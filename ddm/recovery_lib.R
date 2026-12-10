# New code: author N. Sullivan. Questions: n.sullivan@lse.ac.uk
# recovery_lib.R: shared functions for the parameter-recovery results of the Set A DDMs (2026-10-23). Used by ddm/recovery_summary.R and pipeline_lib/r/pv1_ddm_post.R.
# The recovery fits are cached by ddm/fit_ddms.R (subset "recovery") as <cache>/<model>_recovery/<model>_recovery_sub<S>_rep<R>.rds with the source parameters, the posterior summary of
# the refit (mean, sd, 2.5%, 97.5%, R-hat) and diagnostics. For the tDDMs the entry time is compared as |s| (model and simulator use |s|).

# ---- label helpers (2026-10-25): every figure label is in title case (APA style: words of four letters or more capitalised; a, an, the, and, but, or, nor, for, as, at, by, in, of, on, to, per, vs, via lowercase
# unless first or after a colon or opening parenthesis). Acronyms and mixed-case words (WAIC, aDDM, tDDM, RT, SD) and symbols in parentheses ((a), (t), (s), |s|) are left as written; p(...) becomes P(...).
tcase <- function(x) {
  small <- c("a", "an", "the", "and", "but", "or", "nor", "for", "as", "at", "by", "in", "of", "on", "to", "per", "vs", "vs.", "via")
  cap1 <- function(tok, first) {
    m <- regmatches(tok, regexec("^([^[:alnum:]|]*)(.*?)([^[:alnum:]|]*)$", tok, perl = TRUE))[[1]]
    lead <- m[2]; core <- m[3]; trail <- m[4]
    if (!nzchar(core) || !grepl("[A-Za-z]", core)) return(tok)
    if (grepl("[(]", lead)) first <- TRUE
    if (grepl("^[pP][(]", core)) return(paste0(lead, "P(", cap1(substring(core, 3), TRUE), trail))
    if (grepl("^[a-z]$", core) && grepl("[(]", lead) && grepl("[)]", trail)) return(tok)        # a symbol such as (a), (t), (s)
    if (grepl("-", core, fixed = TRUE) && !grepl("^-", core)) return(paste0(lead, paste(vapply(strsplit(core, "-", fixed = TRUE)[[1]], cap1, "", first = TRUE), collapse = "-"), trail))
    if (grepl("[A-Z]", core)) return(tok)                                                          # acronym or mixed case: keep
    if (!first && tolower(core) %in% small) return(tok)
    paste0(lead, toupper(substr(core, 1, 1)), substring(core, 2), trail)
  }
  one <- function(s) {
    if (is.na(s) || !nzchar(s)) return(s)
    w <- strsplit(s, " ", fixed = TRUE)[[1]]; out <- character(length(w)); first <- TRUE
    for (i in seq_along(w)) { out[i] <- cap1(w[i], first); first <- grepl(":$", w[i]) }
    paste(out, collapse = " ")
  }
  vapply(x, one, "", USE.NAMES = FALSE)
}
# display names of DDM parameters (facet labels); the names in the tables keep the code names
par_label <- function(p) {
  m <- c(a = "Boundary Separation (a)", t = "Non-Decision Time (t)", theta_life = "Attentional Discount: Life Expectancy", theta_prob = "Attentional Discount: Responsibility", theta = "Attentional Discount (One Theta)",
         v0 = "Drift Intercept", v_life = "Drift Weight: Life Expectancy", v_prob = "Drift Weight: Responsibility", v_default = "Drift: Preselection",
         "z_beta[1]" = "Starting Point: Intercept", "z_beta[2]" = "Starting Point: Preselection", "v_beta[1]" = "Drift Intercept", "v_beta[2]" = "Drift Weight: Life Expectancy",
         "v_beta[3]" = "Drift Weight: Responsibility", "v_beta[4]" = "Drift: Preselection", z_raw = "Starting Point", s = "Entry Time (|s|)")
  ifelse(p %in% names(m), m[p], p)
}

recovery_collect <- function(root, model, suffix = "recovery") {   # suffix "recovery_odd": recovery fits made with the odd-trial design
  fs <- list.files(file.path(root, paste0(model, "_", suffix)), pattern = "[.]rds$", full.names = TRUE)
  if (length(fs) == 0) return(NULL)
  F <- do.call(rbind, lapply(fs, function(f) {
    r <- readRDS(f); src <- r$source; sm <- r$summary
    pars <- intersect(names(src), rownames(sm))
    data.frame(SubjectNumber = r$SubjectNumber, rep = r$rep, par = pars, source = as.numeric(src[pars]), rec = sm[pars, "mean"], post_sd = sm[pars, "sd"],
               lo = sm[pars, "2.5%"], hi = sm[pars, "97.5%"], max_rhat = r$max_rhat, n_div = r$n_divergent, secs = r$seconds, stringsAsFactors = FALSE)
  }))
  F$model <- if (suffix == "recovery") model else paste0(model, "_odd")
  if (grepl("^tddm_", model)) {
    i <- F$par == "s"
    lo <- ifelse(F$lo[i] > 0, F$lo[i], ifelse(F$hi[i] < 0, -F$hi[i], 0)); hi <- pmax(abs(F$lo[i]), abs(F$hi[i]))
    F$source[i] <- abs(F$source[i]); F$rec[i] <- abs(F$rec[i]); F$lo[i] <- lo; F$hi[i] <- hi
  }
  F
}

# one row per source participant and parameter: recovered value = mean over the participant's simulated datasets
recovery_participant_means <- function(F) {
  do.call(rbind, lapply(split(F, list(F$par, F$SubjectNumber), drop = TRUE), function(z)
    data.frame(par = z$par[1], SubjectNumber = z$SubjectNumber[1], source = z$source[1], rec = mean(z$rec), n = nrow(z), within_sd = if (nrow(z) > 1) sd(z$rec) else NA_real_,
               lo10 = unname(quantile(z$rec, 0.1)), hi90 = unname(quantile(z$rec, 0.9)))))
}

# metrics per parameter, for all fits and for fits with max R-hat < 1.01
recovery_metrics <- function(F) {
  rows <- list()
  for (subset in c("all fits", "converged (R-hat < 1.01)")) {
    G <- if (subset == "all fits") F else F[F$max_rhat < 1.01, ]
    if (nrow(G) == 0) next
    for (p in unique(F$par)) {
      X <- G[G$par == p, ]; if (nrow(X) == 0) next
      P <- recovery_participant_means(X)
      ok <- nrow(P) > 2 && sd(P$source) > 0
      rows[[length(rows) + 1]] <- data.frame(model = F$model[1], subset = subset, par = p, n_participants = nrow(P), n_fits = nrow(X),
        r = if (ok) cor(P$rec, P$source) else NA, slope = if (ok) unname(coef(lm(rec ~ source, P))[2]) else NA,
        bias = mean(P$rec - P$source), bias_in_source_sd = if (ok) mean(P$rec - P$source) / sd(P$source) else NA, rmse = sqrt(mean((P$rec - P$source)^2)),
        sd_source = sd(P$source), coverage95 = mean(X$lo <= X$source & X$source <= X$hi), mean_post_sd = mean(X$post_sd),
        within_sd_mean = mean(P$within_sd, na.rm = TRUE), stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, rows)
}

# convergence of the recovery fits (one row per fit)
recovery_fits <- function(F) unique(F[, c("model", "SubjectNumber", "rep", "max_rhat", "n_div", "secs")])

recovery_plot <- function(F, title, th, pal_line = "#1B9E77") {
  P <- recovery_participant_means(F); P$par <- factor(par_label(P$par), levels = par_label(unique(F$par)))
  ggplot2::ggplot(P, ggplot2::aes(source, rec)) + ggplot2::geom_abline(colour = pal_line) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = lo10, ymax = hi90), colour = "grey70") + ggplot2::geom_point(alpha = 0.8) +
    ggplot2::facet_wrap(~par, nrow = 2, scales = "free") +
    ggplot2::labs(x = "Source Value", y = "Recovered Value (Mean Over Simulated Datasets)", title = tcase(title),
                  caption = "Green line: identity. Each point is one source participant; grey bars: 10th to 90th percentile of the recovered values across that participant's datasets.") + th
}

# ---- model recovery (ddm/fit_ddms.R subset "modelrec"; see ddm/model_recovery_summary.R for the description)
model_recovery_families <- list(preselection = c("static_DDM_null_stan", "static_DDM_vonly_stan", "static_DDM_zonly_stan", "static_DDM_full_stan"),
                                attention = c("static_DDM_full_stan", "addm_1theta_stan_full", "addm_2theta_att_full_stan"),
                                timing = c("static_DDM_full_stan", "tddm_life_later_stan", "tddm_prob_later_stan"))
model_recovery_short <- c(static_DDM_null_stan = "null", static_DDM_vonly_stan = "v-only", static_DDM_zonly_stan = "z-only", static_DDM_full_stan = "full (tDDM 1)",
                          addm_1theta_stan_full = "aDDM 1-theta", addm_2theta_att_full_stan = "aDDM 2-theta", tddm_life_later_stan = "tDDM 2", tddm_prob_later_stan = "tDDM 3")
model_recovery_tables <- function(root, fam = model_recovery_families) {
  ds <- list.files(root, pattern = "_modelrec_", full.names = TRUE)
  L <- do.call(rbind, lapply(ds, function(d) {
    nm <- basename(d); fit <- sub("_modelrec_.*$", "", nm); gen <- sub("^.*_modelrec_", "", nm)
    fs <- list.files(d, pattern = "[.]rds$", full.names = TRUE)
    if (length(fs) == 0) return(NULL)
    do.call(rbind, lapply(fs, function(f) { r <- readRDS(f); data.frame(gen = gen, fit = fit, SubjectNumber = r$SubjectNumber, rep = r$rep, waic = r$waic, max_rhat = r$max_rhat, n_div = r$n_divergent) }))
  }))
  if (is.null(L)) return(NULL)
  conf_all <- list(); pop_all <- list(); dat_all <- list(); allm <- unique(unlist(fam))     # families have different models: tables use the union of models as columns, NA for non-members
  for (fn in names(fam)) {
    M <- fam[[fn]]
    for (g in intersect(M, unique(L$gen))) {
      X <- L[L$gen == g & L$fit %in% M, ]
      key <- paste(X$SubjectNumber, X$rep); ok <- names(which(tapply(X$fit, key, function(z) all(M %in% z))))
      X <- X[key %in% ok, ]
      if (nrow(X) == 0) next
      W <- reshape(X[, c("SubjectNumber", "rep", "fit", "waic")], idvar = c("SubjectNumber", "rep"), timevar = "fit", direction = "wide"); names(W) <- sub("^waic[.]", "", names(W))
      wm <- as.matrix(W[, M]); win <- M[max.col(-wm, ties.method = "first")]; gi <- match(g, M)
      margin <- apply(wm[, -gi, drop = FALSE], 1, min) - wm[, gi]                         # positive: the generating model is better than its best rival
      dat_all[[length(dat_all) + 1]] <- data.frame(family = fn, gen = g, SubjectNumber = W$SubjectNumber, rep = W$rep, winner = win, margin = margin)
      cf <- setNames(rep(NA_real_, length(allm)), allm); cf[M] <- sapply(M, function(m) mean(win == m))
      conf_all[[length(conf_all) + 1]] <- data.frame(family = fn, gen = g, n_datasets = nrow(W), t(cf), correct = mean(win == g), correct_by_gt2 = mean(win == g & margin > 2),
                                                     median_margin = median(margin), check.names = FALSE)
      S <- aggregate(wm, list(rep = W$rep), sum); n_p <- as.integer(table(W$rep)[as.character(S$rep)])
      for (i in seq_len(nrow(S))) {
        v <- unlist(S[i, M]); dv <- setNames(rep(NA_real_, length(allm)), paste0("dWAIC_", allm)); dv[paste0("dWAIC_", M)] <- v - v[g]
        pop_all[[length(pop_all) + 1]] <- data.frame(family = fn, gen = g, rep = S$rep[i], n_participants = n_p[i], winner = M[which.min(v)], gen_wins = M[which.min(v)] == g, t(dv), check.names = FALSE)
      }
    }
  }
  if (length(conf_all) == 0) return(NULL)
  list(fits = L, conf = do.call(rbind, conf_all), pop = do.call(rbind, pop_all), datasets = do.call(rbind, dat_all), fam = fam)
}
