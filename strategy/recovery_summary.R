# New code: author N. Sullivan. Questions: n.sullivan@lse.ac.uk
# recovery_summary.R: results of the strategy-model recovery checks (2026-10-23; extended 2026-10-25 with figures and a project-root argument; see strategy/run_recovery_model_nophi.R and strategy/README.txt).
# Reads the cached fits in model_cache/strategy_recovery/<phase>/gen_<gen>_rep<k>/<setting>/<model>/<model>_sub<S>.rds (results of fit_strategy_models.R with sim_gen: BIC, DIC, WAIC, posterior mean
# and sd of the parameters, posterior mean and sd of the identified products phi*p, phi*q, phi*r, the source parameters used to simulate, convergence).
# MODEL RECOVERY (phase model): per simulated dataset the winner is the model with the lowest BIC among the generating model and its rivals (the paper's rule); confusion matrix by generating
#   model (share of datasets won by each model), share won by the generating model, share won with a BIC advantage above 2 over the best rival, median advantage; population level: BIC summed
#   over participants per dataset index. The same with DIC and WAIC. Pairwise NA2 versus NA4 (the paper's selected model against the lowest-BIC model) when either generated the data.
# PARAMETER RECOVERY (phase param): for each parameter and product, one point per source participant (mean over the datasets): correlation with the source value, slope, bias in source SDs, RMSE,
#   approximate 95% coverage (posterior mean +- 1.96 posterior sd; the cache keeps mean and sd, not quantiles), posterior sd against the spread across datasets.
# FIGURES (written to figdir): figS6_strategy_param_recovery_NA2 and figS7_strategy_param_recovery_NA4 (source against recovered value, one point per source participant, as Fig. S10),
#   figS20_strategy_model_recovery (share of datasets won by each model, by generating model). All labels in title case.
# Run:  Rscript strategy/recovery_summary.R [phase=both] [root=<top folder of the release>] [out=strategy/estimates_recovery] [figdir=<folder>] [base=model_cache/strategy_recovery]
args <- commandArgs(TRUE); kv <- function(k, d) { h <- args[startsWith(args, paste0(k, "="))]; if (length(h)) sub(paste0(k, "="), "", h[1], fixed = TRUE) else d }
if (nzchar(kv("root", ""))) setwd(kv("root", ""))
rule <- kv("rule", "BIC")   # criterion that decides the winner in the figure (2026-10-30: WAIC is the criterion of the paper; BIC stays the default for the old outputs)
phase <- kv("phase", "both"); out <- kv("out", file.path("strategy", "estimates_recovery")); dir.create(out, showWarnings = FALSE, recursive = TRUE)
figdir <- kv("figdir", out); dir.create(figdir, showWarnings = FALSE, recursive = TRUE)
setting <- "all_dispersed_b1000_s5000_t1"; base <- kv("base", file.path("model_cache", "strategy_recovery"))
have_gg <- requireNamespace("ggplot2", quietly = TRUE)
if (file.exists("ddm/recovery_lib.R")) source("ddm/recovery_lib.R") else tcase <- function(x) x      # tcase(): title case for figure labels
read_fits <- function(ph) {
  ds <- list.dirs(file.path(base, ph), recursive = FALSE); rows <- list()
  for (d in ds) for (mdir in list.dirs(file.path(d, setting), recursive = FALSE)) for (f in list.files(mdir, pattern = "[.]rds$", full.names = TRUE)) rows[[length(rows) + 1]] <- readRDS(f)
  rows
}
save_fig <- function(p, name, w, h) { ggplot2::ggsave(file.path(figdir, paste0(name, ".pdf")), p, width = w, height = h); ggplot2::ggsave(file.path(figdir, paste0(name, ".png")), p, width = w, height = h, dpi = 300); cat("saved figure", name, "\n") }
if (phase %in% c("model", "both") && dir.exists(file.path(base, "model"))) {
  R <- read_fits("model")
  L <- do.call(rbind, lapply(R, function(x) data.frame(gen = x$sim_gen, rep = x$sim_rep, SubjectNumber = x$SubjectNumber, fit = x$model, BIC = x$BIC, DIC = x$DIC, WAIC = x$WAIC,
                                                       rhat_dev = x$rhat_deviance, chains_kept = if (is.null(x$chains_kept)) x$chains else x$chains_kept)))
  write.csv(L, file.path(out, "model_recovery_fits.csv"), row.names = FALSE)
  cat("MODEL RECOVERY:", nrow(L), "fits;", length(unique(paste(L$gen, L$rep, L$SubjectNumber))), "simulated datasets; chains kept per fit (min, median):", min(L$chains_kept), median(L$chains_kept), "\n")
  conf_bic <- NULL
  for (crit in c("BIC", "DIC", "WAIC")) {
    conf <- list(); pop <- list(); pair <- list()
    for (g in sort(unique(L$gen))) {
      X <- L[L$gen == g, ]; models <- sort(unique(c("NA2", "NA4", "NA0", "NA1", "NA5", "AA0", "NA3", "AA3", g))); key <- paste(X$rep, X$SubjectNumber)   # the design's rival set (strategy/run_recovery.R); only datasets fitted by every model count
      ok <- names(which(tapply(X$fit, key, function(z) all(models %in% z)))); X <- X[key %in% ok, ]
      if (nrow(X) == 0) next
      W <- reshape(X[, c("rep", "SubjectNumber", "fit", crit)], idvar = c("rep", "SubjectNumber"), timevar = "fit", direction = "wide"); names(W) <- sub(paste0("^", crit, "[.]"), "", names(W))
      wm <- as.matrix(W[, models]); win <- models[max.col(-wm, ties.method = "first")]; gi <- match(g, models)
      margin <- apply(wm[, -gi, drop = FALSE], 1, min) - wm[, gi]
      conf[[length(conf) + 1]] <- data.frame(gen = g, n_datasets = nrow(W), t(sapply(models, function(m) mean(win == m))), correct = mean(win == g), correct_by_gt2 = mean(win == g & margin > 2), median_margin = median(margin), check.names = FALSE)
      S <- aggregate(wm, list(rep = W$rep), sum)
      pop[[length(pop) + 1]] <- data.frame(gen = g, rep = S$rep, winner = models[max.col(-as.matrix(S[, models]), ties.method = "first")], check.names = FALSE)
      if (g %in% c("NA2", "NA4") && all(c("NA2", "NA4") %in% models)) pair[[length(pair) + 1]] <- data.frame(gen = g, datasets = nrow(W), NA2_beats_NA4 = mean(wm[, "NA2"] < wm[, "NA4"]), median_diff_NA4_minus_NA2 = median(wm[, "NA4"] - wm[, "NA2"]))
    }
    if (length(conf) == 0) next
    # generating models can have different rival sets only if the design was changed; the tables use the union of models as columns
    allm <- unique(unlist(lapply(conf, function(x) setdiff(names(x), c("gen", "n_datasets", "correct", "correct_by_gt2", "median_margin")))))
    cf <- do.call(rbind, lapply(conf, function(x) { y <- x[, c("gen", "n_datasets")]; for (m in allm) y[[m]] <- if (m %in% names(x)) x[[m]] else NA_real_; y$correct <- x$correct; y$correct_by_gt2 <- x$correct_by_gt2; y$median_margin <- x$median_margin; y }))
    pp <- do.call(rbind, pop); pw <- if (length(pair)) do.call(rbind, pair) else NULL
    write.csv(cf, file.path(out, paste0("model_recovery_confusion_", crit, ".csv")), row.names = FALSE); write.csv(pp, file.path(out, paste0("model_recovery_population_", crit, ".csv")), row.names = FALSE)
    if (!is.null(pw)) write.csv(pw, file.path(out, paste0("model_recovery_pairwise_", crit, ".csv")), row.names = FALSE)
    if (crit == rule) conf_bic <- cf
    cat("\n== Share of simulated datasets won by each model (lowest", crit, "); rows = generating model\n"); print(cbind(cf[, 1:2], round(cf[, -(1:2)], 3)), row.names = FALSE)
    cat("population level (", crit, " summed over participants, one comparison per dataset index): generating model wins in",
        sum(pp$winner == pp$gen), "of", nrow(pp), "comparisons\n")
    if (!is.null(pw)) { cat("NA2 against NA4 on datasets generated by NA2 or NA4 (", crit, "):\n"); print(pw, row.names = FALSE, digits = 3) }
  }
  if (have_gg && !is.null(conf_bic)) {
    mc <- setdiff(names(conf_bic), c("gen", "n_datasets", "correct", "correct_by_gt2", "median_margin"))
    H <- do.call(rbind, lapply(seq_len(nrow(conf_bic)), function(i) data.frame(gen = conf_bic$gen[i], winner = mc, share = as.numeric(conf_bic[i, mc]))))
    H <- H[!is.na(H$share), ]; H$gen <- factor(H$gen, levels = rev(unique(conf_bic$gen))); H$winner <- factor(H$winner, levels = mc)
    g <- ggplot2::ggplot(H, ggplot2::aes(winner, gen, fill = share)) + ggplot2::geom_tile(colour = "white") + ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", share)), size = 4) +
      ggplot2::scale_fill_gradient(low = "white", high = "#1B9E77", limits = c(0, 1), name = "Share of Datasets") +
      ggplot2::labs(x = paste0("Winning Model (Lowest ", rule, ")"), y = "Generating Model", title = tcase("Strategy-model recovery: share of simulated datasets won by each model"),
                    caption = paste0("Each row: datasets simulated from the generating model.\nThe model with the lowest ", rule, " among the models fitted to the same dataset wins.")) + ggplot2::theme_classic(base_size = 13)
    save_fig(g, "figS20_strategy_model_recovery", 9, 5.5)
  }
}
if (phase %in% c("param", "both") && dir.exists(file.path(base, "param"))) {
  R <- read_fits("param")
  rows <- list()
  for (x in R) {
    pars <- intersect(names(x$source), names(x$mean))
    src <- x$source; prodsrc <- if (all(c("phi", "p") %in% names(src))) src[["phi"]] * src[intersect(c("p", "q", "r"), names(src))] else NULL
    rows[[length(rows) + 1]] <- data.frame(gen = x$sim_gen, rep = x$sim_rep, SubjectNumber = x$SubjectNumber, par = pars, source = as.numeric(src[pars]), rec = as.numeric(x$mean[pars]), sd = as.numeric(x$sd[pars]), stringsAsFactors = FALSE)
    if (!is.null(prodsrc) && length(x$prod_mean) > 0) {
      nm <- paste0("phi_x_", names(prodsrc)); okp <- nm %in% names(x$prod_mean)
      rows[[length(rows) + 1]] <- data.frame(gen = x$sim_gen, rep = x$sim_rep, SubjectNumber = x$SubjectNumber, par = nm[okp], source = as.numeric(prodsrc)[okp], rec = as.numeric(x$prod_mean[nm[okp]]), sd = as.numeric(x$prod_sd[nm[okp]]), stringsAsFactors = FALSE)
    }
  }
  F <- do.call(rbind, rows); write.csv(F, file.path(out, "param_recovery_fits.csv"), row.names = FALSE)
  fitinfo <- do.call(rbind, lapply(R, function(x) data.frame(gen = x$sim_gen, rep = x$sim_rep, SubjectNumber = x$SubjectNumber, model = x$model, rhat_dev = x$rhat_deviance, chains_kept = if (is.null(x$chains_kept)) x$chains else x$chains_kept, max_rhat = max(x$rhat, na.rm = TRUE))))
  write.csv(fitinfo, file.path(out, "param_recovery_fitinfo.csv"), row.names = FALSE)
  PM <- do.call(rbind, lapply(split(F, list(F$gen, F$par, F$SubjectNumber), drop = TRUE), function(z) data.frame(gen = z$gen[1], par = z$par[1], SubjectNumber = z$SubjectNumber[1], source = z$source[1], rec = mean(z$rec), within = if (nrow(z) > 1) sd(z$rec) else NA,
                                                                                                                     lo = unname(quantile(z$rec, 0.1)), hi = unname(quantile(z$rec, 0.9)))))
  write.csv(PM, file.path(out, "param_recovery_participants.csv"), row.names = FALSE)
  M <- do.call(rbind, lapply(split(F, list(F$gen, F$par), drop = TRUE), function(X) {
    P <- do.call(rbind, lapply(split(X, X$SubjectNumber), function(z) data.frame(source = z$source[1], rec = mean(z$rec), within = if (nrow(z) > 1) sd(z$rec) else NA)))
    ok <- nrow(P) > 2 && sd(P$source) > 0
    data.frame(gen = X$gen[1], par = X$par[1], n_participants = nrow(P), n_fits = nrow(X), r = if (ok) cor(P$rec, P$source) else NA, slope = if (ok) unname(coef(lm(rec ~ source, P))[2]) else NA,
               bias_in_source_sd = if (ok) mean(P$rec - P$source) / sd(P$source) else NA, rmse = sqrt(mean((P$rec - P$source)^2)), cover95_approx = mean(abs(X$rec - X$source) <= 1.96 * X$sd),
               mean_post_sd = mean(X$sd), within_sd_mean = mean(P$within, na.rm = TRUE))
  }))
  write.csv(M, file.path(out, "param_recovery_summary.csv"), row.names = FALSE)
  cat("\nPARAMETER RECOVERY:", nrow(F), "parameter rows from", length(R), "fits\n"); print(cbind(M[, 1:4], round(M[, -(1:4)], 3)), row.names = FALSE)
  if (have_gg) {
    plab <- c(p = "p (Weight on Life Expectancy)", q = "q (Weight on Responsibility)", alpha = "Alpha (Curvature of Life Expectancy)", beta = "Beta (Curvature of Responsibility)", theta = "Theta (Reference Parameter)",
              r = "Tau (Preselection Boost)", phi = "Phi", phi_x_p = "Phi x p", phi_x_q = "Phi x q", phi_x_r = "Phi x r")
    ord <- c("p", "q", "alpha", "beta", "theta", "r", "phi", "phi_x_p", "phi_x_q", "phi_x_r")
    for (g in sort(unique(PM$gen))) {
      D <- PM[PM$gen == g & PM$par %in% ord, ]; if (nrow(D) == 0) next
      D$par <- factor(plab[D$par], levels = plab[ord[ord %in% D$par]])
      pl <- ggplot2::ggplot(D, ggplot2::aes(source, rec)) + ggplot2::geom_abline(colour = "#1B9E77") + ggplot2::geom_linerange(ggplot2::aes(ymin = lo, ymax = hi), colour = "grey70") + ggplot2::geom_point(alpha = 0.8) +
        ggplot2::facet_wrap(~par, nrow = 3, scales = "free") +
        ggplot2::labs(x = "Source Value", y = "Recovered Value (Mean Over Simulated Datasets)", title = tcase(paste0("Parameter recovery, strategy model ", paste0(substr(g, 1, 1), ".", substr(g, 3, 3)), " (", length(unique(D$SubjectNumber)), " source participants)")),
                      caption = "Green line: identity. Each point is one source participant; grey bars: 10th to 90th percentile of the recovered values across that participant's datasets.") +
        ggplot2::theme_classic(base_size = 12)
      save_fig(pl, paste0("figS", if (g %in% c("NA3", "NA2", "NA4")) c(NA3 = 5, NA2 = 6, NA4 = 7)[[g]] else paste0("x_", g), "_strategy_param_recovery_", g), 11, 9)
    }
  }
}
