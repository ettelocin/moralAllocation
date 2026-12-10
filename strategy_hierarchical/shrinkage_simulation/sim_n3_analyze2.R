# sim_n3_analyze2.R
# Shrinkage of extreme individuals, robust version of sim_n3_analyze.R, for the scenarios of sim_n3_fit2.R:
#   w_normal, w_t   : truth = winsorised ML parameters (no optimiser-bound artefacts), normal vs multivariate-t population distribution
#   ml_normal, ml_t : truth = raw ML parameters (heavy, with boundary artefacts); ml_normal is the original fit (fits/sim_n3_mltruth)
# Quantities (as sim_n3_analyze.R): Rlife, Rresp, lratio = log(|Rresp|/|Rlife|), sens, r. Metrics are computed on the raw scale for w and on a signed-log scale for ml
# (the raw ML truth has values up to 2e8). Reported per method: Spearman; slope of estimate on truth (1 = unbiased, < 1 = shrunk); extremes_kept (median over the 10% most
# extreme true values of |estimate - median(truth)| / |truth - median(truth)|; 1 = full size); mean estimate vs mean truth in the lowest and highest decile; 95% interval coverage (all, top 10%).
# Per-participant ML on the simulated choices (theta <= 1) is cached in sim_<tag>_ml.csv.
# Usage: Rscript sim_n3_analyze2.R [scenario ...]   (default: all scenarios whose fit exists)
# Author: N. Sullivan. Questions: n.sullivan@lse.ac.uk
suppressPackageStartupMessages({library(cmdstanr); library(posterior)})
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])))
out_dir <- file.path(here, "estimates")   # outputs and the cached per-participant maximum-likelihood fits (sim_<tag>_ml.csv)
Q <- c("Rlife", "Rresp", "lratio", "sens", "r")
sc <- list(w_normal = list(tag = "n3w", dir = "sim_n3w_w_normal"), w_t = list(tag = "n3w", dir = "sim_n3w_w_t"),
           ml_normal = list(tag = "n3", dir = "sim_n3_mltruth"), ml_t = list(tag = "n3", dir = "sim_n3_ml_t"))
want <- commandArgs(TRUE); if (!length(want)) want <- names(sc)
quant <- function(p, q, al, be, th, r, s) {
  wr <- function(R) R^be / (R^be + th^be)
  Rl <- p * (19^al - 3^al); Rr <- q * (wr(0.995) - wr(0.005))
  eta <- sapply(seq_len(nrow(s)), function(i) p * s$lifeL[i]^al + q * wr(s$rL[i]) + r * s$pL[i] - (p * s$lifeR[i]^al + q * wr(s$rR[i]) + r * s$pR[i]))
  eta <- matrix(eta, nrow = length(p))
  cbind(Rlife = Rl, Rresp = Rr, lratio = log(abs(Rr) / abs(Rl)), sens = apply(eta, 1, sd), r = r)
}
vf <- function(x, L, R, pre) x[1] * L^x[3] + x[2] * (R^x[4] / (R^x[4] + x[5]^x[4])) + x[6] * pre
ml_fit <- function(s) {
  nll <- function(x) { eta <- vf(x, s$lifeL, s$rL, s$pL) - vf(x, s$lifeR, s$rR, s$pR); -sum(s$choseL * plogis(eta, log.p = TRUE) + (1 - s$choseL) * plogis(-eta, log.p = TRUE)) }
  best <- list(value = Inf)
  for (k in 1:25) { x0 <- c(runif(1, -20, 40), runif(1, -20, 100), runif(1, .1, 2), runif(1, .3, 3), runif(1, .1, 1), runif(1, 0, 3))
    o <- try(optim(x0, nll, method = "L-BFGS-B", lower = c(-100, -100, .01, .01, .01, 0), upper = c(100, 5000, 5, 5, 1, 50)), silent = TRUE)
    if (!inherits(o, "try-error") && is.finite(o$value) && o$value < best$value) best <- o }
  best$par
}
sl <- function(x) sign(x) * log1p(abs(x))
metrics <- function(est, tru, lo = NULL, hi = NULL, tf = identity) {
  ok <- is.finite(est) & is.finite(tru); if (!is.null(lo)) { lo <- lo[ok]; hi <- hi[ok] }
  e <- tf(est[ok]); t <- tf(tru[ok]); md <- median(t); dd <- abs(t - md); top <- dd >= quantile(dd, .9)
  up <- t >= quantile(t, .9); dn <- t <= quantile(t, .1)
  cv <- if (is.null(lo)) c(NA, NA) else c(mean(tf(lo) <= t & t <= tf(hi)), mean(tf(lo)[top] <= t[top] & t[top] <= tf(hi)[top]))
  c(n = length(t), spearman = cor(e, t, method = "spearman"), slope = unname(coef(lm(e ~ t))[2]), extremes_kept = median(abs(e[top] - md) / dd[top]),
    est_low10 = mean(e[dn]), true_low10 = mean(t[dn]), est_high10 = mean(e[up]), true_high10 = mean(t[up]), sd_ratio = sd(e) / sd(t), cover_all = cv[1], cover_top10 = cv[2])
}
sink(file.path(out_dir, "sim_n3_results2.txt"), split = TRUE)
cat("Shrinkage of extreme individuals in hierarchical N.3: winsorised truth (w) and raw ML truth (ml); normal vs multivariate-t population (see sim_n3_analyze2.R).\n")
cat("Scale: raw for w; signed log (sign(x) log(1+|x|)) for ml, except lratio (raw). extremes_kept 1 = extremes recovered at full size, < 1 = shrunk toward the middle.\n\n")
allres <- list()
for (nm in intersect(want, names(sc))) {
  S <- sc[[nm]]; fd <- file.path(here, "fits", S$dir); files <- list.files(fd, pattern = "[.]csv$", full.names = TRUE)
  if (length(files) < 4) { cat(nm, ": fit not available\n\n"); next }
  d <- read.csv(file.path(here, paste0("sim_", S$tag, "_data.csv"))); M <- read.csv(file.path(here, paste0("sim_", S$tag, "_truth.csv"))); subs <- M$SubjectNumber; J <- length(subs)
  fit <- as_cmdstan_fit(files); dg <- fit$diagnostic_summary(quiet = TRUE); pars <- c("mu", "delta", "sd_", if (grepl("_t$", nm)) "nu")
  sm <- fit$summary(pars)
  cat(sprintf("==== %s: divergences %d, max-treedepth hits %d, max R-hat %.3f, min bulk ESS %.0f", nm, sum(dg$num_divergent), sum(dg$num_max_treedepth), max(sm$rhat), min(sm$ess_bulk)))
  if (grepl("_t$", nm)) cat(sprintf("; nu median %.1f [%.1f, %.1f]", sm$median[sm$variable == "nu"], sm$q5[sm$variable == "nu"], sm$q95[sm$variable == "nu"]))
  cat("\n")
  isT <- grepl("_t$", nm)   # fit diagnostics for the paper script (pv1_shrinkage_sim.R)
  write.csv(data.frame(scenario = nm, divergences = sum(dg$num_divergent), treedepth_hits = sum(dg$num_max_treedepth), rhat_max = max(sm$rhat), ess_bulk_min = min(sm$ess_bulk),
                       nu_median = if (isT) sm$median[sm$variable == "nu"] else NA, nu_q5 = if (isT) sm$q5[sm$variable == "nu"] else NA, nu_q95 = if (isT) sm$q95[sm$variable == "nu"] else NA,
                       n_participants = nrow(read.csv(file.path(here, paste0("sim_", S$tag, "_truth.csv"))))), file.path(out_dir, paste0("sim_n3_fit_diagnostics_", nm, ".csv")), row.names = FALSE)
  Tq <- t(sapply(seq_len(J), function(i) quant(M$p[i], M$q[i], M$alpha[i], M$beta[i], M$theta[i], M$r[i], d[d$SubjectNumber == subs[i], ]))); colnames(Tq) <- Q
  set.seed(1); pn <- as_draws_matrix(fit$draws("par_nat")); keep <- sort(sample(nrow(pn), min(300, nrow(pn))))
  HM <- HL <- HU <- matrix(NA, J, 5, dimnames = list(NULL, Q))
  for (i in seq_len(J)) { g <- function(k) pn[keep, sprintf("par_nat[%d,%d]", i, k)]
    qq <- quant(g(1), g(2), g(3), g(4), g(5), g(6), d[d$SubjectNumber == subs[i], ])
    HM[i, ] <- apply(qq, 2, median); HL[i, ] <- apply(qq, 2, quantile, .025); HU[i, ] <- apply(qq, 2, quantile, .975) }
  mf <- file.path(out_dir, paste0("sim_", S$tag, "_ml.csv"))
  if (!file.exists(mf)) {
    if (S$tag == "n3" && file.exists(file.path(here, "sim_n3_estimates.csv"))) { e <- read.csv(file.path(here, "sim_n3_estimates.csv")); MLm <- as.matrix(e[, paste0("ml_", Q)]); colnames(MLm) <- Q }
    else { set.seed(2); MLm <- t(sapply(seq_len(J), function(i) { s <- d[d$SubjectNumber == subs[i], ]; x <- ml_fit(s); quant(x[1], x[2], x[3], x[4], x[5], x[6], s) })); colnames(MLm) <- Q }
    write.csv(MLm, mf, row.names = FALSE) } else MLm <- as.matrix(read.csv(mf))
  rows <- list()
  for (k in Q) { tf <- if (grepl("^ml", nm) && k != "lratio") sl else identity
    rows[[length(rows) + 1]] <- c(quantity = k, method = "hierarchical", round(metrics(HM[, k], Tq[, k], HL[, k], HU[, k], tf), 2))
    rows[[length(rows) + 1]] <- c(quantity = k, method = "ML per participant", round(metrics(MLm[, k], Tq[, k], tf = tf), 2)) }
  res <- as.data.frame(do.call(rbind, rows)); res$scenario <- nm; allres[[nm]] <- res
  print(res[, setdiff(names(res), "scenario")], row.names = FALSE)
  cat("Truth, 5/50/95%:\n"); print(round(apply(Tq, 2, quantile, c(.05, .5, .95)), 2)); cat("\n")
  write.csv(cbind(SubjectNumber = subs, setNames(as.data.frame(Tq), paste0("true_", Q)), setNames(as.data.frame(HM), paste0("hier_", Q)), setNames(as.data.frame(MLm), paste0("ml_", Q)),
                  setNames(as.data.frame(HL), paste0("hier_lo_", Q)), setNames(as.data.frame(HU), paste0("hier_hi_", Q))),
            file.path(out_dir, paste0("sim_n3_estimates_", nm, ".csv")), row.names = FALSE)
}
sink()
