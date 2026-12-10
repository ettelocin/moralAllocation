# loo_strat.R
# Model comparison of the hierarchical strategy models NA0 to NA5 (fit_strat_hier.R, one fit per model). Per-trial log-likelihoods are recomputed here from the saved participant parameters (par_nat) of a thinned set of draws, then
# PSIS-LOO and WAIC (package loo) are computed on trials (leave-one-trial-out: predicts new trials of the same participant).
# Output (in estimates/): loo_strat_results.txt, loo_strat_participants.csv (elpd per participant and model), loo_strat_summary.csv (read by pipeline_lib/r/pv1_strategy_hier.R).
# Usage: Rscript loo_strat.R [ndraws=400] [models ...]
# Author: N. Sullivan. Questions: n.sullivan@lse.ac.uk
suppressPackageStartupMessages({library(cmdstanr); library(posterior); library(loo)})
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])))
root <- normalizePath(file.path(here, ".."))
args <- commandArgs(TRUE); nd <- if (length(args) && grepl("^[0-9]+$", args[1])) as.integer(args[1]) else 400
models <- setdiff(args, as.character(nd)); if (!length(models)) models <- paste0("NA", 0:5)
d <- read.csv(file.path(root, "paper_cache", "trials_all.csv"))
d <- d[order(d$SubjectNumber, d$Block, d$Trial), ]
orient <- function(p) ifelse(d$Condition == "praise", p, 100 + p) / 100
cl <- function(r) pmin(pmax(r, 0.005), 0.995)
rL <- cl(orient(d$probL)); rR <- cl(orient(d$probR)); pL <- as.numeric(d$preSelectLR == 1); pR <- as.numeric(d$preSelectLR == -1)
subs <- sort(unique(d$SubjectNumber)); j <- match(d$SubjectNumber, subs); N <- nrow(d); J <- length(subs)
cols <- list(NA0 = c("p", "q", "r"), NA1 = c("p", "q", "al", "r"), NA2 = c("p", "q", "al", "be", "r"), NA3 = c("p", "q", "al", "be", "th", "r"),
             NA4 = c("p", "q", "be", "r"), NA5 = c("p", "q", "be", "th", "r"))
wfun <- function(R, m, be, th) switch(m, lin = R, tk = R^be / (R^be + (1 - R)^be)^(1 / be), ref = R^be / (R^be + th^be))
wtype <- c(NA0 = "lin", NA1 = "lin", NA2 = "tk", NA3 = "ref", NA4 = "tk", NA5 = "ref")
set.seed(11); pw <- list(); sm <- list(); dgn <- list()
for (m in models) {
  dir <- file.path(here, "fits", paste0("strat_", m, "_cond"))
  files <- list.files(dir, pattern = "[.]csv$", full.names = TRUE); if (!length(files)) { cat(m, ": no fit in", dir, "\n"); next }
  fit <- as_cmdstan_fit(files); K <- length(cols[[m]])
  dg <- fit$diagnostic_summary(quiet = TRUE); sx <- fit$summary(c("mu", "delta", "sd_"))
  sm[[m]] <- sprintf("%s: divergences %d, max-treedepth hits %d, max R-hat %.3f, min bulk ESS %.0f", m, sum(dg$num_divergent), sum(dg$num_max_treedepth), max(sx$rhat), min(sx$ess_bulk))
  dgn[[m]] <- c(divergences = sum(dg$num_divergent), treedepth_hits = sum(dg$num_max_treedepth), rhat_max = max(sx$rhat), ess_bulk_min = min(sx$ess_bulk))
  pn <- as_draws_matrix(fit$draws("par_nat")); keep <- sort(sample(nrow(pn), min(nd, nrow(pn))))
  ll <- matrix(NA_real_, length(keep), N)
  for (b in seq_along(keep)) {
    P <- matrix(pn[keep[b], ], J, K); colnames(P) <- cols[[m]]            # column-major: par_nat[j, k]
    g <- function(k) if (k %in% colnames(P)) P[j, k] else NULL
    al <- g("al"); be <- g("be"); th <- g("th")
    fl <- function(L, R, pre) (if (is.null(al)) P[j, "p"] * L else P[j, "p"] * L^al) + P[j, "q"] * wfun(R, wtype[[m]], be, th) + P[j, "r"] * pre
    eta <- fl(d$lifeL, rL, pL) - fl(d$lifeR, rR, pR)
    ll[b, ] <- ifelse(d$choseL == 1, plogis(eta, log.p = TRUE), plogis(-eta, log.p = TRUE))
  }
  pw[[m]] <- ll
  cat(m, "log-likelihood matrix", dim(ll), "\n")
}
res <- list(); pp <- data.frame(SubjectNumber = subs)
for (m in names(pw)) {
  ll <- pw[[m]]; l <- suppressWarnings(loo(ll, r_eff = rep(1, N))); w <- suppressWarnings(waic(ll))
  res[[m]] <- l; pp[[paste0("elpd_", m)]] <- as.numeric(tapply(l$pointwise[, "elpd_loo"], j, sum))
  cat(sprintf("%s: elpd_loo %.1f (se %.1f), p_loo %.1f, waic %.1f, Pareto k > 0.7: %d of %d trials; mean in-sample log-lik %.1f\n", m, l$estimates["elpd_loo", 1], l$estimates["elpd_loo", 2],
              l$estimates["p_loo", 1], w$estimates["waic", 1], sum(l$diagnostics$pareto_k > 0.7), N, mean(rowSums(ll))))
}
write.csv(pp, file.path(here, "estimates", "loo_strat_participants.csv"), row.names = FALSE)
# Model-level summary read by the paper script (pipeline_lib/r/pv1_strategy_hier.R): elpd and WAIC with SE, elpd difference NA3 minus model with the trial-level SE of the
# difference (as loo_compare), Pareto-k count, sampler diagnostics.
ref <- if ("NA3" %in% names(res)) "NA3" else names(res)[1]
sumdf <- do.call(rbind, lapply(names(res), function(m) { l <- res[[m]]; w <- suppressWarnings(waic(pw[[m]])); dd <- res[[ref]]$pointwise[, "elpd_loo"] - l$pointwise[, "elpd_loo"]
  data.frame(model = m, n_trials = N, n_participants = J, ndraws = nrow(pw[[m]]), elpd_loo = l$estimates["elpd_loo", 1], se_elpd_loo = l$estimates["elpd_loo", 2], p_loo = l$estimates["p_loo", 1],
             waic = w$estimates["waic", 1], se_waic = w$estimates["waic", 2], ref_model = ref, elpd_diff_ref_minus_model = sum(dd), se_diff = sqrt(N) * sd(dd),
             pareto_k_gt07 = sum(l$diagnostics$pareto_k > 0.7), pareto_k_max = max(l$diagnostics$pareto_k), as.list(dgn[[m]])) }))
write.csv(sumdf, file.path(here, "estimates", "loo_strat_summary.csv"), row.names = FALSE)
sink(file.path(here, "estimates", "loo_strat_results.txt"), split = TRUE)
cat("Hierarchical strategy models, leave-one-trial-out (PSIS-LOO), thinned draws:", nd, "\n"); for (s in sm) cat(s, "\n")
cat("\nModel comparison (elpd differences relative to the best; se of the difference):\n"); print(loo_compare(res), digits = 1)
cat("\nBy participant: number of participants whose summed elpd_loo is highest for each model (and share):\n")
E <- as.matrix(pp[, -1]); best <- colnames(E)[max.col(E)]; print(table(sub("elpd_", "", best)))
cat("\nSummed elpd_loo difference NA3 minus each model, and number of participants favouring NA3:\n")
if ("elpd_NA3" %in% colnames(E)) for (m in setdiff(names(pw), "NA3")) cat(sprintf("NA3 - %s: %.1f; favours NA3 in %d of %d participants\n", m, sum(E[, "elpd_NA3"] - E[, paste0("elpd_", m)]), sum(E[, "elpd_NA3"] > E[, paste0("elpd_", m)]), J))
sink()
