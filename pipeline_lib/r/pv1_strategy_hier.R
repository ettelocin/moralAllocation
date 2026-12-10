# New code: author N. Sullivan. Questions: n.sullivan@lse.ac.uk
# pv1_strategy_hier.R
# Supplementary Information: comparison of the HIERARCHICAL versions of the strategy models NA0 to NA5 (Stan, partial pooling over participants, framing
# condition as a predictor of every participant parameter; strategy_hierarchical/). Reads the cached
# comparison written by loo_strat.R (PSIS-LOO on trials, thinned posterior draws) and reports effect sizes:
#   elpd difference NA3 minus each model, its standard error (trial level, as loo::loo_compare), the ratio of the two, the percentage of participants whose
#   summed elpd favours NA3 over that model, and the percentage of participants for whom each model is best of the six; sampler diagnostics of each fit.
# A positive difference favours NA3. A difference more than 4 standard errors from zero is a large effect on this scale.
#
# Usage: Rscript pv1_strategy_hier.R <dir with loo_strat_summary.csv and loo_strat_participants.csv> <out_dir>
# Writes <out_dir>/stats_strathier.csv (ids 5.H*). Writes no file if the cached comparison is missing (the section then reports NOT RUN).
args <- commandArgs(trailingOnly = TRUE); est_dir <- args[1]; out_dir <- args[2]
src_new <- "ANALYSIS"
rows <- list()
add <- function(id, label, value, src = src_new, isP = 0, upper = 0, extra = "") {
  rows[[length(rows) + 1]] <<- data.frame(id = id, label = label, value = value, src = src, isP = isP, upper = upper, extra = extra)
}
fs <- file.path(est_dir, "loo_strat_summary.csv"); fp <- file.path(est_dir, "loo_strat_participants.csv")
if (file.exists(fs) && file.exists(fp)) {
  S <- read.csv(fs); P <- read.csv(fp); ref <- S$ref_model[1]; J <- nrow(P)
  E <- as.matrix(P[, grep("^elpd_", names(P))]); colnames(E) <- sub("^elpd_", "", colnames(E))
  nb <- sprintf("N = %d trials, %d participants, %d thinned posterior draws", S$n_trials[1], J, S$ndraws[1])
  best <- colnames(E)[max.col(E, ties.method = "first")]
  for (m in S$model) {
    r <- S[S$model == m, ]
    add(paste0("5.H1.", m), sprintf("Hierarchical model %s: elpd_loo", m), r$elpd_loo, extra = sprintf("SE %.1f; %s", r$se_elpd_loo, nb))
    add(paste0("5.H8.", m), sprintf("Hierarchical model %s: share of participants for whom it is the best of the six models (%%)", m), 100 * mean(best == m), extra = sprintf("%d of %d", sum(best == m), J))
    add(paste0("5.H9.", m), sprintf("Hierarchical model %s: divergences / max R-hat", m), r$divergences,
        extra = sprintf("max R-hat %.3f; min bulk ESS %.0f; max-treedepth hits %d; Pareto k > 0.7 for %d of %d trials", r$rhat_max, r$ess_bulk_min, r$treedepth_hits, r$pareto_k_gt07, r$n_trials))
    if (m == ref) next
    d <- r$elpd_diff_ref_minus_model; se <- r$se_diff; dj <- E[, ref] - E[, m]
    add(paste0("5.H2.", m), sprintf("Hierarchical %s minus %s: elpd_loo difference (positive favours %s)", ref, m, ref), d)
    add(paste0("5.H3.", m), sprintf("Hierarchical %s minus %s: SE of the difference", ref, m), se)
    add(paste0("5.H4.", m), sprintf("Hierarchical %s minus %s: difference / SE", ref, m), d / se)
    add(paste0("5.H5.", m), sprintf("Hierarchical %s vs %s: share of participants whose summed elpd favours %s (%%)", ref, m, ref), 100 * mean(dj > 0), extra = sprintf("%d of %d", sum(dj > 0), J))
    add(paste0("5.H6.", m), sprintf("Hierarchical %s minus %s: mean elpd difference per participant (SD in extra)", ref, m), mean(dj), extra = sprintf("SD %.2f; per-participant dz %.2f", sd(dj), mean(dj) / sd(dj)))
  }
  oth <- S$model != ref
  add("5.H7", sprintf("Hierarchical: smallest elpd difference of %s over the other models, in SE units", ref), min(S$elpd_diff_ref_minus_model[oth] / S$se_diff[oth]),
      extra = sprintf("vs %s", S$model[oth][which.min(S$elpd_diff_ref_minus_model[oth] / S$se_diff[oth])]))
}
out <- if (length(rows)) do.call(rbind, rows) else data.frame(id = character(), label = character(), value = numeric(), src = character(), isP = numeric(), upper = numeric(), extra = character())
if (nrow(out)) write.csv(out, file.path(out_dir, "stats_strathier.csv"), row.names = FALSE) else unlink(file.path(out_dir, "stats_strathier.csv"))
cat(sprintf("pv1_strategy_hier.R: %d rows written\n", nrow(out)))
