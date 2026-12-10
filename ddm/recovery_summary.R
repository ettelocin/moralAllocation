# New code: author N. Sullivan. Questions: n.sullivan@lse.ac.uk
# recovery_summary.R: parameter-recovery results for the Set A DDMs from the cached recovery fits (written by fit_ddms.R, subset "recovery"). (2026-10-22, refactored 2026-10-23)
# Reads <cache>/<model>_recovery/*.rds directly (source parameters, posterior summary of each refit, diagnostics); the functions are in ddm/recovery_lib.R, shared with the paper pipeline.
# Per model and parameter: correlation of recovered with source (recovered = mean over a participant's simulated datasets), slope, bias, RMSE, coverage of the source value by the 95% interval of
# each refit, within-participant spread against the refit posterior sd; convergence of the refits. Results for all fits and for fits with max R-hat < 1.01.
# Usage (from ddm/):  Rscript recovery_summary.R [models=addm_2theta_att_full_stan,static_DDM_full_stan,tddm_life_later_stan,tddm_prob_later_stan] [out=estimates_recovery]
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(TRUE); kv <- function(k, d) { h <- args[startsWith(args, paste0(k, "="))]; if (length(h)) sub(paste0(k, "="), "", h[1]) else d }
models <- strsplit(kv("models", "addm_2theta_att_full_stan,static_DDM_full_stan,tddm_life_later_stan,tddm_prob_later_stan"), ",")[[1]]
out_dir <- kv("out", "estimates_recovery"); dir.create(out_dir, showWarnings = FALSE)
root <- kv("cache", "../model_cache/fits_data_4cd7b752/stan")
source("recovery_lib.R"); th <- theme_classic(base_size = 12)
M <- NULL; FF <- NULL
for (model in models) {
  F <- recovery_collect(root, model)
  if (is.null(F)) { cat(model, ": no recovery fits found\n"); next }
  M <- rbind(M, recovery_metrics(F)); FF <- rbind(FF, recovery_fits(F))
  g <- recovery_plot(F, model, th)
  ggsave(file.path(out_dir, paste0("recovery_", model, ".png")), g, width = 12, height = 7, dpi = 200); ggsave(file.path(out_dir, paste0("recovery_", model, ".pdf")), g, width = 12, height = 7)
}
write.csv(M, file.path(out_dir, "recovery_summary.csv"), row.names = FALSE); write.csv(FF, file.path(out_dir, "recovery_fits.csv"), row.names = FALSE)
cat("\nConvergence of the recovery fits:\n"); print(do.call(rbind, lapply(split(FF, FF$model), function(x) data.frame(model = x$model[1], fits = nrow(x), rhat_ge_1.01 = sum(x$max_rhat >= 1.01), with_divergences = sum(x$n_div > 0), max_rhat = round(max(x$max_rhat), 3)))), row.names = FALSE)
cat("\nRecovery summary (all fits):\n"); print(M[M$subset == "all fits", c("model", "par", "n_participants", "n_fits", "r", "slope", "bias_in_source_sd", "rmse", "coverage95", "mean_post_sd", "within_sd_mean")], digits = 3, row.names = FALSE)
