# New code: author N. Sullivan. Questions: n.sullivan@lse.ac.uk
# make_recovery_sources_ml.R (2026-10-30): source tables for the phi-free recovery runs, from the per-participant MAXIMUM-LIKELIHOOD parameters (strategy_simulations/01b_ml_params.R).
# Why not the posterior means used in the earlier recovery: for the weighted models the vector of marginal posterior means is not a coherent parameter set (p, alpha, q, beta, theta trade off along ridges);
# data simulated from it are far from the real data (mean log-likelihood per participant -246 against -99 for N.2). The ML estimates reproduce the real choices (see strategy_simulations/README.txt).
# Output: strategy/recovery_sources_ml/<model>_param_ests.csv with the model's parameters and SubjectNumber (all 172 participants).
# Run from the top folder of the release:  Rscript strategy/make_recovery_sources_ml.R [models=NA0,NA1,NA2,NA3,NA4,NA5,AA3]
args <- commandArgs(TRUE); kv <- function(k, d) { h <- args[startsWith(args, paste0(k, "="))]; if (length(h)) sub(paste0(k, "="), "", h[1], fixed = TRUE) else d }
models <- strsplit(kv("models", "NA0,NA1,NA2,NA3,NA4,NA5,AA3"), ",")[[1]]
out <- file.path("strategy", "recovery_sources_ml"); dir.create(out, showWarnings = FALSE)
for (m in models) {
  x <- readRDS(file.path("strategy_simulations", "tables", "ml", paste0(m, ".rds")))
  pars <- setdiff(names(x), c("SubjectNumber", "ll", "ll_marginal_means", "Condition", "model"))
  x <- x[order(x$SubjectNumber), c(pars, "SubjectNumber")]
  write.csv(x, file.path(out, paste0(m, "_param_ests.csv")), row.names = FALSE)
  cat(m, ":", nrow(x), "participants; columns", paste(names(x), collapse = ", "), "\n")
}
