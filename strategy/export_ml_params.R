# New code: author N. Sullivan. Questions: n.sullivan@lse.ac.uk
# export_ml_params.R: copy the per-participant maximum-likelihood parameters of the selected model (NA3) from strategy_simulations to strategy/estimates_ml/ for Fig. S3 (MATLAB reads csv).
# Why ML and not the posterior means: p, alpha, q, beta, theta trade off along ridges, so the vector of marginal posterior means is not a coherent parameter set (strategy_simulations/README.txt).
# Run from the top folder of the release:  Rscript strategy/export_ml_params.R
out <- file.path("strategy", "estimates_ml"); dir.create(out, showWarnings = FALSE)
for (m in c("NA3", "NA2")) {
  x <- readRDS(file.path("strategy_simulations", "tables", "ml", paste0(m, ".rds"))); x$model <- NULL
  write.csv(x[order(x$SubjectNumber), ], file.path(out, paste0(m, "_param_ml.csv")), row.names = FALSE); cat(m, nrow(x), "participants\n")
}
