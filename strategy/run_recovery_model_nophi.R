# New code: author N. Sullivan. Questions: n.sullivan@lse.ac.uk
# run_recovery_model_nophi.R (2026-10-30): model and parameter recovery of the strategy models with the PHI-FREE additive model files, judged by WAIC (the criterion of the paper; BIC and DIC are also stored).
#   Rscript strategy/run_recovery_model_nophi.R phase=model|param [cores=8] [gens=...] [reps=...] [seed_offset=0] [out_root=<folder>] [dry=1]
# Same design as run_recovery.R, but (a) the phi-free model files (strategy/models_final), (b) sources = maximum-likelihood parameters (strategy/recovery_sources_ml, make_recovery_sources_ml.R),
# (c) generating models and rivals chosen from the WAIC ranking of the real data:
#   phase=model: generating models NA0, NA1, NA2, NA3, NA4, NA5, AA3 (default) x 2 datasets x 20 source participants; rivals NA0, NA1, NA2, NA3, NA4, NA5, AA3, AA0 (the leading models by WAIC plus A.0).
#   phase=param: parameter recovery of the model of Table 1 (default NA3): 10 datasets x 20 source participants, only the generating model is fitted.
# Fitting protocol as in run_recovery.R: 12 pilot chains, 6 final chains, chains more than 10 deviance units above the best dropped (at least 3 kept), 5,000 samples after 1,000 burn-in.
# Fits that fail the chain rule leave no file: repeat the command with seed_offset=1, then 2 (finished fits are skipped).
# Output: <out_root>/<phase>/gen_<gen>_rep<k>/ (fits) and <out_root>/estimates/<phase>/gen_<gen>_rep<k>/ (tables); default out_root = model_cache/strategy_recovery_nophi_waic.
# Summary: strategy/recovery_summary_waic.R
raw <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", raw[grep("^--file=", raw)][1]))); root <- dirname(here); top <- dirname(root)
kv <- commandArgs(trailingOnly = TRUE)
arg <- function(k, d) { h <- kv[startsWith(kv, paste0(k, "="))]; if (length(h)) sub(paste0(k, "="), "", h[1], fixed = TRUE) else d }
phase <- arg("phase", "model"); cores <- arg("cores", "8"); seed_offset <- as.integer(arg("seed_offset", "0")); dry <- arg("dry", "0") == "1"; run_flag <- arg("run", "1")
out_root <- arg("out_root", file.path(root, "model_cache", "strategy_recovery_nophi_waic"))
S20 <- as.integer(strsplit(arg("subjects", "1,20,39,58,77,96,115,134,153,173,10,29,48,67,86,105,124,143,162,172"), ",")[[1]])
rivals <- c("NA0", "NA1", "NA2", "NA3", "NA4", "NA5", "AA3", "AA0")
gens <- strsplit(arg("gens", if (phase == "model") "NA0,NA1,NA2,NA3,NA4,NA5,AA3" else "NA3"), ",")[[1]]
reps <- as.integer(strsplit(arg("reps", if (phase == "model") "1,2" else "1,2,3,4,5,6,7,8,9,10"), ",")[[1]])
rscript <- file.path(R.home("bin"), "Rscript"); status <- integer(0)
for (g in gens) for (k in reps) {
  src <- file.path(here, "recovery_sources_ml", paste0(g, "_param_ests.csv"))
  if (!file.exists(src)) stop("source table missing: ", src, " (run strategy/make_recovery_sources_ml.R)")
  tag <- sprintf("gen_%s_rep%02d", g, k)
  args <- c(file.path(here, "fit_strategy_models.R"),
            sprintf("raw=%s", file.path(root, "rawData")), sprintf("models=%s", file.path(here, "models_final")), sprintf("settings=%s", file.path(here, "models", "model_settings.csv")),
            sprintf("cache=%s", file.path(out_root, phase, tag)), sprintf("estimates=%s", file.path(out_root, "estimates", phase, tag)),
            sprintf("participants=%s", file.path(root, "paper_cache", "participants.csv")), sprintf("trial_table=%s", file.path(root, "paper_cache", "stage", "data_LR.csv")), "trials=all",
            sprintf("subjects=%s", paste(S20, collapse = ",")), sprintf("only_models=%s", if (phase == "model") paste(unique(c(rivals, g)), collapse = ",") else g),
            sprintf("sim_gen=%s", g), sprintf("sim_params=%s", src), sprintf("sim_rep=%d", k),
            sprintf("cores=%s", cores), "chains=6", sprintf("seed=%d", 20265051 + 100 * seed_offset), "drop_stuck=1", "stuck_thresh=10", "pilot_chains=12", if (run_flag == "0") "run=0")
  cat("\n==== phi-free", phase, "recovery | generating model", g, "| dataset", k, "|", tag, "====\n")
  if (dry) { cat(paste(shQuote(args), collapse = " "), "\n"); next }
  status <- c(status, system2(rscript, c("--vanilla", shQuote(args))))
}
if (any(status != 0)) { cat("at least one call ended with a non-zero status:", status, "\n"); quit(status = 1) }
