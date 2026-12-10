# New code: author N. Sullivan. Questions: n.sullivan@lse.ac.uk
# run_phi_decoupled.R: driver for the phi-decoupled recovery of NA2 (2026-10-27; see strategy/make_decoupled_sources.R). Same machinery as run_recovery.R (which is left untouched while other runs use it).
#   Rscript strategy/run_phi_decoupled.R [cores=4] [reps=1,2,3,4,5] [seed_offset=0] [run=0]
# Datasets are simulated from NA2 with the decoupled source parameters (phi rescaled, p, q, r rescaled inversely, products unchanged) for the 20 source participants and only NA2 is fitted (final protocol).
# Output: model_cache/strategy_recovery_decoupled/gen_NA2_rep<k>/ ; summary: strategy/phi_decoupled_summary.R. run=0 only reports how many fits are missing (completion check for ddm/watchdog.ps1);
# the exit status is non-zero when a call failed.
raw <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", raw[grep("^--file=", raw)][1]))); root <- dirname(here); top <- dirname(root)
kv <- commandArgs(trailingOnly = TRUE)
arg <- function(k, d) { h <- kv[startsWith(kv, paste0(k, "="))]; if (length(h)) sub(paste0(k, "="), "", h[1], fixed = TRUE) else d }
cores <- arg("cores", "4"); seed_offset <- as.integer(arg("seed_offset", "0")); run_flag <- arg("run", "1"); reps <- as.integer(strsplit(arg("reps", "1,2,3,4,5"), ",")[[1]])
S20 <- c(1, 20, 39, 58, 77, 96, 115, 134, 153, 173, 10, 29, 48, 67, 86, 105, 124, 143, 162, 172)
src <- file.path(here, "recovery_sources_decoupled", "NA2_param_ests.csv")
if (!file.exists(src)) stop("run strategy/make_decoupled_sources.R first")
rscript <- file.path(R.home("bin"), "Rscript"); status <- integer(0)
for (k in reps) {
  tag <- sprintf("gen_NA2_rep%02d", k)
  args <- c(file.path(here, "fit_strategy_models.R"), sprintf("raw=%s", file.path(root, "rawData")), sprintf("models=%s", file.path(here, "models")),
            sprintf("cache=%s", file.path(root, "model_cache", "strategy_recovery_decoupled", tag)), sprintf("estimates=%s", file.path(here, "estimates_recovery_decoupled", tag)),
            sprintf("participants=%s", file.path(root, "paper_cache", "participants.csv")), sprintf("trial_table=%s", file.path(root, "paper_cache", "stage", "data_LR.csv")), "trials=all",
            sprintf("subjects=%s", paste(S20, collapse = ",")), "only_models=NA2", "sim_gen=NA2", sprintf("sim_params=%s", src), sprintf("sim_rep=%d", k),
            sprintf("cores=%s", cores), "chains=6", sprintf("seed=%d", 20267071 + 100 * seed_offset), "drop_stuck=1", "stuck_thresh=10", "pilot_chains=12", if (run_flag == "0") "run=0")
  cat("\n==== phi-decoupled recovery, dataset", k, "====\n")
  status <- c(status, system2(rscript, c("--vanilla", shQuote(args))))
}
if (any(status != 0)) { cat("at least one call ended with a non-zero status:", status, "\n"); quit(status = 1) }
