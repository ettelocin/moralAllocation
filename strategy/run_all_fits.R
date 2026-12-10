# Strategy-model code: first author S. Yin; edited by N. Sullivan. Questions: n.sullivan@lse.ac.uk
# run_all_fits.R
# Fits the strategy models for every participant, outside MATLAB.
#
#   Rscript run_all_fits.R [cores=3] [any other fit_strategy_models.R key=value]
#
# Pass 1 of the paper's fits: all 36 models (strategy/models_final) on all 351 recorded trials of each
#   participant, 6 chains started from dispersed values, 1,000 burn-in and 5,000 samples per chain.
#   36 x 172 = 6,192 fits. Results: strategy/estimates.
# strategy/estimates_final is pass 1 plus the reruns with informed starts for fits whose chains sat in
#   different modes (pilot_chains, drop_stuck and task_list options of fit_strategy_models.R; the source of
#   every fit is in strategy/estimates_final/fit_provenance.csv, see strategy/README.txt). The pipeline reads estimates_final.
#
# Fits can be stopped and started again: finished fits are kept in model_cache/strategy_r/<setting>/ and skipped.
# Participants are the ones pv1_build_trials.m keeps (paper_cache/participants.csv);
# run paper once first.
raw <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", raw[grep("^--file=", raw)][1])))
root <- dirname(here); top <- dirname(root)
kv <- commandArgs(trailingOnly = TRUE)
has <- function(k) any(startsWith(kv, paste0(k, "=")))
val <- function(k, d) if (has(k)) sub(paste0("^", k, "="), "", kv[startsWith(kv, paste0(k, "="))][1]) else d
part <- file.path(root, "paper_cache", "participants.csv")
if (!file.exists(part)) stop("Participant list not found: ", part, "\nRun paper once first.")
common <- c(sprintf("raw=%s", file.path(root, "rawData")),
            sprintf("models=%s", file.path(here, "models_final")),
            sprintf("cache=%s", file.path(root, "model_cache", "strategy_r")),
            sprintf("participants=%s", part),
            if (!has("trials")) "trials=all",
            if (!has("chains")) "chains=6",
            if (!has("cores")) "cores=3")
rscript <- file.path(R.home("bin"), "Rscript")
call <- function(extra) system2(rscript, c("--vanilla", shQuote(file.path(here, "fit_strategy_models.R")), shQuote(c(common, extra, kv))))
cat("==== All models, comparison length ====\n")
s1 <- call(sprintf("estimates=%s", file.path(here, "estimates")))
quit(status = s1)
