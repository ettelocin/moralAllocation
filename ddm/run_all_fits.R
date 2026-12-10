# DDM estimation code: first author N. Desai; edited by N. Sullivan. Questions: n.sullivan@lse.ac.uk
# run_all_fits.R
# Fits all DDMs of the paper at the paper's settings (4 chains, 4,000 iterations,
# 2,000 of them warm-up) to the raw-derived trial data, outside MATLAB.
#
#   Rscript run_all_fits.R [cores=3] [only_subsets=all,odd] [any other fit_ddms.R key=value]
#
# It can be stopped at any time (close the window, or end the Rscript processes)
# and started again: finished fits are kept, one file per model per participant,
# and are not repeated. Progress: model_cache/fits_data_<tag>/stan/progress.log.
# Estimates and fit statistics: ddm/estimates (rewritten at the end of every run,
# and by "Rscript run_all_fits.R run=0" at any time).
#
# By default the parameter-recovery fits are left out: 25 simulated datasets for
# each of 172 participants is 4,300 further fits of the slowest model. Add
# only_subsets=all,odd,recovery to include them.
#
# The trial table is the one pipeline_main.m builds from the raw files and stages in
# paper_cache/stage/data_LR.csv. Run paper once before this script.
raw <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", raw[grep("^--file=", raw)][1])))
root <- dirname(here)
kv <- commandArgs(trailingOnly = TRUE)
has <- function(k) any(startsWith(kv, paste0(k, "=")))
trials <- file.path(root, "paper_cache", "stage", "data_LR.csv")
if (!file.exists(trials)) stop("Trial table not found: ", trials, "\nRun paper once first; it builds the table from the raw files.")
tag <- substr(unname(tools::md5sum(trials)), 1, 8)
args <- c(sprintf("trials=%s", trials),
          sprintf("cache=%s", file.path(root, "model_cache", paste0("fits_data_", tag), "stan")),
          sprintf("estimates=%s", file.path(here, "estimates")),
          sprintf("compiled=%s", file.path(root, "model_cache", "stan_compiled")),
          if (!has("cores")) "cores=3",
          if (!has("only_subsets")) "only_subsets=all,odd",
          kv)
rscript <- file.path(R.home("bin"), "Rscript")
status <- system2(rscript, c("--vanilla", shQuote(file.path(here, "fit_ddms.R")), shQuote(args)))
quit(status = status)
