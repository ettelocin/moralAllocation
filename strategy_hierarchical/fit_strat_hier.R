# fit_strat_hier.R
# Hierarchical versions of the strategy models NA0 to NA5 (Stan files strat_NA*_hier.stan, written by gen_strat_hier.py), each with framing condition as a
# predictor of every participant-level parameter. Used for the model comparison in the Supplementary Information (loo_strat.R). See README.txt.
#
# Usage: Rscript fit_strat_hier.R <model: NA0|NA1|NA2|NA3|NA4|NA5> [key=value ...]
#   cond_effect [1]   0 fits the same model without condition effects (for comparison)
#   subjects    [all] comma-separated SubjectNumbers (for quick tests)
#   chains [4]  warmup [1000]  sampling [1000]  threads [8]  seed [20261105]  tag [""] (appended to the output name)
#   adapt_delta [0.9]  max_treedepth [10]
# Output: strategy_hierarchical/fits/strat_<model>_<cond|nocond><tag>/ (CmdStan CSV files) and a summary .rds.
#
# Author: N. Sullivan. Questions: n.sullivan@lse.ac.uk
suppressPackageStartupMessages(library(cmdstanr))
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])))
root <- normalizePath(file.path(here, ".."))
args <- commandArgs(trailingOnly = TRUE); model <- args[1]
kv <- setNames(sub("^[^=]*=", "", args[-1]), sub("=.*$", "", args[-1]))
arg <- function(n, d) if (n %in% names(kv)) kv[[n]] else d
cond_effect <- as.integer(arg("cond_effect", "1")); tag <- arg("tag", "")
chains <- as.integer(arg("chains", "4")); warmup <- as.integer(arg("warmup", "1000")); sampling <- as.integer(arg("sampling", "1000"))
threads <- as.integer(arg("threads", "8")); seed <- as.integer(arg("seed", "20261105"))
subjects <- arg("subjects", "all"); adapt_delta <- as.numeric(arg("adapt_delta", "0.9")); max_td <- as.integer(arg("max_treedepth", "10"))
stopifnot(model %in% paste0("NA", 0:5))

d <- read.csv(file.path(root, "paper_cache", "trials_all.csv"))     # all 60,372 trials of the 172 participants
subs <- sort(unique(d$SubjectNumber))
if (subjects != "all") subs <- intersect(subs, as.integer(strsplit(subjects, ",")[[1]]))
d <- d[d$SubjectNumber %in% subs, ]
d <- d[order(d$SubjectNumber, d$Block, d$Trial), ]
subj <- match(d$SubjectNumber, subs)
condJ <- sapply(subs, function(s) if (d$Condition[d$SubjectNumber == s][1] == "praise") 0.5 else -0.5)
cat(sprintf("%s | %d participants (%d praise) | %d trials | cond_effect %d\n", model, length(subs), sum(condJ > 0), nrow(d), cond_effect))

orient <- function(p) ifelse(d$Condition == "praise", p, 100 + p) / 100      # higher is better in both conditions
clamp <- function(r) pmin(pmax(r, 0.005), 0.995)
data <- list(N = nrow(d), J = length(subs), subj = subj, cond = condJ,
             lifeL = d$lifeL, lifeR = d$lifeR, respL = clamp(orient(d$probL)), respR = clamp(orient(d$probR)),
             preL = as.numeric(d$preSelectLR == 1), preR = as.numeric(d$preSelectLR == -1), y = d$choseL, cond_effect = cond_effect, grainsize = 1000)
stan_file <- file.path(here, paste0("strat_", model, "_hier.stan"))

mod <- cmdstan_model(stan_file, cpp_options = list(stan_threads = TRUE), dir = file.path(here, "compiled"))
out <- file.path(here, "fits", sprintf("strat_%s_%s%s", model, if (cond_effect) "cond" else "nocond", tag)); dir.create(out, recursive = TRUE, showWarnings = FALSE)
t0 <- Sys.time()
fit <- mod$sample(data = data, chains = chains, parallel_chains = chains, threads_per_chain = threads,
                  iter_warmup = warmup, iter_sampling = sampling, seed = seed, refresh = 50, output_dir = out,
                  adapt_delta = adapt_delta, max_treedepth = max_td, init = 0.1)
cat("elapsed", format(Sys.time() - t0), "\n")
saveRDS(list(subs = subs, cond = condJ, data_N = nrow(d), summary = fit$summary(c("mu", "delta", "sd_", "mean_blame", "mean_praise", "mean_diff")),
             diagnostics = fit$diagnostic_summary(), elapsed = Sys.time() - t0), file.path(out, "summary.rds"))
print(fit$diagnostic_summary())
print(fit$summary(c("mu", "delta", "sd_", "mean_diff")), n = 80)
