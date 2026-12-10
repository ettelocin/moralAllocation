# sim_cond_fit.R
# EXPLORATORY. Recovery of condition differences (see sim_cond_analyze.R). Hierarchical N.3 (n3_hier.stan, normal population) on the simulated data sim_n3w_data.csv with the condition
# labels PERMUTED among the 86 simulated participants (43 and 43, seed 5000 + rep). The participants' true parameters and simulated choices are unchanged, so the true population difference
# between the permuted groups is zero (the true sample difference is whatever the permutation produces). rep = 0 is the observed labelling and is the existing fit
# fits/sim_n3w_w_normal (sim_n3_fit2.R); it is not refitted here.
# Usage: Rscript sim_cond_fit.R rep=1 [chains=4] [threads=8] [warmup=500] [sampling=500]
# Output: fits/sim_cond_rep<rep>/, estimates/sim_cond_labels_rep<rep>.csv
# Author: N. Sullivan. Questions: n.sullivan@lse.ac.uk
suppressPackageStartupMessages(library(cmdstanr))
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])))
args <- commandArgs(trailingOnly = TRUE); kv <- setNames(sub("^[^=]*=", "", args), sub("=.*$", "", args))
g <- function(n, d) if (n %in% names(kv)) as.numeric(kv[[n]]) else d
rep <- g("rep", 1); chains <- g("chains", 4); threads <- g("threads", 8); warm <- g("warmup", 500); samp <- g("sampling", 500)
stopifnot(rep >= 1)
d <- read.csv(file.path(here, "sim_n3w_data.csv")); M <- read.csv(file.path(here, "sim_n3w_truth.csv")); subs <- M$SubjectNumber
set.seed(5000 + rep)
lab <- sample(M$Condition)                                   # permuted labels, one per participant (order of subs)
write.csv(data.frame(SubjectNumber = subs, Condition_true = M$Condition, Condition_permuted = lab), file.path(here, "estimates", sprintf("sim_cond_labels_rep%d.csv", rep)), row.names = FALSE)
condJ <- ifelse(lab == "praise", 0.5, -0.5)
subj <- match(d$SubjectNumber, subs)
data <- list(N = nrow(d), J = length(subs), subj = subj, cond = condJ, lifeL = d$lifeL, lifeR = d$lifeR, respL = d$rL, respR = d$rR,
             preL = d$pL, preR = d$pR, y = d$choseL, cond_effect = 1L, grainsize = 1000)
mod <- cmdstan_model(file.path(here, "n3_hier.stan"), cpp_options = list(stan_threads = TRUE), dir = file.path(here, "compiled"))
out <- file.path(here, "fits", sprintf("sim_cond_rep%d", rep)); dir.create(out, recursive = TRUE, showWarnings = FALSE)
t0 <- Sys.time()
fit <- mod$sample(data = data, chains = chains, parallel_chains = chains, threads_per_chain = threads, iter_warmup = warm, iter_sampling = samp,
                  seed = 20261120 + rep, refresh = 50, output_dir = out, adapt_delta = 0.95, max_treedepth = 12, init = 0.1)
cat("elapsed", format(Sys.time() - t0), "\n"); print(fit$diagnostic_summary())
