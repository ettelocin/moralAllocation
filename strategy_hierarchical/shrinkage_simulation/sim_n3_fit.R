# sim_n3_fit.R
# Does the hierarchical N.3 shrink extreme individuals? Simulation test.
# Truth: the per-participant maximum-likelihood N.3 parameters of strategy/estimates_ml/NA3_param_ml.csv (a heavy-tailed population:
# SD of q about 90, of p about 38), applied to the real stimuli of a random half of the participants (balanced by condition).
# Choices are simulated from the model, then fitted by (a) the hierarchical N.3 of n3_hier.stan and (b) per-participant maximum likelihood
# (theta <= 1). sim_n3_analyze2.R compares both with the truth.
# Usage: Rscript sim_n3_fit.R [n_participants=86] [seed=1] [chains=4] [threads=4] [warmup=500] [sampling=500]
# Author: N. Sullivan. Questions: n.sullivan@lse.ac.uk
suppressPackageStartupMessages(library(cmdstanr))
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])))
root <- normalizePath(file.path(here, "..", ".."))
args <- commandArgs(trailingOnly = TRUE); kv <- setNames(sub("^[^=]*=", "", args), sub("=.*$", "", args))
arg <- function(n, d) if (n %in% names(kv)) as.numeric(kv[[n]]) else d
nP <- arg("n_participants", 86); seed <- arg("seed", 1); chains <- arg("chains", 4); threads <- arg("threads", 4)
warm <- arg("warmup", 500); samp <- arg("sampling", 500)
d <- read.csv(file.path(root, "paper_cache", "trials_all.csv"))
M <- read.csv(file.path(root, "strategy", "estimates_ml", "NA3_param_ml.csv"))
orient <- function(p) ifelse(d$Condition == "praise", p, 100 + p) / 100
cl <- function(r) pmin(pmax(r, 0.005), 0.995)
d$rL <- cl(orient(d$probL)); d$rR <- cl(orient(d$probR)); d$pL <- as.numeric(d$preSelectLR == 1); d$pR <- as.numeric(d$preSelectLR == -1)
subsAll <- sort(unique(d$SubjectNumber)); cnd <- sapply(subsAll, function(s) d$Condition[d$SubjectNumber == s][1])
set.seed(seed)
subs <- sort(c(sample(subsAll[cnd == "praise"], nP %/% 2), sample(subsAll[cnd == "blame"], nP - nP %/% 2)))
d <- d[d$SubjectNumber %in% subs, ]; d <- d[order(d$SubjectNumber, d$Block, d$Trial), ]
M <- M[match(subs, M$SubjectNumber), ]
stopifnot(all(M$SubjectNumber == subs))
# simulate
Vf <- function(P, L, R, pre) P$p * L^P$alpha + P$q * (R^P$beta / (R^P$beta + P$theta^P$beta)) + P$r * pre
ix <- match(d$SubjectNumber, M$SubjectNumber); P <- M[ix, ]
eta <- Vf(P, d$lifeL, d$rL, d$pL) - Vf(P, d$lifeR, d$rR, d$pR)
d$choseL_true <- d$choseL; d$choseL <- rbinom(nrow(d), 1, plogis(eta))
cat(sprintf("simulated %d trials, %d participants; mean P(left) %.3f; agreement with real choices %.3f\n", nrow(d), length(subs), mean(plogis(eta)), mean(d$choseL == d$choseL_true)))
write.csv(d, file.path(here, "sim_n3_data.csv"), row.names = FALSE)
write.csv(M, file.path(here, "sim_n3_truth.csv"), row.names = FALSE)
# hierarchical fit (same coding and Stan program as fit_hier.R)
subj <- match(d$SubjectNumber, subs)
condJ <- sapply(subs, function(s) if (d$Condition[d$SubjectNumber == s][1] == "praise") 0.5 else -0.5)
data <- list(N = nrow(d), J = length(subs), subj = subj, cond = condJ, lifeL = d$lifeL, lifeR = d$lifeR, respL = d$rL, respR = d$rR,
             preL = d$pL, preR = d$pR, y = d$choseL, cond_effect = 1L, grainsize = 1000)
mod <- cmdstan_model(file.path(here, "n3_hier.stan"), cpp_options = list(stan_threads = TRUE), dir = file.path(here, "compiled"))
out <- file.path(here, "fits", "sim_n3_mltruth"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
t0 <- Sys.time()
fit <- mod$sample(data = data, chains = chains, parallel_chains = chains, threads_per_chain = threads, iter_warmup = warm, iter_sampling = samp,
                  seed = 20261110, refresh = 50, output_dir = out, adapt_delta = 0.95, max_treedepth = 12, init = 0.1)
cat("elapsed", format(Sys.time() - t0), "\n"); print(fit$diagnostic_summary())
