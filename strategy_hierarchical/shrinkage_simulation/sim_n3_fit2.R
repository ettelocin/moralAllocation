# sim_n3_fit2.R
# Follow-up to sim_n3_fit.R (shrinkage of extreme individuals in the hierarchical N.3).
# truth = ml : the raw per-participant ML parameters (as sim_n3_fit.R; reads the existing sim_n3_data.csv). Contains boundary artefacts (alpha = 5, r = 50, p = 100).
# truth = w  : the same ML parameters winsorised at the 5th and 95th percentiles (p, q, alpha, beta, r) and theta clipped to [0.02, 0.95], so that no
#              participant sits on an optimiser bound; heavy-tailed but plausible. Same 86 participants and stimuli (seed 1). Data go to sim_n3w_data.csv.
# model = normal : n3_hier.stan (normal population distribution);  model = t : n3_hier_t.stan (multivariate-t population distribution).
# Output: fits/sim_n3_<truth>_<model>.
# Usage: Rscript sim_n3_fit2.R truth=w model=t [chains=4] [threads=4] [warmup=500] [sampling=500]
# Author: N. Sullivan. Questions: n.sullivan@lse.ac.uk
suppressPackageStartupMessages(library(cmdstanr))
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])))
root <- normalizePath(file.path(here, "..", ".."))
args <- commandArgs(trailingOnly = TRUE); kv <- setNames(sub("^[^=]*=", "", args), sub("=.*$", "", args))
g <- function(n, d) if (n %in% names(kv)) kv[[n]] else d
truth <- g("truth", "w"); model <- g("model", "normal"); chains <- as.numeric(g("chains", 4)); threads <- as.numeric(g("threads", 4))
warm <- as.numeric(g("warmup", 500)); samp <- as.numeric(g("sampling", 500))
tag <- if (truth == "ml") "n3" else "n3w"
df <- file.path(here, paste0("sim_", tag, "_data.csv")); tf <- file.path(here, paste0("sim_", tag, "_truth.csv"))
if (!file.exists(df)) {
  if (truth == "ml") stop("sim_n3_data.csv not found: run sim_n3_fit.R first (it simulates the data for the raw-ML truth).")
  d <- read.csv(file.path(root, "paper_cache", "trials_all.csv"))
  M <- read.csv(file.path(root, "strategy", "estimates_ml", "NA3_param_ml.csv"))
  orient <- function(p) ifelse(d$Condition == "praise", p, 100 + p) / 100
  cl <- function(r) pmin(pmax(r, 0.005), 0.995)
  d$rL <- cl(orient(d$probL)); d$rR <- cl(orient(d$probR)); d$pL <- as.numeric(d$preSelectLR == 1); d$pR <- as.numeric(d$preSelectLR == -1)
  subsAll <- sort(unique(d$SubjectNumber)); cnd <- sapply(subsAll, function(s) d$Condition[d$SubjectNumber == s][1])
  set.seed(1); subs <- sort(c(sample(subsAll[cnd == "praise"], 43), sample(subsAll[cnd == "blame"], 43)))   # same participants as sim_n3_fit.R
  wins <- function(x) { q <- quantile(x, c(.05, .95)); pmin(pmax(x, q[1]), q[2]) }
  for (k in c("p", "q", "alpha", "beta", "r")) M[[k]] <- wins(M[[k]])
  M$theta <- pmin(pmax(M$theta, 0.02), 0.95)
  d <- d[d$SubjectNumber %in% subs, ]; d <- d[order(d$SubjectNumber, d$Block, d$Trial), ]; M <- M[match(subs, M$SubjectNumber), ]
  Vf <- function(P, L, R, pre) P$p * L^P$alpha + P$q * (R^P$beta / (R^P$beta + P$theta^P$beta)) + P$r * pre
  P <- M[match(d$SubjectNumber, M$SubjectNumber), ]
  eta <- Vf(P, d$lifeL, d$rL, d$pL) - Vf(P, d$lifeR, d$rR, d$pR)
  set.seed(101); d$choseL_true <- d$choseL; d$choseL <- rbinom(nrow(d), 1, plogis(eta))
  write.csv(d, df, row.names = FALSE); write.csv(M, tf, row.names = FALSE)
}
d <- read.csv(df); M <- read.csv(tf); subs <- M$SubjectNumber
cat(sprintf("truth %s, model %s: %d trials, %d participants\n", truth, model, nrow(d), length(subs)))
subj <- match(d$SubjectNumber, subs)
condJ <- sapply(subs, function(s) if (d$Condition[d$SubjectNumber == s][1] == "praise") 0.5 else -0.5)
data <- list(N = nrow(d), J = length(subs), subj = subj, cond = condJ, lifeL = d$lifeL, lifeR = d$lifeR, respL = d$rL, respR = d$rR,
             preL = d$pL, preR = d$pR, y = d$choseL, cond_effect = 1L, grainsize = 1000)
mod <- cmdstan_model(file.path(here, if (model == "t") "n3_hier_t.stan" else "n3_hier.stan"), cpp_options = list(stan_threads = TRUE), dir = file.path(here, "compiled"))
out <- file.path(here, "fits", paste0("sim_", tag, "_", truth, "_", model)); dir.create(out, recursive = TRUE, showWarnings = FALSE)
t0 <- Sys.time()
fit <- mod$sample(data = data, chains = chains, parallel_chains = chains, threads_per_chain = threads, iter_warmup = warm, iter_sampling = samp,
                  seed = 20261111, refresh = 50, output_dir = out, adapt_delta = 0.95, max_treedepth = 12, init = 0.1)
cat("elapsed", format(Sys.time() - t0), "\n"); print(fit$diagnostic_summary())
