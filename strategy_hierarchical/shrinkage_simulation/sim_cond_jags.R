# sim_cond_jags.R
# EXPLORATORY. Recovery of condition differences (see sim_cond_analyze.R). Fits the PAPER's per-participant strategy estimator to the simulated data of
# sim_n3_fit2.R (truth = winsorised ML parameters, file sim_n3w_data.csv): JAGS, model NA3 without phi (strategy/models_final/kidney_decisions_IND_NA3.txt), one run per
# participant, dispersed starts, informed restart (a pilot of 12 chains x 500 draws finds the better mode; 6 final chains start there; burn-in 1,000, 5,000 samples per chain;
# chains with a mean deviance more than 50 above the best are dropped, at least 3 kept), as strategy/fit_strategy_models.R with pilot_chains > 0. The posterior means are the
# two-stage estimates. Same simulated choices as the hierarchical fit, so the two methods see identical data.
# Usage: Rscript sim_cond_jags.R [cores=12] [seed=20261112]
# Output: estimates/sim_cond_jags_est.csv (SubjectNumber, p, q, alpha, beta, theta, r posterior means; rhat_max; chains_kept)
# Author: N. Sullivan. Questions: n.sullivan@lse.ac.uk
suppressPackageStartupMessages({library(rjags); library(parallel)})
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])))
root <- normalizePath(file.path(here, "..", ".."))   # top folder of the release
args <- commandArgs(TRUE); kv <- setNames(sub("^[^=]*=", "", args), sub("=.*$", "", args))
cores <- as.integer(if ("cores" %in% names(kv)) kv[["cores"]] else 12); seed <- as.integer(if ("seed" %in% names(kv)) kv[["seed"]] else 20261112)
D <- read.csv(file.path(here, "sim_n3w_data.csv")); D <- D[order(D$SubjectNumber, D$Block, D$Trial), ]
mfile <- file.path(root, "strategy", "models_final", "kidney_decisions_IND_NA3.txt")
stopifnot(file.exists(mfile))
subs <- sort(unique(D$SubjectNumber))
fit_one <- function(s) {
  suppressPackageStartupMessages(library(rjags)); rjags::load.module("dic", quiet = TRUE)
  t0 <- Sys.time(); set.seed(seed + s)
  d <- D[D$SubjectNumber == s, ]; n <- nrow(d); col <- function(x) matrix(as.numeric(x), n, 1)
  dat <- list(choicedata = col(d$choseL), choiceAva = col(d$lifeL), choiceAvb = col(d$rL), choiceBva = col(d$lifeR), choiceBvb = col(d$rR),
              pApreSlct = col(d$pL), pBpreSlct = col(d$pR), numSubject = 1, numTrials = n)
  pars <- c("p", "q", "alpha", "beta", "theta", "r"); base <- c(1, 1, 0.5, 0.5, 0.5, 1); lo <- c(-100, -100, 0, 0, 0, 0); hi <- c(100, 500, 5, 5, 1, 50)
  eps <- 1e-3 * (hi - lo)
  mk <- function(spread, nch, sb) lapply(seq_len(nch), function(ch) {
    v <- pmin(pmax(base * exp(runif(6, -log(spread), log(spread))), lo + eps), hi - eps)
    c(as.list(setNames(v, pars)), list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = sb + ch)) })
  jp <- NULL
  for (spread in c(2, 1.25, 1)) { jp <- tryCatch(rjags::jags.model(mfile, data = dat, inits = mk(spread, 12, seed + 100 * s), n.chains = 12, n.adapt = 1000, quiet = TRUE), error = function(e) NULL); if (!is.null(jp)) break }
  if (is.null(jp)) return(list(s = s, err = "pilot rejected"))
  jps <- rjags::jags.samples(jp, c(pars, "deviance"), n.iter = 500, progress.bar = "none")
  pm <- colMeans(matrix(jps$deviance[1, , ], 500, 12)); good <- which(pm <= min(pm) + 50)
  pool <- expand.grid(it = seq_len(500), ch = good); pick <- pool[sample(nrow(pool), 6), , drop = FALSE]
  st <- lapply(1:6, function(k) c(as.list(setNames(sapply(pars, function(p) jps[[p]][1, pick$it[k], pick$ch[k]]), pars)), list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = seed + 100 * s + 50 + k)))
  jm <- rjags::jags.model(mfile, data = dat, inits = st, n.chains = 6, n.adapt = 1000, quiet = TRUE)
  js <- rjags::jags.samples(jm, c(pars, "deviance"), n.iter = 5000, progress.bar = "none")
  dm <- colMeans(matrix(js$deviance[1, , ], 5000, 6)); keep <- which(dm <= min(dm) + 50); if (length(keep) < 3) keep <- order(dm)[1:3]
  arr <- function(p) matrix(js[[p]][1, , ], 5000, 6)[, keep, drop = FALSE]
  rhat <- function(x) { nn <- nrow(x); W <- mean(apply(x, 2, var)); B <- nn * var(colMeans(x)); if (W == 0) NA else sqrt(((nn - 1) / nn * W + B / nn) / W) }
  est <- sapply(pars, function(p) mean(arr(p))); rh <- sapply(pars, function(p) rhat(arr(p)))
  list(s = s, est = est, rhat_max = max(rh, na.rm = TRUE), chains_kept = length(keep), secs = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}
cl <- makeCluster(cores); clusterExport(cl, c("D", "mfile", "seed", "fit_one"), envir = environment())
res <- parLapplyLB(cl, subs, function(s) tryCatch(fit_one(s), error = function(e) list(s = s, err = conditionMessage(e))), chunk.size = 1)
stopCluster(cl)
bad <- Filter(function(r) !is.null(r$err), res); if (length(bad)) cat("FAILED:", sapply(bad, `[[`, "s"), "\n")
ok <- Filter(function(r) is.null(r$err), res)
out <- data.frame(SubjectNumber = sapply(ok, `[[`, "s"), t(sapply(ok, `[[`, "est")), rhat_max = sapply(ok, `[[`, "rhat_max"), chains_kept = sapply(ok, `[[`, "chains_kept"), secs = sapply(ok, `[[`, "secs"))
write.csv(out, file.path(here, "estimates", "sim_cond_jags_est.csv"), row.names = FALSE)
cat(sprintf("%d of %d participants fitted; mean %.0f s each; max R-hat %.3f (participants with R-hat > 1.1: %d)\n", nrow(out), length(subs), mean(out$secs), max(out$rhat_max), sum(out$rhat_max > 1.1)))
