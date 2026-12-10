# popdiff.R
# Population-level condition difference of the hierarchical NA3 on the natural scale (Supplementary Table S13, hierarchical columns).
# In each of 1,000 posterior draws a large simulated population (4,000) is drawn from the fitted group distribution (mu + delta * condition +
# correlated deviations with SDs sd_ and correlation Omega), transformed to the natural scale, and the difference of the population means
# (praiseworthy minus blameworthy) is taken. Its 95% interval includes uncertainty about delta, mu and the spread. Also reported: Welch t, Wilcoxon and
# trimmed-mean tests of the two-stage estimates (strategy/estimates_final).
# Reads fits/strat_NA3_cond/ (fit_strat_hier.R NA3; fits are not included in the release) and paper_cache/ (rebuilt by paper).
# Usage (from this folder or anywhere): Rscript strategy_hierarchical/popdiff.R      Output: estimates/popdiff_results.txt
# The paper's numbers come from the development fit of the same Stan program (n3_hier.stan, identical to strat_NA3_hier.stan apart from comments);
# a refit reproduces them to Monte Carlo error, not to the digit.
# Author: N. Sullivan. Questions: n.sullivan@lse.ac.uk
suppressPackageStartupMessages({library(cmdstanr); library(posterior)})
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])))
root <- normalizePath(file.path(here, ".."))
t_all <- read.csv(file.path(root, "paper_cache", "trials_all.csv"))
condOf <- tapply(t_all$Condition, t_all$SubjectNumber, `[`, 1)
sp <- list(dir = "strat_NA3_cond", est = file.path(root, "strategy", "estimates_final", "NA3_param_ests.csv"), names = c("p", "q", "alpha", "beta", "theta", "r"),
           tr = list(identity, identity, exp, exp, plogis, exp), lab = c("p", "q", "alpha", "beta", "theta", "r"))
S <- 4000; set.seed(7)
dir.create(file.path(here, "estimates"), showWarnings = FALSE)
files <- list.files(file.path(here, "fits", sp$dir), pattern = "[.]csv$", full.names = TRUE)
if (!length(files)) stop("No fit in ", file.path(here, "fits", sp$dir), ": run fit_strat_hier.R NA3 first (see run_all_fits.sh).")
sink(file.path(here, "estimates", "popdiff_results.txt"), split = TRUE)
cat("Population-level condition difference (praiseworthy minus blameworthy), natural scale, from the hierarchical NA3,\nnext to the two-stage tests of the participant-level posterior means. See popdiff.R.\n\n")
K <- length(sp$names)
fit <- as_cmdstan_fit(files)
mu <- as_draws_matrix(fit$draws("mu")); de <- as_draws_matrix(fit$draws("delta")); sdv <- as_draws_matrix(fit$draws("sd_"))
Om <- as_draws_matrix(fit$draws("Omega")); keep <- sort(sample(nrow(mu), min(1000, nrow(mu))))
Z <- matrix(rnorm(S * K), S, K)
pd <- matrix(NA, length(keep), K)
for (b in seq_along(keep)) {
  i <- keep[b]; O <- matrix(as.numeric(Om[i, ]), K, K); sv <- as.numeric(sdv[i, ]); Sg <- diag(sv, K) %*% O %*% diag(sv, K)
  dev <- Z %*% chol(Sg + diag(1e-10, K))
  for (k in seq_len(K)) pd[b, k] <- mean(sp$tr[[k]](mu[i, k] + 0.5 * de[i, k] + dev[, k])) - mean(sp$tr[[k]](mu[i, k] - 0.5 * de[i, k] + dev[, k]))
}
est <- read.csv(sp$est, check.names = FALSE); est$cond <- condOf[as.character(est$SubjectNumber)]
cat(sprintf("==== n3 ====\n%-24s | %-34s | %-30s | %-34s\n", "Parameter", "Population mean difference [95% CrI], P(>0)", "Link-scale delta [95% CrI]", "Two-stage: diff, Welch p, Wilcoxon p, 10%-trimmed p"))
tm <- function(v) { v <- sort(v); n <- length(v); g <- floor(.1 * n); v[(g + 1):(n - g)] }
for (k in seq_len(K)) {
  x <- est[[sp$names[k]]]; x1 <- x[est$cond == "praise"]; x0 <- x[est$cond == "blame"]
  tt <- t.test(x1, x0)$p.value; wp <- suppressWarnings(wilcox.test(x1, x0)$p.value)
  tp <- t.test(tm(x1), tm(x0))$p.value   # trimmed-mean test through a Welch t test on the trimmed samples (approximate)
  q <- quantile(pd[, k], c(.025, .975)); dq <- quantile(de[, k], c(.025, .975))
  cat(sprintf("%-24s | %8.4f [%8.4f, %8.4f] %.2f | %7.3f [%7.3f, %7.3f]   | %8.4f  %.3f  %.3f  %.3f\n", sp$lab[k], median(pd[, k]), q[1], q[2], mean(pd[, k] > 0),
              median(de[, k]), dq[1], dq[2], mean(x1) - mean(x0), tt, wp, tp))
}
cat("\n")
sink()
