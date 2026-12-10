# sim_cond_analyze.R
# EXPLORATORY. Recovery of condition differences in model N.3: hierarchical model versus the two-stage approach, on simulated data with known parameters.
# Data: sim_n3w_data.csv (86 participants, 43 per condition; choices simulated from the winsorised ML parameters of sim_n3w_truth.csv on the real stimuli; see sim_n3_fit2.R).
# Replicates: rep 0 = the observed condition labels (the truth contains real condition differences, for example in q); rep 1..R = condition labels permuted among the participants
# (sim_cond_fit.R), for which the true POPULATION difference is zero. The same simulated choices are analysed by
#   hier   the hierarchical N.3 (n3_hier.stan): population-level difference (praiseworthy minus blameworthy) on the natural scale, 95% credible interval (as popdiff.R)
#   jags   the paper's two-stage approach: per-participant JAGS posterior means (sim_cond_jags.R), Welch, Wilcoxon and 10%-trimmed tests
#   ml     two-stage on per-participant maximum-likelihood estimates (sim_cond_ml.R), Welch and Wilcoxon tests
# "truth" is the difference between the group means of the TRUE parameters of the 86 simulated participants for that labelling (the sample-level target, with its own Welch P).
# Reported: for each replicate, estimate versus truth; across replicates, bias, RMSE and the slope of estimate on truth, and how often a method declares a difference
# (Welch P < .05; credible interval excluding zero) in the permuted replicates, where there is none to find.
# Usage: Rscript sim_cond_analyze.R
# Output: estimates/sim_cond_results.txt, estimates/sim_cond_results.csv
# Author: N. Sullivan. Questions: n.sullivan@lse.ac.uk
suppressPackageStartupMessages({library(cmdstanr); library(posterior)})
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])))
P <- c("p", "q", "alpha", "beta", "theta", "r"); tr <- list(identity, identity, exp, exp, plogis, exp)
M <- read.csv(file.path(here, "sim_n3w_truth.csv")); subs <- M$SubjectNumber
J <- read.csv(file.path(here, "estimates", "sim_cond_jags_est.csv")); J <- J[match(subs, J$SubjectNumber), ]
Lm <- read.csv(file.path(here, "estimates", "sim_cond_ml_est.csv")); Lm <- Lm[match(subs, Lm$SubjectNumber), ]
trim <- function(v) { v <- sort(v); n <- length(v); g <- floor(.1 * n); v[(g + 1):(n - g)] }
S <- 4000; set.seed(7)
popdiff <- function(fit) {
  mu <- as_draws_matrix(fit$draws("mu")); de <- as_draws_matrix(fit$draws("delta")); sdv <- as_draws_matrix(fit$draws("sd_")); Om <- as_draws_matrix(fit$draws("Omega"))
  keep <- sort(sample(nrow(mu), min(1000, nrow(mu)))); K <- 6; Z <- matrix(rnorm(S * K), S, K); pd <- matrix(NA, length(keep), K)
  for (b in seq_along(keep)) { i <- keep[b]; O <- matrix(as.numeric(Om[i, ]), K, K); sv <- as.numeric(sdv[i, ]); dev <- Z %*% chol(diag(sv, K) %*% O %*% diag(sv, K) + diag(1e-10, K))
    for (k in 1:K) pd[b, k] <- mean(tr[[k]](mu[i, k] + 0.5 * de[i, k] + dev[, k])) - mean(tr[[k]](mu[i, k] - 0.5 * de[i, k] + dev[, k])) }
  list(med = apply(pd, 2, median), lo = apply(pd, 2, quantile, .025), hi = apply(pd, 2, quantile, .975))
}
rows <- list(); diagl <- list()
for (rep in 0:9) {
  fd <- file.path(here, "fits", if (rep == 0) "sim_n3w_w_normal" else sprintf("sim_cond_rep%d", rep)); files <- list.files(fd, pattern = "[.]csv$", full.names = TRUE)
  if (length(files) < 4) next
  done <- all(sapply(files, function(f) any(grepl("Elapsed Time", tail(readLines(f), 12), fixed = TRUE))))   # skip fits still running (CSV not finished)
  if (!done) { cat("rep", rep, ": fit not finished, skipped\n"); next }
  lab <- if (rep == 0) M$Condition else read.csv(file.path(here, "estimates", sprintf("sim_cond_labels_rep%d.csv", rep)))$Condition_permuted
  pr <- lab == "praise"; fit <- as_cmdstan_fit(files); dg <- fit$diagnostic_summary(quiet = TRUE); sx <- fit$summary(c("mu", "delta", "sd_"))
  diagl[[length(diagl) + 1]] <- data.frame(rep = rep, divergences = sum(dg$num_divergent), treedepth_hits = sum(dg$num_max_treedepth), rhat_max = max(sx$rhat), ess_min = min(sx$ess_bulk))
  pdf <- popdiff(fit)
  for (k in seq_along(P)) {
    tv <- M[[P[k]]]; tt <- t.test(tv[pr], tv[!pr])$p.value; td <- mean(tv[pr]) - mean(tv[!pr])
    add <- function(method, est, lo = NA, hi = NA, p = NA, pw = NA, pt = NA) rows[[length(rows) + 1]] <<- data.frame(rep = rep, parameter = P[k], method = method, truth_diff = td, truth_welch_p = tt,
      estimate = est, lo = lo, hi = hi, welch_p = p, wilcoxon_p = pw, trimmed_p = pt)
    add("hier", pdf$med[k], pdf$lo[k], pdf$hi[k])
    x <- J[[P[k]]]; add("jags", mean(x[pr]) - mean(x[!pr]), p = t.test(x[pr], x[!pr])$p.value, pw = suppressWarnings(wilcox.test(x[pr], x[!pr])$p.value), pt = t.test(trim(x[pr]), trim(x[!pr]))$p.value)
    x <- Lm[[P[k]]]; add("ml", mean(x[pr]) - mean(x[!pr]), p = t.test(x[pr], x[!pr])$p.value, pw = suppressWarnings(wilcox.test(x[pr], x[!pr])$p.value))
  }
}
R <- do.call(rbind, rows); D <- do.call(rbind, diagl); write.csv(R, file.path(here, "estimates", "sim_cond_results.csv"), row.names = FALSE)
sig <- function(r) ifelse(r$method == "hier", r$lo > 0 | r$hi < 0, r$welch_p < .05)
R$sig <- sig(R)
sink(file.path(here, "estimates", "sim_cond_results.txt"), split = TRUE)
cat("EXPLORATORY. Recovery of condition differences (praiseworthy minus blameworthy), simulated N.3 data, 86 participants. See sim_cond_analyze.R.\n")
cat("rep 0: observed labels (true differences exist); rep >= 1: labels permuted (true population difference 0). 'truth' = difference of the true parameters' group means (sample level).\n\n")
cat("Hierarchical fit diagnostics:\n"); print(D, row.names = FALSE)
f <- function(x, d = 2) formatC(x, format = "f", digits = d)
for (rep in sort(unique(R$rep))) {
  cat(sprintf("\n==== rep %d ====\n%-7s | %-22s | %-30s | %-26s | %-22s\n", rep, "param", "truth diff (Welch P)", "hier: pop. diff [95% CrI]", "jags two-stage: diff (Welch P; Wilcoxon P)", "ML two-stage: diff (Welch P)"))
  for (p in P) { a <- R[R$rep == rep & R$parameter == p, ]; h <- a[a$method == "hier", ]; j <- a[a$method == "jags", ]; m <- a[a$method == "ml", ]
    cat(sprintf("%-7s | %9s (%s)%s | %8s [%7s, %7s]%s | %9s (%s; %s)%s | %9s (%s)%s\n", p, f(h$truth_diff, 3), f(h$truth_welch_p, 3), "", f(h$estimate, 3), f(h$lo, 3), f(h$hi, 3), if (h$sig) " *" else "  ",
                f(j$estimate, 3), f(j$welch_p, 3), f(j$wilcoxon_p, 3), if (j$sig) " *" else "  ", f(m$estimate, 3), f(m$welch_p, 3), if (m$sig) " *" else "")) }
}
cat("\n(* = declares a difference: Welch P < .05, or 95% credible interval excluding 0)\n")
nrep <- length(unique(R$rep)); cat(sprintf("\n==== Across the %d replicates: estimate versus truth, by parameter ====\n", nrep))
cat("bias = mean(estimate - truth); rmse; slope = regression of estimate on truth across replicates (1 = unbiased, < 1 = difference shrunk); corr\n")
for (p in P) for (m in c("hier", "jags", "ml")) { a <- R[R$parameter == p & R$method == m, ]
  cat(sprintf("%-6s %-5s bias %9s  rmse %9s  slope %6s  corr %5s  (truth diff SD %s)\n", p, m, f(mean(a$estimate - a$truth_diff), 3), f(sqrt(mean((a$estimate - a$truth_diff)^2)), 3),
              if (nrow(a) >= 3) f(unname(coef(lm(estimate ~ truth_diff, a))[2]), 2) else "NA", if (nrow(a) >= 3) f(cor(a$estimate, a$truth_diff), 2) else "NA", f(sd(a$truth_diff), 3))) }
N <- R[R$rep >= 1, ]
if (nrow(N)) { cat(sprintf("\n==== Permuted labels (%d replicates): share of tests declaring a difference where the true population difference is zero ====\n", length(unique(N$rep))))
  for (m in c("hier", "jags", "ml")) { a <- N[N$method == m, ]; cat(sprintf("%-5s all parameters: %d of %d (%.0f%%); by parameter: %s\n", m, sum(a$sig), nrow(a), 100 * mean(a$sig),
      paste(sapply(P, function(p) sprintf("%s %d/%d", p, sum(a$sig[a$parameter == p]), sum(a$parameter == p))), collapse = ", "))) }
  cat("jags, Wilcoxon P < .05:", sum(N$wilcoxon_p[N$method == "jags"] < .05), "of", sum(N$method == "jags"), "; trimmed P < .05:", sum(N$trimmed_p[N$method == "jags"] < .05), "\n") }
sink()
