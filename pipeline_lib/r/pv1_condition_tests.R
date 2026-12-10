# New code: author N. Sullivan. Questions: n.sullivan@lse.ac.uk
# pv1_condition_tests.R
# Supplementary Information: condition (framing) differences in the parameters of model NA3.
#   Table S13   real data, blameworthy minus praiseworthy (the manuscript's convention):
#                 two-stage     participant-level posterior means of the final JAGS fits (strategy/estimates_final/NA3_param_ests.csv), two-sample t test
#                               with pooled variance, df = 170; recomputed here from the fits
#                 hierarchical  population-level difference and 95% credible interval (strategy_hierarchical/estimates/real_cond_table.csv, from popdiff.R and the
#                               Stan fit, which is not included); read, not recomputed
#   Condition Test   simulated N.3 data (86 participants; strategy_hierarchical/shrinkage_simulation/estimates/sim_cond_results.csv, written by sim_cond_analyze.R):
#                 rep 0 uses the observed condition labels, reps 1 to 4 permuted labels (true population difference 0). Differences are praiseworthy minus blameworthy.
#                 Per parameter and method (hier = hierarchical, jags = two-stage JAGS, ml = two-stage ML): correlation, slope (estimate on true difference over the five
#                 replicates), bias and RMSE; and the number of the 24 tests (4 permuted replicates x 6 parameters) declaring a difference
#                 (Welch P < .05 for jags and ml; 95% credible interval excluding zero for hier).
# Usage: Rscript pv1_condition_tests.R <release root> <out_dir>
# Writes <out_dir>/stats_condtests.csv (ids 5.C* for Table S13, 5.K* for the Condition Test). Writes no file if an input is missing (the section then reports NOT RUN).
args <- commandArgs(trailingOnly = TRUE); root <- args[1]; out_dir <- args[2]
rows <- list()
add <- function(id, label, value, src = "ANALYSIS", isP = 0, upper = 0, extra = "") {
  rows[[length(rows) + 1]] <<- data.frame(id = id, label = label, value = value, src = src, isP = isP, upper = upper, extra = extra)
}
pars <- c("p", "q", "alpha", "beta", "theta", "r"); parlab <- c(p = "p", q = "q", alpha = "alpha", beta = "beta", theta = "theta", r = "tau (r)")

## ---- Table S13
fe <- file.path(root, "strategy", "estimates_final", "NA3_param_ests.csv"); fp <- file.path(root, "paper_cache", "participants.csv")
fh <- file.path(root, "strategy_hierarchical", "estimates", "real_cond_table.csv")
if (file.exists(fe) && file.exists(fp)) {
  E <- read.csv(fe); P <- read.csv(fp); P <- P[P$included == 1, ]; E$Condition <- P$Condition[match(E$SubjectNumber, P$SubjectNumber)]; E <- E[!is.na(E$Condition), ]
  nb <- sum(E$Condition == "blame"); np <- sum(E$Condition == "praise")
  for (k in seq_along(pars)) {
    x <- E[[pars[k]]][E$Condition == "blame"]; y <- E[[pars[k]]][E$Condition == "praise"]; tt <- t.test(x, y, var.equal = TRUE)
    add(sprintf("5.C%d.b", k), sprintf("Table S13: %s, two-stage difference (blame minus praise; %d vs %d participants)", parlab[k], nb, np), mean(x) - mean(y))
    add(sprintf("5.C%d.t", k), sprintf("Table S13: %s, two-stage t(%g)", parlab[k], unname(tt$parameter)), unname(tt$statistic))
    add(sprintf("5.C%d.P", k), sprintf("Table S13: %s, two-stage P", parlab[k]), tt$p.value, isP = 1)
  }
}
if (file.exists(fh)) {
  H <- read.csv(fh)
  for (k in seq_along(pars)) { h <- H[H$parameter == pars[k], ]; if (!nrow(h)) next
    add(sprintf("5.C%d.hb", k), sprintf("Table S13: %s, hierarchical population difference (blame minus praise)", parlab[k]), h$hier_b)
    add(sprintf("5.C%d.lo", k), sprintf("Table S13: %s, hierarchical 95%% credible interval, lower", parlab[k]), h$hier_lo)
    add(sprintf("5.C%d.hi", k), sprintf("Table S13: %s, hierarchical 95%% credible interval, upper", parlab[k]), h$hier_hi) }
  add("5.C0.n", "Table S13: parameters whose hierarchical 95% credible interval excludes zero (the SI: only beta)", sum(H$hier_excludes0), extra = paste(H$parameter[H$hier_excludes0], collapse = ", "))
}

## ---- Condition Test
fs <- file.path(root, "strategy_hierarchical", "shrinkage_simulation", "estimates", "sim_cond_results.csv")
if (file.exists(fs)) {
  S <- read.csv(fs); S$decl <- ifelse(S$method == "hier", S$lo > 0 | S$hi < 0, S$welch_p < 0.05)
  for (k in seq_along(pars)) for (m in c("hier", "jags", "ml")) {
    d <- S[S$parameter == pars[k] & S$method == m, ]; if (!nrow(d)) next
    sfx <- paste0(pars[k], ".", m); lab <- function(w) sprintf("Condition Test, %s, %s: %s (%d replicates)", parlab[k], m, w, nrow(d))
    add(paste0("5.K1.", sfx), lab("correlation of the estimated with the true difference"), cor(d$estimate, d$truth_diff))
    add(paste0("5.K2.", sfx), lab("slope of the estimated on the true difference"), unname(coef(lm(estimate ~ truth_diff, d))[2]))
    add(paste0("5.K3.", sfx), lab("root mean squared error"), sqrt(mean((d$estimate - d$truth_diff)^2)), extra = sprintf("bias %.3f", mean(d$estimate - d$truth_diff)))
  }
  pm <- S[S$rep >= 1, ]
  for (m in c("hier", "jags", "ml")) { d <- pm[pm$method == m, ]
    add(paste0("5.K4.", m), sprintf("Condition Test, permuted labels, %s: tests declaring a difference (of %d)", m, nrow(d)), sum(d$decl),
        extra = paste(sprintf("%s (replicate %d)", d$parameter[d$decl], d$rep[d$decl]), collapse = "; ")) }
  d <- pm[pm$method == "jags" & pm$decl, ]
  for (i in seq_len(nrow(d))) add(sprintf("5.K5.%d", i), sprintf("Condition Test, permuted labels, jags: P of the test declaring a difference (%s, replicate %d)", d$parameter[i], d$rep[i]), d$welch_p[i], isP = 1)
}
out <- if (length(rows)) do.call(rbind, rows) else data.frame()
if (nrow(out)) write.csv(out, file.path(out_dir, "stats_condtests.csv"), row.names = FALSE) else unlink(file.path(out_dir, "stats_condtests.csv"))
cat(sprintf("pv1_condition_tests.R: %d rows written\n", nrow(out)))
