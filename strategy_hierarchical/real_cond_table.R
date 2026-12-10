# real_cond_table.R
# Supplementary Table S13: condition differences in the parameters of model NA3, BLAME minus PRAISE (the manuscript's convention), from
#   two-stage     participant-level JAGS posterior means (strategy/estimates_final, the fits of Table 2), pooled-variance t test, t(170)
#   ml            two-stage on per-participant maximum-likelihood estimates (strategy/estimates_ml), same test (not in the table; for comparison)
#   hierarchical  population-level difference on the natural scale with its 95% credible interval (estimates/popdiff_results.txt, written by popdiff.R,
#                 flipped from praise minus blame to blame minus praise)
# Usage: Rscript strategy_hierarchical/real_cond_table.R      Output: estimates/real_cond_table.csv, estimates/real_cond_table.txt
# Needs paper_cache/trials_all.csv (rebuilt by paper).
# Author: N. Sullivan. Questions: n.sullivan@lse.ac.uk
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])))
root <- normalizePath(file.path(here, ".."))
t_all <- read.csv(file.path(root, "paper_cache", "trials_all.csv")); cond <- tapply(t_all$Condition, t_all$SubjectNumber, function(x) as.character(x[1]))
P <- c("p", "q", "alpha", "beta", "theta", "r")
rd <- function(f) { e <- read.csv(f, check.names = FALSE); e$cond <- cond[as.character(e$SubjectNumber)]; e[!is.na(e$cond), ] }
S <- list(final = rd(file.path(root, "strategy", "estimates_final", "NA3_param_ests.csv")), ml = rd(file.path(root, "strategy", "estimates_ml", "NA3_param_ml.csv")))
L <- readLines(file.path(here, "estimates", "popdiff_results.txt")); i0 <- grep("^==== n3 ====", L); blk <- L[(i0 + 2):(i0 + 7)]
H <- do.call(rbind, lapply(blk, function(l) { fs <- strsplit(l, "|", fixed = TRUE)[[1]]; nm <- trimws(fs[1]); v <- as.numeric(regmatches(fs[2], gregexpr("-?[0-9]+[.][0-9]+", fs[2]))[[1]])
  data.frame(parameter = nm, est = -v[1], lo = -v[3], hi = -v[2]) }))      # praise - blame  ->  blame - praise: flip sign, swap bounds
rows <- list()
for (p in P) { r <- list(parameter = p)
  for (m in names(S)) { e <- S[[m]]; a <- e[[p]][e$cond == "blame"]; b <- e[[p]][e$cond == "praise"]; tt <- t.test(a, b, var.equal = TRUE)
    r[[paste0(m, "_b")]] <- mean(a) - mean(b); r[[paste0(m, "_t")]] <- unname(tt$statistic); r[[paste0(m, "_P")]] <- tt$p.value }
  h <- H[H$parameter == p, ]; r$hier_b <- h$est; r$hier_lo <- h$lo; r$hier_hi <- h$hi; r$hier_excludes0 <- h$lo > 0 | h$hi < 0
  rows[[p]] <- as.data.frame(r) }
R <- do.call(rbind, rows); write.csv(R, file.path(here, "estimates", "real_cond_table.csv"), row.names = FALSE)
sink(file.path(here, "estimates", "real_cond_table.txt"), split = TRUE)
cat("Supplementary Table S13. Condition differences, model NA3 (blame minus praise). See real_cond_table.R.\n")
cat(sprintf("n = %d blame, %d praise; pooled-variance t, df = %d\n\n", sum(S$final$cond == "blame"), sum(S$final$cond == "praise"), nrow(S$final) - 2))
f <- function(x, d = 2) formatC(x, format = "f", digits = d)
cat(sprintf("%-6s | %-26s | %-26s | %-30s\n", "param", "two-stage (final): b, t, P", "ML: b, t, P", "hierarchical: b [95% CrI]"))
for (i in seq_len(nrow(R))) { x <- R[i, ]
  cat(sprintf("%-6s | %8s %6s %7s    | %8s %6s %7s    | %8s [%7s, %7s]%s\n", x$parameter, f(x$final_b, 3), f(x$final_t), f(x$final_P, 3),
              f(x$ml_b, 3), f(x$ml_t), f(x$ml_P, 3), f(x$hier_b, 3), f(x$hier_lo, 3), f(x$hier_hi, 3), if (x$hier_excludes0) " *" else "")) }
cat("\n(* = hierarchical 95% credible interval excludes zero)\n")
sink()
