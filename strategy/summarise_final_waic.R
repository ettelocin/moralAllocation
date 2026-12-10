# New code: author N. Sullivan. Questions: n.sullivan@lse.ac.uk
# summarise_final_waic.R: WAIC-only model comparison of the 36 strategy models (2026-10-30). WAIC is the criterion of the paper for both the strategy models and the DDMs;
# BIC and DIC stay as columns in the raw fit files but are not used for any result. Reads strategy/estimates_final (the fits used in the paper); writes
# strategy/final_nophi_results/waic_*.csv and waic_results.txt. Run from the top folder of the release.
out <- "strategy/final_nophi_results"; sink(file.path(out, "waic_results.txt"), split = TRUE)
S <- read.csv("strategy/estimates_final/strategy_fit_summary.csv")
pp <- read.csv("paper_cache/participants.csv"); S$Condition <- pp$Condition[match(S$SubjectNumber, pp$SubjectNumber)]
lab <- function(m) ifelse(substr(m, 2, 2) == "A", paste0(substr(m, 1, 1), ".", substr(m, 3, 3)), paste0(substr(m, 1, 2), substr(m, 3, 3)))
models <- unique(S$model); W <- sapply(models, function(m) { x <- S[S$model == m, ]; setNames(x$WAIC[order(x$SubjectNumber)], sort(x$SubjectNumber)) })   # participants x models
ids <- as.integer(rownames(W)); cond <- pp$Condition[match(ids, pp$SubjectNumber)]; colnames(W) <- models
# difference of summed WAIC to a reference model with the SE of the paired per-participant differences (scaled to the sum)
cmp <- function(ref, sel = rep(TRUE, nrow(W))) { d <- W[sel, ] - W[sel, ref]; data.frame(model = lab(colnames(W)), sum_waic = colSums(W[sel, ]), diff = colSums(d), se = apply(d, 2, function(z) sd(z) * sqrt(length(z))), n_participants_better = colSums(d < 0, na.rm = TRUE)) }
best_all <- colnames(W)[which.min(colSums(W))]
cat("Reference (lowest summed WAIC over all 172 participants):", lab(best_all), "\n")
A <- cmp(best_all); A$z <- A$diff / A$se; A <- A[order(A$sum_waic), ]; write.csv(A, file.path(out, "waic_summed_ranking.csv"), row.names = FALSE)
cat("\n== Summed WAIC over 172 participants, difference to the lowest, SE of the paired difference ==\n"); print(A[1:18, ], digits = 5, row.names = FALSE)
cat("\n(remaining models)\n"); print(A[19:36, c("model", "sum_waic", "diff", "se")], digits = 5, row.names = FALSE)
for (cn in c("blame", "praise")) {
  sel <- cond == cn; b <- colnames(W)[which.min(colSums(W[sel, ]))]; B <- cmp(b, sel); B$z <- B$diff / B$se; B$mean_waic_per_participant <- B$sum_waic / sum(sel); B <- B[order(B$sum_waic), ]
  write.csv(B, file.path(out, paste0("waic_", cn, ".csv")), row.names = FALSE)
  cat("\n==", cn, "(n =", sum(sel), "): lowest summed WAIC", lab(b), "==\n"); print(B[1:10, c("model", "sum_waic", "mean_waic_per_participant", "diff", "se", "z")], digits = 5, row.names = FALSE)
}
cat("\n== Selected model N.2 against its closest rivals, all participants and by condition (positive = N.2 better) ==\n")
rows <- list()
for (g in c("all", "blame", "praise")) { sel <- if (g == "all") rep(TRUE, nrow(W)) else cond == g
  for (r in c("NA3", "NA4", "NA0", "NA1", "NA5", "AA3", "NP2", "NP3")) { d <- W[sel, r] - W[sel, "NA2"]; rows[[length(rows) + 1]] <- data.frame(group = g, rival = lab(r), rival_minus_N2 = sum(d), se = sd(d) * sqrt(length(d)), z = sum(d) / (sd(d) * sqrt(length(d)))) } }
R <- do.call(rbind, rows); write.csv(R, file.path(out, "waic_N2_vs_rivals.csv"), row.names = FALSE); print(R, digits = 4, row.names = FALSE)
cat("\n== Best model per participant by WAIC (all 36 models): top 8 ==\n"); bm <- apply(W, 1, function(z) colnames(W)[which.min(z)]); print(head(sort(table(lab(bm)), decreasing = TRUE), 8)); cat("additive (N.A, A.A, R.A) best for", sum(substr(bm, 2, 2) == "A"), "of", length(bm), "\n")
cat("Best product model against best additive model, summed WAIC:", lab(colnames(W)[substr(colnames(W), 2, 2) == "P"][which.min(colSums(W[, substr(colnames(W), 2, 2) == "P"]))]), "minus", lab(best_all), "=", round(min(colSums(W[, substr(colnames(W), 2, 2) == "P"])) - min(colSums(W)), 0), "\n")
sink()
