# New code: author N. Sullivan. Questions: n.sullivan@lse.ac.uk
# make_table_s4.R: supplementary Table S4 (all 36 strategy models, both conditions): summed WAIC (the criterion of the paper), mean individual BIC and summed DIC (kept in the table only), plus WAIC differences
# to the best model with the SE of the paired difference. From strategy/estimates_final. Writes strategy/final_nophi_results/table_s4.csv. Run from the top folder of the release.
S <- read.csv("strategy/estimates_final/strategy_fit_summary.csv"); pp <- read.csv("paper_cache/participants.csv"); S$Condition <- pp$Condition[match(S$SubjectNumber, pp$SubjectNumber)]
lab <- function(m) paste0(substr(m, 1, 1), ".", substr(m, 3, 3))
ord <- unlist(lapply(c("NA", "NP", "AA", "AP", "RA", "RP"), function(f) paste0(f, 0:5)))   # order of the existing table: N addition, N product, A addition, A product, R addition, R product
rows <- list()
for (cn in c("blame", "praise")) {
  x <- S[S$Condition == cn, ]; W <- sapply(ord, function(m) { z <- x[x$model == m, ]; setNames(z$WAIC[order(z$SubjectNumber)], sort(z$SubjectNumber)) })
  best <- colnames(W)[which.min(colSums(W))]
  for (m in ord) { z <- x[x$model == m, ]; d <- W[, m] - W[, best]
    rows[[length(rows) + 1]] <- data.frame(model = m, condition = cn, summed_WAIC = sum(z$WAIC), WAIC_diff_to_best = sum(d), WAIC_diff_SE = sd(d) * sqrt(length(d)), mean_BIC = mean(z$BIC), summed_DIC = sum(z$DIC)) }
}
R <- do.call(rbind, rows); R$label <- lab(R$model); R$variant <- ifelse(substr(R$model, 2, 2) == "A", "Addition", "Product")
w <- reshape(R[, c("model", "label", "variant", "condition", "summed_WAIC", "WAIC_diff_to_best", "WAIC_diff_SE", "mean_BIC", "summed_DIC")], idvar = c("model", "label", "variant"), timevar = "condition", direction = "wide")
w <- w[match(ord, w$model), ]; write.csv(w, "strategy/final_nophi_results/table_s4.csv", row.names = FALSE)
print(w[, c("label", "variant", "summed_WAIC.blame", "summed_WAIC.praise", "mean_BIC.blame", "mean_BIC.praise", "summed_DIC.blame", "summed_DIC.praise")], digits = 6, row.names = FALSE)
