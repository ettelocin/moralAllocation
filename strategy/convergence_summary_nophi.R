# New code: author N. Sullivan. Questions: n.sullivan@lse.ac.uk
# convergence_summary_nophi.R (2026-10-30): numbers for the Supplementary Methods (model fitting, stuck chains, priors) from strategy/estimates_final and strategy/models_final. Run from the top folder of the release.
S <- read.csv("strategy/estimates_final/strategy_fit_summary.csv"); P <- read.csv("strategy/estimates_final/fit_provenance.csv")
add <- substr(S$model, 2, 2) == "A"
cat("fits:", nrow(S), "; additive", sum(add), "; product", sum(!add), "\n")
cat("\nchains kept per fit (additive / product):\n"); print(table(S$chains_kept[add])); print(table(S$chains_kept[!add]))
cat("\nsource of the fits:\n"); print(table(ifelse(substr(P$model, 2, 2) == "A", "additive", "product"), P$source))
cat("\nstill flagged (no refit passed the chain rule):\n"); print(P[P$still_flagged %in% c(TRUE, "TRUE"), c("model", "SubjectNumber", "source")])
for (thr in c(1.01, 1.1)) cat("deviance R-hat above", thr, ": all", sum(S$rhat_deviance > thr), "of", nrow(S), sprintf("(%.1f%%)", 100 * mean(S$rhat_deviance > thr)), "; additive", sum(S$rhat_deviance[add] > thr), "of", sum(add), "; product", sum(S$rhat_deviance[!add] > thr), "of", sum(!add), "\n")
cat("\nN.3 (NA3) comparison-length parameter R-hat, by condition:\n")
H <- read.csv("strategy/estimates_final/NA3_rhat.csv"); pp <- read.csv("paper_cache/participants.csv"); H$Condition <- pp$Condition[match(H$SubjectNumber, pp$SubjectNumber)]
for (cn in c("blame", "praise")) { v <- unlist(H[H$Condition == cn, c("p", "q", "alpha", "beta", "theta", "r")]); cat(cn, ": values", length(v), "; below 1.01:", sum(v < 1.01), "; largest", round(max(v), 2), "\n") }
