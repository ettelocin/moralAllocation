# New code: author N. Sullivan. Questions: n.sullivan@lse.ac.uk
# make_decoupled_sources.R: source table for the phi-decoupled recovery of NA2 (2026-10-27).
# Idea: in NA2 the choice probability depends on phi only through the products phi*p, phi*q, phi*r (binval = 1 / (1 + exp(phi * (Vb - Va))) with V linear in p, q, r). If phi is rescaled and p, q, r are rescaled
# inversely, the products and so the data distribution do not change. Each participant's source phi is therefore replaced by a NEW phi drawn log-uniformly over the range that keeps p, q, r inside their prior
# bounds (p in (-20, 50), q in (-100, 100), r in (0, 10), phi in (0, 5)); p, q, r are scaled by phi_old / phi_new. alpha and beta are unchanged. The data distribution is the same as for the original source, so a
# recovered phi that follows the NEW phi would show real identification; one that follows the ORIGINAL phi (or the products) shows that phi is recovered only through the prior bounds.
# Source: the frozen NA2 table (strategy/recovery_sources/NA2_param_ests.csv). Output: strategy/recovery_sources_decoupled/NA2_param_ests.csv and NA2_decoupling_map.csv. Run from the top folder of the release.
set.seed(20261027)
src <- read.csv("strategy/recovery_sources/NA2_param_ests.csv", check.names = FALSE); dir.create("strategy/recovery_sources_decoupled", showWarnings = FALSE)
lo <- function(phi, p, q, r) {
  # smallest feasible new phi: scaled values phi_old * x / phi_new must stay inside the prior ranges
  need <- c(if (p > 0) p * phi / 50 else abs(p) * phi / 20, abs(q) * phi / 100, r * phi / 10)
  max(0.02, need) * 1.02
}
new <- src; map <- data.frame(SubjectNumber = src$SubjectNumber, phi_orig = src$phi, phi_new = NA_real_, k = NA_real_, feasible_range_lo = NA_real_, feasible_range_hi = NA_real_, multiplier = 1)
for (i in seq_len(nrow(src))) {
  L <- lo(src$phi[i], src$p[i], src$q[i], src$r[i]); U <- 5 * 0.98
  map$feasible_range_lo[i] <- L; map$feasible_range_hi[i] <- U
  if (L >= U) { map$phi_new[i] <- src$phi[i]; map$k[i] <- 1; next }          # no room: keep the original (these participants carry no information on the test)
  ks <- c(0.25, 0.5, 2, 4); ok <- ks[src$phi[i] * ks > L & src$phi[i] * ks < U]     # new phi = multiplier x old phi, among the multipliers that keep p, q, r inside their ranges
  if (length(ok) == 0) { map$phi_new[i] <- src$phi[i]; map$k[i] <- 1; next }
  mult <- if (length(ok) == 1) ok else sample(ok, 1); pn <- src$phi[i] * mult; k <- src$phi[i] / pn   # p, q, r are multiplied by k = old / new
  new$phi[i] <- pn; new$p[i] <- src$p[i] * k; new$q[i] <- src$q[i] * k; new$r[i] <- src$r[i] * k
  map$phi_new[i] <- pn; map$k[i] <- k; map$multiplier[i] <- mult
}
stopifnot(all(new$phi > 0 & new$phi < 5), all(new$p > -20 & new$p < 50), all(new$q > -100 & new$q < 100), all(new$r > 0 & new$r < 10))
stopifnot(isTRUE(all.equal(new$phi * new$p, src$phi * src$p)), isTRUE(all.equal(new$phi * new$q, src$phi * src$q)), isTRUE(all.equal(new$phi * new$r, src$phi * src$r)))   # products unchanged
write.csv(new, "strategy/recovery_sources_decoupled/NA2_param_ests.csv", row.names = FALSE); write.csv(map, "strategy/recovery_sources_decoupled/NA2_decoupling_map.csv", row.names = FALSE)
S20 <- c(1, 20, 39, 58, 77, 96, 115, 134, 153, 173, 10, 29, 48, 67, 86, 105, 124, 143, 162, 172); m <- map[map$SubjectNumber %in% S20, ]
cat("participants:", nrow(map), "; 20 source participants: original phi range", round(range(m$phi_orig), 2), "-> new phi range", round(range(m$phi_new), 2), "; correlation of new with original phi:", round(cor(m$phi_new, m$phi_orig), 2),
    "; log scale:", round(cor(log(m$phi_new), log(m$phi_orig)), 2), "; participants with no room:", sum(map$k == 1), "\n")
