# New code: author N. Sullivan. Questions: n.sullivan@lse.ac.uk
# pv1_shrinkage_sim.R
# Supplementary Information: does the hierarchical N.3 shrink extreme individuals? Simulation (strategy_hierarchical/shrinkage_simulation/). Choices of 86 participants are simulated from the N.3 model on the real stimuli, with participant parameters taken from
#   ml : the per-participant maximum-likelihood fits (strategy/estimates_ml; contains values at the optimiser's bounds),
#   w  : the same fits winsorised at the 5th and 95th percentile (theta clipped to [0.02, 0.95]), so that no participant sits on a bound,
# and fitted with the hierarchical N.3 with a normal (normal) or multivariate-t (t) population distribution, and by per-participant maximum likelihood (ML).
# This script reads the cached per-participant truth and estimates (sim_n3_estimates_<scenario>.csv) and the sampler diagnostics (sim_n3_fit_diagnostics_<scenario>.csv) and reports:
#   quantity   Rlife = p (19^alpha - 3^alpha), Rresp = q (w(0.995) - w(0.005)), lratio = log(|Rresp| / |Rlife|), sens = SD over the participant's trials of V_left - V_right, r (preselection boost)
#   spearman   rank correlation of the estimate with the truth
#   slope      regression of the estimate on the truth (1 = unbiased, < 1 = shrunk toward the middle)
#   kept       extremes kept: median over the 10% most extreme true values of |estimate - median(truth)| / |truth - median(truth)| (1 = full size)
#   high10     mean estimate and mean truth in the highest decile of the truth; low10 likewise for the lowest decile
#   cover      share of 95% credible intervals containing the truth, over all participants and over the 10% most extreme
# Scale: raw for w; signed log, sign(x) log(1 + |x|), for ml except lratio (the raw ML truth has values up to 2e8).
#
# Usage: Rscript pv1_shrinkage_sim.R <dir with the cached csv files> <out_dir>
# Writes <out_dir>/stats_shrinksim.csv (ids 5.S*). Writes no file if no scenario is cached (the section then reports NOT RUN).
args <- commandArgs(trailingOnly = TRUE); est_dir <- args[1]; out_dir <- args[2]
src_new <- "ANALYSIS"
rows <- list()
add <- function(id, label, value, src = src_new, isP = 0, upper = 0, extra = "") {
  rows[[length(rows) + 1]] <<- data.frame(id = id, label = label, value = value, src = src, isP = isP, upper = upper, extra = extra)
}
Q <- c("Rlife", "Rresp", "lratio", "sens", "r")
sl <- function(x) sign(x) * log1p(abs(x))
metrics <- function(est, tru, lo = NULL, hi = NULL, tf = identity) {
  ok <- is.finite(est) & is.finite(tru); if (!is.null(lo)) { lo <- lo[ok]; hi <- hi[ok] }
  e <- tf(est[ok]); t <- tf(tru[ok]); md <- median(t); dd <- abs(t - md); top <- dd >= quantile(dd, .9)
  up <- t >= quantile(t, .9); dn <- t <= quantile(t, .1)
  cv <- if (is.null(lo)) c(NA, NA) else c(mean(tf(lo) <= t & t <= tf(hi)), mean(tf(lo)[top] <= t[top] & t[top] <= tf(hi)[top]))
  c(n = length(t), spearman = cor(e, t, method = "spearman"), slope = unname(coef(lm(e ~ t))[2]), kept = median(abs(e[top] - md) / dd[top]),
    est_low10 = mean(e[dn]), true_low10 = mean(t[dn]), est_high10 = mean(e[up]), true_high10 = mean(t[up]), cover_all = cv[1], cover_top10 = cv[2])
}
scen <- c(w_normal = "winsorised truth, normal population", w_t = "winsorised truth, t population", ml_normal = "raw ML truth, normal population", ml_t = "raw ML truth, t population")
for (nm in names(scen)) {
  f <- file.path(est_dir, paste0("sim_n3_estimates_", nm, ".csv")); if (!file.exists(f)) next
  E <- read.csv(f); fd <- file.path(est_dir, paste0("sim_n3_fit_diagnostics_", nm, ".csv"))
  scale <- if (grepl("^ml", nm)) "signed log (lratio raw)" else "raw"
  if (file.exists(fd)) { D <- read.csv(fd)
    add(paste0("5.S0.", nm), sprintf("Simulation, %s: divergences of the hierarchical fit", scen[[nm]]), D$divergences,
        extra = sprintf("max-treedepth hits %d; max R-hat %.3f; min bulk ESS %.0f; %d simulated participants", D$treedepth_hits, D$rhat_max, D$ess_bulk_min, D$n_participants))
    if (is.finite(D$nu_median)) add(paste0("5.S10.", nm), sprintf("Simulation, %s: degrees of freedom nu of the t population (median)", scen[[nm]]), D$nu_median, extra = sprintf("90%% interval %.1f to %.1f", D$nu_q5, D$nu_q95)) }
  for (q in Q) {
    tf <- if (grepl("^ml", nm) && q != "lratio") sl else identity
    h <- metrics(E[[paste0("hier_", q)]], E[[paste0("true_", q)]], E[[paste0("hier_lo_", q)]], E[[paste0("hier_hi_", q)]], tf)
    m <- metrics(E[[paste0("ml_", q)]], E[[paste0("true_", q)]], tf = tf)
    lab <- function(what, meth) sprintf("Simulation, %s, %s: %s, %s (scale: %s)", scen[[nm]], q, what, meth, scale)
    sfx <- paste0(nm, ".", q)
    add(paste0("5.S1.", sfx), lab("Spearman correlation with the truth", "hierarchical"), h[["spearman"]], extra = sprintf("n = %d", h[["n"]]))
    add(paste0("5.S2.", sfx), lab("slope of estimate on truth", "hierarchical"), h[["slope"]])
    add(paste0("5.S3.", sfx), lab("extremes kept (1 = full size)", "hierarchical"), h[["kept"]])
    add(paste0("5.S4.", sfx), lab("mean estimate in the highest true decile", "hierarchical"), h[["est_high10"]], extra = sprintf("mean truth %.2f", h[["true_high10"]]))
    add(paste0("5.S5.", sfx), lab("mean estimate in the lowest true decile", "hierarchical"), h[["est_low10"]], extra = sprintf("mean truth %.2f", h[["true_low10"]]))
    add(paste0("5.S6.", sfx), lab("95% interval coverage of the truth, all participants", "hierarchical"), h[["cover_all"]])
    add(paste0("5.S7.", sfx), lab("95% interval coverage of the truth, most extreme 10%", "hierarchical"), h[["cover_top10"]])
    add(paste0("5.S8.", sfx), lab("Spearman correlation with the truth", "per-participant ML"), m[["spearman"]])
    add(paste0("5.S9.", sfx), lab("extremes kept (1 = full size)", "per-participant ML"), m[["kept"]], extra = sprintf("slope %.2f", m[["slope"]]))
  }
}
out <- if (length(rows)) do.call(rbind, rows) else data.frame()
if (nrow(out)) write.csv(out, file.path(out_dir, "stats_shrinksim.csv"), row.names = FALSE) else unlink(file.path(out_dir, "stats_shrinksim.csv"))
cat(sprintf("pv1_shrinkage_sim.R: %d rows written\n", nrow(out)))
