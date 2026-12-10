# pv1_ddm_post.R
# Everything that follows the DDM fits: WAIC comparisons, participant
# classification, entry latency, odd/even validation, parameter recovery and
# posterior predictive checks, with their figures (S3 to S6, S8 to S11).
#
# Each statistic is
# computed from the manuscript's or supplement's description and is labelled
# RECONSTRUCTED or GUESS in the results file.
#
# It reads the tables written by run_stan_fits.R (<out_dir>/<model>_refit.csv)
# and the per-participant fit caches (for posterior draws). A block whose fits
# are not on disk is skipped; MATLAB then reports its lines as NOT RUN.
#
# Usage: Rscript pv1_ddm_post.R <out_dir> <stage_dir> <cache_root> <fig_dir>
#                               <ppc_draws> <seed> <lib_r_dir>

suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
args <- commandArgs(trailingOnly = TRUE)
out_dir <- args[1]; stage_dir <- args[2]; cache_root <- args[3]; fig_dir <- args[4]
ppc_draws <- as.integer(args[5]); seed <- as.integer(args[6])
source(file.path(args[7], "ddm_common.R"))
source(file.path(args[7], "recovery_lib.R"))   # also defines tcase() (title case for every figure label) and par_label()
set.seed(seed)

d <- read.csv(file.path(stage_dir, "data_LR.csv"))
cond_of <- unique(d[, c("SubjectNumber", "Condition")])
good <- read.csv(file.path(out_dir, "analysis_good_subjects.csv"))$SubjectNumber   # process-model participant filter
pal <- c(blame = "#1B9E77", praise = "#D95F02")                               # Dark2
# PARTICIPANT 166 IS EXCLUDED FROM THE tDDM 2 (life expectancy later) RESULTS AND FROM THE tDDM 1/2/3 COMPARISON (decision 2026-10-18).
# Why: for this participant the longest response time is 3.31 s, and the fitted entry time s of life expectancy (about 2.9 s) sits at the end of the data (longest RT minus t = 2.87 s),
# so almost no trial is ever in the second stage and the life-expectancy coefficient is not identified (it follows its N(0, 5) prior). The tDDM 2 sampler is stuck for this participant
# (R-hat about 1e12, WAIC 153,598 against 372 to 379 in the other models; two reruns fail identically; a guarded likelihood removes the numerical spike but not the non-identification:
# R-hat 1.11, 1,904 divergences). Explained in the Supplementary Information ('Participant exclusion from tDDM'). 166 is NOT in the 161-participant process-model sample and stays in every other analysis.
excl_tddm <- 166L
excl_note <- "participant 166 excluded: tDDM 2 entry time not identified (Supplementary Information, 'Participant exclusion from tDDM')"

rows <- list()
add <- function(id, label, value, src = "RECONSTRUCTED", isP = 0, upper = 0, extra = "") {
  rows[[length(rows) + 1]] <<- data.frame(id = id, label = label, value = value, src = src,
                                          isP = isP, upper = upper, extra = extra)
}
rd <- function(tag) {
  f <- file.path(out_dir, paste0(tag, "_refit.csv"))
  if (file.exists(f)) read.csv(f) else NULL
}
save_fig <- function(p, name, w, h) {
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), p, width = w, height = h)
  ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  cat("saved figure", name, "\n")
}
th <- theme_classic(base_size = 13)
nfit <- function(x) sprintf("N = %d participants; chains %d, iterations %d", nrow(x), max(x$chains), max(x$iter))

# ---------------------------------------------------------------- effect sizes for WAIC comparisons (added 2026-11)
# WAIC is summed over participants in the main comparisons. Because participants, not trials, are the independent units here, the standard error of a summed
# WAIC (or of a difference of summed WAICs) is sqrt(n) times the SD across participants of the per-participant WAIC (or of the per-participant difference).
# For a pair of models, "advantage of A over B" = WAIC_B - WAIC_A per participant (positive = A fits better). Reported: the summed advantage, its SE, the ratio
# (z), the mean per-participant advantage, the standardised paired effect size dz = mean / SD of the per-participant advantage, and the % of participants
# whose WAIC favours A. For a set of models: % of participants best fit by each model (lowest WAIC), % for whom it is clearly best (WAIC lower by more than
# 2 than every other model in the set), and the mean Akaike weight exp(-delta/2) / sum(exp(-delta/2)) over participants.
src_new <- "ANALYSIS"
wadv <- function(id, label, wa, wb, extra = "") {
  dd <- wb - wa; n <- length(dd); se <- sqrt(n) * sd(dd)
  add(id, paste0(label, ": summed WAIC advantage"), sum(dd), src_new, extra = extra)
  add(paste0(id, "se"), paste0(label, ": SE of the summed advantage"), se, src_new, extra = "sqrt(n) x SD across participants of the per-participant advantage")
  add(paste0(id, "z"), paste0(label, ": advantage / SE"), sum(dd) / se, src_new)
  add(paste0(id, "m"), paste0(label, ": mean per-participant WAIC advantage"), mean(dd), src_new, extra = sprintf("SD across participants = %.4g, n = %d", sd(dd), n))
  add(paste0(id, "dz"), paste0(label, ": standardised paired effect size dz"), mean(dd) / sd(dd), src_new, extra = "mean / SD of the per-participant advantage")
  add(paste0(id, "pc"), paste0(label, ": participants whose WAIC favours the first model (%)"), 100 * mean(dd > 0), src_new, extra = sprintf("%d of %d", sum(dd > 0), n))
}
wse <- function(id, label, w, extra = "") add(id, paste0(label, ": SE of the summed WAIC"), sqrt(length(w)) * sd(w), src_new, extra = paste0("sqrt(n) x SD across participants of the per-participant WAIC", extra))
wbest <- function(ids, labels, M) {
  n <- nrow(M); dl <- M - apply(M, 1, min); aw <- exp(-dl / 2) / rowSums(exp(-dl / 2))
  for (k in seq_len(ncol(M))) {
    best <- apply(M, 1, which.min) == k
    clear <- apply(M, 1, function(r) all(r[k] < r[-k] - 2))
    add(ids[k], paste0(labels[k], ": participants best fit by this model (%)"), 100 * mean(best), src_new, extra = sprintf("%d of %d participants, lowest WAIC of %d models", sum(best), n, ncol(M)))
    add(paste0(ids[k], "c"), paste0(labels[k], ": participants clearly best fit (WAIC lower by more than 2 than every other model) (%)"), 100 * mean(clear), src_new, extra = sprintf("%d of %d", sum(clear), n))
    add(paste0(ids[k], "w"), paste0(labels[k], ": mean Akaike weight"), mean(aw[, k]), src_new, extra = "per participant exp(-delta/2) normalised over the models in the set, then averaged")
  }
}

# ============================================================ Section 4
# Fig. S24: distributions of the full static DDM estimates. The estimates are
# those in static_DDM_full_stan_param_ests.csv.
sf <- read.csv(file.path(stage_dir, "static_DDM_full_stan_param_ests.csv"), check.names = FALSE)
sf <- sf[sf$SubjectNumber %in% d$SubjectNumber, ]
lab6 <- c(a = "Boundary Separation (a)", t = "Non-Decision Time (t)", "v_beta[1]" = "Drift Intercept",
          "v_beta[2]" = "Drift: Life Expectancy", "v_beta[3]" = "Drift: Responsibility",
          "v_beta[4]" = "Drift: Preselection", "z_beta[1]" = "Starting Point Intercept",
          "z_beta[2]" = "Starting Point: Preselection")
l6 <- do.call(rbind, lapply(names(lab6), function(p) data.frame(par = lab6[[p]], value = sf[[p]])))
l6$par <- factor(l6$par, levels = unname(lab6))
s6 <- aggregate(value ~ par, l6, function(v) c(m = mean(v), s = sd(v)))
s6 <- data.frame(par = s6$par, m = s6$value[, "m"], s = s6$value[, "s"])
p6 <- ggplot(l6, aes(x = "", y = value)) + geom_violin(fill = "grey85", colour = "grey40") +
  geom_pointrange(data = s6, aes(y = m, ymin = m - s, ymax = m + s)) +
  facet_wrap(~par, nrow = 2, scales = "free_y") + labs(x = NULL, y = "Posterior Mean") + th +
  theme(axis.ticks.x = element_blank())
save_fig(p6, "figS24_ddm_parameters", 12, 6)
for (p in names(lab6)) {
  id <- sprintf("4.6%d", match(p, names(lab6)))
  add(id, paste0("Fig. S24, full static DDM, ", lab6[[p]], ": mean of the estimates"), mean(sf[[p]]),
      "ANALYSIS", extra = sprintf("N = %d, SD = %.4g", nrow(sf), sd(sf[[p]])))
}

# WAIC comparison of the four static DDMs
st <- list(null = rd("static_DDM_null_stan"), vonly = rd("static_DDM_vonly_stan"),
           zonly = rd("static_DDM_zonly_stan"), full = rd("static_DDM_full_stan"))
if (!any(sapply(st, is.null))) {
  W <- Reduce(function(a, b) merge(a, b, by = "SubjectNumber"),
              lapply(names(st), function(n) setNames(st[[n]][, c("SubjectNumber", "waic")], c("SubjectNumber", n))))
  ex <- nfit(st$full); ex <- sub("participants", sprintf("participants with all four fits (%d)", nrow(W)), ex)
  add("4.09", "Preselection DDM null (neither): summed WAIC", sum(W$null), extra = ex)
  add("4.10", "Preselection DDM drift only: summed WAIC", sum(W$vonly), extra = ex)
  add("4.11", "Preselection DDM starting point only: summed WAIC", sum(W$zonly), extra = ex)
  add("4.12", "Preselection DDM both: summed WAIC", sum(W$full), extra = ex)
  # Exclusion sensitivity. The supplement removes "4 participants for whom the
  # full model performs substantially better than the other restricted models"
  # without naming them or the rule. Default here: the four participants with the lowest
  # catch-trial accuracy (ddm/catch_accuracy.csv; the summed WAIC change matches the supplement
  # better than any WAIC-gain rule). Fallback if the file is missing: the four largest improvements
  # of the full model over the better restricted model (GUESS).
  cf <- file.path(stage_dir, "..", "..", "ddm", "catch_accuracy.csv")
  if (file.exists(cf)) {
    ca <- read.csv(cf); four <- ca$SubjectNumber[order(ca$correct, ca$SubjectNumber)][1:4]
    keep <- !(W$SubjectNumber %in% four); rule <- "four lowest catch-trial accuracy"
  } else {
    gain <- pmin(W$vonly, W$zonly) - W$full
    keep <- rank(-gain, ties.method = "first") > 4; rule <- "four largest WAIC gains of the full model (guess)"
  }
  if (nrow(W) > 8) {
    exs <- sprintf("N = %d; removed participants %s (%s)", sum(keep), paste(W$SubjectNumber[!keep], collapse = ", "), rule)
    add("4.13", "Exclusion sensitivity (4 participants removed) both: summed WAIC", sum(W$full[keep]), if (file.exists(cf)) "RECONSTRUCTED" else "GUESS", extra = exs)
    add("4.14", "Exclusion sensitivity (4 participants removed) drift only: summed WAIC", sum(W$vonly[keep]), if (file.exists(cf)) "RECONSTRUCTED" else "GUESS")
    add("4.15", "Exclusion sensitivity (4 participants removed) starting point only: summed WAIC", sum(W$zonly[keep]), if (file.exists(cf)) "RECONSTRUCTED" else "GUESS")
  }
  # Classification by the best-fitting (lowest WAIC) model. The rule is not stated.
  M <- as.matrix(W[, c("null", "vonly", "zonly", "full")])
  best <- colnames(M)[apply(M, 1, which.min)]
  n <- nrow(W); cnt <- function(k) sum(best %in% k)
  cl <- function(id, label, k) add(id, label, 100 * cnt(k) / n, "GUESS",
                                   extra = sprintf("%d of %d participants; rule: lowest WAIC of the four models", cnt(k), n))
  cl("4.20", "Classification: no influence (%)", "null")
  cl("4.22", "Classification: drift only (%)", "vonly")
  cl("4.23", "Classification: starting point only (%)", "zonly")
  cl("4.24", "Classification: both (%)", "full")
  cl("4.21", "Classification: any influence (%)", c("vonly", "zonly", "full"))
  cl("4.25", "Derived: drift-influenced total = drift only + both (%)", c("vonly", "full"))
  cl("4.26", "Derived: starting point only (%)", "zonly")
  cl("4.27", "Derived: starting-point-influenced total = starting point only + both (%)", c("zonly", "full"))
  # Effect sizes of the static DDM comparison (ids 4.40 to 4.54)
  exs4 <- sprintf("N = %d participants with all four fits", nrow(W))
  wadv("4.40", "Full vs null (static DDMs)", W$full, W$null, exs4)
  wadv("4.41", "Full vs drift only", W$full, W$vonly, exs4)
  wadv("4.42", "Full vs starting point only", W$full, W$zonly, exs4)
  wadv("4.43", "Drift only vs null", W$vonly, W$null, exs4)
  wadv("4.44", "Starting point only vs null", W$zonly, W$null, exs4)
  wadv("4.45", "Drift only vs starting point only", W$vonly, W$zonly, exs4)
  wse("4.46", "Preselection DDM null", W$null); wse("4.47", "Preselection DDM drift only", W$vonly)
  wse("4.48", "Preselection DDM starting point only", W$zonly); wse("4.49", "Preselection DDM both", W$full)
  wbest(c("4.51", "4.52", "4.53", "4.54"), c("Preselection DDM null", "Preselection DDM drift only", "Preselection DDM starting point only", "Preselection DDM both"),
        as.matrix(W[, c("null", "vonly", "zonly", "full")]))
  # Fig. S23
  mlab <- c(null = "Null", vonly = "Drift Rate", zonly = "Starting Point", full = "Full")
  rk <- t(apply(M, 1, rank, ties.method = "first"))
  ord <- order(match(best, colnames(M)), M[, "full"] - M[, "null"])
  la <- do.call(rbind, lapply(colnames(M), function(k)
    data.frame(x = match(seq_len(n), ord), rank = rk[, k], model = mlab[[k]])))
  la$model <- factor(la$model, levels = unname(mlab))
  pa <- ggplot(la, aes(x, factor(rank, levels = 4:1, labels = c("Worst", "Third", "Second", "Best")), fill = model)) +
    geom_tile() + scale_fill_brewer(palette = "Set2", name = "Model") +
    labs(x = "Participant", y = "Fit (WAIC)") + th + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  lb <- do.call(rbind, lapply(c("full", "vonly", "zonly"), function(k)
    data.frame(model = paste(mlab[[k]], "vs. Null"), diff = M[, k] - M[, "null"])))
  lb$model <- factor(lb$model, levels = paste(mlab[c("full", "vonly", "zonly")], "vs. Null"))
  pb <- ggplot(lb, aes(diff, 0)) + geom_vline(xintercept = 0, linetype = "dashed") +
    geom_jitter(height = 0.3, width = 0, alpha = 0.5) + facet_wrap(~model, nrow = 1) + ylim(-1, 1) +
    labs(x = "WAIC Difference From the Null Model (Negative = Better Than Null)", y = NULL) + th +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), panel.spacing = unit(2, "lines"))
  save_fig(pa / pb + plot_annotation(tag_levels = "A"), "figS23_preselection_model_comparison", 12, 8)
}

# ============================================================ Section 2
a2 <- rd("addm_2theta_att_full_stan"); a1 <- rd("addm_1theta_stan_full")
if (!is.null(a2) && !is.null(a1)) {
  A <- merge(a1[, c("SubjectNumber", "waic")], a2[, c("SubjectNumber", "waic")], by = "SubjectNumber", suffixes = c("_1", "_2"))
  g <- A$SubjectNumber %in% good
  ex <- sprintf("%d participants kept by the process-model filter that have both fits; chains %d, iterations %d", sum(g), max(a2$chains), max(a2$iter))
  add("2.40", "Traditional aDDM: summed WAIC", sum(A$waic_1[g]), extra = ex)
  add("2.41", "Two-theta aDDM: summed WAIC", sum(A$waic_2[g]), extra = ex)
  add("2.42", "Traditional aDDM: summed WAIC, all fitted participants", sum(A$waic_1), extra = sprintf("N = %d", nrow(A)))
  add("2.43", "Two-theta aDDM: summed WAIC, all fitted participants", sum(A$waic_2), extra = sprintf("N = %d", nrow(A)))
  # Effect sizes (ids 2.70 to 2.72), on the participants kept by the original filter, as 2.40 and 2.41
  wadv("2.70", "Two-theta vs traditional aDDM", A$waic_2[g], A$waic_1[g], ex)
  wse("2.71", "Traditional aDDM", A$waic_1[g]); wse("2.72", "Two-theta aDDM", A$waic_2[g])
}

# ============================================================ Section 3
t2 <- rd("tddm_life_later_stan"); t3 <- rd("tddm_prob_later_stan"); t1 <- st$full
# The refit tables have the entry time as column s (sign arbitrary; the model uses |s|). The latency used below is the posterior mean of |s| per participant, from the cached draws
# (fallback: |posterior mean of s| from the table). This column was expected here but never created by the pipeline (found 2026-10-22: lines 3.04 to 3.07 read NOT RUN).
add_latency <- function(x, model) {
  if (is.null(x) || !is.null(x$latency) || is.null(x$s)) return(x)
  lat <- abs(x$s)
  for (i in seq_len(nrow(x))) {
    f <- file.path(cache_root, model, sprintf("%s_sub%03d.rds", model, x$SubjectNumber[i]))
    if (file.exists(f)) { dr <- readRDS(f)$draws; if (!is.null(dr) && "s" %in% colnames(dr)) lat[i] <- mean(abs(dr[, "s"])) }
  }
  x$latency <- lat; x
}
t2 <- add_latency(t2, "tddm_life_later_stan"); t3 <- add_latency(t3, "tddm_prob_later_stan")
if (!is.null(t1) && !is.null(t2) && !is.null(t3)) {
  ids <- Reduce(intersect, list(t1$SubjectNumber, t2$SubjectNumber, t3$SubjectNumber))
  ids <- setdiff(ids, excl_tddm)                                       # participant 166: see the note at the top of this file
  s <- function(x) sum(x$waic[x$SubjectNumber %in% ids])
  ex <- sprintf("N = %d participants with all three fits, %s; chains %d, iterations %d", length(ids), excl_note, max(t3$chains), max(t3$iter))
  add("3.01", "tDDM 1 baseline: summed WAIC", s(t1), "GUESS",
      extra = paste0(ex, "; tDDM 1 as written in the supplement is the full static DDM, so this equals id 4.12 restricted to the same participants (4.12 itself keeps all fitted participants)"))
  add("3.02", "tDDM 2 life expectancy later: summed WAIC", s(t2), "GUESS", extra = ex)
  add("3.03", "tDDM 3 responsibility later: summed WAIC", s(t3), "GUESS", extra = ex)
  lat <- t3$latency[t3$SubjectNumber %in% ids]
  add("3.04", "Entry latency of responsibility after life expectancy (s): mean", mean(lat), "GUESS",
      extra = sprintf("N = %d; posterior mean of |s| per participant, tDDM 3", length(lat)))
  add("3.05", "Entry latency: SD", sd(lat), "GUESS")
  if (length(lat) > 2) {
    tt <- t.test(lat)
    add("3.06", "Entry latency: test against zero, P", tt$p.value, "GUESS", isP = 1,
        extra = sprintf("one-sample t(%d) = %.3f; |s| cannot be negative, so this test is of limited meaning", tt$parameter, tt$statistic))
  }
  lat2 <- t2$latency[t2$SubjectNumber %in% ids]
  add("3.07", "Entry latency of life expectancy in tDDM 2 (s): mean", mean(lat2), "GUESS", extra = sprintf("N = %d, SD = %.4g", length(lat2), sd(lat2)))
  # Effect sizes of the tDDM comparison (ids 3.20 to 3.28), same participants as 3.01 to 3.03
  W3 <- Reduce(function(x, y) merge(x, y, by = "SubjectNumber"),
               list(setNames(t1[t1$SubjectNumber %in% ids, c("SubjectNumber", "waic")], c("SubjectNumber", "t1")),
                    setNames(t2[t2$SubjectNumber %in% ids, c("SubjectNumber", "waic")], c("SubjectNumber", "t2")),
                    setNames(t3[t3$SubjectNumber %in% ids, c("SubjectNumber", "waic")], c("SubjectNumber", "t3"))))
  ex3 <- sprintf("N = %d participants with all three fits, %s", nrow(W3), excl_note)
  wadv("3.20", "tDDM 2 (life expectancy later) vs tDDM 1", W3$t2, W3$t1, ex3)
  wadv("3.21", "tDDM 3 (responsibility later) vs tDDM 1", W3$t3, W3$t1, ex3)
  wadv("3.22", "tDDM 3 (responsibility later) vs tDDM 2 (life expectancy later)", W3$t3, W3$t2, ex3)
  wse("3.23", "tDDM 1", W3$t1); wse("3.24", "tDDM 2", W3$t2); wse("3.25", "tDDM 3", W3$t3)
  wbest(c("3.26", "3.27", "3.28"), c("tDDM 1 (both attributes from the start)", "tDDM 2 (life expectancy later)", "tDDM 3 (responsibility later)"), as.matrix(W3[, c("t1", "t2", "t3")]))

  # ---- Exploratory (not preregistered): is the attribute looked at first the attribute that enters first?
  # The tDDMs use no gaze. For every retained trial the first dwell on either attribute (area L or P of the dwell table) is taken, and for
  # every participant the share of trials on which it was on responsibility (firstP). Participants for whom responsibility enters early
  # (a short entry time in the responsibility-later model tDDM 3, a long one in the life-expectancy-later model tDDM 2) should have a high firstP.
  # The entry times of the two models are negatively correlated across participants (they are two views of one order), so the tests below are not independent.
  dw <- read.csv(file.path(dirname(stage_dir), "dwell_attribute.csv"))
  dw$attr <- sub(".*_", "", dw$AOI); dw <- dw[dw$attr %in% c("L", "P"), ]
  dw <- dw[paste(dw$SubjectNumber, dw$overall_trial_number) %in% paste(d$SubjectNumber, d$overall_trial_number), ]    # retained trials only
  dw <- dw[order(dw$SubjectNumber, dw$overall_trial_number, dw$dwellStart), ]
  fd <- dw[!duplicated(dw[, c("SubjectNumber", "overall_trial_number")]), ]
  fg <- aggregate(cbind(firstP = as.numeric(attr == "P")) ~ SubjectNumber, fd, mean)
  G <- Reduce(function(a, b) merge(a, b, by = "SubjectNumber"),
              list(fg, setNames(t2[, c("SubjectNumber", "latency", "waic")], c("SubjectNumber", "latL", "waicL")),
                   setNames(t3[, c("SubjectNumber", "latency", "waic")], c("SubjectNumber", "latP", "waicP")), cond_of))
  G <- G[G$SubjectNumber %in% ids, ]
  G$dLat <- G$latP - G$latL                 # > 0: responsibility enters later than life expectancy
  G$dWaic <- G$waicL - G$waicP              # > 0: tDDM 3 (responsibility later) fits better
  write.csv(G, file.path(out_dir, "first_gaze_vs_latency.csv"), row.names = FALSE)
  exg <- sprintf("N = %d participants (participant 166 excluded); first dwell on either attribute in the retained trials; exploratory", nrow(G))
  add("3.08", "First gaze: share of trials with responsibility looked at first, mean across participants", mean(G$firstP), "GUESS", extra = exg)
  add("3.09", "First gaze: share of trials with responsibility looked at first, SD across participants", sd(G$firstP), "GUESS")
  add("3.10", "First gaze: proportion of participants who look at responsibility first on most trials", mean(G$firstP > .5), "GUESS")
  gt <- function(id, lab, y) {
    ct <- suppressWarnings(cor.test(G$firstP, y, method = "spearman", exact = FALSE))
    add(id, paste0("First gaze and ", lab, ": Spearman rho"), unname(ct$estimate), "GUESS", extra = exg)
    add(paste0(id, "p"), paste0("First gaze and ", lab, ": P"), ct$p.value, "GUESS", isP = 1)
    m <- summary(lm(y ~ scale(firstP) + Condition, G))$coefficients
    add(paste0(id, "b"), paste0("First gaze and ", lab, ": slope per SD of the share, adjusted for condition"), m[2, 1], "GUESS",
        extra = sprintf("t = %.3f, P = %.3g", m[2, 3], m[2, 4]))
  }
  gt("3.11", "entry-time difference (tDDM 3 minus tDDM 2)", G$dLat)
  gt("3.12", "WAIC advantage of tDDM 3 over tDDM 2", G$dWaic)
  gt("3.13", "entry time of responsibility in tDDM 3", G$latP)
  gt("3.14", "entry time of life expectancy in tDDM 2", G$latL)
  add("3.15", "Entry times of tDDM 2 and tDDM 3 across participants: Spearman rho", cor(G$latP, G$latL, method = "spearman"), "GUESS",
      extra = "the two entry times are negatively correlated, so the four tests above are not independent")
  add("3.16", "Share of participants better fit by tDDM 3 (responsibility later)", mean(G$dWaic > 0), "GUESS")
  add("3.17", "Agreement of the majority first-looked attribute with the better-fitting tDDM (share of participants)", mean((G$firstP > .5) == (G$dWaic < 0)), "GUESS",
      extra = "chance level 0.5")
}

# ============================================================ Section 6
# Odd/even cross-validation: parameters from fits to odd trials against
# choices on even trials (both counted over retained trials in presentation order).
ev <- do.call(rbind, lapply(split(d, d$SubjectNumber), function(x) {
  e <- subset_trials(x, "even")
  pre <- e[e$preSelectLR != 0, ]; li <- e[e$lifeLR != 0, ]; pr <- e[e$probLR != 0, ]
  data.frame(SubjectNumber = x$SubjectNumber[1],
             pPre = mean((pre$preSelectLR == 1) == (pre$choseL == 1)),
             pLife = mean((li$lifeLR > 0) == (li$choseL == 1)),
             pProb = mean((pr$probLR > 0) == (pr$choseL == 1)))
}))
so <- rd("static_DDM_full_stan_odd")
if (!is.null(so) && nrow(so) > 3) {
  J <- merge(so, ev)
  ct <- function(x, y, ids, name, up) {
    r <- cor.test(x, y)
    add(ids[1], paste0("Odd/even: ", name, " vs choosing preselected: r"), unname(r$estimate), extra = nfit(so))
    add(ids[2], paste0("Odd/even: ", name, " vs choosing preselected: df"), unname(r$parameter))
    add(ids[3], paste0("Odd/even: ", name, " vs choosing preselected: P", if (up) " upper bound" else ""), r$p.value, isP = 1, upper = up)
  }
  ct(J$v_beta_4, J$pPre, c("6.01", "6.02", "6.03"), "drift weight on preselection", 0)   # the paper prints P = 1e-13
  ct(J$z_beta_2, J$pPre, c("6.04", "6.05", "6.06"), "starting-point weight on preselection", 0)
}
ao <- rd("addm_2theta_att_full_stan_odd")
if (!is.null(ao) && nrow(ao) > 4) {
  J <- merge(ao, ev)
  rg <- function(f, ids, what, attr) {
    cf <- coef(summary(lm(f, J)))
    ex <- sprintf("%s; lm(P(choose candidate with the higher %s on even trials) ~ drift weight + attentional discount), residual df = %d",
                  nfit(ao), attr, nrow(J) - 3)
    add(ids[1], paste0("Odd/even maDDM: drift weight on ", what, ": beta"), cf[2, 1], extra = ex)
    add(ids[2], paste0("Odd/even maDDM: drift weight on ", what, ": P upper bound"), cf[2, 4], isP = 1, upper = 1)
    add(ids[3], paste0("Odd/even maDDM: attentional discount on ", what, ": beta"), cf[3, 1])
    add(ids[4], paste0("Odd/even maDDM: attentional discount on ", what, ": P"), cf[3, 4], isP = 1)
  }
  rg(pLife ~ v_life + theta_life, c("6.07", "6.08", "6.09", "6.10"), "life expectancy", "life expectancy")
  rg(pProb ~ v_prob + theta_prob, c("6.11", "6.12", "6.13", "6.14"), "responsibility", "responsibility value")
  # Fig. S26
  J <- merge(J, cond_of)
  sc <- function(x, y, xl, yl) ggplot(J, aes(.data[[x]], .data[[y]], colour = Condition)) + geom_point(alpha = 0.7) +
    scale_colour_manual(values = pal, breaks = c("blame", "praise"), labels = c("Blameworthy", "Praiseworthy"), name = NULL) + labs(x = tcase(xl), y = tcase(yl)) + th
  yl1 <- "P(choose higher life expectancy), even trials"; yl2 <- "P(choose higher proportion), even trials"
  p8 <- (sc("v_life", "pLife", "Drift weight on life expectancy (odd trials)", yl1) +
           sc("theta_life", "pLife", "Attentional discount on life expectancy (odd trials)", yl1)) /
    (sc("v_prob", "pProb", "Drift weight on proportion (odd trials)", yl2) +
       sc("theta_prob", "pProb", "Attentional discount on proportion (odd trials)", yl2)) +
    plot_annotation(tag_levels = "A") + plot_layout(guides = "collect") & theme(legend.position = "bottom")   # legend: green = blameworthy, orange = praiseworthy
  save_fig(p8, "figS26_odd_even_validation", 11, 9)
}

# Parameter recovery (Fig. S10 and extensions). The paper shows Fig. S10 only for the two-theta aDDM, as a plot of the mean recovered value (over simulated datasets) against the source value,
# one point per source participant, with no statistics, no number of participants, no convergence report and no interval coverage. Here the same plot is made for the aDDM and
# extended to the static full DDM (tDDM 1) and to tDDM 2 and 3, and every model gets correlation, slope, bias, RMSE, 95% interval coverage of the source value and the convergence of the refits.
# Source: the recovery fits cached by ddm/fit_ddms.R (subset "recovery"; datasets simulated from each source participant's own estimates, trials and gaze proportions, Euler step 0.5 ms),
# read directly from the cache (functions in ddm/recovery_lib.R). Written: recovery_metrics.csv and recovery_fits.csv in out_dir (printed by section6_validation.m), figures figS10 to figS19.
source(file.path(args[7], "recovery_lib.R"))
rec_specs <- list(
  list(model = "addm_2theta_att_full_stan", suffix = "recovery", fig = "figS10_addm_parameter_recovery", title = "Parameter recovery, two-theta aDDM (Fig. S10)"),
  list(model = "static_DDM_full_stan", suffix = "recovery", fig = "figS11_static_ddm_recovery", title = "Parameter recovery, full static DDM (tDDM 1)"),
  list(model = "tddm_life_later_stan", suffix = "recovery", fig = "figS12_tddm2_recovery", title = "Parameter recovery, tDDM 2 (life expectancy later); entry time shown as |s|"),
  list(model = "tddm_prob_later_stan", suffix = "recovery", fig = "figS13_tddm3_recovery", title = "Parameter recovery, tDDM 3 (responsibility later); entry time shown as |s|"),
  list(model = "static_DDM_null_stan", suffix = "recovery", fig = "figS14_static_null_recovery", title = "Parameter recovery, static DDM without preselection effects"),
  list(model = "static_DDM_vonly_stan", suffix = "recovery", fig = "figS15_static_vonly_recovery", title = "Parameter recovery, static DDM with preselection on drift only"),
  list(model = "static_DDM_zonly_stan", suffix = "recovery", fig = "figS16_static_zonly_recovery", title = "Parameter recovery, static DDM with preselection on starting point only"),
  list(model = "addm_1theta_stan_full", suffix = "recovery", fig = "figS17_addm_1theta_recovery", title = "Parameter recovery, one-theta aDDM"),
  list(model = "static_DDM_full_stan", suffix = "recovery_odd", fig = "figS18_static_full_odd_recovery", title = "Parameter recovery, full static DDM fitted to odd trials (odd-trial design)"),
  list(model = "addm_2theta_att_full_stan", suffix = "recovery_odd", fig = "figS19_addm_2theta_odd_recovery", title = "Parameter recovery, two-theta aDDM fitted to odd trials (odd-trial design)"))
addm_pars <- c("a", "t", "theta_life", "theta_prob", "v0", "v_life", "v_prob", "v_default", "z_beta[1]", "z_beta[2]")
rec_metrics <- NULL; rec_fits <- NULL
for (sp in rec_specs) {
  F <- recovery_collect(cache_root, sp$model, sp$suffix)
  if (is.null(F)) next
  Mm <- recovery_metrics(F); rec_metrics <- rbind(rec_metrics, Mm); rec_fits <- rbind(rec_fits, recovery_fits(F))
  save_fig(recovery_plot(F, sp$title, th), sp$fig, 14, 7)
  if (sp$model == "addm_2theta_att_full_stan" && sp$suffix == "recovery") {
    for (i in seq_along(addm_pars)) {
      x <- Mm[Mm$subset == "all fits" & Mm$par == addm_pars[i], ]
      if (nrow(x) == 1)
        add(sprintf("6.4%d", i - 1), paste0("Parameter recovery, ", gsub("[", "_", gsub("]", "", addm_pars[i], fixed = TRUE), fixed = TRUE), ": correlation of recovered with source value"), x$r,
            extra = sprintf("%d source participants, up to %d simulated datasets each (%d fits); slope %.3f, bias %.3g source SD, RMSE %.4g, 95%% interval coverage %.3f",
                            x$n_participants, max(table(F$SubjectNumber[F$par == addm_pars[i]])), x$n_fits, x$slope, x$bias_in_source_sd, x$rmse, x$coverage95))
    }
  }
}
if (!is.null(rec_metrics)) {
  write.csv(rec_metrics, file.path(out_dir, "recovery_metrics.csv"), row.names = FALSE)
  write.csv(rec_fits, file.path(out_dir, "recovery_fits.csv"), row.names = FALSE)
}
# Model recovery (not in the paper): data simulated from each model, all rivals of its family fitted to the same datasets, WAIC decides (functions in ddm/recovery_lib.R).
mrt <- tryCatch(model_recovery_tables(cache_root), error = function(e) { message("model recovery skipped: ", conditionMessage(e)); NULL })
if (!is.null(mrt)) {
  write.csv(mrt$conf, file.path(out_dir, "model_recovery_confusion.csv"), row.names = FALSE)
  write.csv(mrt$pop, file.path(out_dir, "model_recovery_population.csv"), row.names = FALSE)
  write.csv(mrt$fits, file.path(out_dir, "model_recovery_fits.csv"), row.names = FALSE)
}

# Posterior predictive checks (Figs. S8, S9, S21 and S22). For each participant,
# ppc_draws parameter sets are drawn from the cached posterior draws and one
# dataset is simulated per set with that participant's design (and, for the
# aDDM, gaze). The tDDMs are simulated with the drift changing at |s|.
qs <- c(0.1, 0.3, 0.5, 0.7, 0.9)
summ <- function(rt, resp) c(pL = mean(resp == 1, na.rm = TRUE),
                             quantile(rt[which(resp == 1)], qs, na.rm = TRUE, names = FALSE),
                             quantile(rt[which(resp == 0)], qs, na.rm = TRUE, names = FALSE))
ppc_model <- function(model, fig_name, id0, title, src = "RECONSTRUCTED", exclude = integer(0)) {
  files <- list.files(file.path(cache_root, model), pattern = "_sub\\d+\\.rds$", full.names = TRUE)
  if (length(exclude) > 0) {                                           # e.g. tDDM 2: participant 166 (see excl_note)
    sn <- as.integer(sub("^.*_sub([0-9]+)[.]rds$", "\\1", files)); files <- files[!(sn %in% exclude)]
  }
  if (length(files) == 0) return(invisible())
  dir.create(file.path(cache_root, "ppc"), showWarnings = FALSE)
  out <- NULL
  for (f in files) {
    r <- readRDS(f)
    if (is.null(r$draws) || !(r$SubjectNumber %in% d$SubjectNumber)) next
    pf <- file.path(cache_root, "ppc", sprintf("%s_sub%03d.rds", model, r$SubjectNumber))
    if (file.exists(pf) && identical(readRDS(pf)$key, c(ppc_draws, r$seed, r$iter))) { out <- rbind(out, readRDS(pf)$row); next }
    x <- order_trials(d[d$SubjectNumber == r$SubjectNumber, ])
    nd <- min(ppc_draws, nrow(r$draws))
    tp <- lapply(seq_len(nd), function(j) ddm_trial_pars(model, r$draws[j, ], x))
    cat1 <- function(n) unlist(lapply(tp, `[[`, n))
    n <- nrow(x)
    sim <- sim_ddm(cat1("v1"), cat1("v2"), cat1("ts"), cat1("z"),
                   rep(sapply(tp, `[[`, "a"), each = n), rep(sapply(tp, `[[`, "t"), each = n))
    g <- rep(seq_len(nd), each = n)
    S <- t(sapply(seq_len(nd), function(j) summ(sim$rt[g == j], sim$resp[g == j])))
    row <- data.frame(SubjectNumber = r$SubjectNumber, t(c(summ(x$RT, x$choseL), colMeans(S, na.rm = TRUE))),
                      unfinished = mean(is.na(sim$rt)), ndraws = nd)
    names(row)[2:23] <- c(paste0("obs_", c("pL", paste0("L", qs), paste0("R", qs))), paste0("sim_", c("pL", paste0("L", qs), paste0("R", qs))))
    saveRDS(list(key = c(ppc_draws, r$seed, r$iter), row = row), pf)
    out <- rbind(out, row)
  }
  if (is.null(out)) return(invisible())
  write.csv(out, file.path(out_dir, paste0("ppc_", model, ".csv")), row.names = FALSE)
  ex <- sprintf("N = %d participants, %d simulated datasets each; Euler step 2 ms; %.2f%% of simulated trials unfinished after 30 s",
                nrow(out), max(out$ndraws), 100 * mean(out$unfinished))
  cr <- function(a, b) if (nrow(out) > 2) cor(a, b, use = "complete.obs") else NA
  add(paste0(id0, "0"), paste0(title, ": correlation of simulated with observed P(left)"), cr(out$sim_pL, out$obs_pL), src, extra = ex)
  add(paste0(id0, "1"), paste0(title, ": mean simulated minus observed P(left)"), mean(out$sim_pL - out$obs_pL), src)
  add(paste0(id0, "2"), paste0(title, ": correlation of simulated with observed median RT, left responses"), cr(out$sim_L0.5, out$obs_L0.5), src)
  add(paste0(id0, "3"), paste0(title, ": correlation of simulated with observed median RT, right responses"), cr(out$sim_R0.5, out$obs_R0.5), src)
  pa <- ggplot(out, aes(obs_pL, sim_pL)) + geom_abline(colour = "grey50") + geom_point(alpha = 0.7) +
    labs(x = "Observed P(Left)", y = "Simulated P(Left)") + th
  L <- do.call(rbind, lapply(c("L", "R"), function(s) do.call(rbind, lapply(qs, function(q)
    data.frame(resp = if (s == "L") "Left responses" else "Right responses", q = paste0(q, " quantile"),
               obs = out[[paste0("obs_", s, q)]], sim = out[[paste0("sim_", s, q)]])))))
  pb <- ggplot(L, aes(obs, sim)) + geom_abline(colour = "grey50") + geom_point(alpha = 0.6, size = 1) +
    facet_grid(resp ~ q) + labs(x = "Observed RT (s)", y = "Simulated Mean RT (s)") + th
  save_fig(pa / pb + plot_layout(heights = c(1, 1.4)) + plot_annotation(tag_levels = "A"), fig_name, 12, 10)
}
ppc_model("static_DDM_full_stan", "figS21_ddm_ppc", "6.5", "PPC, full static DDM (Fig. S21)")
ppc_model("addm_2theta_att_full_stan", "figS22_addm_ppc", "6.6", "PPC, two-theta aDDM (Fig. S22)")
ppc_model("tddm_life_later_stan", "figS8_tddm_life_later_ppc", "6.7", "PPC, tDDM 2 life expectancy later (Fig. S8)", "GUESS", exclude = excl_tddm)   # participant 166 excluded
ppc_model("tddm_prob_later_stan", "figS9_tddm_prob_later_ppc", "6.8", "PPC, tDDM 3 responsibility later (Fig. S9)", "GUESS")

# ============================================================ Convergence
# The supplement states that all R-hat values were below 1.01.
for (f in sort(list.files(out_dir, pattern = "_refit[.]csv$"))) {
  x <- read.csv(file.path(out_dir, f)); tag <- sub("_refit[.]csv$", "", f)
  note166 <- ""
  if (tag == "tddm_life_later_stan" && excl_tddm %in% x$SubjectNumber) {   # participant 166 is excluded from the tDDM 2 results; report its value separately
    note166 <- sprintf("; %s (its own largest R-hat was %.3g)", excl_note, max(x$max_rhat[x$SubjectNumber == excl_tddm]))
    x <- x[x$SubjectNumber != excl_tddm, ]
  }
  add(paste0("6.9.", tag), sprintf("Convergence, %s: largest R-hat over parameters and fits", tag), max(x$max_rhat),
      extra = sprintf("%d of %d fits have every R-hat below 1.01; chains %d, iterations %d%s",
                      sum(x$max_rhat < 1.01), nrow(x), max(x$chains), max(x$iter), note166))
}

out <- do.call(rbind, rows)
write.csv(out, file.path(out_dir, "stats_ddm.csv"), row.names = FALSE)
cat("pv1_ddm_post.R done:", nrow(out), "statistics\n")
