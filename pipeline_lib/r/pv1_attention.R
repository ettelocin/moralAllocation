# pv1_attention.R
# Section 2: dwell proportions on each attribute and the four attention
# indices (attribute, Payne, chosen-candidate, default-bias), with
# Figs. S27, S28, S30 and S31.
#
# The four indices and their regressions are in pipeline_lib/r/attention_indices.R (sourced here). It reads two input
# files, data_attribute_cleaned.csv and addm_data_LR_cleaned.csv, which are staged from the data built from the raw files:
#   data_attribute_cleaned.csv   dwell_attribute.csv from pv1_build_trials.m
#   addm_data_LR_cleaned.csv     the raw-derived trial table plus a ConditionName
#                                column (a copy of Condition), which the
#                                script expects
# Every number from this script is RECONSTRUCTED from the Methods: the dwell proportions and Figs. S27 and S28 are
# computed here, the indices and regressions by attention_indices.R.
#
# Usage: Rscript pv1_attention.R <indices_script> <dwell_csv> <stage_dir>
#                                <work_dir> <fig_dir> <out_dir> <jags_params_csv or "none">

suppressPackageStartupMessages({library(lme4); library(lmerTest); library(PerformanceAnalytics)})
args <- commandArgs(trailingOnly = TRUE)
indices_script <- normalizePath(args[1]); dwell_csv <- normalizePath(args[2])
stage_dir <- normalizePath(args[3]); work_dir <- args[4]
fig_dir <- normalizePath(args[5]); out_dir <- normalizePath(args[6]); jags_csv <- args[7]

rows <- list()
add <- function(id, label, value, src = "RECONSTRUCTED", isP = 0, upper = 0, extra = "") {
  rows[[length(rows) + 1]] <<- data.frame(id = id, label = label, value = value, src = src,
                                          isP = isP, upper = upper, extra = extra)
}

# ---- Stage the inputs under the names attention_indices.R reads
dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
work_dir <- normalizePath(work_dir)
dl <- read.csv(file.path(stage_dir, "data_LR.csv"))
dl$ConditionName <- dl$Condition
write.csv(dl, file.path(work_dir, "addm_data_LR_cleaned.csv"), row.names = FALSE)
invisible(file.copy(dwell_csv, file.path(work_dir, "data_attribute_cleaned.csv"), overwrite = TRUE))
invisible(file.copy(file.path(stage_dir, "addm_2theta_att_full_stan_param_ests.csv"), work_dir, overwrite = TRUE))

# ---- Run attention_indices.R (it prints summaries and draws two charts)
setwd(work_dir)
pdf(NULL)
t0 <- Sys.time()
# With very few participants (smoke test) the chart.Correlation calls on
# lines 185 and 186 stop with an error. Everything this driver needs is defined
# before those lines, so the error is reported and the run continues.
err <- tryCatch({ suppressMessages(suppressWarnings(source(indices_script, echo = FALSE))); "" },
                error = function(e) conditionMessage(e))
invisible(dev.off())
if (nzchar(err)) cat("attention_indices.R stopped early:", err, "\n")
stopifnot(exists("opt.d"), exists("avg.d"), exists("b_cor_mat"), exists("p_cor_mat"), "preSlt_idx" %in% names(opt.d))
cat(sprintf("attention_indices.R ran in %.0f s\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))

# ---- The four regressions of the Indices table
m_att   <- lmer(att_idx ~ ConditionName + abs(lifeLR) + abs(probLR) + (1 | SubjectNumber), opt.d)
m_payne <- lmer(payne_idx ~ ConditionName + abs(lifeLR) + abs(probLR) + (1 | SubjectNumber), opt.d)
m_chsn  <- lmer(chsn_idx ~ ConditionName + chsnLEdiff + chsnPRdiff + (1 | SubjectNumber), opt.d)
m_pre   <- lmer(preSlt_idx ~ ConditionName + preSltLEdiff + preSltPRdiff + (1 | SubjectNumber), opt.d)
tab <- function(m, name, line, ids, labs) {
  cf <- coef(summary(m))
  ex <- sprintf("%s model on raw-derived dwell data; N = %d trials, %d participants",
                name, nobs(m), length(unique(model.frame(m)$SubjectNumber)))
  for (k in seq_along(ids)) {
    r <- labs[[k]][1]; what <- labs[[k]][2]; isp <- what == "P"
    add(ids[k], sprintf("%s: %s %s", name, r, if (isp) "P" else "coefficient"),
        cf[as.integer(labs[[k]][3]), if (isp) "Pr(>|t|)" else "Estimate"], isP = as.integer(isp), extra = if (k == 1) ex else "")
  }
}
tab(m_att, "Attribute index", 190, c("2.50", "2.51", "2.52", "2.52p", "2.53", "2.54"),
    list(c("framing", "b", 2), c("framing", "P", 2), c("absolute life expectancy difference", "b", 3),
         c("absolute life expectancy difference", "P", 3), c("absolute responsibility difference", "b", 4),
         c("absolute responsibility difference", "P", 4)))
tab(m_payne, "Payne index", 191, c("2.55", "2.56", "2.57", "2.57p", "2.58", "2.58p"),
    list(c("framing", "b", 2), c("framing", "P", 2), c("absolute life expectancy difference", "b", 3),
         c("absolute life expectancy difference", "P", 3), c("absolute responsibility difference", "b", 4),
         c("absolute responsibility difference", "P", 4)))
tab(m_chsn, "Chosen patient index", 193, c("2.59", "2.60", "2.61", "2.62", "2.63", "2.64"),
    list(c("framing", "b", 2), c("framing", "P", 2), c("life expectancy difference", "b", 3),
         c("life expectancy difference", "P", 3), c("responsibility difference", "b", 4), c("responsibility difference", "P", 4)))
tab(m_pre, "Default bias index", 194, c("2.65", "2.66", "2.67", "2.67p", "2.68", "2.68p"),
    list(c("framing", "b", 2), c("framing", "P", 2), c("life expectancy difference", "b", 3),
         c("life expectancy difference", "P", 3), c("responsibility difference", "b", 4), c("responsibility difference", "P", 4)))
for (v in c("att_idx", "payne_idx", "chsn_idx", "preSlt_idx")) {
  x <- opt.d[[v]]
  add(paste0("2.69.", v), sprintf("Index %s: trial-level mean", v), mean(x, na.rm = TRUE),
      extra = sprintf("%d trials with a value, SD = %.4f", sum(!is.na(x)), sd(x, na.rm = TRUE)))
}

# ---- Figs. S30 and S31: saved to file
chart_labels <- c(att_idx_avg = "Attention\nIndex", payne_idx_avg = "Payne\nIndex", chsn_idx_avg = "Chosen\nCandidate Index", preSlt_idx_avg = "Default\nBias Index",
  a = "Boundary\nSeparation (a)", t = "Non-Decision\nTime (t)", theta_life = "Theta:\nLife Expectancy", theta_prob = "Theta:\nResponsibility", v0 = "Drift\nIntercept",
  v_life = "Drift:\nLife Expectancy", v_prob = "Drift:\nResponsibility", v_default = "Drift:\nPreselection", "z_beta[1]" = "Starting Point\nIntercept", "z_beta[2]" = "Starting Point:\nPreselection",
  p = "Rho", q = "Q", alpha = "Alpha", beta = "Beta", theta = "Theta", phi = "Phi", r = "Tau")   # title-case labels for the diagonal of the charts (2026-10-25); the code names stay in the tables
chart <- function(m, name) {
  m <- as.data.frame(m)
  names(m) <- ifelse(names(m) %in% names(chart_labels), chart_labels[names(m)], names(m))
  if (nrow(m) < 4) { cat("figure", name, "skipped: fewer than 4 participants\n"); return(invisible()) }
  for (dev in c("pdf", "png")) {
    f <- file.path(fig_dir, paste0(name, ".", dev))
    if (dev == "pdf") pdf(f, width = 14, height = 14) else png(f, width = 14, height = 14, units = "in", res = 200)
    suppressWarnings(chart.Correlation(m, histogram = TRUE, pch = 19, cex.labels = 1.15, main = "Pearson Correlation"))
    dev.off()
  }
  cat("saved figure", name, "\n")
}
chart(b_cor_mat, "figS30_blame_ddm_attention_correlations")
chart(p_cor_mat, "figS31_praise_ddm_attention_correlations")

# ---- Figs. S27 and S28: the same chart with the strategy-model (JAGS) parameters.
# Built by analogy with Figs. S30 and S31.
if (jags_csv != "none" && file.exists(jags_csv)) {
  jp <- read.csv(jags_csv)
  bj <- merge(as.data.frame(avg.d), jp, by = "SubjectNumber")
  cols <- c("att_idx_avg", "payne_idx_avg", "chsn_idx_avg", "preSlt_idx_avg", intersect(c("p", "q", "alpha", "beta", "theta", "phi", "r"), names(bj)))
  chart(bj[bj$ConditionName == "blame", cols], "figS27_blame_bayesian_attention_correlations")
  chart(bj[bj$ConditionName == "praise", cols], "figS28_praise_bayesian_attention_correlations")
} else {
  cat("Figs. S27 and S28 skipped: no strategy-model (JAGS) estimates for the selected model\n")
}

# ---- Dwell proportions on each attribute
# Per trial: time in dwells on the life expectancy AOIs (left and right) and on
# the responsibility AOIs, as a share of the response time.
a <- as.data.frame(att.d)
le <- aggregate(dwellTime ~ SubjectNumber + overall_trial_number, a[a$AOI %in% c("left_L", "right_L"), ], sum)
pr <- aggregate(dwellTime ~ SubjectNumber + overall_trial_number, a[a$AOI %in% c("left_P", "right_P"), ], sum)
names(le)[3] <- "dwell_L"; names(pr)[3] <- "dwell_P"
tr <- merge(merge(dl[, c("SubjectNumber", "overall_trial_number", "Condition", "RT")], le, all.x = TRUE), pr, all.x = TRUE)
tr$dwell_L[is.na(tr$dwell_L)] <- 0; tr$dwell_P[is.na(tr$dwell_P)] <- 0
tr$pL <- tr$dwell_L / tr$RT; tr$pP <- tr$dwell_P / tr$RT
tr$cond <- as.numeric(tr$Condition == "praise")
sb <- aggregate(cbind(pL, pP) ~ SubjectNumber, tr, mean)
# The manuscript's SDs (14.8 and 14.0) are far above the SD across participants
# (about 7) and close to the SD across trials, so ids 2.01 to 2.04 are trial-level
# and the participant-level versions follow as 2.01s to 2.04s.
ex <- sprintf("share of response time over %d trials of %d participants, raw-derived dwells", nrow(tr), nrow(sb))
add("2.01", "Dwell proportion on life expectancy: mean (%)", 100 * mean(tr$pL), extra = ex)
add("2.02", "Dwell proportion on life expectancy: SD (%)", 100 * sd(tr$pL), extra = "across trials")
add("2.03", "Dwell proportion on responsibility: mean (%)", 100 * mean(tr$pP))
add("2.04", "Dwell proportion on responsibility: SD (%)", 100 * sd(tr$pP), extra = "across trials")
add("2.01s", "Dwell proportion on life expectancy: mean of participant means (%)", 100 * mean(sb$pL))
add("2.02s", "Dwell proportion on life expectancy: SD across participants (%)", 100 * sd(sb$pL))
add("2.03s", "Dwell proportion on responsibility: mean of participant means (%)", 100 * mean(sb$pP))
add("2.04s", "Dwell proportion on responsibility: SD across participants (%)", 100 * sd(sb$pP))
if (nrow(sb) > 2) {
  tt <- t.test(sb$pL, sb$pP, paired = TRUE)
  add("2.05", "Life expectancy vs responsibility dwell: t", unname(tt$statistic), extra = "paired t test on participant means")
  add("2.06", "Life expectancy vs responsibility dwell: df", unname(tt$parameter))
  add("2.07", "Life expectancy vs responsibility dwell: P", tt$p.value, isP = 1)
  cL <- coef(summary(lmer(pL ~ cond + (1 | SubjectNumber), tr)))
  cP <- coef(summary(lmer(pP ~ cond + (1 | SubjectNumber), tr)))
  exm <- "lmer(dwell proportion ~ condition + (1 | participant)), trial level"
  add("2.08", "Condition effect on life expectancy dwell proportion: beta", cL[2, "Estimate"], extra = exm)
  add("2.09", "Condition effect on life expectancy dwell proportion: P", cL[2, "Pr(>|t|)"], isP = 1)
  add("2.10", "Condition effect on responsibility dwell proportion: beta", cP[2, "Estimate"], extra = exm)
  add("2.11", "Condition effect on responsibility dwell proportion: P", cP[2, "Pr(>|t|)"], isP = 1)
}

out <- do.call(rbind, rows)
write.csv(out, file.path(out_dir, "stats_attention.csv"), row.names = FALSE)
cat("pv1_attention.R done:", nrow(out), "statistics\n")
