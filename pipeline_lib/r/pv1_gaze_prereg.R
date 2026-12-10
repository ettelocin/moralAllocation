# New code: author N. Sullivan. Questions: n.sullivan@lse.ac.uk
# pv1_gaze_prereg.R
# Validation analyses of gaze, as pre-registered (Section C, "Eye movement analysis"); reported in the Supplementary Information:
#   gaze cascade (Shimojo et al., 2003), last fixation, first fixation.
# Chosen-candidate gaze uses WHOLE candidates: icon, life expectancy, responsibility and the check box above the candidate (which carries
# the yellow tick of a preselected candidate), i.e. the areas left_N/L/P/C and right_N/L/P/C of the dwell table.
# "Last" and "first" are the very last and very first dwell of a trial (lookLeftLast, lookLeftFirst; dwells end at the response).
#
# Usage: Rscript pv1_gaze_prereg.R <stage_dir> <dwell_csv> <out_dir> <fig_dir> <cache_dir> <seed>
# Writes <out_dir>/stats_gaze.csv (ids 6.G*), <out_dir>/gaze_cascade_curves.csv, <out_dir>/gaze_last_fixation_curves.csv and
# figures figS32_gaze_cascade and figS33_last_fixation in <fig_dir>.

suppressPackageStartupMessages({library(lme4); library(ggplot2)})
args <- commandArgs(trailingOnly = TRUE)
stage_dir <- args[1]; dwell_csv <- normalizePath(args[2]); out_dir <- args[3]; fig_dir <- args[4]; cache_dir <- args[5]; seed <- as.integer(args[6])
set.seed(seed)
rows <- list()
add <- function(id, label, value, src = "RECONSTRUCTED", isP = 0, upper = 0, extra = "") {
  rows[[length(rows) + 1]] <<- data.frame(id = id, label = label, value = value, src = src, isP = isP, upper = upper, extra = extra)
}
cached <- function(file, expr) {
  f <- file.path(cache_dir, file)
  if (file.exists(f)) { cat("CACHE reused:", f, "\n"); return(readRDS(f)) }
  t0 <- Sys.time(); m <- eval(expr); saveRDS(m, f); cat("CACHE written:", f, "(", format(Sys.time() - t0), ")\n"); m
}
ctl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5), calc.derivs = FALSE)

tr <- read.csv(file.path(stage_dir, "data_LR.csv")); dw <- read.csv(dwell_csv)
tr <- tr[!is.na(tr$lookLeftLast), ]
dw$left <- as.numeric(startsWith(dw$AOI, "left"))
nS <- length(unique(tr$SubjectNumber))
add("6.G01", "Pre-registered gaze analyses: trials", nrow(tr), "DATA")
add("6.G02", "Pre-registered gaze analyses: participants", nS, "DATA")

# ---- Relative subjective value of each trial: each participant's own logistic fit of choosing left on the attribute differences
# (higher = better in both conditions); difficulty = |linear predictor|, hard = at or below the participant's median
tr$sv <- NA_real_
for (s in unique(tr$SubjectNumber)) {
  k <- tr$SubjectNumber == s
  f <- suppressWarnings(glm(choseL ~ lifeLR + probLR, data = tr[k, ], family = binomial))
  tr$sv[k] <- as.numeric(predict(f, type = "link"))
}
tr$hard <- ave(abs(tr$sv), tr$SubjectNumber, FUN = function(x) as.numeric(x <= median(x)))
tr$presel <- ifelse(tr$preSelectLR == 0, "Normal", "Preselected")

# ---- Gaze series: for every trial the candidate the gaze is on at the centre of each bin (1 = chosen, 0 = other, NA = outside every area).
# Vectorised: trials are placed on one time axis, 1000 s apart.
tr$ti <- seq_len(nrow(tr)); key <- paste(tr$SubjectNumber, tr$overall_trial_number)
dw$ti <- tr$ti[match(paste(dw$SubjectNumber, dw$overall_trial_number), key)]
dw <- dw[!is.na(dw$ti), ]; dw <- dw[order(dw$ti, dw$dwellStart), ]
gs <- dw$dwellStart + 1000 * dw$ti; ge <- dw$dwellEnd + 1000 * dw$ti
nb <- 100; w <- 2.5 / nb; jj <- seq_len(nb)
series <- function(centres) {                      # centres: trials x bins matrix of times (s)
  cg <- centres + 1000 * tr$ti
  j <- findInterval(as.vector(cg), gs)
  ok <- j > 0; ok[ok] <- as.vector(cg)[ok] <= ge[j[ok]]
  left <- rep(NA_real_, length(ok)); left[ok] <- dw$left[j[ok]]
  matrix(ifelse(is.na(left), NA, as.numeric(left == rep(tr$choseL, nb))), nrow(tr), nb)
}
G <- list(resp = series(outer(tr$RT, rep(1, nb)) - 2.5 + w * (col(matrix(0, nrow(tr), nb)) - 0.5)),     # last 2.5 s before the response, 25 ms bins
          norm = series(outer(tr$RT, (jj - 0.5) / nb)),                                                  # trial normalised to 100 bins
          stim = series(outer(rep(1, nrow(tr)), w * (jj - 0.5))))                                        # first 2.5 s of the trial
x <- list(resp = -2.5 + w * (jj - 0.5), norm = (jj - 0.5) / nb, stim = w * (jj - 0.5))
part_curve <- function(M, sel) {
  S <- tr$SubjectNumber[sel]; Ms <- M[sel, , drop = FALSE]
  t(sapply(split(seq_along(S), S), function(ix) colMeans(Ms[ix, , drop = FALSE], na.rm = TRUE)))
}
summ <- function(P, xx, lab) data.frame(x = xx, mean = colMeans(P, na.rm = TRUE), se = apply(P, 2, sd, na.rm = TRUE) / sqrt(colSums(!is.na(P))), n = colSums(!is.na(P)), group = lab)
groups <- list(All = rep(TRUE, nrow(tr)), Blame = tr$Condition == "blame", Praise = tr$Condition == "praise",
               Easy = tr$hard == 0, Hard = tr$hard == 1,
               "Chosen Preselected" = tr$presel == "Preselected" & ((tr$preSelectLR == 1) == (tr$choseL == 1)),
               "Chosen New" = tr$presel == "Preselected" & ((tr$preSelectLR == 1) != (tr$choseL == 1)))
curves <- list(); PC <- list()
for (a in names(G)) for (g in names(groups)) {
  if (a != "resp" && !(g %in% c("All", "Blame", "Praise"))) next
  P <- part_curve(G[[a]], groups[[g]]); PC[[paste(a, g)]] <- P; curves[[paste(a, g)]] <- cbind(align = a, summ(P, x[[a]], g))
}
cv <- do.call(rbind, curves); write.csv(cv, file.path(out_dir, "gaze_cascade_curves.csv"), row.names = FALSE)
win <- function(P, xx, lo, hi) rowMeans(P[, xx > lo & xx <= hi, drop = FALSE], na.rm = TRUE)
tdf <- function(t) unname(t$parameter)

# ---- 1. Gaze cascade
Pa <- PC[["resp All"]]; late <- win(Pa, x$resp, -0.5, 0); early <- win(Pa, x$resp, -2.5, -2.0)
t1 <- t.test(late, mu = 0.5); t2 <- t.test(late, early, paired = TRUE)
ex <- sprintf("response-aligned, whole-candidate gaze; participant means; N = %d participants", nrow(Pa))
add("6.G10", "Gaze cascade: likelihood of gaze on the chosen candidate in the last 0.5 s before the response", mean(late), extra = ex)
add("6.G11", "Gaze cascade: likelihood of gaze on the chosen candidate, 2.5 to 2.0 s before the response", mean(early))
add("6.G12", "Gaze cascade: last 0.5 s against 0.5, t", unname(t1$statistic), extra = sprintf("df = %g", tdf(t1)))
add("6.G12p", "Gaze cascade: last 0.5 s against 0.5, P", t1$p.value, isP = 1)
add("6.G13", "Gaze cascade: last 0.5 s minus 2.5 to 2.0 s earlier", mean(late - early))
add("6.G14", "Gaze cascade: last 0.5 s minus earlier window, paired t", unname(t2$statistic), extra = sprintf("df = %g", tdf(t2)))
add("6.G14p", "Gaze cascade: last 0.5 s minus earlier window, paired P", t2$p.value, isP = 1)
cs <- function(g) { P <- PC[[paste("resp", g)]]; list(late = win(P, x$resp, -0.5, 0), early = win(P, x$resp, -2.5, -2.0)) }
b <- cs("Blame"); p <- cs("Praise")
add("6.G15", "Gaze cascade, blameworthy: likelihood in the last 0.5 s", mean(b$late)); add("6.G16", "Gaze cascade, praiseworthy: likelihood in the last 0.5 s", mean(p$late))
add("6.G17", "Gaze cascade, blameworthy: last 0.5 s minus earlier window", mean(b$late - b$early)); add("6.G18", "Gaze cascade, praiseworthy: last 0.5 s minus earlier window", mean(p$late - p$early))
tt <- t.test(b$late - b$early, p$late - p$early)
add("6.G19", "Gaze cascade size, blameworthy minus praiseworthy: Welch t", unname(tt$statistic), extra = sprintf("df = %.1f", tdf(tt)))
add("6.G19p", "Gaze cascade size, blameworthy minus praiseworthy: P", tt$p.value, isP = 1)
pe <- PC[["resp Easy"]]; ph <- PC[["resp Hard"]]; cm <- intersect(rownames(pe), rownames(ph))
de <- (win(pe, x$resp, -0.5, 0) - win(pe, x$resp, -2.5, -2.0))[cm]; dh <- (win(ph, x$resp, -0.5, 0) - win(ph, x$resp, -2.5, -2.0))[cm]
tt <- t.test(dh, de, paired = TRUE)
add("6.G20", "Gaze cascade size, hard minus easy trials", mean(dh - de, na.rm = TRUE), extra = sprintf("hard %.3f, easy %.3f; difficulty = |relative value| above/below each participant's median", mean(dh, na.rm = TRUE), mean(de, na.rm = TRUE)))
add("6.G20t", "Gaze cascade size, hard minus easy trials: paired t", unname(tt$statistic), extra = sprintf("df = %g", tdf(tt)))
add("6.G20p", "Gaze cascade size, hard minus easy trials: P", tt$p.value, isP = 1)
pn <- PC[["resp Chosen Preselected"]]; pw <- PC[["resp Chosen New"]]; cm <- intersect(rownames(pn), rownames(pw))
a1 <- win(pn, x$resp, -0.5, 0)[cm]; a2 <- win(pw, x$resp, -0.5, 0)[cm]; tt <- t.test(a1, a2, paired = TRUE)
add("6.G21", "Gaze cascade, preselected trials, last 0.5 s: likelihood when the chosen candidate was the preselected one", mean(a1))
add("6.G21b", "Gaze cascade, preselected trials, last 0.5 s: likelihood when the chosen candidate was the new one", mean(a2))
add("6.G21p", "Gaze cascade, preselected trials: chosen preselected vs chosen new, paired P", tt$p.value, isP = 1, extra = sprintf("t(%g) = %.2f", tdf(tt), tt$statistic))
Ps <- PC[["stim All"]]
add("6.G22", "Gaze cascade control, aligned to the start of the trial: likelihood 0 to 0.5 s", mean(win(Ps, x$stim, 0, 0.5)))
add("6.G23", "Gaze cascade control, aligned to the start of the trial: likelihood 2.0 to 2.5 s", mean(win(Ps, x$stim, 2.0, 2.5)))

# ---- 2. Last fixation
tr$lastOnChosen <- as.numeric(tr$lookLeftLast == tr$choseL)
pp <- aggregate(lastOnChosen ~ SubjectNumber + Condition, tr, mean); t1 <- t.test(pp$lastOnChosen, mu = 0.5)
add("6.G30", "Last fixation: share of trials whose last dwell is on the chosen candidate (%)", 100 * mean(tr$lastOnChosen), "DATA")
add("6.G31", "Last fixation: participant mean share on the chosen candidate", mean(pp$lastOnChosen), extra = sprintf("SD = %.3f", sd(pp$lastOnChosen)))
add("6.G32", "Last fixation: share on the chosen candidate against 0.5, t", unname(t1$statistic), extra = sprintf("df = %g", tdf(t1)))
add("6.G32p", "Last fixation: share on the chosen candidate against 0.5, P", t1$p.value, isP = 1)
add("6.G33", "Last fixation, blameworthy: share on the chosen candidate", mean(pp$lastOnChosen[pp$Condition == "blame"]))
add("6.G34", "Last fixation, praiseworthy: share on the chosen candidate", mean(pp$lastOnChosen[pp$Condition == "praise"]))
tt <- t.test(lastOnChosen ~ Condition, pp); add("6.G35", "Last fixation, blameworthy vs praiseworthy: Welch P", tt$p.value, isP = 1, extra = sprintf("t(%.1f) = %.2f", tdf(tt), tt$statistic))
tr$lastLeft <- tr$lookLeftLast - 0.5; tr$firstLeft <- tr$lookLeftFirst - 0.5
tr$cond <- ifelse(tr$Condition == "blame", -0.5, 0.5); tr$isPre <- as.numeric(tr$preSelectLR != 0) - mean(tr$preSelectLR != 0)
re <- "(1 + lifeLR + probLR + preSelectLR | SubjectNumber)"
fit <- function(file, rhs) cached(file, bquote(suppressWarnings(glmer(as.formula(paste("choseL ~", .(rhs), "+", .(re))), tr, family = binomial, control = ctl, nAGQ = 0))))
m0 <- fit("glmer_gaze_base.rds", "lifeLR + probLR + preSelectLR")
m1 <- fit("glmer_gaze_last.rds", "lifeLR + probLR + preSelectLR + lastLeft")
m2 <- fit("glmer_gaze_last_int.rds", "lifeLR + probLR + preSelectLR + lastLeft * cond + lastLeft * isPre")
m3 <- fit("glmer_gaze_first.rds", "lifeLR + probLR + preSelectLR + firstLeft")
cf <- coef(summary(m1)); ex <- sprintf("N = %d trials; main regression (random intercept and slopes by participant) plus the side of the last dwell (+0.5 left, -0.5 right)", nobs(m1))
add("6.G36", "Last fixation: choice regression, last dwell on the left, beta", cf["lastLeft", 1], extra = ex)
add("6.G36s", "Last fixation: choice regression, last dwell on the left, SE", cf["lastLeft", 2])
add("6.G36p", "Last fixation: choice regression, last dwell on the left, P", cf["lastLeft", 4], isP = 1, extra = sprintf("z = %.2f", cf["lastLeft", 3]))
add("6.G37", "Last fixation: odds ratio for choosing the left candidate, last dwell left vs right", exp(cf["lastLeft", 1]))
add("6.G38", "Last fixation: AIC of the main regression", AIC(m0)); add("6.G39", "Last fixation: AIC with the last-dwell term", AIC(m1))
add("6.G39y", "Last fixation: last-dwell coefficient in years of life expectancy", cf["lastLeft", 1] / cf["lifeLR", 1], extra = "beta_last / beta_life")
c2 <- coef(summary(m2))
add("6.G40", "Last fixation x condition (praiseworthy minus blameworthy): beta", c2["lastLeft:cond", 1], extra = "condition coded -0.5 blameworthy, +0.5 praiseworthy")
add("6.G40p", "Last fixation x condition: P", c2["lastLeft:cond", 4], isP = 1)
add("6.G41", "Last fixation x preselected trial: beta", c2["lastLeft:isPre", 1]); add("6.G41p", "Last fixation x preselected trial: P", c2["lastLeft:isPre", 4], isP = 1)
tr$bin <- ave(tr$sv, tr$SubjectNumber, FUN = function(v) as.integer(cut(v, quantile(v, 0:10 / 10), include.lowest = TRUE)))
cur <- aggregate(choseL ~ SubjectNumber + bin + lastLeft + presel, tr, mean); cur <- aggregate(choseL ~ bin + lastLeft + presel, cur, mean)
cur$Last <- ifelse(cur$lastLeft > 0, "Last Dwell on Left", "Last Dwell on Right")
write.csv(cur, file.path(out_dir, "gaze_last_fixation_curves.csv"), row.names = FALSE)

# ---- 3. First fixation
pf <- aggregate(lookLeftFirst ~ SubjectNumber + Condition, tr, mean); t1 <- t.test(pf$lookLeftFirst, mu = 0.5)
add("6.G50", "First fixation: share of trials whose first dwell is on the left candidate (%)", 100 * mean(tr$lookLeftFirst), "DATA")
add("6.G51", "First fixation: participant mean share on the left candidate", mean(pf$lookLeftFirst), extra = sprintf("SD = %.3f", sd(pf$lookLeftFirst)))
add("6.G52", "First fixation: share on the left candidate against 0.5, t", unname(t1$statistic), extra = sprintf("df = %g", tdf(t1)))
add("6.G52p", "First fixation: share on the left candidate against 0.5, P", t1$p.value, isP = 1)
add("6.G53", "First fixation: participants with more than half of first dwells on the left", sum(pf$lookLeftFirst > 0.5), "DATA", extra = sprintf("of %d", nrow(pf)))
add("6.G54", "First fixation, blameworthy: share on the left candidate", mean(pf$lookLeftFirst[pf$Condition == "blame"]))
add("6.G55", "First fixation, praiseworthy: share on the left candidate", mean(pf$lookLeftFirst[pf$Condition == "praise"]))
tt <- t.test(lookLeftFirst ~ Condition, pf); add("6.G55p", "First fixation, blameworthy vs praiseworthy: Welch P", tt$p.value, isP = 1, extra = sprintf("t(%.1f) = %.2f", tdf(tt), tt$statistic))
tr$firstOnChosen <- as.numeric(tr$lookLeftFirst == tr$choseL); pc <- aggregate(firstOnChosen ~ SubjectNumber, tr, mean); t2 <- t.test(pc$firstOnChosen, mu = 0.5)
add("6.G56", "First fixation: share of trials whose first dwell is on the chosen candidate (%)", 100 * mean(tr$firstOnChosen), "DATA")
add("6.G56p", "First fixation: share on the chosen candidate against 0.5, P", t2$p.value, isP = 1, extra = sprintf("t(%g) = %.2f", tdf(t2), t2$statistic))
c3 <- coef(summary(m3))
add("6.G57", "First fixation: choice regression, first dwell on the left, beta", c3["firstLeft", 1], extra = "main regression plus the side of the first dwell (+0.5 left, -0.5 right)")
add("6.G57p", "First fixation: choice regression, first dwell on the left, P", c3["firstLeft", 4], isP = 1, extra = sprintf("z = %.2f", c3["firstLeft", 3]))
add("6.G57o", "First fixation: odds ratio for choosing the left candidate, first dwell left vs right", exp(c3["firstLeft", 1]))
ps <- tr[tr$preSelectLR != 0, ]; ps$firstOnPre <- as.numeric((ps$preSelectLR == 1) == (ps$lookLeftFirst == 1))
pq <- aggregate(firstOnPre ~ SubjectNumber, ps, mean); t5 <- t.test(pq$firstOnPre, mu = 0.5)
add("6.G58", "First fixation, preselected trials: share of first dwells on the preselected candidate", mean(pq$firstOnPre))
add("6.G58p", "First fixation, preselected trials: share on the preselected candidate against 0.5, P", t5$p.value, isP = 1, extra = sprintf("t(%g) = %.2f", tdf(t5), t5$statistic))

out <- do.call(rbind, rows); write.csv(out, file.path(out_dir, "stats_gaze.csv"), row.names = FALSE)

# ---- Figures (labels in title case; green = blameworthy, orange = praiseworthy)
th <- theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank())
cb <- c(Blame = "#1B9E77", Praise = "#D95F02")
ribbon <- function(d, cols, xl) ggplot(d, aes(x, mean, colour = group, fill = group)) + geom_hline(yintercept = 0.5, linetype = 3) +
  geom_ribbon(aes(ymin = mean - se, ymax = mean + se), alpha = 0.2, colour = NA) + geom_line() + scale_colour_manual(values = cols) + scale_fill_manual(values = cols) +
  labs(x = xl, y = "Likelihood of Gaze on Chosen Candidate", colour = NULL, fill = NULL) + coord_cartesian(ylim = c(0.35, 0.9)) + th
p1 <- ribbon(cv[cv$align == "resp" & cv$group %in% c("Blame", "Praise") & cv$n >= 20, ], cb, "Time Relative to Response (s)")
p2 <- ribbon(cv[cv$align == "resp" & cv$group %in% c("Easy", "Hard") & cv$n >= 20, ], c(Easy = "#7570B3", Hard = "#E7298A"), "Time Relative to Response (s)")
p3 <- ribbon(cv[cv$align == "norm" & cv$group %in% c("Blame", "Praise"), ], cb, "Normalised Time in Trial")
p4 <- ggplot(cv[cv$align == "stim" & cv$group == "All", ], aes(x, mean)) + geom_hline(yintercept = 0.5, linetype = 3) + geom_ribbon(aes(ymin = mean - se, ymax = mean + se), alpha = 0.2) + geom_line() +
  labs(x = "Time Since Start of Trial (s)", y = "Likelihood of Gaze on Chosen Candidate") + coord_cartesian(ylim = c(0.35, 0.9)) + th
p5 <- ggplot(cur, aes(bin, choseL, colour = Last)) + geom_hline(yintercept = 0.5, linetype = 3) + geom_line() + geom_point() + facet_wrap(~presel) +
  scale_colour_manual(values = c("Last Dwell on Left" = "#1F78B4", "Last Dwell on Right" = "#E31A1C")) +
  labs(x = "Relative Value of the Left Candidate (Decile)", y = "Probability of Choosing the Left Candidate", colour = NULL) + scale_x_continuous(breaks = 1:10) + th + theme(legend.position = "bottom")
library(patchwork)
fig <- (p1 + p2) / (p3 + p4) + plot_annotation(tag_levels = "a")
ggsave(file.path(fig_dir, "figS32_gaze_cascade.png"), fig, width = 10, height = 8, dpi = 300); ggsave(file.path(fig_dir, "figS32_gaze_cascade.pdf"), fig, width = 10, height = 8)
ggsave(file.path(fig_dir, "figS33_last_fixation.png"), p5, width = 8, height = 4, dpi = 300); ggsave(file.path(fig_dir, "figS33_last_fixation.pdf"), p5, width = 8, height = 4)
cat("pv1_gaze_prereg.R done:", nrow(out), "statistics\n")
