# pv1_stats.R
# Mixed-model statistics. Each one is
# computed from the manuscript's description and is labelled RECONSTRUCTED or
# GUESS in the results file. Each choice is stated where it is made. The derived trial variables (choseDefault, lookDefaultFirst,
# gazeDefaultProp, gazeDefaultProp_shifted) are defined exactly as in the
# analysis_core.R, section 'Derived trial variables'.
#
# Usage: Rscript pv1_stats.R <stage_dir> <out_dir> <cache_dir> <choice_random_effects> <seed>
#   choice_random_effects: "slopes3" (life, responsibility, preselection),
#                          "slopes2" (life, responsibility) or "intercept"

suppressPackageStartupMessages({library(lme4); library(lmerTest)})
args <- commandArgs(trailingOnly = TRUE)
stage_dir <- args[1]; out_dir <- args[2]; cache_dir <- args[3]
choice_re <- args[4]; seed <- as.integer(args[5])
set.seed(seed)

d <- read.csv(file.path(stage_dir, "data_LR.csv"))
d$cond <- as.numeric(d$Condition == "praise")   # manuscript: 0 = blameworthy
nS <- length(unique(d$SubjectNumber))

rows <- list()
add <- function(id, label, value, src = "RECONSTRUCTED", isP = 0, upper = 0, extra = "") {
  rows[[length(rows) + 1]] <<- data.frame(id = id, label = label, value = value, src = src,
                                          isP = isP, upper = upper, extra = extra)
}
cached <- function(file, expr) {
  f <- file.path(cache_dir, file)
  if (file.exists(f)) { cat("CACHE reused:", f, "\n"); return(readRDS(f)) }
  t0 <- Sys.time(); m <- eval(expr)
  saveRDS(m, f); cat("CACHE written:", f, "(", format(Sys.time() - t0), ")\n"); m
}
ctl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5), calc.derivs = FALSE)

# ---------------------------------------------------------------- Section 1
# Basic full mixed-effects logistic regression: choice of the left candidate from the differences (left minus right) in
# life expectancy (years), responsibility (percentage points) and preselection status, pooled over the two framing
# conditions (ids 1.B*). The random-effects structure is chosen by <choice_random_effects>.
re_term <- switch(choice_re,
                  slopes3   = "(1 + lifeLR + probLR + preSelectLR | SubjectNumber)",
                  slopes2   = "(1 + lifeLR + probLR | SubjectNumber)",
                  intercept = "(1 | SubjectNumber)")
chk <- function(m, f) {                           # a cached fit is reused only if it has this formula and these data
  stopifnot(nobs(m) == nrow(d), identical(gsub("\\s+", " ", paste(deparse(formula(m)), collapse = " ")),
                                          gsub("\\s+", " ", paste(deparse(f), collapse = " "))))
  m
}
conv <- function(m) if (length(m@optinfo$conv$lme4$messages)) paste(m@optinfo$conv$lme4$messages, collapse = " | ") else "no convergence warnings"
term_rows <- function(cf, term, id_b, id_p, name, ex, src = "RECONSTRUCTED") {
  add(id_b, paste0("Choice regression: beta ", name), cf[term, 1], src, extra = ex)
  add(paste0(id_b, "se"), paste0("Choice regression: SE ", name), cf[term, 2], src)
  add(paste0(id_b, "z"), paste0("Choice regression: z ", name), cf[term, 3], src)
  add(id_p, paste0("Choice regression: P ", name), cf[term, 4], src, isP = 1)
}
f_basic <- as.formula(paste("choseL ~ lifeLR + probLR + preSelectLR +", re_term))
mBasic <- chk(cached(sprintf("glmer_choice_basic_%s.rds", choice_re),
                     quote(glmer(f_basic, d, family = binomial, control = ctl, nAGQ = 0))), f_basic)
cBasic <- coef(summary(mBasic))
exBasic <- sprintf("N = %d trials, %d participants; random effects %s; no condition terms; %s", nobs(mBasic), nS, re_term, conv(mBasic))
term_rows(cBasic, "(Intercept)", "1.B0", "1.B0p", "intercept [basic, no condition terms]", exBasic)
term_rows(cBasic, "lifeLR", "1.B1", "1.B2", "life expectancy difference [basic, no condition terms]", "per year")
term_rows(cBasic, "probLR", "1.B3", "1.B4", "responsibility difference [basic, no condition terms]", "per percentage point")
term_rows(cBasic, "preSelectLR", "1.B5", "1.B6", "preselection [basic, no condition terms]", "")
add("1.B7", "Odds ratio for choosing the preselected candidate [basic, no condition terms]", exp(cBasic["preSelectLR", 1]), extra = "exp(beta_preselection)")
add("1.B8", "AIC [basic, no condition terms]", AIC(mBasic))

# ---------------------------------------------------------------- Section 4
dd <- d[d$preSelectLR != 0, ]
dd$choseDefault     <- as.numeric((dd$preSelectLR == 1) == (dd$choseL == 1))
dd$lookDefaultFirst <- as.numeric((dd$preSelectLR == 1) == (dd$lookLeftFirst == 1))
dd$gazeDefault      <- ifelse(dd$preSelectLR == 1, dd$gazeLeft, dd$gazeRight)
dd$gazeNonDefault   <- ifelse(dd$preSelectLR == 1, dd$gazeRight, dd$gazeLeft)
dd$gazeDefaultProp  <- dd$gazeDefault / (dd$gazeDefault + dd$gazeNonDefault)
dd$gazeDefaultProp_shifted <- dd$gazeDefaultProp - 0.5
exD <- sprintf("N = %d preselection trials, %d participants", nrow(dd), length(unique(dd$SubjectNumber)))

# Gaze proportion on the preselected candidate against 0.5, and by condition
mG <- lmer(gazeDefaultProp_shifted ~ cond + (1 | SubjectNumber), dd)
cG <- coef(summary(mG))
add("4.01", "Gaze proportion on preselected candidate minus 0.5: beta (intercept)", cG[1, "Estimate"],
    extra = paste0(exD, "; lmer, random intercept"))
add("4.01se", "Gaze proportion on preselected candidate minus 0.5: SE", cG[1, "Std. Error"])
add("4.01t", "Gaze proportion on preselected candidate minus 0.5: t", cG[1, "t value"],
    extra = sprintf("Satterthwaite df = %.1f", cG[1, "df"]))
add("4.02", "Gaze proportion on preselected candidate minus 0.5: P", cG[1, "Pr(>|t|)"], isP = 1, upper = 1)   # reported as P < 0.001
add("4.03", "Gaze proportion on preselected candidate by condition: beta", cG[2, "Estimate"])
add("4.03se", "Gaze proportion on preselected candidate by condition: SE", cG[2, "Std. Error"])
add("4.03t", "Gaze proportion on preselected candidate by condition: t", cG[2, "t value"],
    extra = sprintf("Satterthwaite df = %.1f", cG[2, "df"]))
add("4.04", "Gaze proportion on preselected candidate by condition: P", cG[2, "Pr(>|t|)"], isP = 1)

# Choice of the preselected candidate from gaze proportion
mC <- cached("glmer_chosedefault_gaze.rds",
             quote(glmer(choseDefault ~ gazeDefaultProp + (1 + gazeDefaultProp | SubjectNumber),
                         dd, family = binomial, control = ctl)))
cC <- coef(summary(mC))
add("4.05", "Choice of preselected candidate from gaze proportion: beta", cC[2, 1],
    extra = paste0(exD, "; glmer, random intercept and slope"))
add("4.05se", "Choice of preselected candidate from gaze proportion: SE", cC[2, 2])
add("4.05z", "Choice of preselected candidate from gaze proportion: z", cC[2, 3])
add("4.06", "Choice of preselected candidate from gaze proportion: P", cC[2, 4], isP = 1, upper = 1)   # reported as P < 0.001

# First-look probability by participant, and its relation to the full static
# DDM's preselection parameters, controlling for condition. The manuscript
# does not say which model's parameters, which variable is the outcome, or
# whether the two parameters enter together. This version: one linear model
# per parameter, first-look probability as outcome, all participants.
fl <- aggregate(cbind(pFirst = lookDefaultFirst, cond = cond) ~ SubjectNumber, dd, mean)
add("4.28", "First-look probability on preselected candidate: mean across participants", mean(fl$pFirst),
    extra = sprintf("N = %d", nrow(fl)))
add("4.29", "First-look probability on preselected candidate: SD across participants", sd(fl$pFirst))
sf <- read.csv(file.path(stage_dir, "static_DDM_full_stan_param_ests.csv"), check.names = FALSE)
P <- merge(sf, fl)
P$z_default <- P[["z_beta[2]"]]; P$v_default <- P[["v_beta[4]"]]
if (nrow(P) > 5) {
  mz <- coef(summary(lm(pFirst ~ z_default + cond, P)))
  mv <- coef(summary(lm(pFirst ~ v_default + cond, P)))
  exF <- sprintf("N = %d, residual df = %d; lm(first-look probability ~ parameter + condition), full static DDM",
                 nrow(P), nrow(P) - 3)
  add("4.30", "First-look probability and starting point: beta", mz[2, 1], "GUESS", extra = exF)
  add("4.30t", "First-look probability and starting point: t", mz[2, 3], "GUESS")
  add("4.31", "First-look probability and starting point: P", mz[2, 4], "GUESS", isP = 1)
  add("4.32", "First-look probability and drift rate: beta", mv[2, 1], "GUESS", extra = exF)
  add("4.32t", "First-look probability and drift rate: t", mv[2, 3], "GUESS")
  add("4.33", "First-look probability and drift rate: P", mv[2, 4], "GUESS", isP = 1)
}

out <- do.call(rbind, rows)
write.csv(out, file.path(out_dir, "stats_r.csv"), row.names = FALSE)
cat("pv1_stats.R done:", nrow(out), "statistics\n")
