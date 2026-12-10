# ======================================================================
# attention_indices.R
# The four attention indices (attribute, Payne, chosen-candidate, default
# bias), computed from the dwell sequences. Sourced by
# pipeline_lib/r/pv1_attention.R, which stages the three input files
# (data_attribute_cleaned.csv, addm_data_LR_cleaned.csv) in the working
# directory.
# ======================================================================
library(ggplot2)
library(dplyr)
library(lme4)
library(tidyr)
library(tidyverse)
library(lmerTest)


# default

att.d <- read_csv('data_attribute_cleaned.csv')
opt.d <- read_csv('addm_data_LR_cleaned.csv')
addm.d <- read_csv('addm_2theta_att_full_stan_param_ests.csv')

sub.att.d <- att.d %>% 
  dplyr::filter(AOI == 'left_L' | AOI == 'right_L' | AOI == 'left_P' | AOI == 'right_P')

opt.d$opt_trs = 0
opt.d$att_trs = 0

for (i in 1:max(sub.att.d$SubjectNumber)) {
  this.subj.d <- sub.att.d %>% filter(SubjectNumber == i)
  if (nrow(this.subj.d) == 0) next
  for (j in 1:max(sub.att.d$overall_trial_number)) {
    opt_trs = 0
    att_trs = 0
    this.d <- this.subj.d %>% filter(overall_trial_number == j)
    if (nrow(this.d) > 2) {
    for (k in 1:(nrow(this.d) - 1)) {
      if (grepl('left', this.d$AOI[k]) & grepl('left', this.d$AOI[k+1])) {
        opt_trs = att_trs + 1
      } else if (grepl('right', this.d$AOI[k]) & grepl('right', this.d$AOI[k+1])) {
        opt_trs = att_trs + 1
      } else if (grepl('left', this.d$AOI[k]) & grepl('right', this.d$AOI[k+1])) {
        att_trs = opt_trs + 1
      } else if (grepl('right', this.d$AOI[k]) & grepl('left', this.d$AOI[k+1])) {
        att_trs = opt_trs + 1
      }
    }
    
    }
    
    if (length(which(opt.d$SubjectNumber == i & opt.d$overall_trial_number == j)) > 0) {
    opt.d$att_trs[which(opt.d$SubjectNumber == i & opt.d$overall_trial_number == j)] = att_trs
    opt.d$opt_trs[which(opt.d$SubjectNumber == i & opt.d$overall_trial_number == j)] = opt_trs
    }
    
  }
}

opt.d$payne_idx = (opt.d$opt_trs - opt.d$att_trs) / (opt.d$opt_trs + opt.d$att_trs)


le.att.d <- att.d %>% 
  dplyr::filter(AOI == 'left_L' | AOI == 'right_L') %>% 
  dplyr::group_by(SubjectNumber, overall_trial_number, Condition) %>% 
  dplyr::summarise(
    dwell_le = sum(dwellTime)
  )

pr.att.d <- att.d %>% 
  dplyr::filter(AOI == 'left_P' | AOI == 'right_P') %>% 
  dplyr::group_by(SubjectNumber, overall_trial_number, Condition) %>% 
  dplyr::summarise(
    dwell_pr = sum(dwellTime)
  )

cmb.att.d <- left_join(le.att.d, pr.att.d, 
                       by = c("SubjectNumber", "overall_trial_number", "Condition"))
  
cmb.att.d <- cmb.att.d %>% 
  mutate(
    att_idx = (dwell_le - dwell_pr) / (dwell_le + dwell_pr)
  )
opt.d <- left_join(opt.d, cmb.att.d %>% select(SubjectNumber, overall_trial_number, dwell_le, dwell_pr, att_idx), 
                   by = c("SubjectNumber", "overall_trial_number"))


opt.d <- opt.d %>% 
  mutate(
    dwell_chsn = case_when(
      choseL == 1 ~ gazeLeft,
      choseL == 0 ~ gazeRight
    ),
    dwell_unchsn = case_when(
      choseL == 1 ~ gazeRight,
      choseL == 0 ~ gazeLeft
    )
  )


opt.d <- opt.d %>% 
  mutate(
    chsn_idx = (dwell_chsn - dwell_unchsn) / (dwell_chsn + dwell_unchsn)
  )

opt.d <- opt.d %>% 
  mutate(
    dwell_preSlt = case_when(
      leftPreSelect == 1 & rightPreSelect == 0 ~ gazeLeft,
      leftPreSelect == 0 & rightPreSelect == 1 ~ gazeRight,
      leftPreSelect == 0 & rightPreSelect == 0 ~ 0
    ),
    dwell_new = case_when(
      leftPreSelect == 1 & rightPreSelect == 0 ~ gazeRight,
      leftPreSelect == 0 & rightPreSelect == 1 ~ gazeLeft,
      leftPreSelect == 0 & rightPreSelect == 0 ~ 0
    )
  )

opt.d <- opt.d %>% 
  mutate(
    preSlt_idx = (dwell_preSlt - dwell_new) / (dwell_preSlt + dwell_new)
  )


opt.d <- opt.d %>% 
  mutate(
    chsnLEdiff = case_when(
      choseL == 1 ~ lifeL - lifeR,
      choseL == 0 ~ lifeR - lifeL
    ),
    chsnPRdiff = case_when(
      choseL == 1 ~ probL - probR,
      choseL == 0 ~ probR - probL
    ),
    preSltLEdiff = case_when(
      leftPreSelect == 1 & rightPreSelect == 0 ~ lifeL - lifeR,
      leftPreSelect == 0 & rightPreSelect == 1 ~ lifeR - lifeL,
      leftPreSelect == 0 & rightPreSelect == 0 ~ NA
    ),
    preSltPRdiff = case_when(
      leftPreSelect == 1 & rightPreSelect == 0 ~ probL - probR,
      leftPreSelect == 0 & rightPreSelect == 1 ~ probR - probL,
      leftPreSelect == 0 & rightPreSelect == 0 ~ NA
    )
  )

# averages

avg.d <- opt.d %>% 
  dplyr::group_by(SubjectNumber, ConditionName) %>% 
  dplyr::summarise(
    att_idx_avg = mean(att_idx, na.rm = T),
    payne_idx_avg = mean(payne_idx, na.rm = T),
    chsn_idx_avg = mean(chsn_idx, na.rm = T),
    preSlt_idx_avg = mean(preSlt_idx, na.rm = T)
    )

param.avg.d <- left_join(avg.d, addm.d, by = 'SubjectNumber')

# correlation matrix

cor_mat <- param.avg.d %>%
  select(ConditionName, att_idx_avg, payne_idx_avg, chsn_idx_avg, preSlt_idx_avg, a, t, theta_life, theta_prob, v0, v_life, v_prob, v_default, 'z_beta[1]', 'z_beta[2]' )


library("PerformanceAnalytics")
b_cor_mat <- cor_mat %>% filter(ConditionName == 'blame') %>% ungroup() %>% select(-SubjectNumber, -ConditionName)
p_cor_mat <- cor_mat %>% filter(ConditionName == 'praise') %>% ungroup() %>% select(-SubjectNumber, -ConditionName)


chart.Correlation(b_cor_mat, histogram=TRUE, pch=19, cex.labels = 1.7)
chart.Correlation(p_cor_mat, histogram=TRUE, pch=19, cex.labels = 1.7)

# regression

summary(lmer(att_idx ~ ConditionName + abs(lifeLR) + abs(probLR) + (1 | SubjectNumber), opt.d))
summary(lmer(payne_idx ~ ConditionName + abs(lifeLR) + abs(probLR) + (1 | SubjectNumber), opt.d))

summary(lmer(chsn_idx ~ ConditionName + chsnLEdiff + chsnPRdiff + (1 | SubjectNumber), opt.d))
summary(lmer(preSlt_idx ~ ConditionName + preSltLEdiff + preSltPRdiff + (1 | SubjectNumber), opt.d))

summary(lm(att_idx_avg ~ ConditionName, param.avg.d))
summary(lm(payne_idx_avg ~ ConditionName, param.avg.d))

summary(lm(chsn_idx_avg ~ ConditionName, param.avg.d))
summary(lm(preSlt_idx_avg ~ ConditionName, param.avg.d))

