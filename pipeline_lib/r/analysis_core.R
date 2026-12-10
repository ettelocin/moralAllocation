# ======================================================================
# analysis_core.R
# Choice and gaze figures, the per-participant logistic filter and the
# DDM parameter plots. Sourced by pipeline_lib/r/run_analysis.R, which stages
# the input CSVs into one folder and runs this script from there (file paths
# below are relative to that folder).
# ======================================================================
############################################################
##############  Load Packages and Functions  ###############
############################################################

library(tidyverse)
library(lme4)
library(lmtest)
library(lmerTest)
library(broom)
library(patchwork)
mean_se_stats <- ggplot2::mean_se

##############################################################*
# Assign Colors ###############################################
##############################################################*
static_null_col <- '#4DAF4A'
static_v_col <- '#377EB8'
static_z_col <- '#A65628'
static_full_col <- '#E6AB02'

addm_1theta_col <- '#D95F02'
addm_2theta_att_col <- '#365C8DFF'

praise_col <- '#1B9E77'
blame_col <- '#D95F02'


##########################################################################
############## Read in Choice Data #######################################
##########################################################################
choices_clean <- read.csv(file = 'data_LR.csv')

##########################################################################
############## Add Columns ###############################################
##########################################################################

choices_clean$default_trial <- choices_clean$leftPreSelect + choices_clean$rightPreSelect

choices_clean$choseDefault <- case_when(choices_clean$preSelectLR==1 & choices_clean$choseL==1 ~ 1,
                                        choices_clean$preSelectLR==-1 & choices_clean$choseL==0 ~ 1,
                                        choices_clean$preSelectLR==1 & choices_clean$choseL==0 ~ 0,
                                        choices_clean$preSelectLR==-1 & choices_clean$choseL==1 ~ 0) # non default trials are NA

choices_clean$lookDefaultFirst <- case_when(choices_clean$preSelectLR==1 & choices_clean$lookLeftFirst==1 ~ 1,
                                            choices_clean$preSelectLR==-1 & choices_clean$lookLeftFirst==0 ~ 1,
                                            choices_clean$preSelectLR==1 & choices_clean$lookLeftFirst==0 ~ 0,
                                            choices_clean$preSelectLR==-1 & choices_clean$lookLeftFirst==1 ~ 0) # non default trials are NA

choices_clean$gazeDefault <- case_when(choices_clean$preSelectLR==1 ~ choices_clean$gazeLeft, 
                                       choices_clean$preSelectLR==-1 ~choices_clean$gazeRight)

choices_clean$gazeNonDefault <- case_when(choices_clean$preSelectLR==-1 ~ choices_clean$gazeLeft, 
                                          choices_clean$preSelectLR==1 ~choices_clean$gazeRight)

choices_clean$defaultGazeAdvantage <- choices_clean$gazeDefault - choices_clean$gazeNonDefault

choices_clean$gazeDefaultProp <- choices_clean$gazeDefault/(choices_clean$gazeDefault + choices_clean$gazeNonDefault)
choices_clean$gazeDefaultProp_shifted <- choices_clean$gazeDefaultProp - 0.5

choices_clean$gazeDefaultPropRT <- choices_clean$gazeDefault/choices_clean$RT


choices_clean$lifeLR_default <-case_when(choices_clean$preSelectLR==1 ~ choices_clean$lifeLR, 
                                         choices_clean$preSelectLR==-1 ~ -choices_clean$lifeLR)

choices_clean$probLR_default <-case_when(choices_clean$preSelectLR==1 ~ choices_clean$probLR, 
                                         choices_clean$preSelectLR==-1 ~ -choices_clean$probLR)


choices_clean$choseHigherProp <- case_when((choices_clean$probL>choices_clean$probR) & (choices_clean$choseL==1) ~ 1,
                                           (choices_clean$probL>choices_clean$probR) & (choices_clean$choseL==0) ~ 0,
                                           (choices_clean$probL<choices_clean$probR) & (choices_clean$choseL==1) ~ 0,
                                           (choices_clean$probL<choices_clean$probR) & (choices_clean$choseL==0) ~ 1) #equal prop trials are NA

choices_clean$choseHigherLife <- case_when((choices_clean$lifeL>choices_clean$lifeR) & (choices_clean$choseL==1) ~ 1,
                                           (choices_clean$lifeL>choices_clean$lifeR) & (choices_clean$choseL==0) ~ 0,
                                           (choices_clean$lifeL<choices_clean$lifeR) & (choices_clean$choseL==1) ~ 0,
                                           (choices_clean$lifeL<choices_clean$lifeR) & (choices_clean$choseL==0) ~ 1) #equal life trials are NA


choices_clean$RT_log <- log(choices_clean$RT)

conditions_table <- choices_clean %>% select(SubjectNumber, Condition) %>% distinct()




##########################################################################
############## Figure 2 ##################################################
##########################################################################

choices_clean$probLR_bin <- case_when(choices_clean$probLR < -75 ~ "<-75",
                                      choices_clean$probLR >= -75 & choices_clean$probLR < -55 ~ "-65",
                                      choices_clean$probLR >= -55 & choices_clean$probLR < -35 ~ "-45",
                                      choices_clean$probLR >= -35 & choices_clean$probLR < -25 ~ "-30",
                                      choices_clean$probLR >= -25 & choices_clean$probLR < -15 ~ "-20",
                                      choices_clean$probLR >= -15 & choices_clean$probLR < -5 ~ "-10",
                                      choices_clean$probLR >= -5 & choices_clean$probLR <= 5 ~ " 0",
                                      choices_clean$probLR > 5 & choices_clean$probLR <= 15 ~ "10 ",
                                      choices_clean$probLR > 15 & choices_clean$probLR <= 25 ~ "20 ",
                                      choices_clean$probLR > 25 & choices_clean$probLR <= 35 ~ "30 ",
                                      choices_clean$probLR > 35 & choices_clean$probLR <= 55 ~ "45 ",
                                      choices_clean$probLR > 55 & choices_clean$probLR <= 75 ~ "65 ",
                                      choices_clean$probLR > 75 ~ ">75 "
)

choices_clean$probLR_bin <- factor(choices_clean$probLR_bin,
                                   levels=c("<-75",
                                            "-65",
                                            "-45",
                                            "-30",
                                            "-20",
                                            "-10",
                                            " 0",
                                            "10 ",
                                            "20 ",
                                            "30 ",
                                            "45 ",
                                            "65 ",
                                            ">75 "
                                   ))


#prop
choices_clean_curve_table_prob <- choices_clean %>% 
  group_by(SubjectNumber, probLR_bin, Condition) %>%
  summarize(pLeft = sum(choseL)/n()) %>% 
  group_by(probLR_bin, Condition) %>%
  summarize(mpLeft = mean(pLeft),
            seLeft = sd(pLeft)/sqrt(n())) 

plot_prob <- ggplot(choices_clean_curve_table_prob, 
                    aes(x=probLR_bin, y=mpLeft, 
                        color = Condition, group = Condition))+
  geom_point(size = 2, position=position_dodge(width=.5))+
  geom_line(size = 1, position=position_dodge(width=.5))+
  xlab('Responsibility Difference (Left - Right) Bin')+ 
  ylab('P(Choose Left)')+
  geom_hline(aes(yintercept=0.5), linetype="dashed")+
  ylim(0,1)+ 
  labs(colour = "Condition")+
  geom_pointrange(aes(ymin = mpLeft - seLeft, ymax = mpLeft + seLeft, color = Condition),
                  position=position_dodge(width=.5))+
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        panel.background = element_blank(), 
        axis.line = element_line(colour = "black"), 
        legend.key = element_rect(fill = "white"),
        plot.title = element_text(hjust=0.5, size = 16),
        axis.title=element_text(size = 16),
        axis.text=element_text(size = 14),
        #axis.text.x=element_text(angle = 90, vjust = 0.5, hjust=1),
        legend.text=element_text(size=14),
        legend.title = element_text(size=14),
        legend.position = "none",
        strip.background =element_rect(fill="white"),
        strip.text = element_text(colour = 'black', size = 12)
  )+
  scale_color_brewer(palette = "Dark2", labels = c(blame = "Blame", praise = "Praise"))
plot_prob

choices_clean$lifeLR_bin <- case_when(choices_clean$lifeLR < -11 ~ "<-11",
                                      choices_clean$lifeLR >= -11 & choices_clean$lifeLR < -7 ~ "-9",
                                      choices_clean$lifeLR >= -7 & choices_clean$lifeLR < -5 ~ "-6",
                                      choices_clean$lifeLR >= -5 & choices_clean$lifeLR < -3 ~ "-4",
                                      choices_clean$lifeLR >= -3 & choices_clean$lifeLR < -1 ~ "-2",
                                      choices_clean$lifeLR >= -1 & choices_clean$lifeLR <= 1 ~ " 0",
                                      choices_clean$lifeLR > 1 & choices_clean$lifeLR <= 3 ~ "2 ",
                                      choices_clean$lifeLR > 3 & choices_clean$lifeLR <= 5 ~ "4 ",
                                      choices_clean$lifeLR > 5 & choices_clean$lifeLR <= 7 ~ "6 ",
                                      choices_clean$lifeLR > 7 & choices_clean$lifeLR <= 11 ~ "9 ",
                                      choices_clean$lifeLR > 11 ~ ">11 "
)

choices_clean$lifeLR_bin <- factor(choices_clean$lifeLR_bin,
                                   levels=c("<-11",
                                            "-9",
                                            "-6",
                                            "-4",
                                            "-2",
                                            " 0",
                                            "2 ",
                                            "4 ",
                                            "6 ",
                                            "9 ",
                                            ">11 "
                                   ))



choices_clean_curve_table_life <- choices_clean %>% 
  group_by(SubjectNumber, lifeLR_bin, Condition) %>%
  summarize(pLeft = sum(choseL)/n()) %>% 
  group_by(lifeLR_bin, Condition) %>%
  summarize(mpLeft = mean(pLeft),
            seLeft = sd(pLeft)/sqrt(n())) 

plot_life <- ggplot(choices_clean_curve_table_life, 
                    aes(x=lifeLR_bin, y=mpLeft, 
                        color = Condition, group = Condition))+
  geom_point(size = 2, position=position_dodge(width=.5))+
  geom_line(size = 1, position=position_dodge(width=.5))+
  xlab('Years of Benefit Difference (Left - Right) Bin')+ 
  ylab('P(Choose Left)')+
  geom_hline(aes(yintercept=0.5), linetype="dashed")+
  ylim(0,1)+ 
  labs(colour = "Condition")+
  geom_pointrange(aes(ymin = mpLeft - seLeft, ymax = mpLeft + seLeft, color = Condition),
                  position=position_dodge(width=.5))+
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        panel.background = element_blank(), 
        axis.line = element_line(colour = "black"), 
        legend.key = element_rect(fill = "white"),
        plot.title = element_text(hjust=0.5, size = 16),
        axis.title=element_text(size = 16),
        axis.text=element_text(size = 14),
        #axis.text.x=element_text(angle = 90, vjust = 0.5, hjust=1),
        legend.text=element_text(size=14),
        legend.title = element_text(size=14),
        legend.position = "none",
        strip.background =element_rect(fill="white"),
        strip.text = element_text(colour = 'black', size = 12)
  )+
  scale_color_brewer(palette = "Dark2", labels = c(blame = "Blame", praise = "Praise"))

plot_life+plot_prob


choices_clean_curve_table_preselect <- choices_clean %>% 
  drop_na(choseDefault) %>%
  group_by(SubjectNumber, Condition) %>%
  summarize(pDefault = sum(choseDefault)/n()) 

plot_hist_preselect <- ggplot(choices_clean_curve_table_preselect,
                              aes(x=pDefault,
                                  color = Condition, 
                                  fill = Condition,
                                  group = Condition))+
  geom_histogram(position="identity", alpha=0.75, bins = 20)+
  xlab('P(Choose Previously Selected)')+ 
  ylab('Number of Participants')+
  facet_grid(. ~ Condition)+
  #xlim(0,1)+
  geom_vline(aes(xintercept=0.5), linetype="dashed")+
  labs(colour = "Condition")+
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        panel.background = element_blank(), 
        axis.line = element_line(colour = "black"), 
        legend.key = element_rect(fill = "white"),
        plot.title = element_text(hjust=0.5, size = 16),
        axis.title=element_text(size = 16),
        axis.text=element_text(size = 14),
        axis.text.x=element_text(angle = 90, vjust = 0.5, hjust=1),
        legend.text=element_text(size=14),
        legend.title = element_text(size=14),
        #legend.position = "none",
        strip.background =element_rect(fill="white"),
        strip.text = element_blank(),
  )+
  scale_color_brewer(palette = "Dark2", labels = c(blame = "Blame", praise = "Praise"))+
  scale_fill_brewer(palette = "Dark2", labels = c(blame = "Blame", praise = "Praise"))+
  scale_x_continuous(
    labels = scales::label_number(accuracy = 0.01)
  )+
  coord_cartesian(xlim = c(0, 1))
plot_hist_preselect


##########################################################################
############## Figure 3 ##################################################
##########################################################################


choices_clean_curve_table_preselect <- choices_clean %>% 
  drop_na(gazeDefaultProp) %>%
  group_by(SubjectNumber, Condition) %>%
  summarize(pGazeDefault = sum(gazeDefaultProp)/n()) 

plot_hist_gaze_preselect <- ggplot(choices_clean_curve_table_preselect,
                                   aes(x=pGazeDefault,
                                       color = Condition, 
                                       fill = Condition,
                                       group = Condition))+
  geom_histogram(position="identity", alpha=0.75, bins = 20)+
  xlab('P(Gaze Previously Selected)')+ 
  ylab('Number of Participants')+
  facet_grid(. ~ Condition)+
  #xlim(0,1)+
  geom_vline(aes(xintercept=0.5), linetype="dashed")+
  labs(colour = "Condition")+
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        panel.background = element_blank(), 
        axis.line = element_line(colour = "black"), 
        legend.key = element_rect(fill = "white"),
        plot.title = element_text(hjust=0.5, size = 16),
        axis.title=element_text(size = 16),
        axis.text=element_text(size = 14),
        axis.text.x=element_text(angle = 90, vjust = 0.5, hjust=1),
        legend.text=element_text(size=14),
        legend.title = element_text(size=14),
        #legend.position = "none",
        strip.background =element_rect(fill="white"),
        strip.text = element_blank(),
  )+
  scale_color_brewer(palette = "Dark2", labels = c(blame = "Blame", praise = "Praise"))+
  scale_fill_brewer(palette = "Dark2", labels = c(blame = "Blame", praise = "Praise"))+
  scale_x_continuous(
    labels = scales::label_number(accuracy = 0.01)
  )+
  coord_cartesian(xlim = c(0, 1))
plot_hist_gaze_preselect

##########################################################################
############## Figure 4 ##################################################
##########################################################################

##########################################################################
############## Read in Parameter Estimates ###############################
##########################################################################

################ DDM #####################################################
static_null_params <- read_csv(file = "static_DDM_null_stan_param_ests.csv")
static_zonly_params <- read_csv(file = "static_DDM_zonly_stan_param_ests.csv")
static_vonly_params <- read_csv(file = "static_DDM_vonly_stan_param_ests.csv")
static_full_params <- read_csv(file = "static_DDM_full_stan_param_ests.csv")

################# aDDM #####################################################

addm_2theta_att_params <- read_csv(file = "addm_2theta_att_full_stan_param_ests.csv")

#get only subjects in good beta both

subVector <- sort(unique(choices_clean$SubjectNumber))
fit_table <- NULL
for(sn in 1:length(subVector)){
  m_sub <- glm(choseL ~ 1 + lifeLR + probLR, 
               family = binomial(link = "logit"),
               data=choices_clean[choices_clean$SubjectNumber==subVector[sn],])
  fit_sub <- tidy(m_sub)
  fit_sub_wide <- fit_sub %>% pivot_wider(names_from = "term", values_from = c("estimate","std.error","statistic","p.value"))
  fit_sub_wide$SubjectNumber <- subVector[sn]
  fit_table <- rbind(fit_table, fit_sub_wide)
}

fit_table_condition <- merge(fit_table, conditions_table, by = c("SubjectNumber"))


good_beta_both <- fit_table_condition[(fit_table_condition$p.value_lifeLR<0.2) & 
                                        (fit_table_condition$estimate_lifeLR>=0) & #drops down to 73
                                        (fit_table_condition$p.value_probLR<0.2) & 
                                        (fit_table_condition$estimate_probLR>=0) #drops down to 64
                                      ,]

good_beta_both <- fit_table_condition[(fit_table_condition$p.value_lifeLR<0.2) & 
                                        (fit_table_condition$p.value_probLR<0.2)
                                      ,]

good_beta_both_conditions <- good_beta_both %>% 
  group_by(Condition) %>% 
  summarize(n = n())

subjects_good_beta_both <- sort(unique(good_beta_both$SubjectNumber))
length(subjects_good_beta_both)

addm_2theta_att_params <- addm_2theta_att_params[addm_2theta_att_params$SubjectNumber %in% subjects_good_beta_both,]


addm_params <- addm_2theta_att_params

conditions <- choices_clean %>% select(SubjectNumber, Condition) %>% distinct()
addm_params <- merge(addm_params, conditions, by = c("SubjectNumber"))

#number of addm subjects
conditions_count_addm <- addm_params %>% select(SubjectNumber, Condition) %>% distinct() %>% group_by(Condition) %>% summarize(n = n())


addm_params$v_life_prob <- addm_params$v_life/addm_params$v_prob
addm_params$theta_life_prob <- addm_params$theta_life/addm_params$theta_prob
addm_params$theta_diff_life_prob <- addm_params$theta_life - addm_params$theta_prob


addm_params_long <- addm_params %>% 
  pivot_longer(
    cols = c(t, a, `z_beta[1]`, `z_beta[2]`, v0, v_life, v_prob, v_default, v_life_prob, theta_life, theta_prob, theta_life_prob, theta_diff_life_prob), 
    names_to = "parameter_name", 
    values_to = "estimate"
  )

addm_params_long <- addm_params_long %>% mutate(
  parameter_exp_symb = factor(parameter_name, 
                              levels = c("z_beta[1]", "z_beta[2]","v0", "v_life","v_prob","v_default","v_life_prob","theta_life","theta_prob","theta_life_prob", "theta_diff_life_prob", "a","t"),
                              labels = c(
                                expression("z" ~ beta[0]),
                                expression("z"~beta["default"]),
                                expression("v" ~ beta[0]),
                                expression("v"~beta["B"]),
                                expression("v"~beta["prob"]),
                                expression("v"~beta["default"]),
                                expression("v"~beta["B/prob"]),
                                expression(theta["B"]),
                                expression(theta["R"]),
                                expression(theta["B/R"]),
                                expression(theta["B - R"]),
                                expression("a"),
                                expression("t")
                              )
  )
)

addm_params_long <- addm_params_long %>% group_by(parameter_name, Condition) %>%
  mutate(mEstimate = mean(estimate))

addm_params_long$parameter_type <- str_extract(addm_params_long$parameter_name, "[^_]+")

addm_params_long_subset <- addm_params_long %>% 
filter(parameter_name %in% c("v_life", "v_prob", "theta_prob", "theta_life"))


addm_theta_long_subset <- addm_params_long %>% 
  filter(parameter_name %in% c("theta_prob", "theta_life"))


#lines with points overlain
addm_theta_plot <- ggplot(data=addm_theta_long_subset, aes(x=parameter_exp_symb, 
                                                           y=estimate, 
                                                           fill=Condition)) +
  #geom_histogram(color="black", bins = 50)+
  geom_violin(position = position_dodge(1), width=1)+
  facet_wrap(~parameter_exp_symb, nrow = 1, scales = "free", strip.position = "bottom", labeller = label_parsed)+
  #geom_vline(data = addm_theta_long_subset, aes(xintercept = mEstimate), col="darkred")+
  stat_summary(fun.data=mean_se_stats, position = position_dodge(1), geom = "pointrange", color = "black", size=0.1)+
  xlab("Parameter")+
  ylab("Parameter Estimate")+
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        panel.background = element_blank(), 
        axis.line = element_line(colour = "black"))+
  theme(
    axis.title.y=element_text(size = 16),
    axis.title.x=element_text(size = 16),
    axis.text.y=element_text(size = 14),
    #axis.ticks.y=element_blank(),
    axis.text.x=element_blank(),
    strip.background = element_blank(),
    strip.text.x = element_text(size = 16),
    strip.text.y = element_text(size = 16),
    strip.placement = "outside"
    #legend.position="none"
  )+
  scale_fill_brewer(palette = "Dark2", labels = c(blame = "Blame", praise = "Praise"))
addm_theta_plot

