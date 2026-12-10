# run_analysis.R
# Driver for analysis_core.R.
#
# It does not compute anything itself. It runs analysis_core.R from a staging
# folder that holds the input CSVs side by side (the script expects them in
# its working directory), then saves the plot objects and tables the script
# created so that MATLAB can read them.
#
# Usage: Rscript run_analysis.R <core_script> <stage_dir> <fig_dir> <out_dir>

args <- commandArgs(trailingOnly = TRUE)
core_script <- normalizePath(args[1])
stage_dir     <- normalizePath(args[2])
fig_dir       <- normalizePath(args[3])
out_dir       <- normalizePath(args[4])

setwd(stage_dir)
pdf(NULL)   # the core script prints plots; keep them off disk
suppressMessages(suppressWarnings(source(core_script, echo = FALSE)))
invisible(dev.off())

save_fig <- function(p, name, w, h) {
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), p, width = w, height = h)
  ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  cat("saved figure", name, "\n")
}

# Fig. 1 (manuscript numbering): panel a (choice of the preselected candidate) and panel b (gaze on the preselected candidate).
# Panel a is plot_hist_preselect and panel b plot_hist_gaze_preselect (analysis_core.R); the stacking and the a, b tags are added here.
fig1 <- plot_hist_preselect / plot_hist_gaze_preselect +
  plot_annotation(tag_levels = "a")
save_fig(fig1, "fig1_gaze", 12, 9)

# The choice curves (life expectancy difference, responsibility difference) are no longer part of Fig. 1; kept as a stand-alone figure.
save_fig(plot_life + plot_prob, "choice_curves", 12, 4.5)

# Fig. 2: attentional discount theta by condition.
save_fig(addm_theta_plot, "fig2_theta", 8, 5)

# Supplementary Fig. S25: the same violin plot, all fitted aDDM parameters.
# analysis_core.R builds addm_params_long with plot labels for every
# parameter but only plots the two thetas. Here the plot object is
# reused with the full table (derived ratios left out).
s7_data <- addm_params_long %>%
  filter(!parameter_name %in% c("v_life_prob", "theta_life_prob", "theta_diff_life_prob"))
save_fig(addm_theta_plot %+% s7_data + facet_wrap(~parameter_exp_symb, nrow = 2, scales = "free",
                                                  strip.position = "bottom", labeller = label_parsed),
         "figS25_addm_parameters", 14, 7)

# Tables for MATLAB
w <- function(x, name) write.csv(as.data.frame(x), file.path(out_dir, name), row.names = FALSE)
w(choices_clean_curve_table_life, "analysis_fig2a_life_curve.csv")
w(choices_clean_curve_table_prob, "analysis_fig2b_prob_curve.csv")
w(plot_hist_preselect$data,       "analysis_fig2c_pdefault.csv")
w(plot_hist_gaze_preselect$data,  "analysis_fig4_pgazedefault.csv")
ft <- fit_table_condition
names(ft) <- gsub("[^A-Za-z0-9_]", "_", names(ft))
w(ft, "analysis_subject_logistic.csv")
w(data.frame(SubjectNumber = subjects_good_beta_both), "analysis_good_subjects.csv")
ap <- addm_params
names(ap) <- gsub("[", "_", gsub("]", "", names(ap), fixed = TRUE), fixed = TRUE)
w(ap, "analysis_addm_params_filtered.csv")

# The stricter rule (P < 0.2 and slope >= 0), which analysis_core.R defines and then overwrites.
strict <- fit_table_condition[(fit_table_condition$p.value_lifeLR < 0.2) &
                                (fit_table_condition$estimate_lifeLR >= 0) &
                                (fit_table_condition$p.value_probLR < 0.2) &
                                (fit_table_condition$estimate_probLR >= 0), ]
w(data.frame(rule = c("p_only", "p_and_sign"),
             n = c(nrow(good_beta_both), nrow(strict)),
             n_blame = c(sum(good_beta_both$Condition == "blame"), sum(strict$Condition == "blame")),
             n_praise = c(sum(good_beta_both$Condition == "praise"), sum(strict$Condition == "praise"))),
  "analysis_filter_counts.csv")
cat("run_analysis.R done\n")
