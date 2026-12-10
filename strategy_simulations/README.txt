STRATEGY-MODEL SIMULATIONS (CREATED 2026-10-29)
===============================================

Authorship: N. Sullivan. Questions: n.sullivan@lse.ac.uk

Purpose: show how each of the 36 strategy models turns the two attributes (life expectancy, responsibility) into choices, and how different those choices are.
Lives in strategy_simulations/ and is run from the top folder of the release. Reads model files, parameter estimates and raw data (rawData/) from the other folders of the release, and paper_cache/participants.csv (rebuilt by paper). Nothing outside this folder is changed.

Scripts and outputs (run from the top folder of the release, Rscript strategy_simulations/<script>, in this order)
------------------------------------------------------------------------------------------------------------------
  01b_ml_params.R        tables/ml/<model>.rds, tables/params_ml_by_model.rds: per-participant maximum-likelihood parameters for all 36 models
                         (used by every later step; about 35 min on 6 workers). Reads tables/params_by_model.rds.
  02_simulate_grid.R     tables/grid_simulations.rds: P(choose A) on the stimulus grid
  06_n3_illustration.R   figures/figE_N3_illustration: Supplementary Fig. S4 (what N.3 means)
  07_frame_shift.R       figures/figF_frame_shift, tables/frame_shift_effects.csv: Supplementary Fig. S29 and the shares of praise trials whose
                         predicted choice changes (p 12%, q 6%, beta 3%, all six 13%)
  10_conflict_simulation.R  tables/conflict_simulation.txt: N.3 against N.0 and N.1 on conflict trials (Results: 61% against 71%)
  11_fig2_new.R          figures/Fig2_new: Fig. 4 of the manuscript (copied to paper_figs/fig4_framing_tradeoff by paper.m), tables/fig2_new_panel_bc_data.csv,
                         tables/fig2_new_validation.txt (Results: 2.6, 2.1 and 2.0 years for N.3; 2.5 and 3.7 years for N.1 and N.0)
  sim_lib.R, ml_lib.R    shared settings and functions
  01_build_params.R      tables/params_by_model.rds, tables/parameter_medians.csv: the fits used in the paper (strategy/estimates_final) for all 36 models.
                         Run it first; 01b_ml_params.R takes its parameters as starting values. The stored maximum-likelihood tables in tables/ml were
                         optimised from earlier starting values (for the *3 and *5 models, from before the final theta refit); they are not rerun in this release.

Design
------
* Stimulus grid: candidate B is the reference (10 years, second attribute 0.5, not preselected); candidate A varies over 3 to 17 years and 0.05 to 0.95. The second attribute is coded as in the fits (praise share, or 1 minus blame share), so "up" always means more favorable to A.
* Model equations are the JAGS model files (strategy/models_final), evaluated in R (ml_lib.R: the value lines are valid R once pow and step exist), not re-written.
* Parameters: per-participant ML estimates within each model's prior bounds. Predictions are averaged over participants (avg, main). Predictions from median parameters (med) are also stored; they differ by up to 0.2 to 0.6 in probability for threshold models because a median cutoff is not a typical person's cutoff.

Why maximum likelihood and not the posterior means
--------------------------------------------------
The fit files hold posterior means of each parameter separately. For models with a power function of life expectancy (alpha with p) and for the weighted models generally, parameters trade off along a ridge (R-hat 1.2 to 1.4 for p and alpha in N.2), so the vector of marginal means is not a coherent parameter set: mean log-likelihood per participant at the marginal means is -246 for N.2 against -99 at the ML estimate (N.0 is unaffected, -105.8 against -105.6). The ML estimates are used only for these simulations, not for any fit statistic in the paper. The same caution applies to anything else computed by plugging marginal posterior means into the nonlinear models (for example the original Fig. S3 reconstruction).

Notes
-----
* theta of N.3 is at or near its bounds (below 0.02 or above 0.98) in 69% of participants (118 of 172; maximum-likelihood estimates), so it is poorly identified
  as a separate parameter (Supplementary Information, Fig. S4).
* Responsibility weighting in N.3 and N.5: w(R) = R^beta / (R^beta + theta^beta), as in strategy/models_final and Supplementary Table S2.
