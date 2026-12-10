ANALYSIS CODE AND DATA
======================

Code and data for the kidney-allocation framing study (choice, gaze, drift diffusion models and strategy models).

Run paper in MATLAB (matlab -batch "paper"). Settings are in pipeline_main.m, the code is in pipeline_lib/.
The run takes about 3 minutes with the fitted models in model_cache/ (see "Fitted models" below) and writes
paper_results.txt, run_log.txt, paper_figs/ and paper_cache/. The release contains paper_results.txt and paper_figs/ from the last run, for comparison;
run_log.txt and paper_cache/ (rebuilt from rawData/) are created by the run. Run paper first: the R scripts in strategy_simulations/ and
strategy_hierarchical/ read tables that it writes to paper_cache/.

Authorship and contact
----------------------
- Strategy-model fitting code (strategy/fit_strategy_models.R, strategy/run_all_fits.R, strategy/make_models_nophi.R): first author S. Yin; edited by N. Sullivan.
- DDM estimation code (ddm/fit_ddms.R, ddm/ddm_common.R, ddm/run_all_fits.R, ddm/models/): first author N. Desai; edited by N. Sullivan.
- All other code (the pipeline, simulations, recovery and validation scripts, summaries, figures): author N. Sullivan.
- Questions: n.sullivan@lse.ac.uk

Requirements
------------
MATLAB (Statistics and Machine Learning Toolbox; run with R2024b), R (4.6.1) with lme4, lmerTest, tidyverse, broom, patchwork,
lmtest, rstan (2.39), loo (2.10.1), rjags (4-17), PerformanceAnalytics, and JAGS 4.3.2 (strategy-model fits only). The hierarchical strategy fits (strategy_hierarchical/, refitting only) also need cmdstanr with CmdStan 2.40, posterior and loo.

Data
----
rawData/ holds all raw data: Raw_Data_Blame/ (87 participants) and Raw_Data_Praise/ (86 participants), one
*_WRKdata.csv (task record) and one *_WRKdata.mat (eye tracker) per participant, and fig1_task.png (task image).
Every analysis starts from these files: pipeline_lib/pv1_build_trials.m builds the trial and dwell tables and applies the exclusion rules
(cfg.excl in pipeline_main.m).
De-identification for this release: the date of testing was removed, both from the TestDate column of every *_WRKdata.csv and from
the file names (which were <ID>_<sex>_<age>_<YYYYMMDD>_WRKdata.*). No analysis used it; the participant numbers (directory order) are
unchanged, and the pipeline reproduces every result after the change. The .mat files were re-saved without the post-task survey
(variable WRKSurvey: race, education, political orientation, kidney disease in self or family, and a questionnaire), which no analysis
used; re-saving also replaced the file header, which held the date of testing. WRKData is unchanged. Sex and age are kept because the
paper reports them (Methods, Participants). Local folder paths were replaced by relative paths in the shipped outputs (pipeline_lib/pv1_relative_paths.m does this
at the end of every run).

Licence
-------
Code: MIT. Data and outputs: CC BY 4.0. See LICENSE.

Folders
-------
- pipeline_main.m, paper.m, pipeline_lib/: the pipeline. pipeline_lib/section*.m follow the order of the Results
  (0 setup and exclusions; 1 choice and gaze; 2 attention; 3 timing DDMs; 4 preselection; 5 strategy models; 6 validation
  (Supplementary Information: model validation and the pre-registered gaze cascade, last-fixation and first-fixation analyses, Figs. S32 and S33, pipeline_lib/r/pv1_gaze_prereg.R); 7 remaining supplementary items). pipeline_lib/r/ holds the R scripts the pipeline calls.
- ddm/: the Stan models (ddm/models), the fitting script (fit_ddms.R, launcher run_all_fits.R), recovery scripts and the
  parameter estimates (ddm/estimates). See ddm/README.txt.
- strategy/: the 36 JAGS strategy models (strategy/models_final, with model_settings.csv), the fitting script
  (fit_strategy_models.R, launcher run_all_fits.R), the estimates (estimates_final) and recovery scripts. See
  strategy/README.txt.
- strategy_hierarchical/: hierarchical (partial pooling) Stan versions of strategy models NA0 to NA5, their comparison (PSIS-LOO) and the cached results that the paper script reports (ids 5.H*, Supplementary Information). See strategy_hierarchical/README.txt.
- strategy_simulations/: simulations from the fitted strategy models and the framing figure (Fig. 4).
- MANUSCRIPT_VALUES.csv: the numbers in the manuscript, which the pipeline compares with the computed values (YES / NO in paper_results.txt).

Result ids
----------
The first digit of every id in paper_results.txt and MANUSCRIPT_VALUES.csv is the section number. Choice regression ids:
1.B0 to 1.B8 (regression without condition terms, the numbers in the Results).

Fitted models
-------------
Fitting the DDMs (RStan) and the strategy models (JAGS) takes days. The estimate files (ddm/estimates, strategy/estimates_final) and the fitted
models are included, so the pipeline reproduces every result without refitting:
  model_cache/fits_data_4cd7b752/      DDM fits (stan/: posterior draws for WAIC, posterior predictive checks, DDM recovery, odd/even validation) and
                                       the cached choice and gaze mixed models (glmer_*.rds). The folder name is the fingerprint of the trial data; a fit
                                       made on other data is never reused.
  model_cache/strategy_recovery_nophi_waic/   strategy-model recovery fits (Supplementary Tables S6, S7; Figs. S5 to S7, S20)
  model_cache/strategy_recovery_decoupled/    phi-decoupled recovery fits of NA2, made with phi still in the model (Supplementary Methods;
                                              the reason phi was removed from the additive models, see strategy/README.txt)
If model_cache/ is removed, the mixed models are refitted (slow) and the lines that need the DDM posterior draws or the strategy recovery fits
read NOT RUN. To refit everything, set RUN_FITS = true in pipeline_main.m, or run ddm/run_all_fits.R and strategy/run_all_fits.R (pass 1 of the
strategy fits; see strategy/README.txt for the reruns). The hierarchical fits (strategy_hierarchical/fits, about 1 GB) are not included; their
results are cached in strategy_hierarchical/estimates and shrinkage_simulation/estimates.

Source labels in the results file
---------------------------------
ANALYSIS (specification follows the Methods), DATA (counted directly from the raw data), DOCUMENT (read from a model file),
RECONSTRUCTED (computed from the manuscript's description of the analysis), GUESS (the description leaves the specification open).
