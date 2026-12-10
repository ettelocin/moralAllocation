%% paper.m
% Entry point of the analysis. Runs pipeline_main.m (all settings are in its CONFIG block).
% The pipeline reads ONLY the raw data in rawData/ (Raw_Data_Blame, Raw_Data_Praise, fig1_task.png) and the
% fits and estimates made by the R scripts (ddm/, strategy/). The DDM estimates are fitted to the raw-derived data
% (ddm/estimates, written by ddm/fit_ddms.R).
%
% Outputs: paper_results.txt, run_log.txt, paper_figs/, paper_cache/ (and paper_smoke/ with
% PV1_SMOKE_TEST=1). Fitted models are in model_cache/. paper_cache/ and model_cache/ can be deleted: they
% are rebuilt (the model fits take days: ddm/run_all_fits.R, strategy/run_all_fits.R).
%
% Run from MATLAB:   paper
% or from a shell:   matlab -batch "paper"
pipeline_main
