%% pipeline_main.m  (run through paper.m)
% Reproduces the analyses and figures of the kidney-allocation paper in the new
% paper order, and writes every numeric result to paper_results.txt.
%
% Run from MATLAB:   paper   (which calls this file)
% or from a shell:   matlab -batch "paper"
%
% What this script does and does not do
%   * Every number is computed from the raw data files in rawData/ (task record and eye-tracker samples).
%   * Where the Methods fix the specification, the statistic follows it. Where the Methods describe an analysis but
%     leave details open, the statistic is labelled RECONSTRUCTED or GUESS in the results file.
%   * One exclusion rule is added to those of the Methods: catch trials are removed (cfg.excl.catchTrials).
%
% See README.txt for dependencies, runtime and the section-to-script map.

clear; close all; clc;

%% ========================================================================
%  CONFIG  (all paths, flags and tool locations live here and nowhere else)
%  ========================================================================
cfg = struct();

% ---- Version. The DDM estimates are fitted to the raw-derived data (ddm/estimates).
pfx = 'paper';

% ---- Flags
cfg.RUN_FITS       = false;   % true: run JAGS and RStan fits that have no cache. false: reuse caches only.
cfg.SMOKE_TEST     = false;   % true: 5 participants, short chains, output in paper_smoke/
cfg.SEED           = 20261011;
% Optional overrides from environment variables, so that a batch run can switch
% modes without editing this file: PV1_SMOKE_TEST=1, PV1_RUN_FITS=1.
if ~isempty(getenv('PV1_SMOKE_TEST')), cfg.SMOKE_TEST = strcmp(getenv('PV1_SMOKE_TEST'), '1'); end
if ~isempty(getenv('PV1_RUN_FITS')),   cfg.RUN_FITS   = strcmp(getenv('PV1_RUN_FITS'), '1');   end

% ---- Folders (relative to this file)
cfg.root         = fileparts(mfilename('fullpath'));
cfg.libDir       = fullfile(cfg.root, 'pipeline_lib');
cfg.rawDir       = fullfile(cfg.root, 'rawData');            % raw data: Raw_Data_Blame, Raw_Data_Praise, fig1_task.png
cfg.rawBlameDir  = fullfile(cfg.rawDir, 'Raw_Data_Blame');
cfg.rawPraiseDir = fullfile(cfg.rawDir, 'Raw_Data_Praise');

% ---- Input files
% Data policy: every analysis runs on trial and dwell data that pv1_build_trials.m builds from the raw
% files (task record and eye-tracker samples).
cfg.paramCsvs             = {'addm_2theta_att_full_stan_param_ests.csv', 'static_DDM_null_stan_param_ests.csv', ...
                             'static_DDM_zonly_stan_param_ests.csv', 'static_DDM_vonly_stan_param_ests.csv', ...
                             'static_DDM_full_stan_param_ests.csv'};
cfg.ddmDir                = fullfile(cfg.root, 'ddm');        % DDM model files (ddm/models), fitting script and estimates
cfg.strategyDir           = fullfile(cfg.root, 'strategy');   % R version of the strategy-model (JAGS) fits and its estimates
cfg.analysisDir           = fullfile(cfg.strategyDir, 'models_final');   % JAGS model files of the 36 strategy models (phi-free; the files the final fits used)
cfg.attentionIndicesR      = fullfile(cfg.libDir, 'r', 'attention_indices.R');
cfg.analysisCoreR          = fullfile(cfg.libDir, 'r', 'analysis_core.R');
cfg.manuscriptValues      = fullfile(cfg.root, 'MANUSCRIPT_VALUES.csv');
cfg.fig1Image             = fullfile(cfg.rawDir, 'fig1_task.png');   % static task image (Fig. 1)

% ---- External tools ('' = find automatically)
cfg.Rscript = '';
cfg.jagsExe = '';

% ---- Design constants and labels
cfg.trialsPerParticipant = 351;
cfg.condNames  = {'blame', 'praise'};               % as coded in data_LR.csv
cfg.condLabels = {'Blameworthy', 'Praiseworthy'};

% ---- Exclusion rules, applied by pv1_build_trials.m to the raw files. As stated in the Methods, except catchTrials.
cfg.excl = struct( ...
    'rtMin', 0.5, ...                 % trials with a response time below 0.5 s are removed
    'rtMax', 15, ...                  % trials with a response time above 15 s are removed
    'minDwellShare', 0.25, ...        % trials with left + right dwell time below 25% of the response time are removed
    'catchTrials', true, ...          % true: catch trials (isCatch in the task record) are removed from every analysis.
                                      ... Not in the Methods; false keeps them.
    'minTrialsWithEyeData', 176);     % participants with eye data on fewer than half of the 351 trials are removed.
                                      % The Methods name one participant with 61 trials; any cut-off from 62 to 230 gives the same sample.

% ---- Areas of interest, in fractions of the screen for centres and pixels for sizes [width height].
% These are the rectangles of the experiment's stimulus display (screen fractions and pixel sizes), taken as the
% specification of the method. The classification itself is done by pv1_build_trials.m.
cfg.aoi = struct('screen', [1920 1200], ...
    'iconSize', [270 270], 'iconX', [0.23 0.80], 'iconY', 0.35, ...      % candidate icon and initials
    'attrSize', [400 200], 'attrX', [0.23 0.81], 'attrY', [0.55 0.75], ... % upper and lower attribute rows
    'boxSize',  [288 180], 'boxX',  [0.23 0.80], 'boxY', 0.13);          % confirmation box

% ---- Model settings
cfg.jags = struct('nchains', 3, 'nburnin', 1000, 'nsamples', 5000, 'doparallel', 1, ...
    'fitsInParallel', false);            % true: several JAGS fits at once (needs much memory at full length)
% Strategy models: fitted by strategy/fit_strategy_models.R (see strategy/README.txt).
% Which strategy-model fits the analyses read: 'all_trials_final' = strategy/estimates_final: all 351 recorded trials per participant,
% with the stuck-chain refits. 'trial_table' = strategy/estimates: the 312-trial table shared with the DDMs, NOT refitted for stuck chains.
cfg.strategyFits = 'all_trials_final';
if strcmp(cfg.strategyFits, 'trial_table'), stTrials = 'clean'; else, stTrials = 'all'; end
cfg.strategy = struct('trials', stTrials, ...      % 'clean': no catch trials, response time within cfg.excl limits. 'all': every recorded trial
    'inits', 'dispersed', ...                     % 'dispersed': each chain starts elsewhere. 'script': one common starting point
    'thin', 1);                                   % keep every thin-th sample
cfg.stan = struct('chains', 4, 'iter', 4000, 'warmup', 2000, ...
    'cores', feature('numcores'), ...      % participants fitted in parallel; chains of one fit run in sequence
    'keepDraws', 300);                    % posterior draws kept per fit for the predictive checks
cfg.ppcDraws = 300;                               % simulated datasets per participant (Figs. S8, S9, S21 and S22)
cfg.recovery = struct('subjects', [1 20 39 58 77 96 115 134 153 173 10 29 48 67 86 105 124 143 162 172], 'datasets', 10);   % Fig. S10 design used here (2026-10-22): 20 source participants x 10 datasets (aDDM, static DDM); tDDM 2 and 3: first 10 participants. The paper used 25 datasets for every participant.

% ---- DDMs fitted with RStan by ddm/fit_ddms.R: model name (= Stan file in ddm/models) and trial subset.
% 'recovery' simulates from the two-theta aDDM estimates and refits.
a2 = 'addm_2theta_att_full_stan';
cfg.stanModels = { ...
    'static_DDM_null_stan', 'all'; 'static_DDM_vonly_stan', 'all'; 'static_DDM_zonly_stan', 'all'; 'static_DDM_full_stan', 'all'; ...
    a2, 'all'; 'addm_1theta_stan_full', 'all'; 'tddm_life_later_stan', 'all'; 'tddm_prob_later_stan', 'all'; ...
    'static_DDM_full_stan', 'odd'; a2, 'odd'; a2, 'recovery'};

% ---- Reconstructed analyses
% Random effects of the Section 1 choice regression: 'slopes3', 'slopes2' or 'intercept'.
% The manuscript does not state them.
cfg.choiceRandomEffects = 'slopes3';

% ---- Smoke test overrides
cfg.subjects = [];                                   % [] = all participants
if cfg.SMOKE_TEST
    cfg.subjects = [1 2 3 88 89];                    % 3 blame, 2 praise (numbering: raw files in directory order, blame first)
    cfg.jags = struct('nchains', 2, 'nburnin', 100, 'nsamples', 200, 'doparallel', 0, 'fitsInParallel', false);
    cfg.stan.cores = min(cfg.stan.cores, 2);         % 4 Stan workers next to MATLAB ran a 16 GB laptop out of memory
    cfg.stan.chains = 2; cfg.stan.iter = 40; cfg.stan.warmup = 20; cfg.stan.keepDraws = 20;
    cfg.ppcDraws = 20;
    cfg.recovery = struct('subjects', [1 88], 'datasets', 1);
    cfg.workDir = fullfile(cfg.root, [pfx '_smoke']);
    cfg.estimatesDir = fullfile(cfg.workDir, 'ddm_estimates');   % smoke-test estimates never mix with the real ones
    cfg.strategyEstimatesDir = fullfile(cfg.workDir, 'strategy_estimates');
else
    cfg.workDir = cfg.root;
    cfg.estimatesDir = fullfile(cfg.ddmDir, 'estimates');
    if strcmp(cfg.strategyFits, 'trial_table'), cfg.strategyEstimatesDir = fullfile(cfg.strategyDir, 'estimates'); else, cfg.strategyEstimatesDir = fullfile(cfg.strategyDir, 'estimates_final'); end
end
% Where the DDM estimate files used by the analyses come from
cfg.paramDir = cfg.estimatesDir;
cfg.addmParamCsv = fullfile(cfg.paramDir, [a2 '_param_ests.csv']);

% ---- Output locations
cfg.figDirName  = [pfx '_figs'];
cfg.figDir      = fullfile(cfg.workDir, cfg.figDirName);
cfg.cacheDir    = fullfile(cfg.workDir, [pfx '_cache']);
cfg.outDir      = fullfile(cfg.cacheDir, 'tables');   % intermediate tables read back by MATLAB
cfg.stageDir    = fullfile(cfg.cacheDir, 'stage');    % input CSVs side by side for the R scripts
cfg.modelCacheRoot  = fullfile(cfg.root, 'model_cache');                    % fitted models, shared by the full run and the smoke tests;
                                                                          % one subfolder per trial data set (see below)
cfg.stanCompiledDir = fullfile(cfg.modelCacheRoot, 'stan_compiled');          % compiled Stan models
cfg.resultsFile = fullfile(cfg.workDir, [pfx '_results.txt']);
cfg.logFile = fullfile(cfg.workDir, 'run_log.txt');
%% ======================== END OF CONFIG =================================

addpath(cfg.libDir);
warning('off', 'MATLAB:table:ModifiedAndSavedVarnames');
for d = {cfg.workDir, cfg.figDir, cfg.cacheDir, cfg.outDir, cfg.stageDir}
    if ~isfolder(d{1}), mkdir(d{1}); end
end
% Supplementary figures are rebuilt from caches on every run; remove old copies so
% that a figure this run cannot produce is not left behind from an earlier one.
old = dir(fullfile(cfg.figDir, 'figS*.*'));
for i = 1:numel(old), delete(fullfile(old(i).folder, old(i).name)); end
cfg.stagedDataLR = fullfile(cfg.stageDir, 'data_LR.csv');

%% Run log header
if isfile(cfg.logFile), delete(cfg.logFile); end
ctx = struct('logFile', cfg.logFile, 'fid', -1, 'mv', []);
tStart = tic;
cfg.runStart = now;
rng(cfg.SEED);
pv1_log(ctx, '%s started. RUN_FITS = %d, SMOKE_TEST = %d, SEED = %d', pfx, cfg.RUN_FITS, cfg.SMOKE_TEST, cfg.SEED);
pv1_log(ctx, 'MATLAB random generator seeded with rng(%d). R scripts receive the same seed.', cfg.SEED);
cfg = pv1_environment(cfg, ctx);

%% Manuscript values and results file
opts = detectImportOptions(cfg.manuscriptValues, 'Delimiter', ',');
opts = setvartype(opts, opts.VariableNames, 'string');
mv = readtable(cfg.manuscriptValues, opts);
mv.value(ismissing(mv.value)) = "";
ctx.mv = mv;
pv1_log(ctx, 'Manuscript values: %d rows from %s', height(mv), cfg.manuscriptValues);

ctx.fid = fopen(cfg.resultsFile, 'w');
closeResults = onCleanup(@() fclose(ctx.fid));
pv1_stat('reset');
fprintf(ctx.fid, '%s results\nGenerated: %s\n', pfx, char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')));
fprintf(ctx.fid, 'RUN_FITS = %d, SMOKE_TEST = %d, SEED = %d\n', cfg.RUN_FITS, cfg.SMOKE_TEST, cfg.SEED);
if cfg.SMOKE_TEST
    fprintf(ctx.fid, ['*** SMOKE TEST: %d participants and short chains. The numbers below are NOT the paper''s results\n' ...
        '*** and the match column is meaningless. This file only shows that the pipeline runs end to end.\n'], numel(cfg.subjects));
end
fprintf(ctx.fid, ['\nLine format: [id] label | computed value | manuscript value | match? | source\n' ...
    '  match?  YES / NO (within rounding of the manuscript value), MISSING IN DOCX (value garbled or absent in\n' ...
    '          the docx), NOT RUN: reason, or "no manuscript value".\n' ...
    '  source  ANALYSIS       the specification follows the Methods\n' ...
    '          DATA           counted or computed directly from the raw data files\n' ...
    '          DOCUMENT       read from a document or model file\n' ...
    '          RECONSTRUCTED  computed from the manuscript''s description of the analysis\n' ...
    '          GUESS          the description leaves the specification open\n' ...
    'Manuscript values come from MANUSCRIPT_VALUES.csv (manuscript and supplement; the choice-regression rows (1.xx) follow the current manuscript).\n' ...
    'P values are printed exactly, with exponents.\n' ...
    '\nDATA POLICY: every analysis in Sections 0 to 7 runs on trial and dwell data built from the raw files\n' ...
    '(task record and eye-tracker samples) by pv1_build_trials.m.\n' ...
    'TRIAL SETS: the DDMs and all other analyses use the exclusion table (312 trials per participant on average). The strategy models use all 351 recorded trials per participant (cfg.strategyFits) because only those fits carry the stuck-chain refits.\n']);
fprintf(ctx.fid, ['DDM ESTIMATES: fitted to the raw-derived data (ddm/fit_ddms.R, files in %s).\n'], cfg.estimatesDir);

%% Trial and dwell data, built from the raw files only
RS = pv1_raw_summary(cfg, ctx);
[D, rawFiles] = pv1_build_trials(cfg, ctx, RS);
% The R scripts read their trial data from the staging folder under the file name data_LR.csv.
% The file staged there is the raw-derived table.
writetable(D, cfg.stagedDataLR);
% Model caches are kept per data set, so that a fit made on other data is never reused.
cfg.dataTag = pv1_file_tag(cfg.stagedDataLR);
cfg.modelCacheDir = fullfile(cfg.modelCacheRoot, ['fits_data_' cfg.dataTag]);
if ~isfolder(cfg.modelCacheDir), mkdir(cfg.modelCacheDir); end
pv1_log(ctx, 'Trial data fingerprint (md5 of the staged file, first 8 characters): %s. Model caches: %s', cfg.dataTag, cfg.modelCacheDir);
pv1_log(ctx, 'Staged the raw-derived trial table as data_LR.csv (%d trials, %d participants) in %s', ...
    height(D), numel(unique(D.SubjectNumber)), cfg.stageDir);

%% DDM fits (RStan; cached, run only with RUN_FITS or SMOKE_TEST). Writes the estimate files to cfg.estimatesDir.
pv1_ddm_fits(cfg, ctx);

%% DDM estimate files used by the analyses (copied to the staging folder)
cfg.nEstimated = pv1_stage_estimates(cfg, ctx, D);

%% R analysis (analysis_core.R): figures 2, 3, 4, S7 and the participant filter
pv1_rscript(cfg, ctx, fullfile(cfg.libDir, 'r', 'run_analysis.R'), ...
    cfg.analysisCoreR, cfg.stageDir, cfg.figDir, cfg.outDir);
ana = struct();
ana.filterCounts = readtable(fullfile(cfg.outDir, 'analysis_filter_counts.csv'));
ana.goodSubjects = readtable(fullfile(cfg.outDir, 'analysis_good_subjects.csv'));
ana.addmFiltered = readtable(fullfile(cfg.outDir, 'analysis_addm_params_filtered.csv'));
ana.pDefault     = readtable(fullfile(cfg.outDir, 'analysis_fig2c_pdefault.csv'));
ana.pGazeDefault = readtable(fullfile(cfg.outDir, 'analysis_fig4_pgazedefault.csv'));

%% Mixed-model statistics (R, lme4)
pv1_rscript(cfg, ctx, fullfile(cfg.libDir, 'r', 'pv1_stats.R'), ...
    cfg.stageDir, cfg.outDir, cfg.modelCacheDir, cfg.choiceRandomEffects, cfg.SEED);
rstats = pv1_read_stats(fullfile(cfg.outDir, 'stats_r.csv'));

%% Fig. 1
pv1_save_fig1(cfg, ctx);

%% Everything computed from the DDM fits: WAIC, classification, validation, predictive checks
ddm = pv1_ddm_post(cfg, ctx);

%% Sections, in paper order: the drift diffusion models first (1 choice and gaze, 2 attention, 3 timing, 4 preselection),
%% then the strategy models (5), then the Supplementary Information (6 model validation, 7 remaining items). Section 5 runs
%% the JAGS fits, and its estimates are needed by the attention script (Figs. S27 and S28) and by Fig. S3 (Section 6). It is
%% therefore computed first, with its text written to a side file that is appended to the results file after Section 4, so
%% that the results file reads in paper order.
res = struct();
res.s0 = section0_setup(cfg, ctx, D, RS, ana, rawFiles);
res.s1 = section1_choice(cfg, ctx, ana, rstats);
ctxStrategy = ctx;
strategyText = fullfile(cfg.cacheDir, 'section5_strategy_text.txt');
ctxStrategy.fid = fopen(strategyText, 'w');
res.s5 = section5_strategy(cfg, ctxStrategy, D);
fclose(ctxStrategy.fid);
if isfile(res.s5.paramCsv), jagsCsv = res.s5.paramCsv; else, jagsCsv = 'none'; end
pv1_rscript(cfg, ctx, fullfile(cfg.libDir, 'r', 'pv1_attention.R'), cfg.attentionIndicesR, rawFiles.attribute, ...
    cfg.stageDir, fullfile(cfg.cacheDir, 'stage_indices'), cfg.figDir, cfg.outDir, jagsCsv);
att = pv1_read_stats(fullfile(cfg.outDir, 'stats_attention.csv'));
% Gaze analyses of the pre-registration (cascade, last and first fixation): validations, reported in the Supplementary Information (Section 6)
pv1_rscript(cfg, ctx, fullfile(cfg.libDir, 'r', 'pv1_gaze_prereg.R'), cfg.stageDir, rawFiles.attribute, cfg.outDir, cfg.figDir, cfg.modelCacheDir, cfg.SEED);
gaze = pv1_read_stats(fullfile(cfg.outDir, 'stats_gaze.csv'));
res.s2 = section2_attention(cfg, ctx, ana, ddm, att);
res.s3 = section3_tddm(cfg, ctx, ddm);
res.s4 = section4_preselection(cfg, ctx, ana, rstats, ddm);
fid = fopen(strategyText, 'r'); fwrite(ctx.fid, fread(fid, '*uint8')); fclose(fid);   % Section 5 text, byte for byte
res.s6 = section6_validation(cfg, ctx, ddm, res.s5, gaze);   % Supplementary Information
res.s7 = section7_supplement(cfg, ctx, res.s0);

%% Fig. 4 (framing and the trade-off between life expectancy and responsibility) is made from the maximum-likelihood strategy
%% parameters by strategy_simulations/11_fig2_new.R, not by this pipeline. It is copied here under its manuscript name.
fig4Src = fullfile(cfg.root, 'strategy_simulations', 'figures', 'Fig2_new');
for e = {'.png', '.pdf'}
    if isfile([fig4Src e{1}]), copyfile([fig4Src e{1}], fullfile(cfg.figDir, ['fig4_framing_tradeoff' e{1}])); end
end
if isfile([fig4Src '.png'])
    pv1_log(ctx, 'Fig. 4 copied from %s (made by strategy_simulations/11_fig2_new.R)', [fig4Src '.png']);
else
    pv1_log(ctx, 'Fig. 4 NOT COPIED: %s.png not found (run strategy_simulations/11_fig2_new.R)', fig4Src);
end

%% Mismatch summary and wrap-up
pv1_stat(ctx, 'summary');
clear closeResults
save(fullfile(cfg.cacheDir, [pfx '_results.mat']), 'res', 'cfg');

f = dir(fullfile(cfg.figDir, '*.*'));
f = f(~[f.isdir]);
pv1_log(ctx, 'Figures in %s: %s', cfg.figDir, strjoin(sort({f.name}), ', '));
tb = license('inuse');
pv1_log(ctx, 'MATLAB licences in use at the end of the run: %s', strjoin({tb.feature}, ', '));
pv1_log(ctx, 'Results written to %s', cfg.resultsFile);
pv1_log(ctx, '%s finished in %.1f minutes', pfx, toc(tStart) / 60);
pv1_relative_paths(cfg, {cfg.resultsFile, ctx.logFile, fullfile(cfg.cacheDir, 'section5_strategy_text.txt'), fullfile(cfg.cacheDir, 'stan_manifest.csv'), fullfile(cfg.estimatesDir, 'ddm_fit_settings.txt')});   % no local paths in the shipped outputs
