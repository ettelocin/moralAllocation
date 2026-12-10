function R = section4_preselection(cfg, ctx, ana, rstats, ddm)
% SECTION4_PRESELECTION  Section 4. "Preselection influences the decision
% process in different ways across participants".
%
% Sources
%   Fig. 1b             pipeline_lib/r/analysis_core.R, driven by run_analysis.R
%   Gaze regressions    Reconstructed in pv1_stats.R; the
%                       trial variables are the ones analysis_core.R defines.
%   DDM estimates       ddm/estimates/static_DDM_{null,vonly,zonly,full}_stan_param_ests.csv
%   Static DDM fits     ddm/models/static_DDM_*_stan.stan, fitted by pv1_ddm_fits.m
%   WAIC, classification, Fig. S23, Fig. S24: r/pv1_ddm_post.R

pv1_banner(ctx, 1, 'Section 4. Preselection influences the decision process in different ways across participants');

pv1_banner(ctx, 2, 'Gaze on the preselected candidate: proportion of time, and effect on choice');
pv1_rstats(ctx, rstats, '^4\.0');
T = ana.pGazeDefault;
for c = 1:2
    k = strcmp(T.Condition, cfg.condNames{c});
    if ~any(k), continue, end
    pv1_stat(ctx, sprintf('4.0%d', 6 + c), sprintf('Fig. 1b: mean gaze proportion on the preselected candidate, %s', cfg.condLabels{c}), ...
        mean(T.pGazeDefault(k)), 'src', 'ANALYSIS', 'extra', sprintf('N = %d, SD = %.4f', sum(k), std(T.pGazeDefault(k))));
end
pv1_note(ctx, 'Figure: this is panel b of %s (written in Section 1).', fullfile(cfg.figDirName, 'fig1_gaze'));
pv1_note(ctx, 'This is Fig. 1b in the manuscript.');

pv1_banner(ctx, 2, 'DDM comparison of preselection mechanisms: summed WAIC');
why = 'no cached static DDM fits (RUN_FITS = false), or too few fitted participants for this statistic; the estimate files hold point estimates only, no WAIC';
pv1_stats_or_notrun(ctx, ddm, {'4.09', 'Preselection DDM null (neither): summed WAIC'; ...
    '4.10', 'Preselection DDM drift only: summed WAIC'; ...
    '4.11', 'Preselection DDM starting point only: summed WAIC'; ...
    '4.12', 'Preselection DDM both: summed WAIC'}, why);
pv1_stats_or_notrun(ctx, ddm, {'4.13', 'Exclusion sensitivity (4 participants removed) both: summed WAIC'; ...
    '4.14', 'Exclusion sensitivity (4 participants removed) drift only: summed WAIC'; ...
    '4.15', 'Exclusion sensitivity (4 participants removed) starting point only: summed WAIC'}, ...
    [why '; the supplement does not name the 4 participants or the rule'], 'GUESS');
pv1_fig_note(cfg, ctx, 'figS23_preselection_model_comparison', 'it needs the four static DDM fits');

pv1_banner(ctx, 2, 'Participant classification: no influence / drift only / starting point only / both');
why = 'needs per-participant WAIC of the four static DDMs (no cached fits); the classification rule is not stated';
pv1_stats_or_notrun(ctx, ddm, {'4.20', 'Classification: no influence (%)'; '4.22', 'Classification: drift only (%)'; ...
    '4.23', 'Classification: starting point only (%)'; '4.24', 'Classification: both (%)'; ...
    '4.21', 'Classification: any influence (%)'; ...
    '4.25', 'Derived: drift-influenced total = drift only + both (%)'; ...
    '4.26', 'Derived: starting point only (%)'; ...
    '4.27', 'Derived: starting-point-influenced total = starting point only + both (%)'}, why, 'GUESS');
pv1_note(ctx, 'Rule used: each participant is assigned to the model with the lowest WAIC (null, drift only, starting point');
pv1_note(ctx, 'only, both). The manuscript does not state its rule. Counts are in the text after each percentage.');
pv1_note(ctx, 'Arithmetic on the manuscript''s own percentages: 30 + 12 + 19 = 61 (any influence), 39 + 61 = 100.');
pv1_note(ctx, 'Drift-influenced total from the manuscript: 30 + 19 = 49%%. Starting point only: 12%%.');
pv1_note(ctx, 'The text says drift was influenced for "more participants (30%%)" than the starting point (12%%); counting');
pv1_note(ctx, 'the "both" group, the starting point was influenced for 12 + 19 = 31%%.');

pv1_banner(ctx, 2, 'Effect sizes for the static DDM WAIC comparison (standard errors, standardised differences, share of participants)');
pv1_rstats(ctx, ddm, '^4\.(4[0-9]|5[1-4])');
pv1_note(ctx, 'Effect sizes (added): standard errors treat participants as the independent units: SE = sqrt(n) x SD across participants of the per-participant WAIC (or of the per-participant difference).');
pv1_note(ctx, 'Advantage of model A over B = WAIC_B - WAIC_A (positive = A better). dz = mean / SD of the per-participant advantage. Clearly best = WAIC lower by more than 2 than every other model in the set.');

pv1_banner(ctx, 2, 'First-look probability on the preselected candidate vs starting-point and drift parameters');
pv1_rstats(ctx, rstats, '^4\.(2[89]|3)');

pv1_banner(ctx, 2, 'Supplementary Fig. S24 (full static DDM parameter distributions)');
pv1_note(ctx, 'Estimates: static_DDM_full_stan_param_ests.csv from %s. The plot is RECONSTRUCTED from the figure caption', cfg.paramDir);
pv1_note(ctx, '(point = mean, line = one standard deviation).');
pv1_rstats(ctx, ddm, '^4\.6');
pv1_fig_note(cfg, ctx, 'figS24_ddm_parameters', 'the post-fit script did not run');

R = struct('stats', rstats(startsWith(rstats.id, "4."), :), 'ddm', ddm(startsWith(ddm.id, "4."), :));
end
