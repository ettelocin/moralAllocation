function R = section2_attention(cfg, ctx, ana, ddm, att)
% SECTION2_ATTENTION  Section 2. "Framing changes how attention gates
% information".
%
% Sources
%   Dwell data         built from the raw files by pv1_build_trials.m (tracker
%                      fixations, areas of interest in cfg.aoi, the supplement's
%                      "Dwells" paragraph).
%   Dwell proportions  Computed in r/pv1_attention.R.
%   Attention indices  pipeline_lib/r/attention_indices.R, run on the raw-derived trial and dwell data
%   aDDM estimates     ddm/estimates/addm_2theta_att_full_stan_param_ests.csv (fitted by ddm/fit_ddms.R)
%   Participant filter pipeline_lib/r/run_analysis.R (analysis_core.R)
%   Fig. 2             pipeline_lib/r/run_analysis.R (analysis_core.R)
%   Welch tests        The test is fully specified in the
%                      manuscript (Welch t on the filtered participants).
%   One-theta aDDM     ddm/models/addm_1theta_stan_full.stan (fits only if RUN_FITS or SMOKE_TEST; cached fits are always read)

pv1_banner(ctx, 1, 'Section 2. Framing changes how attention gates information');

%% Dwell proportions on each attribute
pv1_banner(ctx, 2, 'Dwell proportions on life expectancy vs responsibility');
why = 'the attention script did not produce this value';
ids = {'2.01', 'Dwell proportion on life expectancy: mean (%)'; '2.02', 'Dwell proportion on life expectancy: SD (%)'; ...
       '2.03', 'Dwell proportion on responsibility: mean (%)'; '2.04', 'Dwell proportion on responsibility: SD (%)'; ...
       '2.05', 'Life expectancy vs responsibility dwell: t'; '2.06', 'Life expectancy vs responsibility dwell: df'; ...
       '2.07', 'Life expectancy vs responsibility dwell: P'; ...
       '2.08', 'Condition effect on life expectancy dwell proportion: beta'; '2.09', 'Condition effect on life expectancy dwell proportion: P'; ...
       '2.10', 'Condition effect on responsibility dwell proportion: beta'; '2.11', 'Condition effect on responsibility dwell proportion: P'};
pv1_note(ctx, 'Dwells are built from the raw eye-tracker data (pv1_build_trials.m). Proportion = time in dwells on the attribute');
pv1_note(ctx, '(both candidates) divided by the response time, per trial.');
pv1_stats_or_notrun(ctx, att, ids, why);
pv1_rstats(ctx, att, '^2.0[1-4]s$');

%% Theta by condition
A = ana.addmFiltered;
b = strcmp(A.Condition, 'blame'); pr = strcmp(A.Condition, 'praise');
pv1_banner(ctx, 2, 'Attentional discount theta by condition (two-theta aDDM), Welch t, blame minus praise');
pv1_note(ctx, 'Participants: those kept by the process-model filter (N = %d: blame %d, praise %d).', height(A), sum(b), sum(pr));
R.theta_life = local_welch(ctx, A.theta_life(b), A.theta_life(pr), {'2.20', '2.21', '2.22'}, 'Theta life expectancy by condition');
R.theta_prob = local_welch(ctx, A.theta_prob(b), A.theta_prob(pr), {'2.23', '2.24', '2.25'}, 'Theta responsibility by condition');
pv1_note(ctx, 'Figure written: %s (.pdf and .png). Panel a = theta life expectancy, panel b = theta responsibility.', ...
    fullfile(cfg.figDirName, 'fig2_theta'));
pv1_note(ctx, 'This is Fig. 2 in the manuscript.');
pv1_note(ctx, 'Points and bars use ggplot2::mean_se (mean and standard error).');

%% Strategy-model weights by condition
pv1_banner(ctx, 2, 'Strategy-model attribute weights by condition');
pv1_note(ctx, 'See Section 5, ids 5.40 to 5.48 (rho and q, blame vs praise). They need the JAGS fits.');

%% DDM weights by condition
pv1_banner(ctx, 2, 'DDM attribute weights by condition (two-theta aDDM drift weights), Welch t, blame minus praise');
R.v_life = local_welch(ctx, A.v_life(b), A.v_life(pr), {'2.30', '2.31', '2.32'}, 'DDM weight on life expectancy by condition');
R.v_prob = local_welch(ctx, A.v_prob(b), A.v_prob(pr), {'2.33', '2.34', '2.35'}, 'DDM weight on responsibility by condition');
pv1_note(ctx, 'Figure written: %s (.pdf and .png), all fitted aDDM parameters by condition.', fullfile(cfg.figDirName, 'figS25_addm_parameters'));

%% aDDM model comparison
pv1_banner(ctx, 2, 'Traditional aDDM vs two-theta aDDM: summed WAIC');
why = 'no cached aDDM fits (RUN_FITS = false), or too few fitted participants for this statistic; WAIC needs the cached fits';
pv1_stats_or_notrun(ctx, ddm, {'2.40', 'Traditional aDDM: summed WAIC'; '2.41', 'Two-theta aDDM: summed WAIC'; ...
    '2.42', 'Traditional aDDM: summed WAIC, all fitted participants'; ...
    '2.43', 'Two-theta aDDM: summed WAIC, all fitted participants'}, why);
pv1_note(ctx, 'The one-theta model file is a reconstruction (the two-theta file with a single theta). The manuscript totals are');
pv1_note(ctx, 'lower than those of the other DDMs, which fits the 161-participant sample, so ids 2.40 and 2.41 use that sample.');

pv1_banner(ctx, 2, 'Effect sizes for the aDDM WAIC comparison (161-participant sample)');
pv1_rstats(ctx, ddm, '^2\.7');
pv1_note(ctx, 'Effect sizes (added): standard errors treat participants as the independent units: SE = sqrt(n) x SD across participants of the per-participant WAIC (or of the per-participant difference).');
pv1_note(ctx, 'Advantage of model A over B = WAIC_B - WAIC_A (positive = A better). dz = mean / SD of the per-participant advantage. Clearly best = WAIC lower by more than 2 than every other model in the set.');

%% Attention indices
pv1_banner(ctx, 2, 'Supplementary: four attention indices (attribute, Payne, chosen-candidate, default-bias)');
pv1_note(ctx, 'Index definitions and regressions are in pipeline_lib/r/attention_indices.R; it runs on the trial and dwell data built from the raw files, so every line is RECONSTRUCTED.');
k = startsWith(att.id, "2.5") | startsWith(att.id, "2.6");
pv1_rstats(ctx, att, '^2\.[56]');
if ~any(k), pv1_note(ctx, 'NOT RUN: the attention script produced no index statistics.'); end
pv1_fig_note(cfg, ctx, 'figS27_blame_bayesian_attention_correlations', 'it needs the JAGS fit of the selected model for at least 4 participants');
pv1_fig_note(cfg, ctx, 'figS28_praise_bayesian_attention_correlations', 'it needs the JAGS fit of the selected model for at least 4 participants');
pv1_fig_note(cfg, ctx, 'figS30_blame_ddm_attention_correlations', 'it needs at least 4 participants');
pv1_fig_note(cfg, ctx, 'figS31_praise_ddm_attention_correlations', 'it needs at least 4 participants');
end

function r = local_welch(ctx, x1, x2, ids, label)
r = pv1_welch(x1, x2);
pv1_stat(ctx, ids{1}, [label ': Welch t'], r.t, 'src', 'RECONSTRUCTED', ...
    'extra', sprintf('blame N = %d, M = %.4f, SD = %.4f; praise N = %d, M = %.4f, SD = %.4f', ...
    r.n1, r.m1, r.sd1, r.n2, r.m2, r.sd2));
pv1_stat(ctx, ids{2}, [label ': df'], round(r.df, 1), 'src', 'RECONSTRUCTED');
pv1_stat(ctx, ids{3}, [label ': P'], r.p, 'src', 'RECONSTRUCTED', 'isP', true);
end
