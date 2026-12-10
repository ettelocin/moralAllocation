function R = section1_choice(cfg, ctx, ana, rstats)
% SECTION1_CHOICE  Section 1. "Choices and gaze reflect both attributes and prior
% selection, regardless of framing".
%
% Sources
%   Fig. 1a, 1b        pipeline_lib/r/analysis_core.R, stacked and tagged a, b by pipeline_lib/r/run_analysis.R
%   Regression         Reconstructed in pipeline_lib/r/pv1_stats.R from the Results text.

pv1_banner(ctx, 1, 'Section 1. Choices and gaze reflect both attributes and prior selection, regardless of framing');

pv1_banner(ctx, 2, 'Basic full mixed-effects logistic regression without condition terms: choice is driven by both attributes and by preselection');
pv1_note(ctx, 'choseL ~ dL + dR + preSelect, random intercept and slopes by participant; pooled over the two framing conditions.');
pv1_note(ctx, 'dL, dR = left minus right life expectancy (years) and responsibility (percentage points); preselection +1 left, -1 right, 0 none.');
pv1_rstats(ctx, rstats, '^1\.B');

pv1_banner(ctx, 2, 'Figure 1');
T = ana.pDefault;
for c = 1:2
    k = strcmp(T.Condition, cfg.condNames{c});
    if ~any(k), continue, end
    pv1_stat(ctx, sprintf('1.6%d', c), sprintf('Fig. 1a: mean probability of choosing the preselected candidate, %s', cfg.condLabels{c}), ...
        mean(T.pDefault(k)), 'src', 'ANALYSIS', 'extra', sprintf('N = %d, SD = %.4f', sum(k), std(T.pDefault(k))));
end
pv1_note(ctx, 'Figure written: %s (.pdf and .png). Panel a is plot_hist_preselect; panel b is plot_hist_gaze_preselect (its statistics are in Section 4).', ...
    fullfile(cfg.figDirName, 'fig1_gaze'));
pv1_note(ctx, 'The choice curves are written separately as %s (.pdf and .png).', fullfile(cfg.figDirName, 'choice_curves'));
pv1_note(ctx, 'Colours: green = blameworthy, orange = praiseworthy.');

R = struct('stats', rstats(startsWith(rstats.id, "1."), :));
end
