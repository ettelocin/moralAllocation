function R = section3_tddm(cfg, ctx, ddm)
% SECTION3_TDDM  Section 3. "Responsibility information enters the decision
% process after life expectancy".
%
% Sources: the models are
% reconstructions from the supplement (ddm/models/tddm_*_stan.stan) and every line of this
% section is labelled GUESS: the supplement states only that the later
% attribute's difference is zero before time |s|.
%   tDDM 1  as written in the supplement it is the full static DDM of
%           Section 4, so that fit is reused (static_DDM_full_stan.stan)
%   tDDM 2  tddm_life_later_stan.stan
%   tDDM 3  tddm_prob_later_stan.stan
% Fits are run by pv1_ddm_fits.m; statistics and Figs. S8 and S9 by
% r/pv1_ddm_post.R. Without cached fits the lines below read NOT RUN.
%
% PARTICIPANT 166 IS EXCLUDED from the tDDM 2 results and from the tDDM 1/2/3 comparison (decision 2026-10-18). The tDDM 2 entry
% time s of this participant is not identified (the longest response time is 3.31 s and the fitted s sits at the end of the data), so the life-expectancy coefficient follows
% its prior and the sampler is stuck (R-hat about 1e12; reruns and a guarded likelihood do not fix it; Supplementary Information, 'Participant exclusion from tDDM'). The exclusion is applied in
% r/pv1_ddm_post.R (excl_tddm). Participant 166 is not in the 161-participant process-model sample and stays in every other analysis.

pv1_banner(ctx, 1, 'Section 3. Responsibility information enters the decision process after life expectancy');
why = 'no cached tDDM fits (RUN_FITS = false), or too few fitted participants for this statistic; the tDDM Stan files are reconstructions';

pv1_banner(ctx, 2, 'Time-dependent DDMs: summed WAIC (Supplementary Table S3)');
pv1_stats_or_notrun(ctx, ddm, {'3.01', 'tDDM 1 baseline: summed WAIC'; ...
    '3.02', 'tDDM 2 life expectancy later: summed WAIC'; ...
    '3.03', 'tDDM 3 responsibility later: summed WAIC'}, why, 'GUESS');
pv1_note(ctx, 'NOTE: participant 166 is excluded from this comparison and from every tDDM 2 result (171 participants, not 172): the entry time of life expectancy is');
pv1_note(ctx, 'not identified for this participant (longest RT 3.31 s, fitted s at the end of the data; sampler stuck, R-hat about 1e12; reruns fail identically).');
pv1_note(ctx, 'See the Supplementary Information (Participant exclusion from tDDM). The 161-participant sample does not contain 166.');

pv1_banner(ctx, 2, 'Effect sizes for the tDDM WAIC comparison, and the share of participants best fit by each tDDM');
pv1_rstats(ctx, ddm, '^3\.2');
pv1_note(ctx, 'Effect sizes (added): standard errors treat participants as the independent units: SE = sqrt(n) x SD across participants of the per-participant WAIC (or of the per-participant difference).');
pv1_note(ctx, 'Advantage of model A over B = WAIC_B - WAIC_A (positive = A better). dz = mean / SD of the per-participant advantage. Clearly best = WAIC lower by more than 2 than every other model in the set.');

pv1_banner(ctx, 2, 'Entry latency of the later attribute');
pv1_stats_or_notrun(ctx, ddm, {'3.04', 'Entry latency of responsibility after life expectancy (s): mean'; ...
    '3.05', 'Entry latency: SD'; '3.06', 'Entry latency: test against zero, P'; ...
    '3.07', 'Entry latency of life expectancy in tDDM 2 (s): mean'}, why, 'GUESS');
pv1_note(ctx, 'The supplement reports the mean latency only. It gives no SD and no test against zero.');
pv1_note(ctx, 'It is Table 2 in the manuscript and Table S3 in the supplement.');

pv1_banner(ctx, 2, 'Exploratory: is the attribute looked at first the attribute that enters first? (first gaze and entry latency)');
pv1_stats_or_notrun(ctx, ddm, {...
    '3.08', 'First gaze: share of trials with responsibility looked at first, mean across participants'; ...
    '3.09', 'First gaze: share of trials with responsibility looked at first, SD across participants'; ...
    '3.10', 'First gaze: proportion of participants who look at responsibility first on most trials'; ...
    '3.11', 'First gaze and entry-time difference (tDDM 3 minus tDDM 2): Spearman rho'; ...
    '3.11p', 'First gaze and entry-time difference (tDDM 3 minus tDDM 2): P'; ...
    '3.11b', 'First gaze and entry-time difference (tDDM 3 minus tDDM 2): slope per SD of the share, adjusted for condition'; ...
    '3.12', 'First gaze and WAIC advantage of tDDM 3 over tDDM 2: Spearman rho'; ...
    '3.12p', 'First gaze and WAIC advantage of tDDM 3 over tDDM 2: P'; ...
    '3.12b', 'First gaze and WAIC advantage of tDDM 3 over tDDM 2: slope per SD of the share, adjusted for condition'; ...
    '3.13', 'First gaze and entry time of responsibility in tDDM 3: Spearman rho'; ...
    '3.13p', 'First gaze and entry time of responsibility in tDDM 3: P'; ...
    '3.13b', 'First gaze and entry time of responsibility in tDDM 3: slope per SD of the share, adjusted for condition'; ...
    '3.14', 'First gaze and entry time of life expectancy in tDDM 2: Spearman rho'; ...
    '3.14p', 'First gaze and entry time of life expectancy in tDDM 2: P'; ...
    '3.14b', 'First gaze and entry time of life expectancy in tDDM 2: slope per SD of the share, adjusted for condition'; ...
    '3.15', 'Entry times of tDDM 2 and tDDM 3 across participants: Spearman rho'; ...
    '3.16', 'Share of participants better fit by tDDM 3 (responsibility later)'; ...
    '3.17', 'Agreement of the majority first-looked attribute with the better-fitting tDDM (share of participants)'}, why, 'GUESS');
pv1_note(ctx, 'Not preregistered. The tDDMs use no gaze. Per participant: share of retained trials whose first dwell on an attribute was on responsibility, against the entry times and WAIC of tDDM 2 and 3 (participant 166 excluded).');
pv1_note(ctx, 'CAVEAT: the entry times of tDDM 2 and tDDM 3 are negatively correlated across participants (3.15), so the four tests are not independent. Per-participant values: first_gaze_vs_latency.csv in the tables folder.');

pv1_banner(ctx, 2, 'Supplementary Figs. S8 and S9 (posterior predictive checks)');
pv1_stats_or_notrun(ctx, ddm, pv1_ppc_items('6.7', 'PPC, tDDM 2 life expectancy later (Fig. S8)'), why, 'GUESS');
pv1_stats_or_notrun(ctx, ddm, pv1_ppc_items('6.8', 'PPC, tDDM 3 responsibility later (Fig. S9)'), why, 'GUESS');
pv1_fig_note(cfg, ctx, 'figS8_tddm_life_later_ppc', 'it needs the tDDM fits');
pv1_fig_note(cfg, ctx, 'figS9_tddm_prob_later_ppc', 'it needs the tDDM fits');

R = struct('stats', ddm(startsWith(ddm.id, "3."), :));
end

