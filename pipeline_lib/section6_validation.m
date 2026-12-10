function R = section6_validation(cfg, ctx, ddm, S2, gaze)
% SECTION6_VALIDATION  Section 6. "Model validation" (Supplementary Information: DDM Predictive Validity, parameter recovery,
% posterior predictive checks; no longer in the main text).
%
% Sources: everything is
% reconstructed from the Supplementary Results and the figure captions:
%   Odd/even cross-validation   fits to odd trials by pv1_ddm_fits.m (full static
%                               DDM and two-theta aDDM), statistics and Fig. S26
%                               in r/pv1_ddm_post.R
%   Parameter recovery, Fig. S10 simulate from the DDM estimates (aDDM; extended here to the static DDM and tDDM 2 and 3), refit
%                               (ddm/fit_ddms.R, subset "recovery"); read from the cache by r/pv1_ddm_post.R and ddm/recovery_lib.R
%   Posterior predictive checks Figs. S21 and S22 (r/pv1_ddm_post.R)
%   Gaze validations (pre-registered)  cascade, last and first fixation: r/pv1_gaze_prereg.R, Figs. S32 and S33
%   Psychophysics, Fig. S3      pv1_fig_s3.m, from the JAGS fit of the selected
%                               strategy model
% Without cached fits the lines below read NOT RUN.

pv1_banner(ctx, 1, 'Section 6. Model validation (Supplementary Information)');

pv1_banner(ctx, 2, 'Odd/even cross-validation: parameters from odd trials vs choices on even trials');
why = 'no cached fits to odd trials (RUN_FITS = false), or too few fitted participants for this statistic';
M = ctx.mv(startsWith(ctx.mv.id, "6.") & ~startsWith(ctx.mv.id, "6.G"), :);   % the 6.G ids belong to the gaze validations below (pv1_gaze_prereg.R)
pv1_stats_or_notrun(ctx, ddm, [cellstr(M.id) cellstr(M.label)], why);
pv1_note(ctx, 'Odd and even are counted over each participant''s retained trials in presentation order (Block, then Trial).');
pv1_note(ctx, 'The manuscript does not say how trials were numbered. Preselected-choice rate uses even preselection trials;');
pv1_note(ctx, 'the "higher" candidate rates use even trials on which the two candidates differ on that attribute.');
pv1_fig_note(cfg, ctx, 'figS26_odd_even_validation', 'it needs the aDDM fits to odd trials for at least 5 participants');

pv1_banner(ctx, 2, 'Parameter recovery (Fig. S10 and extensions)');
why = 'no cached recovery fits (RUN_FITS = false), or too few fitted participants for this statistic';
pars = {'a', 't', 'theta_life', 'theta_prob', 'v0', 'v_life', 'v_prob', 'v_default', 'z_beta_1', 'z_beta_2'};
items = cell(numel(pars), 2);
for i = 1:numel(pars)
    items(i, :) = {sprintf('6.4%d', i - 1), sprintf('Parameter recovery, %s: correlation of recovered with source value', pars{i})};
end
pv1_stats_or_notrun(ctx, ddm, items, why);
pv1_note(ctx, 'Reported in Supplementary Table S5 and Figs. S10 to S19: recovered against source value for the aDDM (Fig. S10), the full static DDM (= tDDM 1), tDDM 2 and tDDM 3 (Figs. S11 to S13) and the other DDMs, and for every model and parameter the correlation, slope, bias,');
pv1_note(ctx, 'RMSE, 95%% interval coverage of the source value and the convergence of the refits. Recovered value = mean over a source participant''s simulated datasets; the tDDM entry time is compared as |s| (the model uses |s|).');
pv1_note(ctx, 'Source values: the DDM estimates (%s). Datasets are simulated with each source participant''s own trials and gaze proportions (Euler scheme, step 0.5 ms, checked against the exact', cfg.paramDir);
pv1_note(ctx, 'first-passage distribution in ddm/recovery_simulator_check.R) and refitted with the same Stan file and settings as the main fits (4 chains, 4,000 iterations, 2,000 warm-up).');
pv1_note(ctx, 'Design run here: every Set A model fitted to participant data. 20 source participants x 10 datasets for the two-theta and one-theta aDDM, the four static DDMs (null, v-only, z-only, full = tDDM 1) and the odd-trial fits of the full static DDM and the two-theta aDDM (odd-trial design, odd-trial estimates as source);');
pv1_note(ctx, '10 source participants x 10 datasets for tDDM 2 and 3. Participants fixed in advance: the 10 of the clamp sensitivity check (1, 20, 39, 58, 77, 96, 115, 134, 153, 173), plus 10 more (10, 29, 48, 67, 86, 105, 124, 143, 162, 172).');
rm = fullfile(cfg.outDir, 'recovery_metrics.csv'); rf = fullfile(cfg.outDir, 'recovery_fits.csv');
if exist(rm, 'file') && exist(rf, 'file')
    Tr = readtable(rm, 'TextType', 'string'); Fz = readtable(rf, 'TextType', 'string');
    mods = unique(Tr.model, 'stable');
    pv1_note(ctx, 'Columns: r = correlation of recovered with source (across source participants); slope = regression of recovered on source; bias/SD = mean (recovered - source) in units of the SD of the source values;');
    pv1_note(ctx, 'RMSE; cover95 = share of refits whose 95%% interval contains the source value; post sd = mean posterior sd of the refits; spread = mean SD of the recovered values across a participant''s datasets (equals post sd when the posterior is calibrated).');
    for k = 1:numel(mods)
        fm = Fz(Fz.model == mods(k), :);
        pv1_note(ctx, ' ');
        pv1_note(ctx, '%s: %d recovery fits from %d source participants; R-hat >= 1.01 in %d fits, divergent transitions in %d fits, largest R-hat %.3f', mods(k), height(fm), numel(unique(fm.SubjectNumber)), sum(fm.max_rhat >= 1.01), sum(fm.n_div > 0), max(fm.max_rhat));
        pv1_note(ctx, '%-12s %6s %7s %8s %9s %8s %9s %9s', 'parameter', 'r', 'slope', 'bias/SD', 'RMSE', 'cover95', 'post sd', 'spread');
        x = Tr(Tr.model == mods(k) & Tr.subset == "all fits", :);
        for j = 1:height(x)
            pv1_note(ctx, '%-12s %6.3f %7.3f %+8.3f %9.4g %8.3f %9.4g %9.4g', x.par(j), x.r(j), x.slope(j), x.bias_in_source_sd(j), x.rmse(j), x.coverage95(j), x.mean_post_sd(j), x.within_sd_mean(j));
        end
    end
else
    pv1_note(ctx, 'NOT RUN: no recovery_metrics.csv (no cached recovery fits for any model).');
end
pv1_fig_note(cfg, ctx, 'figS10_addm_parameter_recovery', 'it needs the recovery fits');
figs9 = {'figS11_static_ddm_recovery', 'figS12_tddm2_recovery', 'figS13_tddm3_recovery', 'figS14_static_null_recovery', 'figS15_static_vonly_recovery', 'figS16_static_zonly_recovery', ...
    'figS17_addm_1theta_recovery', 'figS18_static_full_odd_recovery', 'figS19_addm_2theta_odd_recovery'};
for k = 1:numel(figs9), pv1_fig_note(cfg, ctx, figs9{k}, 'it needs the recovery fits'); end

pv1_banner(ctx, 2, 'Model recovery (not in the paper)');
mc = fullfile(cfg.outDir, 'model_recovery_confusion.csv'); mpf = fullfile(cfg.outDir, 'model_recovery_population.csv');
if exist(mc, 'file') && exist(mpf, 'file')
    pv1_note(ctx, 'Datasets are simulated from one model''s estimates (a source participant''s own design and gaze) and every rival of its family is fitted to the same datasets; the model with the lowest WAIC wins,');
    pv1_note(ctx, 'the rule the paper uses to classify participants. Rows: generating model. Columns: share of simulated datasets won by each model; correct = share won by the generating model; margin>2 = share won by it with a WAIC');
    pv1_note(ctx, 'advantage over its best rival above 2; median margin = median WAIC advantage of the generating model over its best rival. Families: preselection (null, v-only, z-only, full), attention (full, one-theta aDDM,');
    pv1_note(ctx, 'two-theta aDDM), timing (full = tDDM 1, tDDM 2, tDDM 3). 2 datasets per source participant; 20 source participants (10 where a tDDM is involved).');
    lab = containers.Map({'static_DDM_null_stan', 'static_DDM_vonly_stan', 'static_DDM_zonly_stan', 'static_DDM_full_stan', 'addm_1theta_stan_full', 'addm_2theta_att_full_stan', 'tddm_life_later_stan', 'tddm_prob_later_stan'}, ...
        {'null', 'v-only', 'z-only', 'full', 'aDDM-1', 'aDDM-2', 'tDDM-2', 'tDDM-3'});
    Cm = readtable(mc, 'TextType', 'string', 'TreatAsMissing', 'NA'); Pm = readtable(mpf, 'TextType', 'string', 'TreatAsMissing', 'NA');
    vn = Cm.Properties.VariableNames; fams = unique(Cm.family, 'stable');
    for k = 1:numel(fams)
        x = Cm(Cm.family == fams(k), :);
        pv1_note(ctx, ' ');
        pv1_note(ctx, 'Family %s', fams(k));
        mcols = {'static_DDM_null_stan', 'static_DDM_vonly_stan', 'static_DDM_zonly_stan', 'static_DDM_full_stan', 'addm_1theta_stan_full', 'addm_2theta_att_full_stan', 'tddm_life_later_stan', 'tddm_prob_later_stan'};
        mcols = mcols(ismember(mcols, vn)); mcols = mcols(cellfun(@(c) ~all(isnan(x.(c))), mcols));   % only the models of this family (the table has NaN for non-members)
        hdr = sprintf('%-9s %8s', 'generated', 'datasets'); for j = 1:numel(mcols), hdr = [hdr sprintf(' %8s', lab(mcols{j}))]; end %#ok<AGROW>
        pv1_note(ctx, '%s %8s %9s %12s', hdr, 'correct', 'margin>2', 'median margin');
        for i = 1:height(x)
            row = sprintf('%-9s %8d', lab(char(x.gen(i))), x.n_datasets(i)); for j = 1:numel(mcols), row = [row sprintf(' %8.3f', x.(mcols{j})(i))]; end %#ok<AGROW>
            pv1_note(ctx, '%s %8.3f %9.3f %12.2f', row, x.correct(i), x.correct_by_gt2(i), x.median_margin(i));
        end
        p = Pm(Pm.family == fams(k), :);
        pv1_note(ctx, 'Population level (WAIC summed over participants, one summed comparison per dataset index; the paper sums WAIC the same way): the generating model has the lowest summed WAIC in %d of %d comparisons.', sum(strcmpi(string(p.gen_wins), "true")), height(p));
    end
    pv1_note(ctx, ' ');
    pv1_note(ctx, 'Per-comparison detail (winner and summed WAIC differences) is in model_recovery_population.csv, per dataset in model_recovery_fits.csv (both in the output folder).');
else
    pv1_note(ctx, 'NOT RUN: no model-recovery fits (or no simulated dataset fitted by every model of a family) in the cache.');
end

pv1_banner(ctx, 2, 'Posterior predictive checks (Figs. S21 and S22)');
why = 'no cached fits with posterior draws (RUN_FITS = false), or too few fitted participants for this statistic';
pv1_stats_or_notrun(ctx, ddm, pv1_ppc_items('6.5', 'PPC, full static DDM (Fig. S21)'), why);
pv1_stats_or_notrun(ctx, ddm, pv1_ppc_items('6.6', 'PPC, two-theta aDDM (Fig. S22)'), why);
pv1_note(ctx, 'Simulated datasets per participant: %d (the supplement uses 300).', cfg.ppcDraws);
pv1_fig_note(cfg, ctx, 'figS21_ddm_ppc', 'it needs the full static DDM fits');
pv1_fig_note(cfg, ctx, 'figS22_addm_ppc', 'it needs the two-theta aDDM fits');
pv1_note(ctx, 'Figs. S8 and S9 (tDDM checks) are listed in Section 3.');

pv1_banner(ctx, 2, 'Convergence of the DDM fits (the supplement states that all R-hat values were below 1.01)');
if any(startsWith(ddm.id, "6.9."))
    pv1_rstats(ctx, ddm, '^6.9.');
else
    pv1_note(ctx, 'NOT RUN: no cached DDM fits (RUN_FITS = false). The estimate files do not include R-hat.');
end

pv1_banner(ctx, 2, 'Gaze validations from the pre-registration: gaze cascade, last fixation, first fixation (Figs. S32 and S33)');
pv1_note(ctx, 'Chosen-candidate gaze uses whole candidates (icon, life expectancy, responsibility and the check box with the preselection tick). Last and first fixation are the very last and very first dwell; dwells end at the response.');
pv1_note(ctx, 'Cascade: likelihood of gaze on the chosen candidate in 25 ms bins over the last 2.5 s before the response (also trial-normalised, 100 bins, and the first 2.5 s of the trial), participant means then across participants.');
pv1_note(ctx, 'Difficulty = |relative value| from each participant''s logistic fit on the two attribute differences, split at the participant''s median. Last and first fixation enter the main choice regression as the side (+0.5 left, -0.5 right).');
pv1_rstats(ctx, gaze, '^6\.G');
pv1_fig_note(cfg, ctx, 'figS32_gaze_cascade', 'the gaze analysis did not run');
pv1_fig_note(cfg, ctx, 'figS33_last_fixation', 'the gaze analysis did not run');

pv1_banner(ctx, 2, 'Psychophysics (Fig. S3)');
if pv1_fig_s3(cfg, ctx, S2)
    pv1_note(ctx, 'Figure written: %s (.pdf and .png). RECONSTRUCTED from the caption.', ...
        fullfile(cfg.figDirName, 'figS3_psychophysics'));
else
    pv1_note(ctx, 'Figure figS3_psychophysics NOT PRODUCED: it needs the JAGS fits of the selected strategy model (%s).', S2.reason);
end

R = struct('stats', ddm(startsWith(ddm.id, "6."), :));
end
