% New code: author N. Sullivan. Questions: n.sullivan@lse.ac.uk
function R = section5_strategy(cfg, ctx, D)
% SECTION5_STRATEGY  Section 5. "Consequences and responsibility are combined
% additively, with diminishing returns to life expectancy".
%
% Sources
%   36 JAGS models  strategy/models_final/kidney_decisions_IND_*.txt, fitted per participant by
%                   strategy/fit_strategy_models.R (one JAGS run per participant)
%   Everything after the fits (ranking, Table 2, comparisons, Fig. S2): this script.
%
% The fits need JAGS. This script reads the fits (strategy/estimates_final); with RUN_FITS it first runs
% strategy/fit_strategy_models.R for participants without a fit.

pv1_banner(ctx, 1, 'Section 5. Consequences and responsibility are combined additively, with diminishing returns to life expectancy');

L = dir(fullfile(cfg.analysisDir, 'kidney_decisions_IND_*.txt'));
models = regexprep({L.name}', '^kidney_decisions_IND_(\w\w\d)\.txt$', '$1');
haveJags = ~isempty(cfg.jagsVersion);

% Participants entering the fits. Table 2 reports t(170), i.e. 172 participants, so the participants present in
% the raw-derived trial table (pv1_build_trials.m) are used.
lb = dir(fullfile(cfg.rawBlameDir,  '*_WRKdata.csv'));
lp = dir(fullfile(cfg.rawPraiseDir, '*_WRKdata.csv'));
subjD = unique(D.SubjectNumber);
valid = {ismember((1:numel(lb))', subjD), ismember(numel(lb) + (1:numel(lp))', subjD)};

complete = false;
why = 'the strategy-model fits are not complete (run strategy/run_all_fits.R, or set RUN_FITS)';
getStats = [];
srcNote = '';
% strategy/fit_strategy_models.R: one JAGS run per participant, catch trials and out-of-range response times
% excluded (trials = clean), dispersed starting values, DIC with pD at the posterior mean, WAIC.
if (cfg.RUN_FITS || cfg.SMOKE_TEST) && haveJags
    kv = @(k, v) sprintf('%s=%s', k, string(v));
    if isempty(cfg.subjects), subjArg = 'all'; else, subjArg = char(strjoin(string(cfg.subjects), ',')); end
    pv1_rscript(cfg, ctx, fullfile(cfg.strategyDir, 'fit_strategy_models.R'), kv('raw', cfg.rawDir), kv('models', cfg.analysisDir), ...
        kv('cache', fullfile(cfg.modelCacheRoot, 'strategy_r')), kv('estimates', cfg.strategyEstimatesDir), ...
        kv('participants', fullfile(cfg.cacheDir, 'participants.csv')), kv('subjects', subjArg), ...
        kv('trials', cfg.strategy.trials), kv('rt_min', cfg.excl.rtMin), kv('rt_max', cfg.excl.rtMax), kv('inits', cfg.strategy.inits), ...
        kv('chains', cfg.jags.nchains), kv('burnin', cfg.jags.nburnin), kv('samples', cfg.jags.nsamples), kv('thin', cfg.strategy.thin), ...
        kv('seed', cfg.SEED), kv('cores', cfg.stan.cores));
end
E = pv1_load_strategy(cfg, D);
if E.complete
    complete = true; why = ''; getStats = E.stats;
    srcNote = sprintf('fitted by strategy/fit_strategy_models.R (%s)', cfg.strategyEstimatesDir);
elseif E.nFits > 0
    pv1_note(ctx, 'Strategy-model fits made in R: %d of %d model-by-participant fits found in %s; not used until complete.', ...
        E.nFits, 36 * numel(subjD), cfg.strategyEstimatesDir);
end
if complete, pv1_note(ctx, 'Strategy-model fits in use: %s.', srcNote); end
if complete && strcmp(cfg.strategyFits, 'all_trials_final')
    pv1_note(ctx, 'FITS IN USE (strategy/estimates_final): all 351 recorded trials per participant (catch trials and slow or fast responses included), 36 models x 172 participants, JAGS, burn-in 1,000 and 5,000 samples per chain.');
    pv1_note(ctx, 'The fits of the first runs (3 chains, dispersed starts) were checked chain by chain: in many fits of the weaker models some chains sit in a much worse local mode (deviance 100 or more above the best chain) and');
    pv1_note(ctx, 'the BIC, DIC and WAIC of such a fit are inflated because they average over all chains. Fits whose chains differ are refitted with a 12-chain pilot to find the better mode, 6 chains started there, chains more than 10 deviance');
    pv1_note(ctx, 'units above the best chain dropped, at least 3 chains kept. Details and counts: strategy/README.txt. The leading models are almost unaffected; weaker models improve (see below).');
    fpv = fullfile(cfg.strategyEstimatesDir, 'fit_provenance.csv'); ftt = fullfile(cfg.strategyEstimatesDir, 'strategy_model_totals_before_after.csv');
    if isfile(fpv)
        Pv = readtable(fpv, 'TextType', 'string'); srcs = unique(Pv.source, 'stable'); sline = '';
        for k = 1:numel(srcs), sline = [sline sprintf('%s %d; ', srcs(k), sum(Pv.source == srcs(k)))]; end %#ok<AGROW>
        sf = Pv.still_flagged; if ~islogical(sf), sf = strcmpi(string(sf), "TRUE"); end
        pv1_note(ctx, 'Fits by source: %s %d fits still flagged (a chain in a worse mode and no refit passed the rule; all in weak models: %s).', sline, sum(sf), strjoin(unique(Pv.model(sf)), ', '));
        lead = {'NA2', 'NA4', 'NA0', 'NA1', 'NA5', 'AA0', 'NA3', 'AA3'};
        pv1_note(ctx, 'Leading models: fits (of 172) with deviance R-hat above 1.01, and summed BIC and DIC over 172 participants before and after the refits (before = the first 3-chain fits):');
        pv1_note(ctx, '%-6s %10s %10s %10s %10s %10s', 'model', 'R-hat>1.01', 'BIC before', 'BIC after', 'DIC before', 'DIC after');
        if isfile(ftt), Tt = readtable(ftt, 'TextType', 'string'); else, Tt = []; end
        for k = 1:numel(lead)
            nr = sum(Pv.model == lead{k} & Pv.rhat_deviance > 1.01);
            if ~isempty(Tt), j = find(Tt.model == lead{k}, 1); pv1_note(ctx, '%-6s %10d %10.0f %10.0f %10.0f %10.0f', lead{k}, nr, Tt.BIC_orig(j), Tt.BIC_comb(j), Tt.DIC_orig(j), Tt.DIC_comb(j));
            else, pv1_note(ctx, '%-6s %10d', lead{k}, nr); end
        end
        if ~isempty(Tt)
            [~, ob] = sort(Tt.BIC_comb); [~, od] = sort(Tt.DIC_comb);
            pv1_note(ctx, 'Summed BIC over 172 participants, lowest six after the refits: %s.', strjoin(arrayfun(@(i) sprintf('%s %.0f', Tt.model(i), Tt.BIC_comb(i)), ob(1:6)', 'UniformOutput', false), '; '));
            pv1_note(ctx, 'Summed DIC over 172 participants, lowest six after the refits: %s.', strjoin(arrayfun(@(i) sprintf('%s %.0f', Tt.model(i), Tt.DIC_comb(i)), od(1:6)', 'UniformOutput', false), '; '));
            if ismember('WAIC_nophi', Tt.Properties.VariableNames)
                [~, ow] = sort(Tt.WAIC_nophi);
                pv1_note(ctx, 'Summed WAIC over 172 participants, lowest six: %s.', strjoin(arrayfun(@(i) sprintf('%s %.0f', Tt.model(i), Tt.WAIC_nophi(i)), ow(1:6)', 'UniformOutput', false), '; '));
            end
            pv1_note(ctx, 'Differences between the leaders are small (about 0.1 BIC unit per participant between the best two); whether BIC can recover the generating model at this size is tested by the model recovery below (Supplementary Table S7; the paper''s criterion is WAIC).');
        end
    end
end

%% DIC and BIC per model per condition; ranking
pv1_banner(ctx, 2, '36 decision-strategy models: DIC and mean individual BIC per model per condition');
pv1_note(ctx, 'Trials: %s. DIC = Dbar + pD with pD = Dbar - D(posterior mean choice probabilities), summed over participants.', cfg.strategy.trials);
pv1_note(ctx, 'An alternative DIC (Dbar - min D) is in strategy_model_table.csv as DIC_alt. BIC = -2 LL + k log N.');
dic = nan(numel(models), 2); bic = nan(numel(models), 2); waic = nan(numel(models), 2);
if complete
    for i = 1:numel(models)
        for c = 1:2
            S = struct('stats', getStats(models{i}, c));
            dic(i, c) = S.stats.dic;
            bic(i, c) = mean(S.stats.BIC);
            waic(i, c) = local_field(S.stats, 'waic');
            pv1_stat(ctx, sprintf('5.W%d.%s', c, models{i}), sprintf('Model %s, %s: summed WAIC', models{i}, cfg.condLabels{c}), waic(i, c), 'src', 'ANALYSIS', 'extra', sprintf('N = %d', numel(S.stats.BIC)));
            pv1_stat(ctx, sprintf('5.8%d.%s', c, models{i}), ...
                sprintf('Model %s, %s: DIC', models{i}, cfg.condLabels{c}), dic(i, c), 'src', 'ANALYSIS', ...
                'extra', local_if(isfield(S.stats, 'waic'), sprintf('summed over participants; WAIC %.1f', local_field(S.stats, 'waic'))));
            pv1_stat(ctx, sprintf('5.9%d.%s', c, models{i}), ...
                sprintf('Model %s, %s: mean individual BIC', models{i}, cfg.condLabels{c}), bic(i, c), ...
                'src', 'ANALYSIS', 'extra', sprintf('N = %d', numel(S.stats.BIC)));
        end
    end
    pv1_banner(ctx, 2, 'Model ranking: five lowest summed WAIC per condition (WAIC is the criterion of the paper; BIC and DIC are reported in the tables only)');
    for c = 1:2
        [b, o] = sort(waic(:, c));
        for r = 1:5
            pv1_note(ctx, '%s rank %d: model %s, summed WAIC %.1f', cfg.condLabels{c}, r, models{o(r)}, b(r));
        end
    end
    pv1_banner(ctx, 2, 'For the tables: five lowest mean individual BIC per condition');
    for c = 1:2
        [b, o] = sort(bic(:, c));
        for r = 1:5
            pv1_note(ctx, '%s rank %d: model %s, mean BIC %.2f', cfg.condLabels{c}, r, models{o(r)}, b(r));
        end
    end
else
    pv1_note(ctx, 'NOT RUN (%s). 72 fits (36 models x 2 conditions) are needed.', why);
end
% Manuscript values (Supplementary Results). Code names: N.4 Addition = NA4, A.0 = AA0, N.2 = NA2, N.5 = NA5.
ms = {'5.01', 'NA4', 1; '5.02', 'AA0', 1; '5.03', 'NA2', 1; '5.04', 'NA4', 2; '5.05', 'NA2', 2; '5.06', 'NA5', 2};
for k = 1:size(ms, 1)
    v = bic(strcmp(models, ms{k, 2}), ms{k, 3});
    pv1_stat(ctx, ms{k, 1}, sprintf('%s: mean BIC of model %s', cfg.condLabels{ms{k, 3}}, ms{k, 2}), v, ...
        'src', 'ANALYSIS', 'notrun', why, 'extra', 'assuming the Addition variant');
end

%% Table 2 and between-condition comparisons (selected model N.3 = NA3)
pv1_banner(ctx, 2, 'Table 2: parameters of the selected model (N.3, Addition; code name NA3; phi-free, final fits)');
% manuscript symbol, field in stats.mean, unbiased value ([] = none), first id of the mean/SD block, first id of the comparison block
par = {'rho', 'p', [], 10, 40; 'q', 'q', [], 14, 45; 'alpha', 'alpha', 1, 18, 53; ...
       'beta', 'beta', 1, 22, 49; 'theta', 'theta', [], 100, 104; 'tau', 'r', 0, 26, 57};   % N.3 has theta and no phi (ids 100 and 104 on are new, not in the manuscript list)
est = cell(1, 2);
if complete
    for c = 1:2
        S = struct('stats', getStats('NA3', c));
        est{c} = S.stats.mean;
        if isfield(S.stats, 'paramSource') && ~isempty(S.stats.paramSource)
            pv1_note(ctx, '%s: parameters of NA3 from the %s.', cfg.condLabels{c}, S.stats.paramSource);
        end
    end
end
for k = 1:size(par, 1)
    x = cell(1, 2);
    for c = 1:2
        if complete, x{c} = est{c}.(par{k, 2})(:); else, x{c} = NaN; end
        pv1_stat(ctx, sprintf('5.%02d', par{k, 4} + 2 * (c - 1)), sprintf('Table 2: %s %s mean', par{k, 1}, cfg.condNames{c}), ...
            mean(x{c}), 'notrun', why, 'extra', local_if(complete, sprintf('N = %d', numel(x{c}))));
        pv1_stat(ctx, sprintf('5.%02d', par{k, 4} + 2 * (c - 1) + 1), sprintf('Table 2: %s %s SD', par{k, 1}, cfg.condNames{c}), ...
            std(x{c}), 'notrun', why);
        if ~isempty(par{k, 3})
            if complete
                [~, p, ~, st] = ttest(x{c}, par{k, 3});
            else
                p = NaN; st = struct('tstat', NaN, 'df', NaN);
            end
            id = sprintf('5.3%d.%s', 4 + c, par{k, 1});
            if strcmp(par{k, 1}, 'beta') && c == 2, id = '5.34'; end
            pv1_stat(ctx, id, sprintf('Table 2: %s %s vs unbiased value %g: P', par{k, 1}, cfg.condNames{c}, par{k, 3}), ...
                p, 'isP', true, 'upper', true, 'notrun', why, 'extra', local_if(complete, sprintf('one-sample t(%g) = %.3f', st.df, st.tstat)));   % the paper reports these as Ps < 0.001
        end
    end
end

pv1_banner(ctx, 2, 'Convergence of the selected model (the supplement states that all R values were below 1.01)');
for c = 1:2
    rh = NaN; nPar = 0; nBelow = 0;
    if complete
        S = struct('stats', getStats('NA3', c));
        if isfield(S.stats, 'Rhat')
            v = [];
            for f = {'p', 'q', 'alpha', 'beta', 'theta', 'r'}
                if isfield(S.stats.Rhat, f{1}), v = [v; S.stats.Rhat.(f{1})(:)]; end %#ok<AGROW>
            end
            rh = max(v); nPar = numel(v); nBelow = sum(v < 1.01);
        end
    end
    pv1_stat(ctx, sprintf('5.7%d', 4 + c), sprintf('Model NA3, %s: largest R-hat over the participant-level parameters', cfg.condLabels{c}), ...
        rh, 'src', 'ANALYSIS', 'notrun', why, 'extra', local_if(complete, sprintf('%d of %d values below 1.01; R-hat as returned by the fitting code', nBelow, nPar)));
end

%% theta of NA3 at or near its bounds (Supplementary Methods, parameter recovery of the strategy models)
% Maximum-likelihood estimates (strategy/estimates_ml), all included participants. The SI states that theta is at or near a bound for most participants,
% which is why theta is not recovered and Table 2 reports medians next to means.
pv1_banner(ctx, 2, 'theta of NA3 at or near its bounds (maximum-likelihood estimates; Supplementary Methods, parameter recovery)');
fth = fullfile(cfg.strategyDir, 'estimates_ml', 'NA3_param_ml.csv');
if isfile(fth)
    Mt = readtable(fth); nT = height(Mt); nearB = Mt.theta < 0.02 | Mt.theta > 0.98;
    pv1_stat(ctx, '5.T1', sprintf('NA3 maximum-likelihood fits: participants with theta below 0.02 or above 0.98 (of %d)', nT), sum(nearB), 'src', 'ANALYSIS', 'extra', sprintf('%d below 0.02, %d above 0.98', sum(Mt.theta < 0.02), sum(Mt.theta > 0.98)));
    pv1_stat(ctx, '5.T2', 'NA3 maximum-likelihood fits: percentage of participants with theta below 0.02 or above 0.98', 100 * mean(nearB), 'src', 'ANALYSIS');
    pv1_stat(ctx, '5.T3', 'NA3 maximum-likelihood fits: participants with theta exactly at the upper bound of 1', sum(Mt.theta >= 1 - 1e-4), 'src', 'ANALYSIS');
else
    pv1_note(ctx, 'NOT RUN: no maximum-likelihood estimates (%s).', fth);
end

pv1_banner(ctx, 2, 'Between-condition parameter comparisons (blame minus praise)');
pv1_note(ctx, 'The manuscript reports b, s.e. and t(170); a two-sample t test with pooled variance gives the same quantities.');
for k = 1:size(par, 1)
    if complete
        x1 = est{1}.(par{k, 2})(:); x2 = est{2}.(par{k, 2})(:);
        [~, p, ~, st] = ttest2(x1, x2);
        b = mean(x1) - mean(x2); se = b / st.tstat; t = st.tstat; df = st.df;
    else
        b = NaN; se = NaN; t = NaN; df = NaN; p = NaN;
    end
    id0 = par{k, 5};
    hasDf = strcmp(par{k, 1}, 'rho');   % MANUSCRIPT_VALUES.csv lists df once (id 6.43)
    pv1_stat(ctx, sprintf('5.%02d', id0),     sprintf('Blame vs praise %s: b', par{k, 1}), b, 'notrun', why);
    pv1_stat(ctx, sprintf('5.%02d', id0 + 1), sprintf('Blame vs praise %s: SE', par{k, 1}), se, 'notrun', why);
    pv1_stat(ctx, sprintf('5.%02d', id0 + 2), sprintf('Blame vs praise %s: t', par{k, 1}), t, 'notrun', why, ...
        'extra', local_if(complete, sprintf('df = %g', df)));
    if hasDf
        pv1_stat(ctx, '5.43', 'Blame vs praise rho: df', df, 'notrun', why);
        pv1_stat(ctx, '5.44', 'Blame vs praise rho: P', p, 'isP', true, 'notrun', why);
    else
        pv1_stat(ctx, sprintf('5.%02d', id0 + 3), sprintf('Blame vs praise %s: P', par{k, 1}), p, 'isP', true, 'notrun', why);
    end
end

%% Recovery for the strategy models (Supplementary Information: Tables S6, S7; Figs. S5 to S7, S20)
pv1_banner(ctx, 2, 'Recovery checks for the strategy models (Supplementary Tables S6, S7)');
recBase = fullfile(cfg.modelCacheRoot, 'strategy_recovery_nophi_waic'); recOut = fullfile(cfg.outDir, 'strategy_recovery_nophi_waic');
if isfolder(recBase)
    pv1_rscript(cfg, ctx, fullfile(cfg.strategyDir, 'recovery_summary.R'), 'phase=both', 'rule=WAIC', ['root=' cfg.root], ['out=' recOut], ['figdir=' cfg.figDir], ['base=' recBase]);
    pv1_note(ctx, 'Parameter recovery for N.3 (the selected model), N.2 and N.4, and model recovery for seven generating models (N.0 to N.5 and A.3), each compared with eight models (N.0 to N.5, A.3, A.0) by WAIC.');
    pv1_note(ctx, 'Datasets are simulated from the generating model''s per-participant maximum-likelihood parameters, with that participant''s own trials (all 351 recorded), and refitted with the final protocol');
    pv1_note(ctx, '(pilot chains for informed starts, 6 chains, chains more than 10 deviance units above the best dropped). 20 source participants (10 blame, 10 praise; the same as for the DDM recovery).');
    pv1_note(ctx, 'Parameter recovery: 10 datasets per participant; model recovery: 2 datasets per participant.');
    fpS = fullfile(recOut, 'param_recovery_summary.csv');
    if isfile(fpS)
        Sp = readtable(fpS, 'TextType', 'string', 'TreatAsMissing', 'NA'); gens = unique(Sp.gen, 'stable');
        pv1_note(ctx, 'Columns: r = correlation of the recovered with the source value across source participants (recovered value = mean over a participant''s datasets); slope; bias/SD = mean (recovered - source) in source SDs; RMSE;');
        pv1_note(ctx, 'cover95 = share of refits with the source value within posterior mean +- 1.96 posterior sd (approximate: the cache keeps mean and sd); post sd = mean posterior sd; spread = mean SD of the recovered values across a participant''s datasets.');
        pv1_note(ctx, 'The additive models are phi-free (p, q, r are on the log-odds scale); sources are per-participant maximum-likelihood parameters (strategy/make_recovery_sources_ml.R), not posterior means.');
        Fi = []; if isfile(fullfile(recOut, 'param_recovery_fitinfo.csv')), Fi = readtable(fullfile(recOut, 'param_recovery_fitinfo.csv'), 'TextType', 'string'); end
        for k = 1:numel(gens)
            x = Sp(Sp.gen == gens(k), :);
            pv1_note(ctx, ' ');
            if ~isempty(Fi), fk = Fi(Fi.gen == gens(k), :); pv1_note(ctx, 'Strategy model %s: %d recovery fits from %d source participants; deviance R-hat above 1.01 in %d fits; chains kept per fit: minimum %d.', gens(k), height(fk), numel(unique(fk.SubjectNumber)), sum(fk.rhat_dev > 1.01), min(fk.chains_kept));
            else, pv1_note(ctx, 'Strategy model %s: %d source participants.', gens(k), max(x.n_participants)); end
            pv1_note(ctx, '%-9s %6s %7s %8s %9s %8s %9s %9s', 'parameter', 'r', 'slope', 'bias/SD', 'RMSE', 'cover95', 'post sd', 'spread');
            for j = 1:height(x)
                pv1_note(ctx, '%-9s %6.3f %7.3f %+8.3f %9.4g %8.3f %9.4g %9.4g', x.par(j), x.r(j), x.slope(j), x.bias_in_source_sd(j), x.rmse(j), x.cover95_approx(j), x.mean_post_sd(j), x.within_sd_mean(j));
            end
        end
    else
        pv1_note(ctx, 'NOT RUN: no parameter-recovery fits for the strategy models in %s.', recBase);
    end
    fcB = fullfile(recOut, 'model_recovery_confusion_WAIC.csv'); fpB = fullfile(recOut, 'model_recovery_population_WAIC.csv');
    if isfile(fcB) && isfile(fpB)
        Cm = readtable(fcB, 'TextType', 'string', 'TreatAsMissing', 'NA'); Pm = readtable(fpB, 'TextType', 'string');
        vn = Cm.Properties.VariableNames; mcols = setdiff(vn, {'gen', 'n_datasets', 'correct', 'correct_by_gt2', 'median_margin'}, 'stable');
        pv1_note(ctx, ' ');
        pv1_note(ctx, 'Model recovery: share of simulated datasets won by each model (lowest WAIC, the paper''s rule). Rows: generating model; correct = share won by the generating model; margin>2 = share won with a WAIC advantage over the best rival above 2.');
        hdr = sprintf('%-9s %8s', 'generated', 'datasets'); for j = 1:numel(mcols), hdr = [hdr sprintf(' %6s', mcols{j})]; end %#ok<AGROW>
        pv1_note(ctx, '%s %8s %9s %12s', hdr, 'correct', 'margin>2', 'median margin');
        for i = 1:height(Cm)
            row = sprintf('%-9s %8d', Cm.gen(i), Cm.n_datasets(i)); for j = 1:numel(mcols), row = [row sprintf(' %6.3f', Cm.(mcols{j})(i))]; end %#ok<AGROW>
            pv1_note(ctx, '%s %8.3f %9.3f %12.2f', row, Cm.correct(i), Cm.correct_by_gt2(i), Cm.median_margin(i));
        end
        pv1_note(ctx, 'Population level (WAIC summed over the source participants, one comparison per dataset index): the generating model has the lowest summed WAIC in %d of %d comparisons.', sum(Pm.winner == Pm.gen), height(Pm));
        for crit = {'BIC', 'DIC'}
            f2 = fullfile(recOut, ['model_recovery_confusion_' crit{1} '.csv']);
            if isfile(f2), C2 = readtable(f2, 'TextType', 'string', 'TreatAsMissing', 'NA'); pv1_note(ctx, 'Share of datasets won by the generating model with %s: %s.', crit{1}, strjoin(arrayfun(@(i) sprintf('%s %.2f', C2.gen(i), C2.correct(i)), (1:height(C2))', 'UniformOutput', false), '; ')); end
        end
        fpw = fullfile(recOut, 'model_recovery_pairwise_WAIC.csv');
        if isfile(fpw), Pw = readtable(fpw, 'TextType', 'string'); for i = 1:height(Pw), pv1_note(ctx, 'NA2 against NA4 on datasets generated by %s: NA2 has the lower WAIC in %.2f of %d datasets (median WAIC difference NA4 minus NA2: %.1f).', Pw.gen(i), Pw.NA2_beats_NA4(i), Pw.datasets(i), Pw.median_diff_NA4_minus_NA2(i)); end, end
    else
        pv1_note(ctx, ' ');
        pv1_note(ctx, 'Model recovery for the strategy models: NOT RUN yet (no complete simulated dataset in %s).', fullfile(recBase, 'model'));
    end
    pv1_fig_note(cfg, ctx, 'figS6_strategy_param_recovery_NA2', 'it needs the strategy-model recovery fits');
    pv1_fig_note(cfg, ctx, 'figS7_strategy_param_recovery_NA4', 'it needs the strategy-model recovery fits');
    pv1_fig_note(cfg, ctx, 'figS5_strategy_param_recovery_NA3', 'it needs the strategy-model recovery fits');
    pv1_fig_note(cfg, ctx, 'figS20_strategy_model_recovery', 'it needs the strategy-model recovery fits');
else
    pv1_note(ctx, 'NOT RUN: no strategy-model recovery fits (%s).', recBase);
end

%% phi-decoupled recovery of NA2 (Supplementary Methods, strategy models: why phi was removed from the additive models)
% The 18 additive models used to have a choice-sensitivity parameter phi. In them the choice probability depends on phi only through the
% products phi x p, phi x q and phi x tau, so phi cannot be told apart from the scale of p, q and tau. The ordinary recovery (fits that still
% included phi) nevertheless correlated the recovered phi with its source value at r = 0.99, which could be read as phi being identified. This
% test shows that it is not, and is the reason the additive models in the paper (strategy/models_final, including NA3 of Table 2) have no phi.
% The product models keep phi. Inputs: strategy/recovery_sources/NA2_param_ests.csv (frozen NA2 sources, fitted with phi) ->
% strategy/make_decoupled_sources.R -> strategy/recovery_sources_decoupled/ -> strategy/run_phi_decoupled.R (fits with strategy/models,
% the originals with phi) -> model_cache/strategy_recovery_decoupled/ -> strategy/phi_decoupled_summary.R.
decBase = fullfile(cfg.modelCacheRoot, 'strategy_recovery_decoupled'); decOut = fullfile(cfg.outDir, 'strategy_recovery_decoupled');
pv1_banner(ctx, 2, 'Is phi identified? Recovery with phi rescaled and p, q, tau rescaled inversely (Supplementary Methods: reason phi was removed)');
fo = fullfile(cfg.strategyDir, 'estimates_recovery_with_phi', 'param_recovery_summary.csv');
if isfile(fo)
    Ro = readtable(fo); k = strcmp(Ro.gen, 'NA2') & strcmp(Ro.par, 'phi');
    pv1_stat(ctx, '5.D3', sprintf('Ordinary recovery of NA2 with phi: r of recovered phi with its source value (%d participants, %d fits; stored result, fits not included)', Ro.n_participants(k), Ro.n_fits(k)), Ro.r(k), 'src', 'ANALYSIS');
end
if isfolder(decBase)
    pv1_rscript(cfg, ctx, fullfile(cfg.strategyDir, 'phi_decoupled_summary.R'), ['root=' cfg.root], ['out=' decOut], ['figdir=' cfg.figDir]);
    fd = fullfile(decOut, 'decoupled_summary.csv');
    if isfile(fd)
        Dd = readtable(fd);
        pv1_note(ctx, 'In NA2 the choice probability depends on phi only through the products phi x p, phi x q, phi x tau. Data were simulated for the source participants with phi multiplied by 0.5, 2 or 4 and p, q, tau divided by the same factor, so the data distribution is unchanged.');
        pv1_note(ctx, 'If phi were identified, log(recovered phi / source phi) would rise one for one with log(multiplier). %d source participants, %d NA2 fits.', Dd.n_participants, Dd.n_fits);
        pv1_stat(ctx, '5.D1', 'Decoupled recovery of NA2: slope of log(recovered phi / source phi) on log(multiplier) (1 = identified, 0 = not identified)', Dd.slope_logratio_on_logmult, 'src', 'ANALYSIS');
        pv1_stat(ctx, '5.D2', 'Decoupled recovery of NA2: SE of the slope', Dd.se, 'src', 'ANALYSIS');
        pv1_note(ctx, 'Correlation (log scale) of the recovered phi with the new phi: %.3f; with the source phi: %.3f. phi is not recovered as an independent parameter; the identified products are.', Dd.r_new, Dd.r_orig);
    else
        pv1_note(ctx, 'NOT RUN: no decoupled recovery summary.');
    end
    pv1_fig_note(cfg, ctx, 'phi_decoupled_recovery', 'it needs the decoupled recovery fits');
else
    pv1_note(ctx, 'NOT RUN: no decoupled recovery fits (%s).', decBase);
end

%% Checklist item e: bounds on beta
pv1_banner(ctx, 2, 'Checklist item e: bounds on beta in the strategy models');
txt = fileread(fullfile(cfg.analysisDir, 'kidney_decisions_IND_NA2.txt'));
tok = regexp(txt, 'beta\[j\]\s*~\s*dunif\(\s*([-\d.]+)\s*,\s*([-\d.]+)\s*\)', 'tokens', 'once');
pv1_stat(ctx, '5.70', 'Upper bound of beta in the selected model file (kidney_decisions_IND_NA2.txt)', ...
    str2double(tok{2}), 'src', 'DOCUMENT', 'extra', sprintf('prior in code: beta[j] ~ dunif(%s,%s)', tok{1}, tok{2}));
L = dir(fullfile(cfg.analysisDir, 'kidney_decisions_IND_*.txt'));
nWith = 0; nSame = 0;
for i = 1:numel(L)
    t = regexp(fileread(fullfile(L(i).folder, L(i).name)), 'beta\[j\]\s*~\s*(\S+)', 'tokens', 'once');
    if ~isempty(t)
        nWith = nWith + 1;
        nSame = nSame + strcmp(regexprep(t{1}, '\s', ''), 'dunif(0,5)');
    end
end
pv1_stat(ctx, '5.71', 'Model files that contain beta', nWith, 'src', 'DOCUMENT');
pv1_stat(ctx, '5.72', 'Model files whose beta prior is dunif(0,5)', nSame, 'src', 'DOCUMENT');
pv1_note(ctx, 'The prior on beta in the model files is dunif(0,5), as stated in the Supplementary Information.');

pv1_banner(ctx, 2, 'Supplementary Fig. S2 (model comparison)');
paramCsv = fullfile(cfg.outDir, 'jags_NA3_params.csv');
if isfile(paramCsv), delete(paramCsv); end
if complete
    local_fig_s1(cfg, models, waic);
    local_fig3(cfg, models, waic);
    pv1_note(ctx, 'Fig. 3 written: %s (.pdf and .png): summed WAIC of the 18 additive (filled circles) and 18 multiplicative (open squares) models, matched pairs joined.', fullfile(cfg.figDirName, 'fig3_strategy_waic'));
    pv1_note(ctx, 'The dashed line marks the best multiplicative model in each condition. RECONSTRUCTED from the caption.');
    pv1_note(ctx, 'Figure written: %s (.pdf and .png). RECONSTRUCTED from the caption.', fullfile(cfg.figDirName, 'figS2_model_comparison'));
    % Estimates of the selected model, one row per participant, for Section 2 (Figs. S27, S28) and Fig. S3
    sn = [find(valid{1}); numel(lb) + find(valid{2})];
    P = table(sn, 'VariableNames', {'SubjectNumber'});
    for f = {'p', 'q', 'alpha', 'beta', 'theta', 'r'}
        P.(f{1}) = [est{1}.(f{1})(:); est{2}.(f{1})(:)];
    end
    writetable(P, paramCsv);
    % Fig. S3 needs one coherent parameter set per participant. The marginal posterior means of p, alpha, q, beta, theta are not one (the parameters trade off along ridges), so the
    % maximum-likelihood estimates (strategy/export_ml_params.R, strategy_simulations/01b_ml_params.R) are used when they cover every participant.
    mlCsv = fullfile(cfg.strategyDir, 'estimates_ml', 'NA3_param_ml.csv'); estFig = est; figSrc = 'posterior means';
    if isfile(mlCsv)
        M = readtable(mlCsv); tmp = cell(1, 2); okML = true;
        for c = 1:2
            snc = find(valid{c}) + (c == 2) * numel(lb);
            [tf, ix] = ismember(snc, M.SubjectNumber);
            if ~all(tf), okML = false; break, end
            tmp{c} = struct(); for f = {'p', 'q', 'alpha', 'beta', 'theta', 'r'}, tmp{c}.(f{1}) = M.(f{1})(ix); end
        end
        if okML, estFig = tmp; figSrc = 'maximum-likelihood estimates'; end
    end
    pv1_note(ctx, 'Fig. S3 parameters: %s of model NA3.', figSrc);
else
    pv1_note(ctx, 'NOT PRODUCED (%s).', why);
end

pv1_banner(ctx, 2, 'Hierarchical strategy models NA0 to NA5 (Supplementary Information: model comparison under partial pooling)');
% Stan fits with partial pooling over participants and condition as a predictor of every parameter (strategy_hierarchical/fit_strat_hier.R, comparison in loo_strat.R).
% Cached comparison (PSIS-LOO on trials): strategy_hierarchical/estimates. r/pv1_strategy_hier.R reports elpd differences with standard errors and the share of participants favouring NA3.
stHier = fullfile(cfg.outDir, 'stats_strathier.csv'); if isfile(stHier), delete(stHier); end
pv1_rscript(cfg, ctx, fullfile(cfg.libDir, 'r', 'pv1_strategy_hier.R'), fullfile(cfg.root, 'strategy_hierarchical/estimates'), cfg.outDir);
sHier = pv1_read_stats(stHier);
if isempty(sHier)
    pv1_note(ctx, 'NOT RUN: the cached hierarchical comparison (strategy_hierarchical/estimates/loo_strat_summary.csv) is missing. Fit the models with strategy_hierarchical/run_all_fits.sh.');
else
    pv1_note(ctx, 'Positive elpd differences favour NA3. SE: trial-level standard error of the difference (as loo_compare). Ratio = difference / SE. Share = participants whose summed elpd favours NA3.');
    pv1_note(ctx, 'Several fits have divergences, R-hat above 1.01 or low ESS (ids 5.H9): the differences are large relative to this noise, but individual elpd values are approximate.');
    pv1_rstats(ctx, sHier, '^5\.H');
end

pv1_banner(ctx, 2, 'Does the hierarchical model shrink extreme individuals? Simulation (Supplementary Information)');
% Choices of 86 participants simulated from N.3 on the real stimuli (truth: per-participant ML fits, raw or winsorised), refitted hierarchically (normal or t population) and by ML.
% Cached results (strategy_hierarchical/shrinkage_simulation/estimates; made by sim_n3_fit.R, sim_n3_fit2.R, sim_n3_analyze2.R); r/pv1_shrinkage_sim.R reports recovery of the truth, in particular of the most extreme individuals.
stSim = fullfile(cfg.outDir, 'stats_shrinksim.csv'); if isfile(stSim), delete(stSim); end
pv1_rscript(cfg, ctx, fullfile(cfg.libDir, 'r', 'pv1_shrinkage_sim.R'), fullfile(cfg.root, 'strategy_hierarchical/shrinkage_simulation/estimates'), cfg.outDir);
sSim = pv1_read_stats(stSim);
if isempty(sSim)
    pv1_note(ctx, 'NOT RUN: the cached simulation results (strategy_hierarchical/shrinkage_simulation/estimates/sim_n3_estimates_*.csv) are missing.');
else
    pv1_note(ctx, 'Quantities: Rlife and Rresp (contribution of the full life-expectancy and responsibility ranges to V), lratio (log of their ratio), sens (SD of V_left - V_right), r (preselection boost).');
    pv1_note(ctx, 'Kept = median over the 10 percent most extreme true values of |estimate - median(truth)| / |truth - median(truth)| (1 = full size, below 1 = shrunk toward the middle). Slope 1 = unbiased.');
    pv1_note(ctx, 'Ids: 5.S1 Spearman, 5.S2 slope, 5.S3 kept, 5.S4 and 5.S5 mean estimate in the highest and lowest true decile, 5.S6 and 5.S7 interval coverage (all, extreme 10 percent), 5.S8 and 5.S9 per-participant ML, 5.S0 sampler divergences, 5.S10 nu.');
    pv1_rstats(ctx, sSim, '^5\.S');
end
pv1_banner(ctx, 2, 'Condition differences in the parameters of NA3: Supplementary Table S13 and the Condition Test (Supplementary Information)');
% Table S13: two-stage t tests recomputed from strategy/estimates_final; hierarchical population differences read from strategy_hierarchical/estimates/real_cond_table.csv (the Stan fit is not included).
% Condition Test: simulated N.3 data, read from strategy_hierarchical/shrinkage_simulation/estimates/sim_cond_results.csv. r/pv1_condition_tests.R; ids 5.C* (Table S13) and 5.K* (Condition Test).
stCond = fullfile(cfg.outDir, 'stats_condtests.csv'); if isfile(stCond), delete(stCond); end
pv1_rscript(cfg, ctx, fullfile(cfg.libDir, 'r', 'pv1_condition_tests.R'), cfg.root, cfg.outDir);
sCond = pv1_read_stats(stCond);
if isempty(sCond)
    pv1_note(ctx, 'NOT RUN: strategy/estimates_final/NA3_param_ests.csv or the cached hierarchical and simulation results (strategy_hierarchical/estimates/real_cond_table.csv, shrinkage_simulation/estimates/sim_cond_results.csv) are missing.');
else
    pv1_note(ctx, 'Table S13 (ids 5.C): blameworthy minus praiseworthy; two-stage b, t(170) and P from the JAGS posterior means (pooled-variance t test); hierarchical b and 95% credible interval from the cached Stan result.');
    pv1_note(ctx, 'Condition Test (ids 5.K): praiseworthy minus blameworthy; hier = hierarchical, jags = two-stage JAGS, ml = two-stage ML. 5.K1 correlation, 5.K2 slope and 5.K3 RMSE of the estimated against the true difference over the 5 replicates;');
    pv1_note(ctx, '5.K4 tests declaring a difference among the 24 with permuted labels (Welch P < .05, or credible interval excluding 0 for hier); 5.K5 the P of the jags test that did.');
    pv1_rstats(ctx, sCond, '^5\.[CK]');
end
if ~exist('estFig', 'var'), estFig = est; end
R = struct('models', {models}, 'dic', dic, 'bic', bic, 'waic', waic, 'complete', complete, 'reason', why, ...
    'est', {est}, 'estFig', {estFig}, 'valid', {valid}, 'paramCsv', paramCsv);
end

function local_fig_s1(cfg, models, waic)
% Fig. S2: summed WAIC (per condition) of each model (WAIC is the criterion of the paper; BIC and DIC are in the tables only).
f = figure('Visible', 'off', 'Color', 'w', 'Units', 'inches', 'Position', [1 1 14 5]);
col = [27 158 119; 217 95 2] / 255;   % green = blameworthy, orange = praiseworthy
ax = axes(f);
b = bar(ax, waic);
b(1).FaceColor = col(1, :); b(2).FaceColor = col(2, :);
set(ax, 'XTick', 1:numel(models), 'XTickLabel', models, 'XTickLabelRotation', 60, 'Box', 'off', 'FontSize', 10);
ylabel(ax, 'Summed WAIC');
lo = min(waic(:)); hi = max(waic(:));
if hi > lo, ylim(ax, [lo - 0.05 * (hi - lo), hi + 0.05 * (hi - lo)]); end
legend(ax, cfg.condLabels, 'Location', 'northeastoutside', 'Box', 'off');
exportgraphics(f, fullfile(cfg.figDir, 'figS2_model_comparison.pdf'), 'ContentType', 'vector');
exportgraphics(f, fullfile(cfg.figDir, 'figS2_model_comparison.png'), 'Resolution', 300);
close(f);
end

function local_fig3(cfg, models, waic)
% Fig. 3 (manuscript): summed WAIC of each strategy model as matched pairs that differ only in whether the two attributes are added
% (second letter A, filled circle) or multiplied (second letter P, open square). One panel per condition, models grouped by threshold
% type (N, A, R) and value-function variant (0 to 5). The dashed line is the best multiplicative model of the condition.
col = [27 158 119; 217 95 2] / 255;   % green = blameworthy, orange = praiseworthy
thr = 'NAR'; nv = 6;
f = figure('Visible', 'off', 'Color', 'w', 'Units', 'inches', 'Position', [1 1 9 4.4]);
tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
tl.OuterPosition = [0 0.09 1 0.88];   % leaves room for the legend below the tick labels
allw = waic(:); lo = floor((min(allw) - 300) / 500) * 500; hi = ceil((max(allw) + 300) / 500) * 500;
yt = ceil(lo / 2000) * 2000:2000:floor(hi / 2000) * 2000;   % ticks every 2000, written out in full (no exponent)
ytl = arrayfun(@(v) regexprep(sprintf('%d', v), '(\d)(?=(\d{3})+$)', '$1,'), yt, 'UniformOutput', false);
panel = 'ab';
for c = 1:2
    ax = nexttile(tl); hold(ax, 'on');
    xs = []; xl = {}; yAdd = []; yMul = []; x = 0;
    for t = 1:3
        for v = 0:nv - 1
            x = x + 1;
            ia = find(strcmp(models, sprintf('%sA%d', thr(t), v)), 1);
            ip = find(strcmp(models, sprintf('%sP%d', thr(t), v)), 1);
            if isempty(ia) || isempty(ip), continue, end
            xs(end + 1) = x; xl{end + 1} = sprintf('%s.%d', thr(t), v); %#ok<AGROW>
            yAdd(end + 1) = waic(ia, c); yMul(end + 1) = waic(ip, c); %#ok<AGROW>
        end
        x = x + 0.7;   % gap between threshold groups
    end
    plot(ax, [xs; xs], [yAdd; yMul], '-', 'Color', [0.72 0.72 0.72], 'LineWidth', 1);
    plot(ax, xs, yMul, 's', 'MarkerSize', 7, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', [0.25 0.25 0.25], 'LineWidth', 1.2);
    plot(ax, xs, yAdd, 'o', 'MarkerSize', 6, 'MarkerFaceColor', col(c, :), 'MarkerEdgeColor', col(c, :));
    best = min(yMul);
    plot(ax, [min(xs) - 0.8, max(xs) + 0.8], [best best], '--', 'Color', [0.4 0.4 0.4], 'LineWidth', 1);
    text(ax, max(xs) + 1.0, best, sprintf('best\nmultiplicative\nmodel'), 'FontSize', 8, 'Color', [0.4 0.4 0.4], 'VerticalAlignment', 'middle');
    set(ax, 'XTick', xs, 'XTickLabel', xl, 'XTickLabelRotation', 90, 'FontSize', 8, 'Box', 'off', 'TickDir', 'out');
    xlim(ax, [min(xs) - 1, max(xs) + 5]); ylim(ax, [lo hi]); set(ax, 'YTick', yt);
    if c == 1, set(ax, 'YTickLabel', ytl); ylabel(ax, 'Summed WAIC (lower is better)', 'FontSize', 10); else, set(ax, 'YTickLabel', []); end
    title(ax, sprintf('\\bf{%s}  \\color[rgb]{%.3f %.3f %.3f}%s', panel(c), col(c, 1), col(c, 2), col(c, 3), cfg.condLabels{c}), 'FontSize', 12, 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0 1.02 0]);
end
ax0 = axes(f, 'Position', [0 0 1 1], 'Visible', 'off'); hold(ax0, 'on'); xlim(ax0, [0 1]); ylim(ax0, [0 1]);
plot(ax0, 0.36, 0.03, 'o', 'MarkerSize', 6, 'MarkerFaceColor', [0.2 0.2 0.2], 'MarkerEdgeColor', [0.2 0.2 0.2]);
text(ax0, 0.38, 0.03, 'Additive', 'FontSize', 10, 'VerticalAlignment', 'middle');
plot(ax0, 0.52, 0.03, 's', 'MarkerSize', 7, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', [0.25 0.25 0.25], 'LineWidth', 1.2);
text(ax0, 0.54, 0.03, 'Multiplicative', 'FontSize', 10, 'VerticalAlignment', 'middle');
exportgraphics(f, fullfile(cfg.figDir, 'fig3_strategy_waic.pdf'), 'ContentType', 'vector');
exportgraphics(f, fullfile(cfg.figDir, 'fig3_strategy_waic.png'), 'Resolution', 300);
close(f);
end

function s = local_if(tf, s)
% Return s when tf is true, otherwise an empty string.
if ~tf, s = ''; end
end

function v = local_field(s, f)
% Field f of struct s, or NaN when it is absent.
if isfield(s, f), v = s.(f); else, v = NaN; end
end
