% New code: author N. Sullivan. Questions: n.sullivan@lse.ac.uk
function ok = pv1_fig_s3(cfg, ctx, S2)
% PV1_FIG_S3  Supplementary Fig. S3 (psychophysics): share of left choices and
% response time against the relative (left minus right) subjective value.
%
% RECONSTRUCTED from the caption. Subjective value is the
% value function of the selected strategy model (N.3, Addition, phi-free;
% strategy/models_final/kidney_decisions_IND_NA3.txt) evaluated at each participant's
% maximum-likelihood parameters (S2.estFig; posterior means if those are not available). Trials and the transformation of the
% responsibility attribute are those of the fit script
% (strategy/fit_strategy_models.R): all trials in the raw file, PR = 1 - p in
% the blame condition. The fit script's small random jitter of proportions of
% exactly 0 or 1 is replaced by fixed bounds of 0.005 and 0.995.
% Each participant's trials are split into 10 bins of relative value. Points: mean
% choice and response time across participants; the x position of a bin is the MEDIAN
% across participants of that participant's bin mean.
% Fixed 2026-10-29: the x axis was the raw value (not scaled by phi) averaged over
% participants. Two blame participants (23 and 34, alpha about 3) have values near 1e5,
% which stretched the blame axis to +-4000 while praise stayed at +-70. The axis is now
% phi x (V_left - V_right), the log-odds of choosing left, which is identified and
% comparable across participants, and the bin position is a median.
ok = false;
if ~S2.complete, return, end
nb = 10;
dirs = {cfg.rawBlameDir, cfg.rawPraiseDir};
X = nan(2, nb); PL = nan(2, nb); RT = nan(2, nb); PLse = nan(2, nb); RTse = nan(2, nb);
for c = 1:2
    L = dir(fullfile(dirs{c}, '*_WRKdata.csv'));
    L = L(S2.valid{c});
    if isfield(S2, 'estFig'), e = S2.estFig{c}; else, e = S2.est{c}; end
    x = nan(numel(L), nb); pl = x; rt = x;
    for s = 1:numel(L)
        T = readtable(fullfile(L(s).folder, L(s).name));
        prA = T.PsnA_V2; prB = T.PsnB_V2;
        if c == 1, prA = 1 - prA; prB = 1 - prB; end
        prA = min(max(prA, 0.005), 0.995); prB = min(max(prB, 0.005), 0.995);
        if isfield(e, 'theta')      % N.3: weight PR^b / (PR^b + theta^b), no exponent 1/b (kidney_decisions_IND_NA3.txt)
            w = @(p) p .^ e.beta(s) ./ (p .^ e.beta(s) + e.theta(s) .^ e.beta(s));
        else                        % N.2
            w = @(p) p .^ e.beta(s) ./ (p .^ e.beta(s) + (1 - p) .^ e.beta(s)) .^ (1 / e.beta(s));
        end
        vA = e.p(s) * T.PsnA_V1 .^ e.alpha(s) + e.q(s) * w(prA) + e.r(s) * T.PsnA_preSelected;
        vB = e.p(s) * T.PsnB_V1 .^ e.alpha(s) + e.q(s) * w(prB) + e.r(s) * T.PsnB_preSelected;
        sgn = 2 * (T.PsnA_loct == 1) - 1;            % +1 when person A is on the left
        dv = sgn .* (vA - vB);                       % left minus right
        if isfield(e, 'phi'), dv = e.phi(s) * dv; end % log-odds scale (phi x value; identified). Fits without phi already have p, q, r on this scale.
        left = T.Who == 1;
        [~, o] = sort(dv);
        b = zeros(height(T), 1); b(o) = ceil((1:height(T))' * nb / height(T));
        x(s, :)  = accumarray(b, dv, [nb 1], @mean)';
        pl(s, :) = accumarray(b, double(left), [nb 1], @mean)';
        rt(s, :) = accumarray(b, T.choiceRT, [nb 1], @mean)';
    end
    n = size(x, 1);
    X(c, :) = median(x, 1); PL(c, :) = 100 * mean(pl, 1); RT(c, :) = mean(rt, 1);
    PLse(c, :) = 100 * std(pl, 0, 1) / sqrt(n); RTse(c, :) = std(rt, 0, 1) / sqrt(n);
end
f = figure('Visible', 'off', 'Color', 'w', 'Units', 'inches', 'Position', [1 1 11 4.5]);
tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact');
sty = {'-', ':'}; col = {[0 0.2 0.8], [0.8 0 0]};   % caption: blameworthy solid blue, praiseworthy dotted red
Y = {PL, RT}; E = {PLse, RTse}; yl = {'Left Choices (%)', 'Response Time (s)'};
for k = 1:2
    ax = nexttile(tl); hold(ax, 'on');
    for c = 1:2
        errorbar(ax, X(c, :), Y{k}(c, :), E{k}(c, :), 'LineStyle', sty{c}, 'Color', col{c}, 'LineWidth', 1.5, 'Marker', 'o', 'MarkerSize', 4);
    end
    xlabel(ax, 'Relative Subjective Value (Left - Right, Log-Odds Units)'); ylabel(ax, yl{k});
    title(ax, char('A' + k - 1), 'Units', 'normalized', 'Position', [0.02 1.01], 'HorizontalAlignment', 'left');
    set(ax, 'Box', 'off');
    if k == 1, legend(ax, cfg.condLabels, 'Location', 'southeast', 'Box', 'off'); end
end
exportgraphics(f, fullfile(cfg.figDir, 'figS3_psychophysics.pdf'), 'ContentType', 'vector');
exportgraphics(f, fullfile(cfg.figDir, 'figS3_psychophysics.png'), 'Resolution', 300);
close(f);
pv1_log(ctx, 'Fig. S3 written from the strategy-model fits');
ok = true;
end
