% New code: author N. Sullivan. Questions: n.sullivan@lse.ac.uk
function E = pv1_load_strategy(cfg, D)
% PV1_LOAD_STRATEGY  Load the strategy-model fits made in R by
% strategy/fit_strategy_models.R (CSV files in cfg.strategyEstimatesDir).
%
%   E.complete      true when all 36 models are fitted for every participant in D
%   E.nFits         number of model-by-participant fits found
%   E.stats(m, c)   function: statistics of model m (for example 'NA2') in
%                   condition c (1 = blame, 2 = praise), a struct with the fields
%                   section5_strategy.m reads:
%                   dic, BIC (one per participant), mean.<parameter>, Rhat.<parameter>
% Participants are ordered by participant number within a condition.

E = struct('complete', false, 'nFits', 0, 'stats', []);
fs = fullfile(cfg.strategyEstimatesDir, 'strategy_fit_summary.csv');
ft = fullfile(cfg.strategyEstimatesDir, 'strategy_model_table.csv');
if ~isfile(fs) || ~isfile(ft), return, end
S = readtable(fs, 'TextType', 'string');
T = readtable(ft, 'TextType', 'string');
subj = unique(D.SubjectNumber);
cond = arrayfun(@(s) string(D.Condition{find(D.SubjectNumber == s, 1)}), subj);
S = S(ismember(S.SubjectNumber, subj), :);
E.nFits = height(S);
need = [sum(cond == "blame"), sum(cond == "praise")];
ok = numel(unique(T.model)) == 36;
for c = 1:2
    k = T.Condition == cfg.condNames{c};
    ok = ok && sum(k) == 36 && all(T.n_participants(k) == need(c));
end
E.complete = ok && height(S) == 36 * numel(subj);
E.stats = @(m, c) local_stats(cfg, S, T, m, c);
end

function st = local_stats(cfg, S, T, m, c)
k = S.model == m & S.Condition == cfg.condNames{c};
s = sortrows(S(k, :), 'SubjectNumber');
t = T(T.model == m & T.Condition == cfg.condNames{c}, :);
st = struct('dic', t.DIC, 'waic', t.WAIC, 'BIC', s.BIC, 'mean', struct(), 'Rhat', struct(), 'paramSource', '');
% Parameters come from the same fits as the fit statistics (cfg.strategyEstimatesDir; strategy/estimates_final).
dirP = cfg.strategyEstimatesDir; st.paramSource = 'final fits (strategy/estimates_final)';
P = readtable(fullfile(dirP, m + "_param_ests.csv"));
H = readtable(fullfile(dirP, m + "_rhat.csv"));
[~, ip] = ismember(s.SubjectNumber, P.SubjectNumber);
[~, ih] = ismember(s.SubjectNumber, H.SubjectNumber);
for v = setdiff(P.Properties.VariableNames, {'SubjectNumber'})
    st.mean.(v{1}) = P.(v{1})(ip);
    st.Rhat.(v{1}) = H.(v{1})(ih);
end
end
