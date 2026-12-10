function S = pv1_raw_summary(cfg, ctx)
% PV1_RAW_SUMMARY  Per-participant summary of the raw files (cached).
%
% Reads every *_WRKdata.csv and *_WRKdata.mat once and keeps only small
% per-participant and per-trial summaries. Participant numbers follow the
% convention used throughout: blame files in directory order are
% 1..87, praise files in directory order are 88..173.
%
% The per-trial gaze fields (L_pct, P_pct, N_pct, L_time, P_time, attIdx,
% payneIdx, opnIdx, preSIdx and the times and transition counts behind them)
% are read as stored in the raw .mat files. No analysis uses them.

cacheFile = fullfile(cfg.cacheDir, 'raw_summary.mat');
if isfile(cacheFile)
    L = load(cacheFile, 'S');
    % A cache written by an older version of this function lacks fields; rebuild it.
    if all(isfield(L.S, {'Block', 'Trial', 'hasFix', 'L_time', 'P_time', 'attIdx', 'preS_time', 'preSelectA', 'hasFixSource'}))
        S = L.S;
        pv1_log(ctx, 'CACHE reused: %s', cacheFile);
        return
    end
    pv1_log(ctx, 'CACHE out of date, rebuilding: %s', cacheFile);
end

lb = dir(fullfile(cfg.rawBlameDir,  '*_WRKdata.mat'));
lp = dir(fullfile(cfg.rawPraiseDir, '*_WRKdata.mat'));
files = [lb; lp];
cond  = [ones(numel(lb),1); 2*ones(numel(lp),1)];   % 1 = blame, 2 = praise
subj  = (1:numel(files))';
if ~isempty(cfg.subjects)
    keep = ismember(subj, cfg.subjects);
else
    keep = true(size(subj));
end

S = struct('SubjectNumber', {}, 'id', {}, 'file', {}, 'cond', {}, 'age', {}, ...
    'gender', {}, 'nTrials', {}, 'nTrialsWithFix', {}, 'Block', {}, 'Trial', {}, 'RT', {}, 'isCatch', {}, ...
    'hasFix', {}, 'L_pct', {}, 'P_pct', {}, 'N_pct', {}, 'L_time', {}, 'P_time', {}, ...
    'attIdx', {}, 'payneIdx', {}, 'opnIdx', {}, 'preSIdx', {}, 'opTrs', {}, 'attTrs', {}, ...
    'Ch_time', {}, 'unCh_time', {}, 'preS_time', {}, 'nonpreS_time', {}, ...
    'lifeA', {}, 'lifeB', {}, 'probA', {}, 'probB', {}, 'preSelectA', {}, 'preSelectB', {}, 'hasFixSource', {});
pv1_log(ctx, 'Reading %d raw participants (this takes a few minutes the first time)', sum(keep));
for i = find(keep)'
    f = fullfile(files(i).folder, files(i).name);
    T = readtable(strrep(f, '.mat', '.csv'));
    W = load(f, 'WRKData');
    W = W.WRKData;
    s.SubjectNumber = subj(i);
    s.id      = files(i).name(1:5);
    s.file    = files(i).name;
    s.cond    = cond(i);
    s.age     = T.Age(1);
    s.gender  = strtrim(T.Gender{1});
    s.nTrials = numel(W);
    % A trial has eye data when the tracker's own fixation filter marked at least one fixation in it.
    hasFix = arrayfun(@(w) ~isempty(w.FixationIndex) && any(~isnan(w.FixationIndex)), W);
    s.nTrialsWithFix = sum(hasFix);
    s.hasFix  = hasFix(:);
    s.hasFixSource = 'FixationIndex';
    s.Block   = [W.Block]';
    s.Trial   = [W.Trial]';
    s.RT      = [W.RT]';
    s.isCatch = [W.isCatch]';
    s.L_pct   = local_get(W, 'L_pct');
    s.P_pct   = local_get(W, 'P_pct');
    s.N_pct   = local_get(W, 'N_pct');
    s.L_time  = local_get(W, 'L_time');
    s.P_time  = local_get(W, 'P_time');
    for f = {'attIdx', 'payneIdx', 'opnIdx', 'preSIdx', 'opTrs', 'attTrs', 'Ch_time', 'unCh_time', 'preS_time', 'nonpreS_time', ...
            'lifeA', 'lifeB', 'probA', 'probB', 'preSelectA', 'preSelectB'}
        s.(f{1}) = local_get(W, f{1});
    end
    S(end+1) = s; %#ok<AGROW>
end
save(cacheFile, 'S');
pv1_log(ctx, 'CACHE written: %s', cacheFile);
end

function v = local_get(W, fld)
v = nan(numel(W), 1);
for k = 1:numel(W)
    x = W(k).(fld);
    if isscalar(x)
        v(k) = x;
    end
end
end
