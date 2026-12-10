function [D, files] = pv1_build_trials(cfg, ctx, RS)
% PV1_BUILD_TRIALS  Build the trial-level and dwell-level data from the raw
% files only (cached).
%
% Inputs, per participant,
% from rawData/Raw_Data_*/<id>_WRKdata.mat (struct WRKData):
%   task record     Block, Trial, isCatch, lifeA, lifeB, probA, probB, loctA,
%                   lifePosA, lifePosB, preSelectA, preSelectB, WhoLoc, RT
%   eye tracker     EyeTraj(:, 1:3) (x, y, time stamp of every gaze sample),
%                   FixationIndex and FixAvgPos (the tracker's own fixation
%                   filter: fixation number and mean position per sample)
% NOT used: FixSeries and EyeTraj(:, 4:7) (fixation labels written at recording time) and the
% per-trial gaze summaries stored in the files (L_time, attIdx and so on).
%
% Steps
%   1. Participants. A participant is dropped when fewer than
%      cfg.excl.minTrialsWithEyeData trials have any tracker fixation (the
%      Methods exclude one participant "who only completed 61 of the 351 trials").
%   2. Fixations. One per tracker fixation number; start and end are the time
%      stamps of its first and last gaze sample, relative to the first sample of
%      the trial. Position is the tracker's mean position.
%   3. Areas of interest (cfg.aoi): candidate icon (N), life expectancy (L),
%      responsibility (P) and confirmation box (C), left and right. Which
%      attribute is in the upper row comes from lifePosA or lifePosB of the
%      candidate shown on that side.
%   4. Dwells (supplement, "Dwells"): consecutive fixations on the same area
%      form one dwell, from the start of the first to the end of the last;
%      fixations outside every area that lie between two fixations on the same
%      area are absorbed, others are dropped; dwell ends after the response are
%      set to the response time and dwells that start after it are removed.
%      Done twice: per area (dwell_attribute.csv) and per candidate (left, right).
%   5. Trial exclusions (Methods): response time above cfg.excl.rtMax or below
%      cfg.excl.rtMin, or left plus right dwell time below
%      cfg.excl.minDwellShare of the response time. Catch trials are removed
%      as well when cfg.excl.catchTrials is true (not a rule of the Methods).
%
% Outputs
%   D                     retained trials, with the column names and coding the R scripts
%                         expect (SubjectNumber = position of the raw
%                         file in directory order, blame files first)
%   files.trialsAll       trials_all.csv: every recorded trial of every
%                         participant with its exclusion flags
%   files.attribute       dwell_attribute.csv: one row per area-level dwell of
%                         the retained trials
%   files.participants    participants.csv: one row per raw participant

files.trialsAll    = fullfile(cfg.cacheDir, 'trials_all.csv');
files.attribute    = fullfile(cfg.cacheDir, 'dwell_attribute.csv');
files.participants = fullfile(cfg.cacheDir, 'participants.csv');
files.settings     = fullfile(cfg.cacheDir, 'trials_settings.mat');
settings = struct('excl', cfg.excl, 'aoi', cfg.aoi, 'subjects', cfg.subjects, 'version', 2);
if all(cellfun(@isfile, {files.trialsAll, files.attribute, files.participants, files.settings}))
    old = load(files.settings, 'settings');
    if isequaln(old.settings, settings)
        T = readtable(files.trialsAll);
        D = local_retained(T);
        pv1_log(ctx, 'CACHE reused: %s (%d retained trials)', files.trialsAll, height(D));
        return
    end
    pv1_log(ctx, 'CACHE out of date (exclusion or AOI settings changed), rebuilding: %s', files.trialsAll);
end

R = local_rects(cfg.aoi);
condNames = cfg.condNames;
nRS = numel(RS);
T = cell(nRS, 1); A = cell(nRS, 1);
P = table([RS.SubjectNumber]', string({RS.id})', string(condNames([RS.cond]))', [RS.nTrials]', [RS.nTrialsWithFix]', ...
    'VariableNames', {'SubjectNumber', 'id', 'Condition', 'nTrials', 'nTrialsWithEyeData'});
P.included = P.nTrialsWithEyeData >= cfg.excl.minTrialsWithEyeData;
pv1_log(ctx, 'Building trials and dwells from the raw files of %d participants (%d dropped for eye data on fewer than %d trials)', ...
    sum(P.included), sum(~P.included), cfg.excl.minTrialsWithEyeData);

for k = find(P.included)'
    rawDirs = {cfg.rawBlameDir, cfg.rawPraiseDir};
    W = load(fullfile(rawDirs{RS(k).cond}, RS(k).file), 'WRKData');
    W = W.WRKData;
    n = numel(W);
    s = RS(k).SubjectNumber;
    sgn = 1; if RS(k).cond == 1, sgn = -1; end      % responsibility is coded negative under blame framing (Results, first paragraph)
    t = table('Size', [n 32], 'VariableTypes', [repmat({'double'}, 1, 13), {'string'}, repmat({'double'}, 1, 18)], ...
        'VariableNames', {'SubjectNumber', 'overall_trial_number', 'nDwells', 'totalDwell', 'gazeLeft', 'gazeRight', ...
        'leftGazeAdvantage', 'gazeLeftProp', 'gazeRightProp', 'lookLeftFirst', 'lookLeftLast', 'Trial', 'Block', 'Condition', ...
        'lifeL', 'probL', 'lifeR', 'probR', 'leftPreSelect', 'rightPreSelect', 'probLR', 'lifeLR', 'preSelectLR', ...
        'leftRightChoice', 'choseL', 'RT', 'isCatch', 'nFixations', 'excl_rt_slow', 'excl_rt_fast', 'excl_dwell', 'excl_catch'});
    a = cell(n, 1);
    for i = 1:n
        w = W(i);
        aIsLeft = w.loctA == 1;
        [aoi, t0, t1] = local_fixations(w, R, aIsLeft);
        side = regexprep(aoi, '_.*$', '');
        [ds, d0, d1] = local_dwells(side, t0, t1, w.RT);
        gL = sum(d1(strcmp(ds, 'left')) - d0(strcmp(ds, 'left')));
        gR = sum(d1(strcmp(ds, 'right')) - d0(strcmp(ds, 'right')));
        t.SubjectNumber(i) = s; t.overall_trial_number(i) = i;
        t.nDwells(i) = numel(ds); t.totalDwell(i) = gL + gR; t.gazeLeft(i) = gL; t.gazeRight(i) = gR;
        t.leftGazeAdvantage(i) = gL - gR; t.gazeLeftProp(i) = gL / (gL + gR); t.gazeRightProp(i) = gR / (gL + gR);
        if isempty(ds)
            t.lookLeftFirst(i) = NaN; t.lookLeftLast(i) = NaN;
        else
            t.lookLeftFirst(i) = strcmp(ds{1}, 'left'); t.lookLeftLast(i) = strcmp(ds{end}, 'left');
        end
        t.Trial(i) = w.Trial; t.Block(i) = w.Block; t.Condition(i) = condNames{RS(k).cond};
        if aIsLeft
            v = [w.lifeA w.probA w.lifeB w.probB w.preSelectA w.preSelectB];
        else
            v = [w.lifeB w.probB w.lifeA w.probA w.preSelectB w.preSelectA];
        end
        t.lifeL(i) = v(1); t.probL(i) = sgn * v(2); t.lifeR(i) = v(3); t.probR(i) = sgn * v(4);
        t.leftPreSelect(i) = v(5); t.rightPreSelect(i) = v(6);
        t.probLR(i) = t.probL(i) - t.probR(i); t.lifeLR(i) = v(1) - v(3); t.preSelectLR(i) = v(5) - v(6);
        t.leftRightChoice(i) = w.WhoLoc; t.choseL(i) = double(w.WhoLoc == 1); t.RT(i) = w.RT;
        t.isCatch(i) = w.isCatch; t.nFixations(i) = numel(aoi);
        t.excl_rt_slow(i) = w.RT > cfg.excl.rtMax;
        t.excl_rt_fast(i) = w.RT < cfg.excl.rtMin;
        t.excl_dwell(i)   = ~(gL + gR >= cfg.excl.minDwellShare * w.RT);
        t.excl_catch(i)   = cfg.excl.catchTrials && w.isCatch == 1;
        % area-level dwells
        [da, d0, d1] = local_dwells(aoi, t0, t1, w.RT);
        m = numel(da);
        a{i} = table(repmat(s, m, 1), repmat(i, m, 1), repmat(w.Block, m, 1), repmat(w.Trial, m, 1), ...
            repmat(string(condNames{RS(k).cond}), m, 1), string(da(:)), d0(:), d1(:), d1(:) - d0(:), ...
            'VariableNames', {'SubjectNumber', 'overall_trial_number', 'Block', 'Trial', 'Condition', ...
            'AOI', 'dwellStart', 'dwellEnd', 'dwellTime'});
    end
    t.retained = ~(t.excl_rt_slow | t.excl_rt_fast | t.excl_dwell | t.excl_catch) & ismember(t.leftRightChoice, [1 2]);
    T{k} = t;
    A{k} = vertcat(a{logical(t.retained)});
end
T = vertcat(T{:}); A = vertcat(A{:});
writetable(T, files.trialsAll);
writetable(A, files.attribute);
writetable(P, files.participants);
save(files.settings, 'settings');
D = local_retained(T);
pv1_log(ctx, 'CACHE written: %s (%d trials recorded, %d retained) and %s (%d dwells)', files.trialsAll, height(T), height(D), ...
    files.attribute, height(A));
end

function D = local_retained(T)
% Retained trials, in the column layout of data_LR.csv.
D = T(logical(T.retained), 1:26);
if isstring(D.Condition), D.Condition = cellstr(D.Condition); end
end

function R = local_rects(aoi)
% Rectangles [x1 y1 x2 y2] in screen pixels for the eight areas.
c = @(wh, fx, fy) [aoi.screen(1) * fx - wh(1) / 2, aoi.screen(2) * fy - wh(2) / 2, ...
                   aoi.screen(1) * fx + wh(1) / 2, aoi.screen(2) * fy + wh(2) / 2];
R.left_N  = c(aoi.iconSize, aoi.iconX(1), aoi.iconY);
R.right_N = c(aoi.iconSize, aoi.iconX(2), aoi.iconY);
R.left_U  = c(aoi.attrSize, aoi.attrX(1), aoi.attrY(1));   % upper attribute row
R.left_D  = c(aoi.attrSize, aoi.attrX(1), aoi.attrY(2));   % lower attribute row
R.right_U = c(aoi.attrSize, aoi.attrX(2), aoi.attrY(1));
R.right_D = c(aoi.attrSize, aoi.attrX(2), aoi.attrY(2));
R.left_C  = c(aoi.boxSize, aoi.boxX(1), aoi.boxY);
R.right_C = c(aoi.boxSize, aoi.boxX(2), aoi.boxY);
end

function [aoi, t0, t1] = local_fixations(w, R, aIsLeft)
% Area label, start and end time (s from the first gaze sample) of each
% fixation the tracker identified in this trial.
aoi = {}; t0 = []; t1 = [];
fi = w.FixationIndex;
if isempty(fi) || all(isnan(fi)), return, end
ids = unique(fi(~isnan(fi)), 'stable');
n = numel(ids);
aoi = cell(n, 1); t0 = nan(n, 1); t1 = nan(n, 1);
% lifePos of the candidate on each side: 1 = life expectancy in the upper row
if aIsLeft, lp = [w.lifePosA w.lifePosB]; else, lp = [w.lifePosB w.lifePosA]; end
sides = {'left', 'right'};
for j = 1:n
    i0 = find(fi == ids(j), 1, 'first');
    i1 = find(fi == ids(j), 1, 'last');
    t0(j) = w.EyeTraj(i0, 3) - w.EyeTraj(1, 3);
    t1(j) = w.EyeTraj(i1, 3) - w.EyeTraj(1, 3);
    x = w.FixAvgPos(i0, 1); y = w.FixAvgPos(i0, 2);
    lab = 'X';
    for q = 1:2
        sd = sides{q};
        if local_in(x, y, R.([sd '_N']))
            lab = [sd '_N'];
        elseif local_in(x, y, R.([sd '_U']))
            if lp(q) == 1, lab = [sd '_L']; else, lab = [sd '_P']; end
        elseif local_in(x, y, R.([sd '_D']))
            if lp(q) == 1, lab = [sd '_P']; else, lab = [sd '_L']; end
        elseif local_in(x, y, R.([sd '_C']))
            lab = [sd '_C'];
        end
        if ~strcmp(lab, 'X'), break, end
    end
    aoi{j} = lab;
end
end

function tf = local_in(x, y, r)
tf = x >= r(1) && x <= r(3) && y >= r(2) && y <= r(4);
end

function [lab, d0, d1] = local_dwells(aoi, t0, t1, rt)
% Merge fixations into dwells (step 4 in the header).
lab = {}; d0 = []; d1 = [];
k = ~strcmp(aoi, 'X');            % dropping outside fixations implements the absorb-or-drop rule: the same
aoi = aoi(k); t0 = t0(k); t1 = t1(k);   % area on both sides then merges, and different areas stay apart
if isempty(aoi), return, end
brk = [true; ~strcmp(aoi(2:end), aoi(1:end-1))];
g = cumsum(brk);
lab = aoi(brk);
d0 = accumarray(g, t0, [], @min);
d1 = accumarray(g, t1, [], @max);
d1 = min(d1, rt);
keep = d0 < rt;
lab = lab(keep); d0 = d0(keep); d1 = d1(keep);
end
