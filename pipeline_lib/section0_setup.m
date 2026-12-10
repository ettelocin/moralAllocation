function R = section0_setup(cfg, ctx, D, RS, ana, rawFiles)
% SECTION0_SETUP  Section 0. Setup, data loading, exclusions.
%
% Sources
%   Raw files                 rawData/Raw_Data_Blame, Raw_Data_Praise
%   Trial data                built from the raw files by pv1_build_trials.m,
%                             with the exclusion rules of the Methods (cfg.excl).
%   Process-model filter      pipeline_lib/r/analysis_core.R, run on the raw-derived trial data

pv1_banner(ctx, 1, 'Section 0. Setup, data loading, exclusions');
pv1_note(ctx, 'All counts in this section come from the raw files. Trial data: pv1_build_trials.m (see the data policy at the top).');

%% Participants
pv1_banner(ctx, 2, 'Participants recruited, excluded, retained');
nBlameRaw  = numel(dir(fullfile(cfg.rawBlameDir,  '*_WRKdata.mat')));
nPraiseRaw = numel(dir(fullfile(cfg.rawPraiseDir, '*_WRKdata.mat')));
pv1_stat(ctx, '0.01', 'Participants recruited (total)', nBlameRaw + nPraiseRaw, 'src', 'DATA');
pv1_stat(ctx, '0.02', 'Participants recruited (blameworthy)', nBlameRaw, 'src', 'DATA');
pv1_stat(ctx, '0.03', 'Participants recruited (praiseworthy)', nPraiseRaw, 'src', 'DATA');

P = readtable(rawFiles.participants, 'TextType', 'string');
P.included = logical(P.included);
subjD  = unique(D.SubjectNumber);
condD  = arrayfun(@(s) string(D.Condition{find(D.SubjectNumber == s, 1)}), subjD);
subjRS = [RS.SubjectNumber]';
inD    = ismember(subjRS, subjD);
pv1_stat(ctx, '0.04', 'Participants excluded before behavioural analyses', sum(~P.included), 'src', 'DATA', ...
    'extra', sprintf('rule: tracker fixations on fewer than %d of the recorded trials', cfg.excl.minTrialsWithEyeData));
for i = find(~P.included)'
    pv1_note(ctx, 'Excluded: participant %d (%s, %s). Behavioural trials recorded: %d. Trials with any tracker fixation: %d.', ...
        P.SubjectNumber(i), P.id(i), P.Condition(i), P.nTrials(i), P.nTrialsWithEyeData(i));
end
if sum(~P.included) == 1
    k = find(~P.included);
    pv1_stat(ctx, '0.05', 'Excluded participant: trials with any tracker fixation (manuscript says trials completed)', ...
        P.nTrialsWithEyeData(k), 'src', 'DATA');
    pv1_stat(ctx, '0.05b', 'Excluded participant: behavioural trials recorded', P.nTrials(k), 'src', 'DATA');
end
inc = sort(P.nTrialsWithEyeData(P.included));
pv1_note(ctx, 'Fewest trials with tracker fixations among the participants kept: %s.', mat2str(inc(1:min(5, numel(inc)))'));
pv1_stat(ctx, '0.06', 'Final N for behavioural and eye-tracking analyses', numel(subjD), 'src', 'DATA');
pv1_stat(ctx, '0.07', 'Final N, blameworthy', sum(condD == "blame"), 'src', 'DATA');
pv1_stat(ctx, '0.08', 'Final N, praiseworthy', sum(condD == "praise"), 'src', 'DATA');

%% Task design
pv1_banner(ctx, 2, 'Task design (Methods: Allocation task), from all recorded trials of the retained participants (raw files)');
K = RS(inD);
life = [vertcat(K.lifeA); vertcat(K.lifeB)]; prob = [vertcat(K.probA); vertcat(K.probB)];
pre = vertcat(K.preSelectA) == 1 | vertcat(K.preSelectB) == 1; ctch = vertcat(K.isCatch) == 1;
pv1_stat(ctx, '0.30', 'Life expectancy after transplant: minimum (years)', min(life), 'src', 'DATA');
pv1_stat(ctx, '0.31', 'Life expectancy after transplant: maximum (years)', max(life), 'src', 'DATA');
pv1_stat(ctx, '0.32', 'Responsibility: minimum (%)', min(prob), 'src', 'DATA', ...
    'extra', 'as recorded in the raw files (probA, probB)');
pv1_stat(ctx, '0.33', 'Responsibility: maximum (%)', max(prob), 'src', 'DATA');
pv1_stat(ctx, '0.34', 'Trials with a previously selected candidate (%)', 100 * mean(pre), 'src', 'DATA', ...
    'extra', sprintf('%d of %d recorded trials; %.2f%% of the %d non-catch trials; %.2f%% of the %d retained trials', ...
    sum(pre), numel(pre), 100 * mean(pre(~ctch)), sum(~ctch), 100 * mean(D.preSelectLR ~= 0), height(D)));
pv1_note(ctx, 'Life expectancy values in the raw files: %s.', mat2str(unique(life(~isnan(life)))'));
pv1_note(ctx, 'Responsibility values in the raw files run from %g to %g (%d distinct values).', min(prob), max(prob), numel(unique(prob(~isnan(prob)))));

%% Process-model sample
pv1_banner(ctx, 2, 'Process-model sample: per-participant logistic filter (on the raw-derived trials)');
fc = ana.filterCounts;
a = fc(strcmp(fc.rule, 'p_only'), :);
b = fc(strcmp(fc.rule, 'p_and_sign'), :);
pv1_stat(ctx, '0.13', 'Participants excluded from process models', numel(subjD) - a.n, 'src', 'ANALYSIS');
pv1_stat(ctx, '0.14', 'Final N for process models', a.n, 'src', 'ANALYSIS', ...
    'extra', 'rule: both slopes P < 0.2');
pv1_stat(ctx, '0.15', 'Final N for process models (blameworthy)', a.n_blame, 'src', 'ANALYSIS');
pv1_stat(ctx, '0.16', 'Final N for process models (praiseworthy)', a.n_praise, 'src', 'ANALYSIS');
pv1_stat(ctx, '0.16b', 'N under the stricter rule that the script defines and then overwrites', b.n, 'src', 'ANALYSIS', ...
    'extra', sprintf('P < 0.2 and slope >= 0; blame %d, praise %d', b.n_blame, b.n_praise));
pv1_note(ctx, 'Degrees of freedom of 170 in the manuscript (Table 2 comparisons, t(170)) correspond to N = %d, not %d.', numel(subjD), a.n);

%% Trials
pv1_banner(ctx, 2, 'Trials removed and retained');
pv1_note(ctx, 'Rules applied to the raw files (Methods): response time > %g s or < %g s; left + right dwell time < %g%% of the response time.', ...
    cfg.excl.rtMax, cfg.excl.rtMin, 100 * cfg.excl.minDwellShare);
if cfg.excl.catchTrials
    pv1_note(ctx, 'Added rule, not in the Methods: catch trials are removed from every analysis (cfg.excl.catchTrials).');
end
T = readtable(rawFiles.trialsAll);
ct = T.excl_catch == 1;
nPer = cfg.trialsPerParticipant;
pv1_stat(ctx, '0.09', 'Trials per participant in the raw files', mode([RS.nTrials]), 'src', 'DATA', ...
    'extra', sprintf('min %d, max %d', min([RS.nTrials]), max([RS.nTrials])));
nRet = height(D);
nRaw = height(T);
perS = groupcounts(D.SubjectNumber);
pv1_stat(ctx, '0.10', 'Percent of trials removed', 100 * (1 - nRet / nRaw), 'src', 'DATA', ...
    'extra', sprintf('%d retained of %d recorded by %d participants', nRet, nRaw, numel(subjD)));
pv1_stat(ctx, '0.10b', 'Percent of trials removed, counting the excluded participant in the denominator', ...
    100 * (1 - nRet / (numel(RS) * nPer)), 'src', 'DATA');
pv1_stat(ctx, '0.10c', 'Percent of non-catch trials removed by the response-time and dwell rules', ...
    100 * (1 - nRet / sum(~ct)), 'src', 'DATA', 'extra', sprintf('%d retained of %d non-catch trials', nRet, sum(~ct)));
pv1_stat(ctx, '0.11', 'Mean retained trials per participant', mean(perS), 'src', 'DATA', ...
    'extra', sprintf('N = %d', numel(perS)));
pv1_stat(ctx, '0.12', 'SD retained trials per participant', std(perS), 'src', 'DATA', ...
    'extra', sprintf('min %d, max %d', min(perS), max(perS)));
pv1_note(ctx, 'Consistency check on the manuscript: 5.85%% removed would leave %.1f trials per participant; its 324.6 retained implies %.2f%% removed.', ...
    nPer * (1 - 0.0585), 100 * (1 - 324.6 / nPer));

slow = T.excl_rt_slow == 1 & ~ct; fast = T.excl_rt_fast == 1 & ~ct; dw = T.excl_dwell == 1 & ~ct; noEye = T.nFixations == 0;
pv1_note(ctx, 'The counts 0.22 to 0.26 are over the trials that are not removed as catch trials.');
pv1_stat(ctx, '0.22', 'Removed trials with response time > 15 s', sum(slow), 'src', 'DATA');
pv1_stat(ctx, '0.23', 'Removed trials with response time < 0.5 s', sum(fast), 'src', 'DATA');
pv1_stat(ctx, '0.24', 'Removed by the dwell rule with a valid response time: no tracker fixation in the trial', sum(dw & ~slow & ~fast & noEye), 'src', 'DATA');
pv1_stat(ctx, '0.25', 'Removed by the dwell rule with a valid response time: fixations present, dwell below 25%', sum(dw & ~slow & ~fast & ~noEye), 'src', 'DATA');
pv1_stat(ctx, '0.26', 'Removed for another reason (no valid choice recorded)', sum(T.retained == 0 & ~ct & ~slow & ~fast & ~dw), 'src', 'DATA');
pv1_stat(ctx, '0.27', 'Retained trials: smallest left + right dwell share of the response time', min(D.totalDwell ./ D.RT), 'src', 'DATA');
other = T.excl_rt_slow == 1 | T.excl_rt_fast == 1 | T.excl_dwell == 1 | ~ismember(T.leftRightChoice, [1 2]);
pv1_stat(ctx, '0.28', 'Catch trials among the retained trials', sum(T.isCatch == 1 & T.retained == 1), 'src', 'DATA', ...
    'extra', sprintf('%d catch trials recorded, %d of them pass the response-time and dwell rules; removed: %d (cfg.excl.catchTrials = %d; the Methods do not mention catch trials)', ...
    sum(T.isCatch == 1), sum(T.isCatch == 1 & ~other), sum(ct), cfg.excl.catchTrials));

%% Demographics
pv1_banner(ctx, 2, 'Demographics (from the raw CSV headers)');
age = [RS.age]';
bad = age > 100 | age < 10;
for i = find(bad)'
    pv1_note(ctx, 'Invalid age entry: participant %d (%s) has Age = %d in the raw CSV and in the file name.', ...
        RS(i).SubjectNumber, RS(i).id, age(i));
end
pv1_stat(ctx, '0.17', 'Age mean, invalid entries left out', mean(age(~bad)), 'src', 'DATA', 'extra', sprintf('N = %d', sum(~bad)));
pv1_stat(ctx, '0.18', 'Age SD, invalid entries left out', std(age(~bad)), 'src', 'DATA');
pv1_stat(ctx, '0.19', 'Age minimum', min(age(~bad)), 'src', 'DATA');
pv1_stat(ctx, '0.20', 'Age maximum', max(age(~bad)), 'src', 'DATA');
pv1_stat(ctx, '0.21', 'Percent female', 100 * mean(strcmp({RS.gender}, 'F')), 'src', 'DATA', 'extra', sprintf('N = %d', numel(RS)));

R = struct('nRecruited', nBlameRaw + nPraiseRaw, 'nBehav', numel(subjD), 'nProcess', a.n, ...
    'nRetainedTrials', nRet, 'pctRemoved', 100 * (1 - nRet / nRaw), 'meanTrials', mean(perS));
end
