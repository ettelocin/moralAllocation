function R = section7_supplement(cfg, ctx, S0)
% SECTION7_SUPPLEMENT  Section 7. Remaining supplementary items.
%
% Sources
%   Table S2 value functions    strategy/models/kidney_decisions_IND_*.txt (the JAGS model files)
%   Exclusion counts            Section 0

pv1_banner(ctx, 1, 'Section 7. Remaining supplementary items');

%% Table S2
pv1_banner(ctx, 2, 'Table S2: left-candidate value function of each strategy model, as coded');
pv1_note(ctx, 'Code names: first letter N / A / R = no, absolute, relative threshold; second letter A / P = Addition / Products;');
pv1_note(ctx, 'digit 0 to 5 = value-function variant (Table S2). Vfa is the value of person A in the model file.');
L = dir(fullfile(cfg.analysisDir, 'kidney_decisions_IND_*.txt'));
tab = cell(numel(L), 3);
for i = 1:numel(L)
    txt = fileread(fullfile(L(i).folder, L(i).name));
    model = regexp(L(i).name, 'IND_(\w\w\d)\.txt', 'tokens', 'once');
    vfa = regexp(txt, 'Vfa\[i,j\]\s*<-\s*([^\r\n]+)', 'tokens', 'once');
    pri = regexp(txt, '(\w+)\[j\]\s*~\s*(\w+\([^)]*\))', 'tokens');
    pri = strjoin(cellfun(@(t) sprintf('%s ~ %s', t{1}, regexprep(t{2}, '\s', '')), pri, 'UniformOutput', false), '; ');
    tab(i, :) = {model{1}, strtrim(vfa{1}), pri};
    pv1_note(ctx, '%s  Vfa = %s', model{1}, strtrim(vfa{1}));
    pv1_note(ctx, '     priors: %s', pri);
end
pv1_stat(ctx, '7.01', 'Strategy model files found', numel(L), 'src', 'DOCUMENT');

%% Exclusion counts
pv1_banner(ctx, 2, 'Exclusion counts');
pv1_note(ctx, 'See Section 0. Recruited %d, behavioural sample %d, process-model sample %d; %d trials retained (%.2f%% removed, mean %.1f per participant).', ...
    S0.nRecruited, S0.nBehav, S0.nProcess, S0.nRetainedTrials, S0.pctRemoved, S0.meanTrials);

R = struct('tableS2', {tab});
end
