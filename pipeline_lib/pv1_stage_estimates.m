function n = pv1_stage_estimates(cfg, ctx, D)
% PV1_STAGE_ESTIMATES  Copy the DDM estimate files the analyses use into the
% staging folder, under the file names the R scripts read.
%
% The files are ddm/estimates/*_param_ests.csv, fitted to the raw-derived data
% by ddm/fit_ddms.R. They may cover only part of the participants while the
% fits are still running; the analyses then use the participants that every
% file has, and the run log and the results file say so.
% Returns the number of participants with estimates in every file.

subj = unique(D.SubjectNumber);
have = subj;
for i = 1:numel(cfg.paramCsvs)
    src = fullfile(cfg.paramDir, cfg.paramCsvs{i});
    if ~isfile(src)
        error('pipeline:noEstimates', ['Estimate file not found: %s\nThe DDMs must be fitted first: ' ...
            'run ddm/run_all_fits.R (see ddm/README.txt).'], src);
    end
    T = readtable(src, 'VariableNamingRule', 'preserve');
    have = intersect(have, T.SubjectNumber);
end
for i = 1:numel(cfg.paramCsvs)
    src = fullfile(cfg.paramDir, cfg.paramCsvs{i});
    dst = fullfile(cfg.stageDir, cfg.paramCsvs{i});
    T = readtable(src, 'VariableNamingRule', 'preserve');
    writetable(T(ismember(T.SubjectNumber, have), :), dst);   % same participants in every file
end
n = numel(have);
pv1_log(ctx, 'DDM estimates in use: %s. Participants with estimates in all %d files: %d of %d.', ...
    cfg.paramDir, numel(cfg.paramCsvs), n, numel(subj));
if n < numel(subj)
    pv1_log(ctx, 'WARNING: estimates are missing for %d participants; analyses of model parameters use the %d available.', numel(subj) - n, n);
    if ctx.fid > 0
        fprintf(ctx.fid, '*** DDM estimates are available for %d of %d participants. Parameter analyses below use those %d only.\n', n, numel(subj), n);
    end
end
end
