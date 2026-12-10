function pv1_fig_note(cfg, ctx, name, why)
% PV1_FIG_NOTE  One results-file line saying whether a figure was written
% during this run. A figure file left over from an earlier run does not count.
f = dir(fullfile(cfg.figDir, [name '.pdf']));
if ~isempty(f) && f(1).datenum >= cfg.runStart
    pv1_note(ctx, 'Figure written: %s (.pdf and .png).', fullfile(cfg.figDirName, name));
else
    pv1_note(ctx, 'Figure %s NOT PRODUCED: %s.', name, why);
end
end
