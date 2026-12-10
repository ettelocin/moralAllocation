function pv1_banner(ctx, level, text)
% PV1_BANNER  Section header (level 1) or analysis sub-header (level 2) in
% the results file, echoed to the run log.
if level == 1
    bar = repmat('=', 1, 78);
    fprintf(ctx.fid, '\n%s\n%s\n%s\n', bar, upper(text), bar);
    pv1_log(ctx, '%s', text);
else
    fprintf(ctx.fid, '\n--- %s ---\n', text);
end
end
