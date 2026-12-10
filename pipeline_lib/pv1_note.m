function pv1_note(ctx, fmt, varargin)
% PV1_NOTE  Free-text line in the results file (indented, not a statistic).
fprintf(ctx.fid, '    %s\n', sprintf(fmt, varargin{:}));
end
