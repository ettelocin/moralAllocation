function pv1_log(ctx, fmt, varargin)
% PV1_LOG  Write a time-stamped line to run_log.txt and to the console.
msg = sprintf(fmt, varargin{:});
line = sprintf('[%s] %s', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')), msg);
fprintf('%s\n', line);
if isfield(ctx, 'logFile') && ~isempty(ctx.logFile)
    fid = fopen(ctx.logFile, 'a');
    fprintf(fid, '%s\n', line);
    fclose(fid);
end
end
