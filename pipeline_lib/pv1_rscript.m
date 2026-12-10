function [status, out] = pv1_rscript(cfg, ctx, script, varargin)
% PV1_RSCRIPT  Run an R script with Rscript through system().
% All arguments are passed as quoted strings. Output goes to the run log.
args = cellfun(@(a) ['"' strrep(char(string(a)), '\', '/') '"'], varargin, 'UniformOutput', false);
cmd = sprintf('"%s" --vanilla "%s" %s 2>&1', cfg.Rscript, strrep(script, '\', '/'), strjoin(args, ' '));
pv1_log(ctx, 'R call: %s', cmd);
t0 = tic;
[status, out] = system(cmd);
keep = regexp(out, '[^\r\n]+', 'match');
keep = keep(~contains(keep, 'was built under R version') & ~startsWith(strtrim(keep), 'Warning message'));
for i = 1:numel(keep)
    pv1_log(ctx, '  R> %s', keep{i});
end
pv1_log(ctx, 'R call finished in %.1f s with status %d', toc(t0), status);
if status ~= 0
    error('pipeline:rscript', 'R script failed: %s', script);
end
end
