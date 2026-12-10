function out = pv1_stat(ctx, id, label, value, varargin)
% PV1_STAT  Write one statistic line to the results file and compare it
% with MANUSCRIPT_VALUES.csv.
%
%   pv1_stat(ctx, id, label, value, 'Name', Value, ...)
%
% Line format:
%   [id] label | computed value | manuscript value | match? | source
%
% Name-value options
%   'src'    'ANALYSIS'       the specification follows the Methods
%            'RECONSTRUCTED'  computed from the manuscript's description of the analysis
%            'GUESS'          the description leaves the
%                             specification open; one plausible version is run
%            'DATA'           read or counted directly from the data files
%            'DOCUMENT'       read from a document or model file
%   'isP'    true prints the value as an exact P value with exponent
%   'upper'  true when the manuscript value is an upper bound (P < x)
%   'notrun' reason string; the value is not computed
%   'extra'  free text appended to the label (N, df, and so on)
%
% Special calls
%   pv1_stat('reset')            clear the mismatch register
%   pv1_stat(ctx, 'summary')     write the MISMATCH SUMMARY block

persistent REG
if ischar(ctx) && strcmp(ctx, 'reset')
    REG = {};
    return
end
if ischar(id) && strcmp(id, 'summary')
    local_summary(ctx, REG);
    return
end

p = inputParser;
p.addParameter('src', 'RECONSTRUCTED');
p.addParameter('isP', false);
p.addParameter('upper', false);
p.addParameter('notrun', '');
p.addParameter('extra', '');
p.parse(varargin{:});
o = p.Results;

id = char(string(id));
if ~isempty(o.extra)
    label = sprintf('%s (%s)', label, o.extra);
end

% manuscript value
row = find(ctx.mv.id == string(id), 1);
if isempty(row)
    msStr = 'n/a';
    hasMs = false;
elseif strlength(ctx.mv.value(row)) == 0
    msStr = '';
    hasMs = false;
else
    msStr = char(ctx.mv.value(row));
    hasMs = true;
end

% computed value
if ~isempty(o.notrun)
    valStr = 'NOT RUN';
elseif ischar(value) || isstring(value)
    valStr = char(value);
elseif o.isP && value == 0
    valStr = '< 1e-300 (below machine precision)';
elseif o.isP
    valStr = sprintf('%.3e', value);
elseif abs(value - round(value)) < 1e-9 && abs(value) < 1e9
    valStr = sprintf('%d', round(value));
else
    valStr = sprintf('%.6g', value);
end

% match
if ~isempty(o.notrun)
    match = ['NOT RUN: ' o.notrun];
elseif isempty(row)
    match = 'no manuscript value';
elseif ~hasMs
    match = 'MISSING IN DOCX';
elseif ischar(value) || isstring(value)
    if strcmpi(strtrim(valStr), strtrim(msStr)), match = 'YES'; else, match = 'NO'; end
else
    m = str2double(msStr);
    if o.upper
        ok = value < m;
    else
        ok = abs(value - m) <= local_tol(msStr);
    end
    if ok, match = 'YES'; else, match = 'NO'; end
end

line = sprintf('[%s] %s | %s | %s | %s | %s', id, label, valStr, msStr, match, o.src);
fprintf(ctx.fid, '%s\n', line);

if strcmp(match, 'NO')
    REG(end+1, :) = {id, label, valStr, msStr, o.src}; %#ok<AGROW>
end
out = struct('id', id, 'label', label, 'value', value, 'manuscript', msStr, 'match', match);
end

function tol = local_tol(s)
% Half a unit in the last digit the manuscript prints, plus a small slack.
s = strtrim(s);
e = 0;
k = regexp(s, '[eE]', 'once');
if ~isempty(k)
    e = str2double(s(k+1:end));
    s = s(1:k-1);
end
d = regexp(s, '\.(\d+)$', 'tokens', 'once');
if isempty(d), nd = 0; else, nd = numel(d{1}); end
tol = 0.5 * 10^(e - nd) * (1 + 1e-6) + 1e-12;
end

function local_summary(ctx, REG)
fprintf(ctx.fid, '\n%s\nMISMATCH SUMMARY\n%s\n', repmat('=', 1, 78), repmat('=', 1, 78));
fprintf(ctx.fid, ['Statistics that differ from the manuscript by more than rounding.\n' ...
    'Format: [id] label | computed | manuscript | source\n' ...
    'Lines marked NOT RUN or MISSING IN DOCX above are not repeated here.\n\n']);
if isempty(REG)
    fprintf(ctx.fid, 'None.\n');
    return
end
groups = {'ANALYSIS', 'DATA', 'DOCUMENT', 'RECONSTRUCTED', 'GUESS'};
titles = {'Specified by the Methods', 'Counted or read directly from the data files', ...
    'Read from documents or model files', ...
    'Reconstructed from the manuscript description', ...
    'Specification not stated in the manuscript; one plausible version was run'};
for g = 1:numel(groups)
    k = find(strcmp(REG(:, 5), groups{g}));
    if isempty(k), continue, end
    fprintf(ctx.fid, '%s (%d):\n', titles{g}, numel(k));
    for i = k'
        fprintf(ctx.fid, '  [%s] %s | %s | %s | %s\n', REG{i, :});
    end
    fprintf(ctx.fid, '\n');
end
end
