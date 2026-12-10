function pv1_stats_or_notrun(ctx, T, items, why, src)
% PV1_STATS_OR_NOTRUN  Write statistics from an R statistics table, or a
% NOT RUN line for each one the table does not contain.
%
%   items  n-by-2 cell: id, label. The label is used only for NOT RUN lines;
%          computed lines carry the label written by the R script.
%   why    reason printed on NOT RUN lines
%   src    source label for NOT RUN lines (default 'RECONSTRUCTED')
if nargin < 5, src = 'RECONSTRUCTED'; end
for k = 1:size(items, 1)
    i = find(T.id == string(items{k, 1}), 1);
    if isempty(i) || isnan(T.value(i))
        pv1_stat(ctx, items{k, 1}, items{k, 2}, NaN, 'notrun', why, 'src', src, ...
            'upper', contains(items{k, 2}, 'upper bound'));
    else
        pv1_stat(ctx, T.id(i), char(T.label(i)), T.value(i), 'src', char(T.src(i)), ...
            'isP', logical(T.isP(i)), 'upper', logical(T.upper(i)), 'extra', char(T.extra(i)));
    end
end
end
