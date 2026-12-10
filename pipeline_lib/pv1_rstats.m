function pv1_rstats(ctx, T, pattern)
% PV1_RSTATS  Write the rows of the R statistics table (stats_r.csv) whose id
% matches the regular expression PATTERN to the results file, in table order.
k = ~cellfun(@isempty, regexp(cellstr(T.id), pattern, 'once'));
for i = find(k)'
    pv1_stat(ctx, T.id(i), char(T.label(i)), T.value(i), 'src', char(T.src(i)), ...
        'isP', logical(T.isP(i)), 'upper', logical(T.upper(i)), 'extra', char(T.extra(i)));
end
end
