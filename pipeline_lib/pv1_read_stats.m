function T = pv1_read_stats(file)
% PV1_READ_STATS  Read a statistics table written by one of the R scripts
% (columns id, label, value, src, isP, upper, extra). Returns an empty table
% with the same columns when the file does not exist.
if ~isfile(file)
    T = table(strings(0, 1), strings(0, 1), zeros(0, 1), strings(0, 1), zeros(0, 1), zeros(0, 1), strings(0, 1), ...
        'VariableNames', {'id', 'label', 'value', 'src', 'isP', 'upper', 'extra'});
    return
end
opts = detectImportOptions(file, 'Delimiter', ',');
opts = setvartype(opts, {'id', 'label', 'src', 'extra'}, 'string');
opts = setvartype(opts, {'value', 'isP', 'upper'}, 'double');
T = readtable(file, opts);
T.extra(ismissing(T.extra)) = "";
end
