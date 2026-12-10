function r = pv1_welch(x1, x2)
% PV1_WELCH  Welch two-sample t test (unequal variances), group 1 minus group 2.
[~, p, ~, st] = ttest2(x1, x2, 'Vartype', 'unequal');
r = struct('t', st.tstat, 'df', st.df, 'p', p, 'm1', mean(x1), 'm2', mean(x2), ...
    'sd1', std(x1), 'sd2', std(x2), 'n1', numel(x1), 'n2', numel(x2));
end
