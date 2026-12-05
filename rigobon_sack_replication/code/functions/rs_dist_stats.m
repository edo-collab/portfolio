function S = rs_dist_stats(x)
%RS_DIST_STATS  Summary of a bootstrap distribution (Table III rows):
%   mean, SD, median, mass below zero, 5th and 95th percentiles, number of
%   valid (non-NaN, i.e. real-root) draws.
x = x(~isnan(x));
S.n_valid = numel(x);
if numel(x) < 2
    S.mean = NaN; S.sd = NaN; S.median = NaN; S.mass_below_zero = NaN;
    S.p05 = NaN; S.p95 = NaN;
    return
end
S.mean = mean(x);
S.sd = std(x);
S.median = median(x);
S.mass_below_zero = mean(x < 0);
S.p05 = rs_prctile(x, 5);
S.p95 = rs_prctile(x, 95);
end
