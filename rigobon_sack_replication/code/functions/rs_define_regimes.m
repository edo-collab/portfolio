function [reg, rvi, rvs, thr_i, thr_s] = rs_define_regimes(Vres, w, k, kind)
%RS_DEFINE_REGIMES  Paper Section IV: a residual series is in a HIGH-variance
%   state when its rolling variance exceeds its sample mean plus k sample SDs
%   (mean and SD computed over the estimation sample). Four regimes:
%     1 = both low, 2 = stock high only, 3 = both high, 4 = rate high only
%   (the numbering of the paper's Table II). 0 = not classified (no window).
rvi = rs_rolling_var(Vres(:, 1), w, kind);
rvs = rs_rolling_var(Vres(:, 2), w, kind);
ok  = ~isnan(rvi) & ~isnan(rvs);
thr_i = mean(rvi(ok)) + k * std(rvi(ok));
thr_s = mean(rvs(ok)) + k * std(rvs(ok));
hi = rvi > thr_i;
hs = rvs > thr_s;
reg = zeros(size(rvi));
reg(ok & ~hi & ~hs) = 1;
reg(ok & ~hi &  hs) = 2;
reg(ok &  hi &  hs) = 3;
reg(ok &  hi & ~hs) = 4;
end
