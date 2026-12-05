function P = rs_prepare_sample(D, X, V, t0, t1, spec, cfg, opts)
%RS_PREPARE_SAMPLE  Build the regression data of one estimation sample.
%   D      : daily (or weekly) panel with fields date, level, i, s
%   X, V   : surprises (n x 6, standardised, placed on D.date) and validity flags
%   t0, t1 : first and last date (datenum) of the estimation sample
%   spec   : 'S0' (no macro surprises) or 'S1' (with surprises)
%   opts.levels     : true -> rate in LEVELS (paper Table I) instead of changes
%   opts.drop_dates : datenums removed from the sample (e.g. crash days)
%
%   Regressors Z = [constant, 5 lags of i, 5 lags of s (, surprises)].
%   WHY lags may come from before t0: the paper's sample "runs from March
%   1985"; using earlier observations as initial conditions keeps every day
%   of March 1985 in the sample (standard practice in time series).
%   WHY all-zero surprise columns are dropped: in samples without any release
%   of an indicator (e.g. early rolling windows, before Bloomberg coverage)
%   the column is identically zero and X'X would be singular.
if nargin < 8, opts = struct(); end
levels     = rs_opt(opts, 'levels', false);
drop_dates = rs_opt(opts, 'drop_dates', []);

if levels, yi_all = D.level; else, yi_all = D.i; end
Li = rs_lagmat(yi_all, cfg.nlags);
Ls = rs_lagmat(D.s, cfg.nlags);
ok = D.date >= t0 & D.date <= t1 & ~isnan(yi_all) & ~isnan(D.s) ...
     & all(~isnan(Li), 2) & all(~isnan(Ls), 2);
if ~isempty(drop_dates)
    ok = ok & ~ismember(D.date, drop_dates);
end
idx = find(ok);

P.idx    = idx;
P.date   = D.date(idx);
P.yi     = yi_all(idx);
P.ys     = D.s(idx);
P.Z      = [ones(numel(idx), 1), Li(idx, :), Ls(idx, :)];
P.xnames = {};
P.xvalid = false(numel(idx), 0);
P.levels = levels;
if strcmp(spec, 'S1')
    keep     = find(any(X(idx, :) ~= 0, 1));
    P.Z      = [P.Z, X(idx, keep)];
    P.xnames = cfg.ind_names(keep);
    P.xvalid = V(idx, keep);
end
P.nx = numel(P.xnames);
end
