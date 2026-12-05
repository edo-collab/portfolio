function R = rs_run_sample(D, X, V, t0, t1, spec, cfg, opts)
%RS_RUN_SAMPLE  The whole estimation chain for one sample:
%   reduced form -> Table I -> regimes -> Omega_j -> beta (subsets + GMM)
%   -> bootstrap. Used by s07 (robustness) and s08 (extension); s03-s06 run
%   the same functions one step at a time for the replication sample.
%   opts: k (threshold, default cfg.thr_k), kind ('trailing'), window
%   (cfg.roll_window), levels (false), drop_dates ([]), two_regime (false),
%   nboot (cfg.nboot).
if nargin < 8, opts = struct(); end
k      = rs_opt(opts, 'k', cfg.thr_k);
kind   = rs_opt(opts, 'kind', 'trailing');
window = rs_opt(opts, 'window', cfg.roll_window);
nboot  = rs_opt(opts, 'nboot', cfg.nboot);
two    = rs_opt(opts, 'two_regime', false);

R.spec = spec;  R.t0 = t0;  R.t1 = t1;  R.k = k;  R.kind = kind;  R.window = window;
R.P    = rs_prepare_sample(D, X, V, t0, t1, spec, cfg, opts);
R.Vres = rs_reduced_form(R.P);
R.T1   = rs_table1(R.P);
[R.reg, R.rvi, R.rvs, R.thr_i, R.thr_s] = rs_define_regimes(R.Vres, window, k, kind);
[R.Om, R.nn] = rs_regime_cov(R.Vres, R.reg, 4);
R.E    = rs_estimate_all(R.Om, R.nn, cfg);
R.ok   = ~isempty(R.E.regimes_used);
R.warn = rs_regime_warning(R.nn, R.E, cfg);
if two
    R.two = cell(1, 3);  R.ratio = NaN(1, 3);
    for j = 2:4
        if R.E.usable(1) && R.E.usable(j)
            R.two{j - 1} = rs_two_regime_beta(R.Om(1, :), R.Om(j, :));
        else
            R.two{j - 1} = rs_two_regime_beta(NaN(1, 3), NaN(1, 3));
        end
        % homoskedastic policy shock AND no common shock: dCov / dVar(s)
        R.ratio(j - 1) = (R.Om(j, 2) - R.Om(1, 2)) / (R.Om(j, 3) - R.Om(1, 3));
    end
end
R.nboot = 0;
if nboot > 0 && R.ok
    R.nboot = nboot;
    R.BT = rs_bootstrap(R.Om, R.nn, nboot, R.E, cfg, struct('two_regime', two));
    R.stats = rs_dist_stats(R.BT.draws(:, 1));
    for s = 2:5
        R.stats(s) = rs_dist_stats(R.BT.draws(:, s));
    end
    d = R.BT.draws(:, 1) - R.BT.draws(:, 2);
    d = d(~isnan(d));
    if isempty(d), R.overid_share = NaN; else, R.overid_share = mean(d < 0); end
end
end
