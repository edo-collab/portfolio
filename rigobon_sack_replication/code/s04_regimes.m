function REP = s04_regimes(REP, cfg)
%S04_REGIMES  Volatility regimes and Table II (replication sample).
%   30-day TRAILING rolling variance of each residual series (main choice:
%   uses past information only; the centred window is a robustness check in
%   s07). A series is "high variance" when its rolling variance exceeds its
%   mean + 1 SD over the estimation sample. Regimes: 1 both low, 2 stock
%   high only, 3 both high, 4 rate high only. The first 29 days have no
%   full window and stay unclassified.
%   Table II: variance of policy (rate) residuals, variance of stock
%   residuals, their covariance and the frequency of each regime.

fprintf('[s04] Regimes and Table II ...\n');
PB = rs_paper_benchmark();
thr_rows = cell(0, 7);
for q = 1:numel(cfg.specs)
    spec = cfg.specs{q};
    [reg, rvi, rvs, thr_i, thr_s] = rs_define_regimes(REP.(spec).Vres, cfg.roll_window, cfg.thr_k, 'trailing');
    [Om, nn] = rs_regime_cov(REP.(spec).Vres, reg, 4);
    REP.(spec).reg = reg;  REP.(spec).rvi = rvi;  REP.(spec).rvs = rvs;
    REP.(spec).thr_i = thr_i;  REP.(spec).thr_s = thr_s;
    REP.(spec).Om = Om;  REP.(spec).nn = nn;
    ncl = sum(reg > 0);
    rows = cell(4, 10);
    for j = 1:4
        rows(j, :) = {j, Om(j, 1), Om(j, 3), Om(j, 2), nn(j), 100 * nn(j) / ncl, ...
                      PB.table2(j, 1), PB.table2(j, 2), PB.table2(j, 3), PB.table2(j, 4)};
        fprintf('      %s regime %d: var_i=%.5f var_s=%.4f cov=%.5f n=%d (%.1f%%)  [paper %.5f %.4f %.5f %.1f%%]\n', ...
            spec, j, Om(j, 1), Om(j, 3), Om(j, 2), nn(j), 100 * nn(j) / ncl, PB.table2(j, :));
    end
    rs_write_csv(fullfile(cfg.out_dir, ['table2_', spec, '.csv']), ...
        {'regime', 'var_rate_resid', 'var_stock_resid', 'covariance', 'n_obs', 'freq_pct', ...
         'paper_var_rate', 'paper_var_stock', 'paper_cov', 'paper_freq_pct'}, rows);
    thr_rows(end + 1, :) = {spec, 'trailing', cfg.roll_window, cfg.thr_k, thr_i, thr_s, sum(reg == 0)}; %#ok<AGROW>
end
rs_write_csv(fullfile(cfg.out_dir, 'regime_thresholds.csv'), ...
    {'spec', 'window_type', 'window_obs', 'k_sd', 'threshold_var_rate', 'threshold_var_stock', ...
     'n_unclassified'}, thr_rows);
end
