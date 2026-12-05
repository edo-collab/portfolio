function EXT = s08_extension(DATA, SUR, cfg)
%S08_EXTENSION  Updated data (spec 4.10): steps 4.4-4.8 on
%   - the full sample 1985:3-2026:11 and five subsamples
%     (1985-1999, 2000-2008, 2009-2015, 2016-2019, 2020-2026),
%   - with the 3-month T-bill (DTB3) and the 2-year yield (DGS2: the
%     T-bill is stuck at ~0 at the zero lower bound 2009-2015 and
%     2020-2021, so it cannot react to anything),
%   - for S0 and S1,
%   - and on rolling 7-year windows moved every 6 months (bootstrap 5-95%
%     bands), plotted in s09.
%   Each estimation re-runs the reduced form, the regimes (thresholds
%   computed within the sample) and the bootstrap inside that sample.
%   The number of days in each regime is reported, with a warning when a
%   regime has fewer than 40 observations. The fed-funds probability of
%   section 4.8 is computed for the T-bill only (the 4/3 factor is specific
%   to the 3-month bill); for DGS2 the bp response to a 5% S&P move is given.

fprintf('[s08] Extension to 2026 ...\n');
erows = cell(0, 30);
t1rows = cell(0, 10);
for r = 1:numel(cfg.rates)
    rate = cfg.rates{r};
    D = DATA.(rate);
    for smp = 1:size(cfg.ext_samples, 1)
        [lab, t0, t1] = cfg.ext_samples{smp, :};
        for q = 1:numel(cfg.specs)
            spec = cfg.specs{q};
            R = rs_run_sample(D, SUR.(rate).X, SUR.(rate).V, t0, t1, spec, cfg);
            zlb = mean(D.dff(R.P.idx) <= cfg.zlb_level);
            cis = corrcoef(R.P.yi, R.P.ys);
            row = {lab, rate, spec, datestr(R.P.date(1), 'yyyy-mm-dd'), datestr(R.P.date(end), 'yyyy-mm-dd'), ...
                   numel(R.P.yi), R.nn(1), R.nn(2), R.nn(3), R.nn(4), 100 * zlb, cis(1, 2), ...
                   R.T1.coef(end), R.T1.t_ols(end), R.E.beta(1), R.E.beta(2), R.E.beta(3), R.E.beta(4), ...
                   R.E.beta(5), NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, R.E.regimes_used, R.warn};
            if R.ok
                S5 = R.stats(5);
                I = rs_interpret(R.E.beta(5));
                prob = 100 * I.prob_25bp;
                if ~strcmp(rate, 'DTB3'), prob = NaN; end
                row(20:28) = {S5.mean, S5.sd, S5.median, S5.p05, S5.p95, S5.mass_below_zero, ...
                              R.overid_share, I.bp_tbill, prob};
            end
            erows(end + 1, :) = row; %#ok<AGROW>
            for j = 1:numel(R.T1.names)
                t1rows(end + 1, :) = {lab, rate, spec, R.T1.names{j}, R.T1.coef(j), R.T1.impact_bp(j), ...
                    R.T1.t_ols(j), R.T1.t_white(j), R.T1.n_events(j), R.T1.N}; %#ok<AGROW>
            end
            fprintf('      %-15s %s %s: N=%5d n=%d/%d/%d/%d ZLB=%5.1f%% beta_all=%7.4f [%7.4f, %7.4f] %s\n', ...
                lab, rate, spec, numel(R.P.yi), R.nn, 100 * zlb, R.E.beta(5), row{23}, row{24}, R.warn);
            EXT.run.(rate).(spec){smp} = struct('label', lab, 'beta', R.E.beta, 'nn', R.nn, ...
                'p05', row{23}, 'p95', row{24}, 'warn', R.warn);
        end
    end
end
hdr = {'sample', 'rate', 'spec', 'first', 'last', 'N', 'n1', 'n2', 'n3', 'n4', 'zlb_share_pct', ...
       'corr_i_s', 'table1_sp_coef', 'table1_sp_t', 'point_123', 'point_124', 'point_134', 'point_234', ...
       'point_all', 'boot_mean_all', 'boot_sd_all', 'boot_median_all', 'boot_p05_all', 'boot_p95_all', ...
       'boot_mass_below_zero_all', 'overid_share_123_vs_124', 'bp_per_5pct_sp_all', 'prob_25bp_pct_all', ...
       'gmm_regimes_used', 'warning'};
rs_write_csv(fullfile(cfg.out_dir, 'extension_table.csv'), hdr, erows);
rs_write_csv(fullfile(cfg.out_dir, 'extension_table1.csv'), ...
    {'sample', 'rate', 'spec', 'variable', 'coef', 'impact_1sd_bp', 't_ols', 't_white', 'n_events', 'N'}, t1rows);
EXT.table = erows;
EXT.header = hdr;

% ---- v2 robustness: subsamples by monetary-policy regime (non-contiguous) -----------------
%   ZLB day = DFF <= cfg.zlb_level. Days outside the chosen regime are dropped from the sample
%   (opts.drop_dates); lags are still the previous common days, and the 30-day rolling windows
%   simply run across the (few) junctions between the pieces - noted in the choices log.
prows = cell(0, 30);
for r = 1:numel(cfg.rates)
    rate = cfg.rates{r};
    D = DATA.(rate);
    for smp = 1:size(cfg.policy_samples, 1)
        [lab, t0, t1, mode] = cfg.policy_samples{smp, :};
        inwin = D.date >= t0 & D.date <= t1;
        iszlb = D.dff <= cfg.zlb_level;
        switch mode
            case 'zlb',    drop = D.date(inwin & ~iszlb);
            case 'nonzlb', drop = D.date(inwin & iszlb);
            otherwise,     drop = [];
        end
        for q = 1:numel(cfg.specs)
            spec = cfg.specs{q};
            R = rs_run_sample(D, SUR.(rate).X, SUR.(rate).V, t0, t1, spec, cfg, struct('drop_dates', drop));
            zlb = mean(D.dff(R.P.idx) <= cfg.zlb_level);
            cis = corrcoef(R.P.yi, R.P.ys);
            row = {lab, rate, spec, datestr(R.P.date(1), 'yyyy-mm-dd'), datestr(R.P.date(end), 'yyyy-mm-dd'), ...
                   numel(R.P.yi), R.nn(1), R.nn(2), R.nn(3), R.nn(4), 100 * zlb, cis(1, 2), ...
                   R.T1.coef(end), R.T1.t_ols(end), R.E.beta(1), R.E.beta(2), R.E.beta(3), R.E.beta(4), ...
                   R.E.beta(5), NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, NaN, R.E.regimes_used, R.warn};
            if R.ok
                S5 = R.stats(5);
                I = rs_interpret(R.E.beta(5));
                prob = 100 * I.prob_25bp;
                if ~strcmp(rate, 'DTB3'), prob = NaN; end
                row(20:28) = {S5.mean, S5.sd, S5.median, S5.p05, S5.p95, S5.mass_below_zero, ...
                              R.overid_share, I.bp_tbill, prob};
            end
            prows(end + 1, :) = row; %#ok<AGROW>
            fprintf('      [policy split] %-34s %s %s: N=%5d n=%d/%d/%d/%d ZLB=%5.1f%% beta_all=%7.4f [%7.4f, %7.4f] %s\n', ...
                lab, rate, spec, numel(R.P.yi), R.nn, 100 * zlb, R.E.beta(5), row{23}, row{24}, R.warn);
        end
    end
end
rs_write_csv(fullfile(cfg.out_dir, 'extension_policy_split.csv'), hdr, prows);
EXT.policy = prows;

% ---- rolling windows -------------------------------------------------------------------
EXT.rolling = cell(0, 20);
if ~cfg.run_rolling
    return
end
[y0, m0] = datevec(cfg.repl_start);
last_day = min(DATA.DTB3.date(end), DATA.DGS2.date(end));
starts = [];
ends = [];
w = 0;
while true
    a = datenum(y0, m0 + cfg.rolling_step * w, 1);
    b = datenum(y0 + cfg.rolling_years, m0 + cfg.rolling_step * w, 1) - 1;
    if b > last_day, break; end
    starts(end + 1) = a; %#ok<AGROW>
    ends(end + 1) = b; %#ok<AGROW>
    w = w + 1;
end
fprintf('      rolling: %d windows of %d years, every %d months, %d draws each\n', ...
    numel(starts), cfg.rolling_years, cfg.rolling_step, cfg.nboot_rolling);
roll = cell(0, 20);
for r = 1:numel(cfg.rates)
    rate = cfg.rates{r};
    D = DATA.(rate);
    for q = 1:numel(cfg.specs)
        spec = cfg.specs{q};
        t_roll = tic;
        for w = 1:numel(starts)
            R = rs_run_sample(D, SUR.(rate).X, SUR.(rate).V, starts(w), ends(w), spec, cfg, ...
                              struct('nboot', cfg.nboot_rolling));
            row = {rate, spec, datestr(starts(w), 'yyyy-mm-dd'), datestr(ends(w), 'yyyy-mm-dd'), ...
                   datestr(starts(w) + (ends(w) - starts(w)) / 2, 'yyyy-mm-dd'), numel(R.P.yi), ...
                   R.nn(1), R.nn(2), R.nn(3), R.nn(4), R.E.beta(1), R.E.beta(2), R.E.beta(5), ...
                   NaN, NaN, NaN, NaN, R.E.regimes_used, R.warn, starts(w) + (ends(w) - starts(w)) / 2};
            if R.ok
                row(14:17) = {R.stats(5).p05, R.stats(5).p95, R.stats(5).median, R.stats(5).mass_below_zero};
            end
            roll(end + 1, :) = row; %#ok<AGROW>
        end
        fprintf('      rolling %s %s done (%.0f s)\n', rate, spec, toc(t_roll));
    end
end
rs_write_csv(fullfile(cfg.out_dir, 'rolling_beta.csv'), ...
    {'rate', 'spec', 'start', 'end', 'mid', 'N', 'n1', 'n2', 'n3', 'n4', 'beta_123', 'beta_124', ...
     'beta_all', 'p05_all', 'p95_all', 'boot_median_all', 'mass_below_zero_all', 'gmm_regimes_used', ...
     'warning', 'mid_datenum'}, roll);
EXT.rolling = roll;
end
