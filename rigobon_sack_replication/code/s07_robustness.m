function ROB = s07_robustness(DATA, SUR, REP, cfg)
%S07_ROBUSTNESS  Robustness checks on the replication sample (spec 4.9).
%   1. Model WITHOUT the common shock (paper p. 658): two regimes identify
%      beta; estimates for {1,2}, {1,3}, {1,4} and the overidentification
%      test {1,2} vs {1,3} with the same bootstrap draws as Table III.
%   2. Thresholds of 0.5 and 2 SD (paper Table V).
%   3. "Random" 3- and 6-month regimes (paper Table IV). The paper's text
%      ("split the sample every three and six months and treat each as a
%      separate regime") and its table header ("random") allow two readings,
%      both reported:
%        A. every block is its own regime (GMM on all blocks, moments
%           relative to the cross-block average: no block is special);
%        B. blocks assigned at random (rng(12345)) to four regimes, then the
%           four-regime GMM as in Table III.
%   4. Weekly data (paper Table VI), 1 SD and 0.5 SD: 6-week window (same
%      calendar span as 30 trading days, main) and 30-week window.
%   5. Centred instead of trailing rolling window.
%   6. S0 vs S1: every row is reported for both.
%   Extra (not in the spec, clearly labelled):
%   7. T-bill in LEVELS, the specification implied by the paper's Table I
%      (R2 = 0.99): shows that beta is unaffected (paper footnote 8).
%   8. Excluding 19-20 October 1987: two crash days that dominate the OLS
%      slope of Table I and the regime-3 covariance.

fprintf('[s07] Robustness ...\n');
PB = rs_paper_benchmark();
D = DATA.DTB3;
X = SUR.DTB3.X;
V = SUR.DTB3.V;
rows = cell(0, 25);
ROB = struct();

for q = 1:numel(cfg.specs)
    spec = cfg.specs{q};
    M = REP.(spec);

    % --- main (for reference) ---------------------------------------------------------
    Rm.P = M.P; Rm.nn = M.nn; Rm.E = M.E; Rm.stats = M.stats; Rm.overid_share = M.overid_share;
    Rm.warn = rs_regime_warning(M.nn, M.E, cfg); Rm.ok = true;
    rows(end + 1, :) = rob_row('main (1 SD, trailing 30-day)', spec, Rm, PB.table3(:, 5)', ''); %#ok<AGROW>

    % --- 2. thresholds --------------------------------------------------------------------
    R = rs_run_sample(D, X, V, cfg.repl_start, cfg.repl_end, spec, cfg, struct('k', 0.5));
    rows(end + 1, :) = rob_row('threshold 0.5 SD', spec, R, PB.table5_05, ''); %#ok<AGROW>
    ROB.(spec).thr05 = R;
    R = rs_run_sample(D, X, V, cfg.repl_start, cfg.repl_end, spec, cfg, struct('k', 2));
    rows(end + 1, :) = rob_row('threshold 2 SD', spec, R, PB.table5_2, ''); %#ok<AGROW>
    ROB.(spec).thr2 = R;

    % --- 5. centred window -------------------------------------------------------------------
    R = rs_run_sample(D, X, V, cfg.repl_start, cfg.repl_end, spec, cfg, struct('kind', 'centred'));
    rows(end + 1, :) = rob_row('centred 30-day window', spec, R, [], ''); %#ok<AGROW>
    ROB.(spec).centred = R;

    % --- 3. random 3- and 6-month regimes ---------------------------------------------------------
    for months = [3, 6]
        if months == 3, pbm = PB.table4_3m; else, pbm = PB.table4_6m; end
        blk = rs_random_blocks(M.P.date, cfg.repl_start, months);
        nb  = max(blk);
        % A. each block a regime
        [Ob, nb_obs] = rs_regime_cov(M.Vres, blk, nb);
        okb = rs_usable_regimes(Ob, nb_obs, cfg);     % (all blocks are usable in practice)
        Ob = Ob(okb, :);  nb_obs = nb_obs(okb);
        st0 = [M.E.beta(1), M.E.theta(1)];
        G = rs_beta_gmm(Ob, st0, cfg, true);
        Eb = struct('beta', [NaN NaN NaN NaN G.beta], 'theta', [NaN NaN NaN NaN G.theta], 'regimes_used', '');
        BT = rs_bootstrap(Ob, nb_obs, cfg.nboot, Eb, cfg, ...
                          struct('subsets', false, 'demean', true, 'start', [G.beta, G.theta]));
        RA.P = M.P;  RA.nn = [nb; min(nb_obs); max(nb_obs); NaN];  RA.E = Eb;  RA.ok = true;
        RA.stats = rs_dist_stats(BT.draws(:, 1));
        for s = 2:5, RA.stats(s) = rs_dist_stats(BT.draws(:, s)); end
        RA.overid_share = NaN;  RA.warn = '';
        rows(end + 1, :) = rob_row(sprintf('%d-month blocks, each a regime', months), spec, RA, pbm, ...
            sprintf('%d blocks; n1 = number of blocks, n2/n3 = min/max obs per block', nb)); %#ok<AGROW>
        % B. blocks pooled at random into four regimes
        s_old = rng;
        rng(cfg.seed, 'twister');
        u = rand(nb, 1);
        rng(s_old);
        assign = ceil(4 * u);
        regB = assign(blk);
        [OB, nB] = rs_regime_cov(M.Vres, regB, 4);
        EB = rs_estimate_all(OB, nB, cfg);
        RB.P = M.P;  RB.nn = nB;  RB.E = EB;  RB.ok = ~isempty(EB.regimes_used);
        BTB = rs_bootstrap(OB, nB, cfg.nboot, EB, cfg);
        RB.stats = rs_dist_stats(BTB.draws(:, 1));
        for s = 2:5, RB.stats(s) = rs_dist_stats(BTB.draws(:, s)); end
        dd = BTB.draws(:, 1) - BTB.draws(:, 2);  dd = dd(~isnan(dd));
        RB.overid_share = mean(dd < 0);  RB.warn = rs_regime_warning(nB, EB, cfg);
        rows(end + 1, :) = rob_row(sprintf('%d-month blocks, random 4 regimes', months), spec, RB, pbm, ...
            sprintf('first block assignments: %s', sprintf('%d ', assign(1:min(5, nb))))); %#ok<AGROW>
    end

    % --- 4. weekly data -----------------------------------------------------------------------------
    [W, Xw, Vw] = rs_weekly_data(D, X, V);
    for w = [cfg.roll_window_weekly, cfg.roll_window_weekly_alt]
        for kk = [1, 0.5]
            if kk == 1, pbw = PB.table6_1; else, pbw = PB.table6_05; end
            R = rs_run_sample(W, Xw, Vw, cfg.repl_start, cfg.repl_end, spec, cfg, struct('k', kk, 'window', w));
            rows(end + 1, :) = rob_row(sprintf('weekly %g SD (%d-week window)', kk, w), spec, R, pbw, ''); %#ok<AGROW>
            if w == cfg.roll_window_weekly && kk == 0.5
                ROB.(spec).weekly05 = R;
            end
        end
    end

    % --- 7. extra: T-bill in levels ------------------------------------------------------------------
    R = rs_run_sample(D, X, V, cfg.repl_start, cfg.repl_end, spec, cfg, struct('levels', true));
    rows(end + 1, :) = rob_row('EXTRA: T-bill in levels', spec, R, [], ''); %#ok<AGROW>
    ROB.(spec).levels = R;
    write_table1(fullfile(cfg.out_dir, ['table1_levels_', spec, '.csv']), R.T1, PB);
    fprintf('      %s levels: Table I R2=%.4f, SD(dep)=%.3f (paper 0.99, 1.43); beta_all=%.4f\n', ...
        spec, R.T1.R2, R.T1.sd_dep, R.E.beta(5));

    % --- 8. extra: excluding the two crash days ----------------------------------------------------
    R = rs_run_sample(D, X, V, cfg.repl_start, cfg.repl_end, spec, cfg, struct('drop_dates', cfg.crash_days));
    rows(end + 1, :) = rob_row('EXTRA: excl. 19-20 Oct 1987', spec, R, [], ''); %#ok<AGROW>
    ROB.(spec).nocrash = R;
    write_table1(fullfile(cfg.out_dir, ['table1_excl_crash_', spec, '.csv']), R.T1, PB);
    fprintf('      %s excl. crash: Table I S&P coef=%.5f t=%.2f (paper t=-1.90); beta_all=%.4f\n', ...
        spec, R.T1.coef(end), R.T1.t_ols(end), R.E.beta(5));

    % --- 9. v2 EXTRA: later start dates (role of the 1987 crash period) -----------------------
    %   The paper reports N = 2,733 for "1985:3-1999:12", but there are 3,710 common days in that
    %   span; a start in Feb-1989 gives ~2,731. Re-estimate from 1988 and 1989 to show how much
    %   of beta comes from the October 1987 crash and its aftermath.
    for st = cfg.alt_starts
        R = rs_run_sample(D, X, V, st, cfg.repl_end, spec, cfg);
        rows(end + 1, :) = rob_row(sprintf('EXTRA: start %s', datestr(st, 'mmm-yyyy')), spec, R, [], ...
            sprintf('sample %s to %s', datestr(st, 'yyyy-mm-dd'), datestr(cfg.repl_end, 'yyyy-mm-dd'))); %#ok<AGROW>
        [yy_st, ~] = datevec(st);
        ROB.(spec).(sprintf('start%d', yy_st)) = R;
    end

    % --- 1. no common shock (two regimes) ----------------------------------------------------
    ROB.(spec).two = M.two;
end

hdr = {'variant', 'spec', 'N', 'n1', 'n2', 'n3', 'n4', 'point_123', 'point_124', 'point_134', ...
       'point_234', 'point_all', 'boot_mean_123', 'boot_sd_123', 'boot_mass_below_zero_123', ...
       'boot_mean_all', 'boot_sd_all', 'boot_median_all', 'boot_mass_below_zero_all', ...
       'overid_share_123_vs_124', 'paper_mean_all', 'paper_sd_all', 'paper_median_all', ...
       'paper_mass_below_zero_all', 'warning_or_note'};
rs_write_csv(fullfile(cfg.out_dir, 'robustness_summary.csv'), hdr, rows);
for r = 1:size(rows, 1)
    fprintf('      %-36s %s: beta_all=%7.4f  boot mean=%7.4f sd=%6.4f mass<0=%5.1f%%  %s\n', ...
        rows{r, 1}, rows{r, 2}, rows{r, 12}, rows{r, 16}, rows{r, 17}, 100 * rows{r, 19}, rows{r, 25});
end
ROB.summary = rows;

% --- 1. no-common-shock table ---------------------------------------------------------------
nrows = cell(0, 14);
for q = 1:numel(cfg.specs)
    spec = cfg.specs{q};
    M = REP.(spec);
    dd = M.BT.draws2(:, 1) - M.BT.draws2(:, 2);
    dd = dd(~isnan(dd));
    sh = mean(dd < 0);
    for j = 1:3
        T2 = M.two{j};
        s2 = rs_dist_stats(M.BT.draws2(:, j));
        nrows(end + 1, :) = {spec, sprintf('1,%d', j + 1), T2.beta, T2.alpha, T2.root_other, T2.rule, ...
            T2.beta_smaller_root, M.ratio(j), s2.mean, s2.sd, s2.median, s2.mass_below_zero, sh, ...
            2 * min(sh, 1 - sh)}; %#ok<AGROW>
        fprintf('      no common shock %s {1,%d}: beta=%.4f alpha=%.2f [%s]; boot mean=%.4f sd=%.4f\n', ...
            spec, j + 1, T2.beta, T2.alpha, T2.rule, s2.mean, s2.sd);
    end
    fprintf('      no common shock %s: overid {1,2} vs {1,3}: share<0 = %.1f%% (two-sided p = %.3f)\n', ...
        spec, 100 * sh, 2 * min(sh, 1 - sh));
end
rs_write_csv(fullfile(cfg.out_dir, 'robustness_no_common_shock.csv'), ...
    {'spec', 'regimes', 'beta', 'alpha', 'other_root', 'selection_rule', 'beta_smaller_root_rule', ...
     'beta_ratio_homosk_policy', 'boot_mean', 'boot_sd', 'boot_median', 'boot_mass_below_zero', ...
     'overid_12_vs_13_share_below_zero', 'overid_two_sided_p'}, nrows);
end

% =========================================================================
function row = rob_row(name, spec, R, pb, note)
nan5 = NaN(1, 5);
if isempty(pb), pb = NaN(1, 4); end
beta = nan5;  mean5 = nan5;  sd5 = nan5;  med5 = nan5;  mbz5 = nan5;  ov = NaN;
if isfield(R, 'E') && isfield(R.E, 'beta'), beta = R.E.beta; end
if isfield(R, 'stats')
    for s = 1:numel(R.stats)
        mean5(s) = R.stats(s).mean;  sd5(s) = R.stats(s).sd;
        med5(s) = R.stats(s).median; mbz5(s) = R.stats(s).mass_below_zero;
    end
end
if isfield(R, 'overid_share'), ov = R.overid_share; end
w = '';
if isfield(R, 'warn'), w = R.warn; end
if ~isempty(note), w = strtrim([w, ' ', note]); end
nn = R.nn(:)';
if numel(nn) < 4, nn = [nn, NaN(1, 4 - numel(nn))]; end
row = {name, spec, numel(R.P.yi), nn(1), nn(2), nn(3), nn(4), beta(1), beta(2), beta(3), ...
       beta(4), beta(5), mean5(1), sd5(1), mbz5(1), mean5(5), sd5(5), med5(5), mbz5(5), ov, ...
       pb(1), pb(2), pb(3), pb(4), w};
end

% =========================================================================
function write_table1(file, T1, PB)
rows = cell(numel(T1.names), 9);
for j = 1:numel(T1.names)
    pj = find(strcmp(PB.table1_vars, T1.names{j}), 1);
    rows(j, :) = {T1.names{j}, T1.coef(j), T1.impact_bp(j), T1.t_ols(j), T1.t_white(j), ...
                  T1.sd_regr(j), T1.n_events(j), PB.table1_impact(pj), PB.table1_t(pj)};
end
rs_write_csv(file, {'variable', 'coef', 'impact_1sd_bp', 't_ols', 't_white', 'sd_regressor', ...
                    'n_events', 'paper_impact_bp', 'paper_t'}, rows);
end
