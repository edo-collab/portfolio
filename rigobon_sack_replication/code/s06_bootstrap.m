function REP = s06_bootstrap(REP, cfg)
%S06_BOOTSTRAP  Distribution of beta (paper Table III, Figures IV-V).
%   Paper p. 654-655: "we use the asymptotic distribution of the covariance
%   matrices in each regime and solve for the estimated coefficient in 1000
%   draws". For each regime j with n_j observations: draw n_j vectors from
%   N(0, Omega_hat_j), take their sample covariance, re-estimate. The SAME
%   draws feed every subset and the GMM, so differences between estimates
%   (overidentification test, Figure V) are correctly distributed.
%   Table III: mean, SD, median, mass below zero. Figure V test: share of
%   draws with beta(1,2,3) - beta(1,2,4) < 0 (paper: 61.8% -> not rejected).
%   Section 4.8: translation of beta into the probability of a 25 bp move.

fprintf('[s06] Bootstrap (%d draws) ...\n', cfg.nboot);
PB = rs_paper_benchmark();
int_rows = cell(0, 7);
for q = 1:numel(cfg.specs)
    spec = cfg.specs{q};
    E = REP.(spec).E;
    BT = rs_bootstrap(REP.(spec).Om, REP.(spec).nn, cfg.nboot, E, cfg, struct('two_regime', true));
    REP.(spec).BT = BT;
    st = rs_dist_stats(BT.draws(:, 1));
    for s = 2:5
        st(s) = rs_dist_stats(BT.draws(:, s));
    end
    REP.(spec).stats = st;

    % Table III (replica and paper side by side) -----------------------------
    lab = {'point_estimate', 'mean', 'sd', 'median', 'mass_below_zero', 'p05', 'p95', ...
           'n_valid_draws', 'n_complex_draws', 'paper_mean', 'paper_sd', 'paper_median', ...
           'paper_mass_below_zero'};
    rows = cell(numel(lab), 6);
    for r = 1:numel(lab)
        rows{r, 1} = lab{r};
        for s = 1:5
            switch lab{r}
                case 'point_estimate', v = E.beta(s);
                case 'n_complex_draws', v = BT.ncomplex(s);
                case 'n_valid_draws', v = st(s).n_valid;
                case 'paper_mean', v = PB.table3(1, s);
                case 'paper_sd', v = PB.table3(2, s);
                case 'paper_median', v = PB.table3(3, s);
                case 'paper_mass_below_zero', v = PB.table3(4, s);
                otherwise, v = st(s).(lab{r});
            end
            rows{r, s + 1} = v;
        end
    end
    rs_write_csv(fullfile(cfg.out_dir, ['table3_', spec, '.csv']), ...
        {'statistic', 'regimes_123', 'regimes_124', 'regimes_134', 'regimes_234', 'all_GMM'}, rows);
    for s = 1:5
        fprintf('      %s %-6s point=%.4f mean=%.4f sd=%.4f median=%.4f mass<0=%5.1f%% complex=%d\n', ...
            spec, E.names{s}, E.beta(s), st(s).mean, st(s).sd, st(s).median, ...
            100 * st(s).mass_below_zero, BT.ncomplex(s));
    end

    % overidentification tests ---------------------------------------------------
    d = BT.draws(:, 1) - BT.draws(:, 2);
    d = d(~isnan(d));
    REP.(spec).overid_share = mean(d < 0);
    fprintf('      %s Figure V: share(beta123 - beta124 < 0) = %.1f%% (paper 61.8%%); GMM draws on inverted branch: %d\n', ...
        spec, 100 * REP.(spec).overid_share, BT.inverted);
    orow = cell(0, 4);
    for a = 1:5
        for b = a + 1:5
            dd = BT.draws(:, a) - BT.draws(:, b);
            dd = dd(~isnan(dd));
            sh = mean(dd < 0);
            orow(end + 1, :) = {[E.names{a}, ' vs ', E.names{b}], sh, 2 * min(sh, 1 - sh), numel(dd)}; %#ok<AGROW>
        end
    end
    rs_write_csv(fullfile(cfg.out_dir, ['overid_tests_', spec, '.csv']), ...
        {'pair', 'share_below_zero', 'two_sided_p', 'n_draws'}, orow);
    drows = num2cell(BT.draws);
    rs_write_csv(fullfile(cfg.out_dir, ['bootstrap_draws_', spec, '.csv']), ...
        {'beta_123', 'beta_124', 'beta_134', 'beta_234', 'beta_all'}, drows);

    % Section 4.8 interpretation -------------------------------------------------
    cand = {'{1,2,3} point', E.beta(1); '{1,2,3} bootstrap mean', st(1).mean; ...
            'All (GMM) point', E.beta(5); 'All (GMM) bootstrap mean', st(5).mean};
    for c = 1:size(cand, 1)
        I = rs_interpret(cand{c, 2});
        int_rows(end + 1, :) = {spec, cand{c, 1}, cand{c, 2}, I.bp_tbill, I.bp_fedfunds, ...
                                100 * I.prob_25bp, ''}; %#ok<AGROW>
    end
    I = rs_interpret(E.beta(1));
    fprintf('      %s: 5%% S&P rise -> %.2f bp T-bill -> %.2f bp fed funds -> %.1f%% probability of 25 bp\n', ...
        spec, I.bp_tbill, I.bp_fedfunds, 100 * I.prob_25bp);
end
int_rows(end + 1, :) = {'paper', 'beta = 0.0214', 0.0214, PB.interp.bp_tbill, PB.interp.bp_fedfunds, ...
                        100 * PB.interp.prob_25bp, 'paper p. 656'};
rs_write_csv(fullfile(cfg.out_dir, 'interpretation.csv'), ...
    {'spec', 'estimate', 'beta', 'bp_tbill_per_5pct', 'bp_fedfunds_per_5pct', 'prob_25bp_move_pct', 'note'}, ...
    int_rows);

% CHECK: bootstrap on the paper's own Table II (n_j = 2733 x frequency) ---------
Pi = REP.paper_input;
BTp = rs_bootstrap(Pi.Om, Pi.nn, cfg.nboot, Pi.E, cfg, struct('two_regime', true));
REP.paper_input.BT = BTp;
prow = cell(0, 7);
PBn = PB.table3(1, :);
for s = 1:5
    sp = rs_dist_stats(BTp.draws(:, s));
    prow(end + 1, :) = {Pi.E.names{s}, Pi.E.beta(s), sp.mean, sp.sd, sp.median, sp.mass_below_zero, PBn(s)}; %#ok<AGROW>
end
for j = 2:4
    T2 = rs_two_regime_beta(Pi.Om(1, :), Pi.Om(j, :));
    prow(end + 1, :) = {sprintf('no common shock {1,%d}', j), T2.beta, NaN, NaN, NaN, NaN, NaN}; %#ok<AGROW>
end
rs_write_csv(fullfile(cfg.out_dir, 'paper_inputs_check.csv'), ...
    {'estimate', 'point_from_paper_table2', 'boot_mean', 'boot_sd', 'boot_median', 'boot_mass_below_zero', ...
     'paper_reported_mean'}, prow);
end
