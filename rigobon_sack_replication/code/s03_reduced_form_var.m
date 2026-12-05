function REP = s03_reduced_form_var(DATA, SUR, cfg)
%S03_REDUCED_FORM_VAR  Replication sample (1985:3-1999:12), 3-month T-bill.
%   For S0 (no surprises) and S1 (with surprises):
%     1. reduced form (paper eq. 4): i_t and s_t on a constant, 5 lags of i
%        and s (and the surprises) -> residuals v_t = (v_i, v_s);
%     2. Table I: i_t on the same regressors PLUS s_t contemporaneously,
%        ignoring endogeneity. The paper expects (and finds) a negative,
%        "perverse" coefficient on the S&P 500: the endogenous fall of stock
%        prices when rates rise biases the OLS slope downwards.
%   Note: the paper's Table I statistics (R2 = 0.99, SD of the dependent
%   variable 1.43) imply the rate in LEVELS; here i_t is the CHANGE (spec
%   4.1). The levels version is run in s07 (footnote 8 says both agree).

fprintf('[s03] Reduced form and Table I (replication sample) ...\n');
PB = rs_paper_benchmark();
D = DATA.DTB3;
stats_rows = cell(0, 9);
for q = 1:numel(cfg.specs)
    spec = cfg.specs{q};
    P = rs_prepare_sample(D, SUR.DTB3.X, SUR.DTB3.V, cfg.repl_start, cfg.repl_end, spec, cfg);
    [Vres, bi, bs] = rs_reduced_form(P);
    T1 = rs_table1(P);
    REP.(spec).P = P;
    REP.(spec).Vres = Vres;
    REP.(spec).b_rate = bi;
    REP.(spec).b_stock = bs;
    REP.(spec).T1 = T1;

    rows = cell(numel(T1.names), 9);
    for j = 1:numel(T1.names)
        pj = find(strcmp(PB.table1_vars, T1.names{j}), 1);
        rows(j, :) = {T1.names{j}, T1.coef(j), T1.impact_bp(j), T1.t_ols(j), T1.t_white(j), ...
                      T1.sd_regr(j), T1.n_events(j), PB.table1_impact(pj), PB.table1_t(pj)};
    end
    rs_write_csv(fullfile(cfg.out_dir, ['table1_', spec, '.csv']), ...
        {'variable', 'coef', 'impact_1sd_bp', 't_ols', 't_white', 'sd_regressor', 'n_events', ...
         'paper_impact_bp', 'paper_t'}, rows);
    stats_rows(end + 1, :) = {spec, T1.N, T1.sd_dep, T1.se_est, T1.R2, T1.DW, ...
        datestr(T1.first, 'yyyy-mm-dd'), datestr(T1.last, 'yyyy-mm-dd'), 'changes'}; %#ok<AGROW>
    fprintf('      %s: N=%d, R2=%.4f, DW=%.3f; S&P500 coef=%.5f (impact %.3f bp, t=%.2f, White t=%.2f)\n', ...
        spec, T1.N, T1.R2, T1.DW, T1.coef(end), T1.impact_bp(end), T1.t_ols(end), T1.t_white(end));
end
stats_rows(end + 1, :) = {'paper', PB.table1_stats.N, PB.table1_stats.sd_dep, PB.table1_stats.se_est, ...
    PB.table1_stats.R2, PB.table1_stats.DW, '1985-03', '1999-12', 'levels (implied)'};
rs_write_csv(fullfile(cfg.out_dir, 'table1_stats.csv'), ...
    {'spec', 'N', 'sd_dep_var', 'se_estimate', 'R2', 'DW', 'first', 'last', 'rate_variable'}, stats_rows);
end
