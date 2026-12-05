function REP = s05_estimate_beta(REP, cfg)
%S05_ESTIMATE_BETA  Point estimates of beta (replication sample).
%   - Three-regime subsets {1,2,3}, {1,2,4}, {1,3,4}, {2,3,4} (base = first
%     regime listed): quadratic of eq. (7); both roots and theta reported;
%     beta = root with the smaller absolute value (the other is 1/theta).
%   - All four regimes: GMM, identity weight, fminsearch from {1,2,3}.
%   - Model without the common shock (for s07): two-regime estimates.
%   - CHECK: the same estimator applied to the paper's own Table II.

fprintf('[s05] Point estimates of beta ...\n');
PB = rs_paper_benchmark();
for q = 1:numel(cfg.specs)
    spec = cfg.specs{q};
    E = rs_estimate_all(REP.(spec).Om, REP.(spec).nn, cfg);
    REP.(spec).E = E;
    two = cell(1, 3);
    ratio = NaN(1, 3);
    for j = 2:4
        two{j - 1} = rs_two_regime_beta(REP.(spec).Om(1, :), REP.(spec).Om(j, :));
        ratio(j - 1) = (REP.(spec).Om(j, 2) - REP.(spec).Om(1, 2)) / ...
                       (REP.(spec).Om(j, 3) - REP.(spec).Om(1, 3));
    end
    REP.(spec).two = two;
    REP.(spec).ratio = ratio;

    rows = cell(5, 12);
    for s = 1:4
        rows(s, :) = {E.names{s}, E.beta(s), E.theta(s), E.root_other(s), 1 / E.theta(s), ...
                      E.quad(s, 1), E.quad(s, 2), E.quad(s, 3), E.quad(s, 4), double(E.is_complex(s)), NaN, NaN};
        fprintf('      %s {%s}: beta=%.5f theta=%.4f other root=%.5f (=1/theta %.5f) complex=%d\n', ...
            spec, E.names{s}, E.beta(s), E.theta(s), E.root_other(s), 1 / E.theta(s), E.is_complex(s));
    end
    rows(5, :) = {'All (GMM)', E.beta(5), E.theta(5), NaN, 1 / E.theta(5), NaN, NaN, NaN, NaN, 0, ...
                  E.gmm.fval, E.gmm.exitflag};
    fprintf('      %s All (GMM, regimes %s): beta=%.5f theta=%.4f objective=%.3g exitflag=%d\n', ...
        spec, E.regimes_used, E.beta(5), E.theta(5), E.gmm.fval, E.gmm.exitflag);
    rs_write_csv(fullfile(cfg.out_dir, ['beta_point_estimates_', spec, '.csv']), ...
        {'subset', 'beta_selected', 'theta', 'other_root', 'one_over_theta', 'a', 'b', 'c', ...
         'discriminant', 'complex_roots', 'gmm_objective', 'gmm_exitflag'}, rows);
end

% CHECK: our estimator on the paper's published Table II -----------------------
Op = PB.table2(:, [1 3 2]);                        % -> [11 12 22]
np = round(PB.table1_stats.N * PB.table2(:, 4) / 100);
Ep = rs_estimate_all(Op, np, cfg);
REP.paper_input.Om = Op;
REP.paper_input.nn = np;
REP.paper_input.E = Ep;
fprintf('      CHECK paper Table II -> eq. (7): beta123=%.4f beta124=%.4f beta134=%.4f beta234=%.4f GMM=%.4f\n', ...
    Ep.beta);
fprintf('      (paper reports 0.0214, 0.0211, 0.0273, 0.1402, 0.0210 as bootstrap means)\n');
end
