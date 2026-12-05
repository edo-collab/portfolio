function BT = rs_bootstrap(Om, nn, B, E, cfg, opts)
%RS_BOOTSTRAP  Asymptotic bootstrap of beta (paper Figures IV-V, Table III).
%   In each draw every usable regime covariance is redrawn (rs_draw_cov) and
%   ALL estimators are recomputed on the SAME draw, so that differences
%   between estimators (overidentification tests) are properly distributed.
%   rng(cfg.seed) at the start: every bootstrap is reproducible on its own
%   and different specifications share the same random numbers.
%   opts.two_regime : also the no-common-shock estimates for {1,2},{1,3},{1,4}
%   opts.subsets    : false -> only the GMM (used for the many-block regimes)
%   opts.demean     : GMM moments relative to the cross-regime mean
%   opts.start      : GMM start when opts.subsets is false
%   Output: BT.draws (B x 5: 123 124 134 234 All), BT.draws2 (B x 3),
%           BT.ncomplex (1 x 5), BT.inverted (GMM draws with |beta|>|1/theta|)
if nargin < 6, opts = struct(); end
two_regime = rs_opt(opts, 'two_regime', false);
subsets_on = rs_opt(opts, 'subsets', true);
demean     = rs_opt(opts, 'demean', false);
if subsets_on
    start_fix = [E.beta(5), E.theta(5)];
else
    start_fix = opts.start;              % required when only the GMM is bootstrapped
end
R  = size(Om, 1);
ok = rs_usable_regimes(Om, nn, cfg);
use = find(ok);
subsets = [1 2 3; 1 2 4; 1 3 4; 2 3 4];
BT.draws    = NaN(B, 5);
BT.draws2   = NaN(B, 3);
BT.ncomplex = zeros(1, 5);
BT.inverted = 0;
do_gmm = (~subsets_on) || ~isempty(E.regimes_used);   % GMM needs regime 1 + >= 3 regimes
rng(cfg.seed, 'twister');
for bdraw = 1:B
    Ob = NaN(R, 3);
    for j = 1:R
        if ok(j)
            Ob(j, :) = rs_draw_cov(Om(j, :), nn(j));
        end
    end
    if subsets_on
        start = [E.beta(5), E.theta(5)];      % fallback start for the GMM
        got_start = false;
        for s = 1:4
            r = subsets(s, :);
            if all(ok(r))
                S = rs_beta_subset(Ob, r(1), r(2), r(3));
                BT.draws(bdraw, s) = S.beta;
                BT.ncomplex(s) = BT.ncomplex(s) + S.is_complex;
                if ~got_start && ~isnan(S.beta) && ~isnan(S.theta)
                    start = [S.beta, S.theta];    % this draw's {1,2,3} if real
                    got_start = true;
                end
            end
        end
    else
        start = start_fix;
    end
    if do_gmm
        G = rs_beta_gmm(Ob(use, :), start, cfg, demean);
        BT.draws(bdraw, 5) = G.beta;
        if G.theta ~= 0 && abs(G.beta) > abs(1 / G.theta)
            BT.inverted = BT.inverted + 1;
        end
    end
    if two_regime
        for j = 2:4
            if ok(1) && ok(j)
                T2 = rs_two_regime_beta(Ob(1, :), Ob(j, :));
                BT.draws2(bdraw, j - 1) = T2.beta;
            end
        end
    end
end
end
