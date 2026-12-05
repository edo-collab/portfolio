function E = rs_estimate_all(Om, nn, cfg)
%RS_ESTIMATE_ALL  Point estimates for the four three-regime subsets
%   {1,2,3}, {1,2,4}, {1,3,4}, {2,3,4} (base = first regime listed) and the
%   GMM estimate on all usable regimes (base = regime 1).
%   E.beta / E.theta : 1x5, order [123 124 134 234 All]
subsets = [1 2 3; 1 2 4; 1 3 4; 2 3 4];
E.names      = {'1,2,3', '1,2,4', '1,3,4', '2,3,4', 'All'};
E.usable     = rs_usable_regimes(Om, nn, cfg);
E.beta       = NaN(1, 5);
E.theta      = NaN(1, 5);
E.root_other = NaN(1, 4);
E.is_complex = false(1, 4);
E.quad       = NaN(4, 4);                 % [a b c discriminant] per subset
for s = 1:4
    r = subsets(s, :);
    if all(E.usable(r))
        S = rs_beta_subset(Om, r(1), r(2), r(3));
        E.beta(s) = S.beta;   E.theta(s) = S.theta;   E.root_other(s) = S.root_other;
        E.is_complex(s) = S.is_complex;  E.quad(s, :) = [S.a, S.b, S.c, S.disc];
    end
end
% GMM on all usable regimes; it needs the base regime 1 and >= 3 regimes
use = find(E.usable);
E.regimes_used = '';
E.gmm = struct('beta', NaN, 'theta', NaN, 'fval', NaN, 'exitflag', NaN, 'iterations', NaN);
if E.usable(1) && numel(use) >= 3
    start = [0.01, -1];                   % fallback, used only if no subset is real
    for s = 1:4
        if ~isnan(E.beta(s)) && ~isnan(E.theta(s))
            start = [E.beta(s), E.theta(s)];
            break
        end
    end
    E.gmm = rs_beta_gmm(Om(use, :), start, cfg, false);
    E.beta(5)  = E.gmm.beta;
    E.theta(5) = E.gmm.theta;
    E.regimes_used = sprintf('%d,', use);
    E.regimes_used = E.regimes_used(1:end - 1);
end
end
