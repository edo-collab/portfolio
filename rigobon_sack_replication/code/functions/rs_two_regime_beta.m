function S = rs_two_regime_beta(O1, Oj)
%RS_TWO_REGIME_BETA  Model WITHOUT the common shock z (robustness, Sect. V).
%   With z = 0 the structural shocks e = A*v, A = [1 -beta; -alpha 1], are
%   uncorrelated in every regime, so for regimes 1 and j:
%     Om12*(1 + alpha*beta) - alpha*Om11 - beta*Om22 = 0
%   Eliminating alpha with the regime-1 equation gives
%     A*beta^2 + B*beta + C = 0,
%     A = O1_22*Oj_12 - Oj_22*O1_12, B = Oj_22*O1_11 - O1_22*Oj_11,
%     C = O1_12*Oj_11 - Oj_12*O1_11,
%   so TWO regimes identify beta (just identified). The roots are beta and
%   1/alpha. Selection: the root whose implied alpha is NEGATIVE (stock
%   prices fall when the interest rate rises, the paper's maintained sign);
%   if both or neither imply alpha < 0, the smaller |root| (flagged).
%   alpha = (beta*O1_22 - O1_12) / (beta*O1_12 - O1_11)
qA = O1(3) * Oj(2) - Oj(3) * O1(2);
qB = Oj(3) * O1(1) - O1(3) * Oj(1);
qC = O1(2) * Oj(1) - Oj(2) * O1(1);
disc = qB ^ 2 - 4 * qA * qC;
S = struct('beta', NaN, 'alpha', NaN, 'root_other', NaN, 'beta_smaller_root', NaN, ...
           'is_complex', disc < 0, 'rule', 'none');
if isnan(disc) || disc < 0 || qA == 0
    return
end
r  = [(-qB + sqrt(disc)) / (2 * qA), (-qB - sqrt(disc)) / (2 * qA)];
al = (r * O1(3) - O1(2)) ./ (r * O1(2) - O1(1));
neg = al < 0;
if neg(1) ~= neg(2)
    m = find(neg, 1);
    S.rule = 'alpha<0';
else
    [~, m] = min(abs(r));
    S.rule = 'smaller|root| (fallback)';
end
S.beta = r(m);
S.alpha = al(m);
S.root_other = r(3 - m);
[~, ms] = min(abs(r));
S.beta_smaller_root = r(ms);
end
