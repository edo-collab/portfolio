function [Om, nn] = rs_regime_cov(Vres, reg, R)
%RS_REGIME_COV  Covariance matrix of the reduced-form residuals in each regime.
%   Om(j,:) = [Omega_11, Omega_12, Omega_22] = [var(v_i), cov(v_i,v_s), var(v_s)]
%   (element (1,1) = interest rate, (2,2) = stock market, as in the paper).
%   nn(j)   = number of observations in regime j.
Om = NaN(R, 3);
nn = zeros(R, 1);
for j = 1:R
    sel   = reg == j;
    nn(j) = sum(sel);
    if nn(j) >= 3
        S = rs_cov2(Vres(sel, :));
        Om(j, :) = [S(1, 1), S(1, 2), S(2, 2)];
    end
end
end
