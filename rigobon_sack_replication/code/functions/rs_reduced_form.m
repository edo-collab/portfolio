function [Vres, bi, bs] = rs_reduced_form(P)
%RS_REDUCED_FORM  Reduced form (paper eq. 4): i_t and s_t on the same
%   predetermined regressors Z (constant, lags, surprises). The residuals
%   v_t = (v_i, v_s) are what the heteroskedasticity identification uses:
%   their covariance matrix in each regime is Omega_j of eq. (6).
[bi, ei] = rs_ols(P.yi, P.Z);
[bs, es] = rs_ols(P.ys, P.Z);
Vres = [ei, es];
end
