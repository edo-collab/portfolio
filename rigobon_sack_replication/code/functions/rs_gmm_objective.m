function Q = rs_gmm_objective(p, Dm)
%RS_GMM_OBJECTIVE  Sum of squared moment conditions (identity weight).
%   p  = [beta; theta];  Dm = rows [dOm_11, dOm_12, dOm_22] of the covariance
%   differences. Moment for each row (from eqs. 9-10 multiplied out):
%     g = dOm_12 - beta*dOm_22 - theta*(dOm_11 - beta*dOm_12) = 0
g = Dm(:, 2) - p(1) * Dm(:, 3) - p(2) * (Dm(:, 1) - p(1) * Dm(:, 2));
Q = g' * g;
end
