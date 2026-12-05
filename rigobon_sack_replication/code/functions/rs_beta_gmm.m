function G = rs_beta_gmm(Om, start, cfg, demean)
%RS_BETA_GMM  (beta, theta) from ALL regimes by minimising the sum of squared
%   moment conditions with identity weight (paper Table III, column "All").
%   Default: moments relative to regime 1, j = 2..R (as specified).
%   demean = true: moments relative to the cross-regime average covariance,
%   used for the many-block regimes of Table IV, where no block is special.
%   Optimiser: fminsearch (base MATLAB), started at the three-regime
%   estimate START = [beta, theta].
if nargin < 4, demean = false; end
if demean
    Dm = Om - repmat(mean(Om, 1), size(Om, 1), 1);
else
    Dm = Om(2:end, :) - repmat(Om(1, :), size(Om, 1) - 1, 1);
end
[p, fval, exitflag, out] = fminsearch(@(q) rs_gmm_objective(q, Dm), start(:), cfg.fmin);
G.beta = p(1);
G.theta = p(2);
G.fval = fval;
G.exitflag = exitflag;
G.iterations = out.iterations;
end
