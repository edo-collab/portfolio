function S = rs_cov2(X)
%RS_COV2  Sample covariance (demeaned, divisor n-1) of the columns of X.
%   Written out explicitly so the definition is unambiguous (same as cov(X)).
n  = size(X, 1);
Xc = X - repmat(mean(X, 1), n, 1);
S  = (Xc' * Xc) / (n - 1);
end
