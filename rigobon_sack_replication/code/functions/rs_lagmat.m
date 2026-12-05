function L = rs_lagmat(x, p)
%RS_LAGMAT  L(t,k) = x(t-k), k = 1..p; NaN where the lag is not available.
x = x(:);
n = numel(x);
L = NaN(n, p);
for k = 1:p
    L(k+1:n, k) = x(1:n-k);
end
end
