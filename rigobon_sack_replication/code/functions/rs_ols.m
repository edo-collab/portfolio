function [b, e] = rs_ols(y, X)
%RS_OLS  OLS by backslash (QR decomposition): numerically stable, base MATLAB.
b = X \ y;
e = y - X * b;
end
