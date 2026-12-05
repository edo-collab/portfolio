function T = rs_table1(P)
%RS_TABLE1  Paper Table I: the interest-rate equation estimated by OLS with
%   the stock return s_t included contemporaneously, i.e. IGNORING the
%   endogeneity of s_t (this is the "wrong" estimate the paper criticises).
%   For each macro surprise and for the S&P 500:
%     impact of a 1-SD change (bp) = 100 * coefficient * SD(regressor),
%     where SD(regressor) is computed in the estimation sample (surprises:
%     on release days with a valid surprise; S&P: all days). Using the
%     in-sample SD makes the column comparable with the paper whatever
%     scaling was used to standardise the surprises.
%   t-statistics: conventional OLS (as in the paper) and White (HC0), the
%   latter because the residuals are strongly heteroskedastic.
X = [P.Z, P.ys];
y = P.yi;
[n, k] = size(X);
[b, e] = rs_ols(y, X);
s2   = (e' * e) / (n - k);
XtXi = (X' * X) \ eye(k);
se   = sqrt(diag(s2 * XtXi));
meat = X' * (X .* repmat(e .^ 2, 1, k));
se_w = sqrt(diag(XtXi * meat * XtXi));

nz = size(P.Z, 2);
m  = P.nx + 1;
T.names     = [P.xnames(:)', {'S&P500'}];
T.coef      = NaN(1, m);  T.impact_bp = NaN(1, m);
T.t_ols     = NaN(1, m);  T.t_white   = NaN(1, m);
T.sd_regr   = NaN(1, m);  T.n_events  = NaN(1, m);
for j = 1:P.nx
    col = nz - P.nx + j;
    sdx = std(P.Z(P.xvalid(:, j), col));
    T.coef(j) = b(col);            T.impact_bp(j) = 100 * b(col) * sdx;
    T.t_ols(j) = b(col) / se(col); T.t_white(j)   = b(col) / se_w(col);
    T.sd_regr(j) = sdx;            T.n_events(j)  = sum(P.xvalid(:, j));
end
sds = std(P.ys);
T.coef(m) = b(k);            T.impact_bp(m) = 100 * b(k) * sds;
T.t_ols(m) = b(k) / se(k);   T.t_white(m)   = b(k) / se_w(k);
T.sd_regr(m) = sds;          T.n_events(m)  = n;

ssr = e' * e;
T.N      = n;
T.sd_dep = std(y);
T.se_est = sqrt(s2);
T.R2     = 1 - ssr / sum((y - mean(y)) .^ 2);
T.DW     = sum(diff(e) .^ 2) / ssr;
T.first  = P.date(1);
T.last   = P.date(end);
end
