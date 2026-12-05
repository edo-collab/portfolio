function row = rs_draw_cov(Om_row, n)
%RS_DRAW_COV  One bootstrap draw of a regime covariance matrix (paper p.654-
%   655: "we use the asymptotic distribution of the covariance matrices"):
%   draw n vectors from N(0, Omega_hat) with randn + chol and take their
%   sample covariance. chol gives upper-triangular R with R'*R = Omega, so
%   the rows of randn(n,2)*R have covariance Omega.
C = [Om_row(1), Om_row(2); Om_row(2), Om_row(3)];
R = chol(C);
S = rs_cov2(randn(n, 2) * R);
row = [S(1, 1), S(1, 2), S(2, 2)];
end
