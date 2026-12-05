function S = rs_beta_subset(Om, ib, ij, ik)
%RS_BETA_SUBSET  beta from three regimes, paper eq. (7) / Appendix 1.
%   Base regime ib; dOm2 = Om(ij)-Om(ib) and dOm3 = Om(ik)-Om(ib) play the
%   roles of the paper's DeltaOmega_21 and DeltaOmega_31. Columns of Om are
%   [11 12 22]. beta solves  a*beta^2 - b*beta + c = 0  with
%     a = dOm3_22*dOm2_12 - dOm2_22*dOm3_12
%     b = dOm3_22*dOm2_11 - dOm2_22*dOm3_11
%     c = dOm3_12*dOm2_11 - dOm2_12*dOm3_11
%   WHY a quadratic: the policy shock variance cancels in the differences
%   (homoskedastic policy shocks) and the common-shock and stock-shock
%   variance changes can be eliminated (eqs. 9-10), leaving two equations in
%   (beta, theta) that combine into this quadratic.
%   The two roots are beta and 1/theta (Appendix 1, footnote 23: the second
%   solution corresponds to the system written "the other way round").
%   Selection rule (choices_log): beta = root with the SMALLER absolute value.
%   theta = (dOm2_12 - beta*dOm2_22) / (dOm2_11 - beta*dOm2_12)   (eq. 9)
%   If b^2-4ac < 0 the roots are complex: flagged, beta = NaN.
d2 = Om(ij, :) - Om(ib, :);
d3 = Om(ik, :) - Om(ib, :);
qa = d3(3) * d2(2) - d2(3) * d3(2);
qb = d3(3) * d2(1) - d2(3) * d3(1);
qc = d3(2) * d2(1) - d2(2) * d3(1);
disc = qb ^ 2 - 4 * qa * qc;
S = struct('beta', NaN, 'theta', NaN, 'root_other', NaN, 'a', qa, 'b', qb, ...
           'c', qc, 'disc', disc, 'is_complex', false);
if isnan(disc)
    return
end
if qa == 0                                  % degenerate: linear equation
    r1 = qc / qb;
    r2 = r1;
elseif disc < 0
    S.is_complex = true;                    % flagged; real part = qb/(2*qa)
    return
else
    r1 = (qb + sqrt(disc)) / (2 * qa);
    r2 = (qb - sqrt(disc)) / (2 * qa);
end
if abs(r1) <= abs(r2)
    S.beta = r1;  S.root_other = r2;
else
    S.beta = r2;  S.root_other = r1;
end
S.theta = (d2(2) - S.beta * d2(3)) / (d2(1) - S.beta * d2(2));
end
