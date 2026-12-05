function PB = rs_paper_benchmark()
%RS_PAPER_BENCHMARK  Numbers published in Rigobon & Sack (2003). They are
%   used ONLY for side-by-side comparison (never in any estimation step).
PB.table1_vars   = {'NAPM', 'NFPAY', 'CPI', 'PPI', 'RETL', 'GDP', 'S&P500'};
PB.table1_impact = [0.10, 3.88, 1.09, 0.04, 1.65, 0.08, -0.21];   % bp per 1-SD change
PB.table1_t      = [0.53, 8.75, 1.74, -0.65, 3.53, 0.13, -1.90];
PB.table1_stats  = struct('N', 2733, 'sd_dep', 1.43, 'se_est', 0.05, 'R2', 0.99, 'DW', 2.08);
% Table II: [var int. rate, var stock, covariance, frequency %]
PB.table2 = [0.00226, 0.5238, -0.00262, 90.2;
             0.00374, 2.4732,  0.02757,  3.1;
             0.02326, 4.5422,  0.03907,  2.6;
             0.01059, 0.4659, -0.02462,  4.1];
% Table III: rows mean, sd, median, mass below zero; cols 123 124 134 234 All
PB.table3 = [0.0214, 0.0211, 0.0273, 0.1402, 0.0210;
             0.0058, 0.0052, 0.3137, 3.8123, 0.0052;
             0.0212, 0.0208, 0.0169, 0.0191, 0.0208;
             0.000,  0.000,  0.014,  0.014,  0.000];
PB.fig5_share_negative = 0.618;
PB.interp = struct('bp_tbill', 10.7, 'bp_fedfunds', 14.3, 'prob_25bp', 0.57);
% Tables IV-VI ("All" regimes): [mean, sd, median, mass below zero]
PB.table4_3m  = [0.0333, 0.1896, 0.0449, 0.318];
PB.table4_6m  = [0.0360, 0.2141, 0.0248, 0.451];
PB.table5_05  = [0.0095, 0.0029, 0.0096, 0.000];
PB.table5_2   = [0.0318, 0.0099, 0.0313, 0.000];
PB.table6_1   = [0.0148, 0.4748, 0.0247, 0.272];
PB.table6_05  = [0.0239, 0.0111, 0.0226, 0.003];
PB.weekly_prob_25bp = 0.64;
end
