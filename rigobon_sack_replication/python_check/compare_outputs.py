#!/usr/bin/env python3
"""
compare_outputs.py - compare the MATLAB outputs with the Python reference.

Usage (from the RS2003_Replication folder, after running run_all.m in MATLAB):
    python3 python_check/compare_outputs.py output python_check/output_python

Only DETERMINISTIC numbers are compared (Tables I-II, beta point estimates and
roots, GMM, regime counts, robustness/extension/rolling point estimates,
surprise construction). They must agree to ~1e-8 (the CSV files keep 10
significant digits). Bootstrap statistics are NOT compared: MATLAB (randn,
ziggurat) and numpy draw different random numbers from the same seed, so they
differ by Monte-Carlo noise (about SD/sqrt(1000)).
Rows "random 4 regimes" depend on rand(); MATLAB's rand after
rng(12345,'twister') should equal numpy's RandomState(12345), in which case
the note column shows "first block assignments: 4 2 1 1 3" in both files.
"""
import os
import sys

import numpy as np
import pandas as pd

A, B = sys.argv[1], sys.argv[2]
DET = {
    "table1_S0.csv": ["coef", "impact_1sd_bp", "t_ols", "t_white", "sd_regressor", "n_events"],
    "table1_S1.csv": ["coef", "impact_1sd_bp", "t_ols", "t_white", "sd_regressor", "n_events"],
    "table1_levels_S0.csv": ["coef", "impact_1sd_bp", "t_ols", "t_white"],
    "table1_levels_S1.csv": ["coef", "impact_1sd_bp", "t_ols", "t_white"],
    "table1_excl_crash_S0.csv": ["coef", "impact_1sd_bp", "t_ols", "t_white"],
    "table1_excl_crash_S1.csv": ["coef", "impact_1sd_bp", "t_ols", "t_white"],
    "table1_stats.csv": ["N", "sd_dep_var", "se_estimate", "R2", "DW"],
    "table2_S0.csv": ["var_rate_resid", "var_stock_resid", "covariance", "n_obs", "freq_pct"],
    "table2_S1.csv": ["var_rate_resid", "var_stock_resid", "covariance", "n_obs", "freq_pct"],
    "beta_point_estimates_S0.csv": ["beta_selected", "theta", "other_root", "one_over_theta", "a", "b", "c", "discriminant"],
    "beta_point_estimates_S1.csv": ["beta_selected", "theta", "other_root", "one_over_theta", "a", "b", "c", "discriminant"],
    "robustness_summary.csv": ["N", "n1", "n2", "n3", "n4", "point_123", "point_124", "point_134", "point_234", "point_all"],
    "robustness_no_common_shock.csv": ["beta", "alpha", "other_root", "beta_smaller_root_rule", "beta_ratio_homosk_policy"],
    "extension_table.csv": ["N", "n1", "n2", "n3", "n4", "zlb_share_pct", "corr_i_s", "table1_sp_coef", "table1_sp_t",
                            "point_123", "point_124", "point_134", "point_234", "point_all", "bp_per_5pct_sp_all"],
    "extension_table1.csv": ["coef", "impact_1sd_bp", "t_ols", "t_white", "n_events", "N"],
    "rolling_beta.csv": ["N", "n1", "n2", "n3", "n4", "beta_123", "beta_124", "beta_all", "mid_datenum"],
    "surprises_summary.csv": ["n_releases", "n_valid", "sd_raw_surprise"],
    "payroll_validation.csv": ["n_matched_releases", "n_with_actual", "n_identical", "share_identical", "corr_all",
                               "n_corr", "corr_excl_covid", "n_corr_excl_covid"],
    "paper_inputs_check.csv": ["point_from_paper_table2"],
}
worst = 0.0
for f, cols in DET.items():
    pa, pb = os.path.join(A, f), os.path.join(B, f)
    if not (os.path.exists(pa) and os.path.exists(pb)):
        print(f"{f:34s} missing in {'first' if not os.path.exists(pa) else 'second'} folder")
        continue
    a, b = pd.read_csv(pa), pd.read_csv(pb)
    if f == "robustness_summary.csv":
        same_assign = (a["warning_or_note"].fillna("") == b["warning_or_note"].fillna(""))
        keep = ~a["variant"].str.contains("random 4 regimes") | same_assign
        a, b = a[keep].reset_index(drop=True), b[keep.values].reset_index(drop=True)
    if len(a) != len(b):
        print(f"{f:34s} ROW COUNT DIFFERS: {len(a)} vs {len(b)}")
        worst = 1.0
        continue
    md = mr = 0.0
    for c in cols:
        x, y = a[c].astype(float).values, b[c].astype(float).values
        both = ~np.isnan(x) & ~np.isnan(y)
        if (np.isnan(x) != np.isnan(y)).any():
            print(f"{f:34s} column {c}: missing values differ in {(np.isnan(x) != np.isnan(y)).sum()} rows")
            worst = 1.0
        d = np.abs(x[both] - y[both])
        if len(d):
            md = max(md, d.max())
            mr = max(mr, (d / np.maximum(np.abs(y[both]), 1e-6)).max())
    worst = max(worst, mr)
    print(f"{f:34s} rows={len(a):4d}  max|diff|={md:.2e}  max rel. diff={mr:.2e}")
print(f"\nWORST relative difference: {worst:.2e}  ->  {'OK' if worst < 1e-5 else 'CHECK'}")
