# Replication of Rigobon & Sack (2003, QJE): "Measuring the Reaction of Monetary Policy to the Stock Market"

MSc Advanced Financial Economics (LUISS), replication assignment. This folder contains:

- MATLAB code (base MATLAB only) that replicates the paper on its original sample (March 1985 – December 1999).
- The same code re-estimated on updated data (1985–2026), with subsamples, the 2-year yield and rolling windows.
- An independent Python implementation of every step, used to check the MATLAB logic.

The parameter of interest is **β**, the same-day reaction of the 3-month T-bill rate (in percentage points) to a 1% move in the S&P 500. It is identified through **heteroskedasticity**: shifts in the covariance matrix of the reduced-form residuals across volatility regimes.

**Data availability.** The Bloomberg survey file (`data/bloomberg/1996-2026_ECO.xlsx`) is not included because of its license; see `data/bloomberg/README.md`. All other inputs are included, and every result computed from the Bloomberg file is in `output/`.

---

## 0. Changes in v2 (after the independent review)

| change | where | why |
|---|---|---|
| Post-2015 subsample is now **one period, 2016–2026** (was 2016–2019 and 2020–2026) | `run_all.m` (`cfg.ext_samples`) | 2016–19 had only 10 T-bill days in regime 3; 2020–26 had 0 DGS2 days in regime 3 |
| **Robustness: subsamples by monetary-policy regime** (ZLB day = DFF ≤ 0.25%): pre-ZLB 2000–Nov 2008, all ZLB days Dec 2008–2022, non-ZLB days 2016–2026 | `s08`, `output/extension_policy_split.csv` | answers "2016–2026 contains the 2020–21 ZLB years"; non-contiguous pieces are fine for this estimator |
| **Robustness: replication sample started in Jan-1988 and Feb-1989** | `s07`, rows "EXTRA: start ..." of `robustness_summary.csv` | shows the weight of the Oct-1987 crash period; Feb-1989 gives ~2,731 days, close to the paper's N = 2,733 |
| `cfg.sd_excl_covid = true` by default | `run_all.m` | COVID payroll outliers inflated the SD ~5×; β(All, S1) moves only 0.0183 → 0.0184 |
| Figures forced to a light theme | `rs_new_figure.m`, `rs_style_axes.m` | MATLAB R2025 dark theme gave black plot backgrounds |

**Key v2 numbers (point estimates, GMM β, S0):**

- Replication 1985–1999: **0.0181**. Starting in Jan-1988: **0.0098**; Feb-1989: **0.0083**. Still positive and significant, but about half: the 1987 crash and its aftermath (Greenspan's easing, plus flight to T-bills) carry a large weight in the full-sample estimate.
- 2016–2026: T-bill **0.0028** (not significant), 2-year **0.0063** (significant; regime 3 has only 17 days, flagged).
- Policy-regime split: pre-ZLB 2000–Nov 2008 T-bill 0.0042 / 2-year 0.0138; ZLB days T-bill 0.0012 / 2-year 0.0053; post-ZLB non-ZLB days T-bill 0.0034 / 2-year 0.0063. Same picture as the calendar split.

Because the subsample list changed, `python_check/compare_outputs.py` will now report a row mismatch for `extension_table.csv` (the Python reference was produced with the v1 split); every other file still compares.

## 1. How to run

**Requirements:** MATLAB R2019b or later (for `readcell`). No toolboxes are used: OLS is computed with `\`, the bootstrap draws with `randn` + `chol`, the GMM with `fminsearch`, and percentiles with our own `rs_prctile`.

1. Keep this layout. `run_all.m` must sit next to the `data/` folder:
   ```
   RS2003_Replication/
     run_all.m   code/   data/   output/   python_check/   tests/
   ```
2. In MATLAB, open the folder and type `run_all`. All paths are relative to `run_all.m`.
3. Outputs are written to `output/`: CSV tables, PNG figures, `choices_log.txt`, `run_log.txt` (a copy of the console) and `results.mat`.

**Run time:** roughly 10–30 minutes with the defaults (`cfg.nboot = cfg.nboot_rolling = 1000`). Most of it is the 280 rolling-window bootstraps. For a quick run, set `cfg.nboot_rolling = 200`, or `cfg.run_rolling = false`.

**Switches** (all in the first block of `run_all.m`; every choice lives in the single `cfg` struct):

| switch | default | meaning |
|---|---|---|
| `cfg.nboot`, `cfg.nboot_rolling` | 1000 | bootstrap draws |
| `cfg.sd_excl_covid` | `false` | standardise the surprises with the SD **excluding Mar–Dec 2020** (see §4, B1) |
| `cfg.thr_k`, `cfg.roll_window` | 1, 30 | regime threshold (mean + k·SD) and rolling-variance window |
| `cfg.run_rolling`, `cfg.make_figures` | `true` | skip the slow parts |

**Checking MATLAB against Python** (optional, Python 3 with pandas):
```
python3 python_check/compare_outputs.py output python_check/output_python
```
This compares every deterministic number: Tables I–II, all point estimates, roots and GMM estimates, regime counts, and the robustness, extension and rolling point estimates. Everything should agree to about 1e-8. Bootstrap statistics are not compared, because MATLAB and numpy draw different random numbers from the same seed (§6).

---

## 2. File map

```
run_all.m                      master script: every choice (cfg) + calls the nine steps
code/
  s01_load_and_align_data.m    read all files; common days of rate and S&P 500; i_t, s_t
  s02_macro_surprises.m        Bloomberg surprises, statistical payroll surprise, placement, validation
  s03_reduced_form_var.m       reduced form (eq. 4), residuals, Table I
  s04_regimes.m                30-day rolling variances, four regimes, Table II
  s05_estimate_beta.m          eq. (7) for the four subsets (both roots, theta), GMM, paper-input check
  s06_bootstrap.m              asymptotic bootstrap, Table III, overid tests (Fig. V), interpretation
  s07_robustness.m             no common shock, 0.5/2 SD, random regimes, weekly, centred, levels, crash
  s08_extension.m              1985-2026, subsamples, DTB3 and DGS2, rolling 7-year windows
  s09_make_tables_figures.m    figures, summary_vs_paper.csv, paper_benchmark.csv, choices_log.txt
  functions/
    rs_read_fred_csv.m  rs_cell2num.m  rs_cell2datenum.m  rs_cell2str.m      input helpers
    rs_prepare_sample.m  rs_lagmat.m  rs_ols.m  rs_reduced_form.m  rs_table1.m
    rs_rolling_var.m  rs_define_regimes.m  rs_regime_cov.m  rs_usable_regimes.m
    rs_beta_subset.m       eq. (7): quadratic, both roots, theta (eq. 9)
    rs_gmm_objective.m  rs_beta_gmm.m  rs_estimate_all.m
    rs_two_regime_beta.m   model without common shock (two regimes)
    rs_draw_cov.m  rs_bootstrap.m  rs_dist_stats.m  rs_prctile.m  rs_interpret.m
    rs_run_sample.m        the whole chain for one sample (used by s07, s08)
    rs_weekly_data.m  rs_random_blocks.m  rs_regime_warning.m  rs_opt.m
    rs_paper_benchmark.m   the paper's published numbers (used ONLY for comparison)
    rs_write_csv.m  rs_palette.m  rs_new_figure.m  rs_style_axes.m  rs_save_figure.m  rs_hist_bars.m
python_check/
  rs_replication_check.py      independent Python implementation of every step (same file outputs)
  compare_outputs.py           MATLAB-vs-Python comparison of deterministic numbers
  output_python/               Python results (1000 draws) + printed_results.txt
tests/octave/                  how the .m files were executed in GNU Octave (test-only readcell shim)
output/                        filled by run_all.m
```

**Main outputs** (`output/`):

- **Paper tables:**
  - `table1_S0/S1.csv` (+ `table1_stats.csv`)
  - `table2_S0/S1.csv`
  - `beta_point_estimates_S0/S1.csv`
  - `table3_S0/S1.csv`
  - `overid_tests_S0/S1.csv`
  - `interpretation.csv`
- **Robustness:** `robustness_summary.csv`, `robustness_no_common_shock.csv`, `table1_levels_*.csv`, `table1_excl_crash_*.csv`.
- **Extension:** `extension_table.csv`, `extension_table1.csv`, `rolling_beta.csv`.
- **Surprises:** `surprises_summary.csv`, `payroll_validation.csv`, `payroll_first_release_ar3.csv`, `data_issues.csv`.
- **Paper comparison:** `paper_benchmark.csv`, `summary_vs_paper.csv`, `paper_inputs_check.csv`.
- **Figures:**
  - `fig_III_rolling_correlation.png`
  - `fig_regime_timeline_S0/S1.png`
  - `fig_IV_beta_distributions_S0/S1.png`
  - `fig_V_overid_test_S0/S1.png`
  - `fig_rolling_beta_S0/S1.png`
  - `fig_extension_beta.png`
  - `fig_rates_zlb.png`
- **Logs:** `choices_log.txt` (every choice, with the numbers of the run) and `run_log.txt`.

---

## 3. What the code does (spec §4)

1. **Daily data (s01).**
   - Keep the days on which both the rate and the S&P 500 exist.
   - i_t = rate change (pp) and s_t = 100·Δlog price (%), both between consecutive common days.
   - DFF is used only to flag zero-lower-bound days.
2. **Surprises (s02).**
   - Bloomberg surprises (from Nov-1996) are actual − survey median, standardised per indicator and placed on the release day (08:30/10:00 ET, so before the close).
   - Before Bloomberg coverage, payrolls use a *statistical* surprise: the first-release change from the ALFRED vintages minus a real-time AR(3) forecast.
   - The other five releases are zero before Nov-1996.
3. **Reduced form and Table I (s03).**
   - OLS of i_t and s_t on a constant and 5 lags of each (plus the surprises in S1).
   - Table I adds s_t contemporaneously to the rate equation, ignoring endogeneity.
4. **Regimes and Table II (s04).**
   - Take the trailing 30-day rolling variance of each residual series.
   - "High" means above the mean + 1 SD.
   - The four regimes are numbered as in the paper: 1 both low, 2 stock high, 3 both high, 4 rate high.
5. **β (s05).**
   - For each three-regime subset, aβ² − bβ + c = 0 (eq. 7). Both roots are reported, and β is the root with the smaller |·|; the other root is 1/θ.
   - θ comes from eq. (9).
   - "All" = GMM on the moment conditions with identity weight, using `fminsearch` started at the {1,2,3} estimate.
6. **Bootstrap (s06).**
   - For each regime, draw n_j vectors from N(0, Ω̂_j), take their covariance and re-estimate; 1000 draws.
   - The same draws feed every subset, so the differences between subsets form the overidentification test (Fig. V).
   - β is translated into the probability of a 25 bp move (×5 → ×4/3 → ÷25).
7. **Robustness (s07):**
   - no common shock;
   - thresholds of 0.5 and 2 SD;
   - random 3- and 6-month regimes (two readings);
   - weekly data;
   - centred window;
   - S0 vs S1;
   - plus two **extra** checks: rate in levels, and excluding 19–20 Oct 1987.
8. **Extension (s08):**
   - full sample 1985–2026 and five subsamples;
   - DTB3 and DGS2;
   - S0 and S1;
   - rolling 7-year windows every 6 months, with 5–95% bootstrap bands.

---

## 4. Assumptions and choices

`output/choices_log.txt` is written by the code. It lists every choice with the numbers of the run. The main ones:

**Data and sample**
- **A1. Changes between common days.** i_t and s_t are always measured between consecutive common days. On a bond-market holiday, the next stock return therefore spans two trading days, just like the T-bill change.
- **A2. Sample size.** The replication sample has **N = 3,710** days. The paper reports N = 2,733, which no start date in 1985 reproduces.
- **A3. Initial conditions.** Lags use pre-sample observations, so the sample starts on the first trading day of March 1985.
- **A4. Optional files.** The optional current-vintage macro files (CPILFESL, …, GDPC1) have no release dates and are not used.

**Surprises**
- **B1. Standardisation.** Each Bloomberg surprise is divided by its **full-sample SD**, as the spec requires.
  - COVID dominates the payroll SD: 552,844 in the full sample, against 104,255 excluding Mar–Dec 2020. The May-2020 surprise alone is +10 million.
  - S1 joins the statistical (pre-1997) and Bloomberg payroll surprises into one regressor, so the literal rule shrinks 1997–99 surprises about 5× relative to 1985–96 ones.
  - `cfg.sd_excl_covid = true` changes this. Effect on the replication sample (S1): the payroll impact in Table I goes from 4.05 to **3.83 bp** (paper 3.88), and β(All) from 0.01834 to 0.01837. Only the two samples that join the two payroll series are affected.
- **B2. Joined tickers.** PPI (PXFECHNG → FDIDSGMO) and retail sales (RTSDCHNG → RSTAMOM) are each treated as one series, with one SD per indicator.
- **B3. GDP.** GDP uses the advance estimate only. The single 1996 row ("3Q P") has no survey, so its surprise is 0.
- **B4. Data issues** (`data_issues.csv`):
  - **Duplicate:** core CPI 18-Nov-1997 is duplicated (dropped).
  - **Mis-dated:** two monthly releases are dated in their own reference month, which is impossible (dropped). These are retail sales "Jan" on 14-Jan-1997 and ISM "Aug" on 31-Aug-1999.
  - **Missing:** a missing survey or actual gives surprise 0.
  - **Shutdown backlog:** two releases of one indicator on the same day are summed (payrolls 16-Dec-2025, PPI 14-Jan-2026).
- **B5. Coverage start.** Bloomberg payrolls and core CPI start in **Jan-1997**, not Nov-1996.
  - The statistical payroll surprise is used for every release before 10-Jan-1997.
  - Core CPI for Nov/Dec-1996 is zero.
- **B6. Statistical payroll surprise.**
  - It is an AR(3) with a constant, fitted on the last 120 first-release changes released *strictly before* the current release. This is real time, with no look-ahead.
  - ALFRED starts in 1980 and its vintages are sparse before Dec-1983, so the window grows from 49 months (Mar-1985) to 120 (Feb-1991).
  - It is standardised by its own SD over Mar-1985–Dec-1996.
  - **Validation 1997–2026:**
    - The first-release change equals the Bloomberg actual in 357 of 358 releases.
    - corr(statistical, Bloomberg surprise) = 0.878, or 0.487 excluding 2020.
- **B7. Table I impact column.** The "impact of a 1-SD change" is 100 × coefficient × the in-sample SD of the regressor (release days only), so it does not depend on B1.

**Estimation**
- **C1. Rolling variance.**
  - The main window is trailing (past data only); the centred window (t−15…t+14) is a robustness check.
  - The divisor is n−1.
  - The first 29 days of each sample are unclassified.
- **C2. Thresholds.** Threshold means and SDs are recomputed inside every estimation sample and window.
- **C3. Complex roots.** Complex roots are flagged, set to NaN and counted; they are excluded from the bootstrap statistics. None occur in the replication sample.
- **C4. Small regimes.** A regime with fewer than 3 observations cannot be used. The GMM then uses the remaining regimes if at least three, including regime 1, are left (flagged). A warning is printed for any regime with fewer than 40 observations.
- **C5. Bootstrap seed.** `rng(12345,'twister')` is reset at the start of **every** bootstrap.
  - Each bootstrap is reproducible on its own.
  - S0 and S1 share the same random numbers.

**Robustness**
- **D1. No common shock: identification.** With z = 0, the structural shocks are uncorrelated in each regime. Two regimes then give a quadratic with roots β and 1/α, which is exactly identified (Rigobon 2003).
- **D2. No common shock: root choice.**
  - We select the root implying **α < 0** (stocks fall when rates rise).
  - The smaller-|root| rule is not used here because 1/α is itself small: on the paper's own Table II it would pick 1/α for regimes {1,3}.
  - We also report ΔCov/ΔVar(s), which additionally imposes homoskedastic policy shocks.
- **D3. Random 3- and 6-month regimes (Table IV).** The paper is ambiguous here: its text says "treat each block as a separate regime", its table says "random". Both readings are reported:
  - **(A) each block is a regime:** GMM on all blocks, with moments relative to the cross-block mean;
  - **(B) blocks assigned at random to four regimes:** `rng(12345,'twister')`, then the Table III GMM.
- **D4. Weekly data.**
  - Weeks run Saturday–Friday, using the last common day of each week; surprises are summed within the week.
  - Main window: 6 weeks (the same calendar span as 30 trading days). A 30-week window is also reported.
- **D5. Extra checks (not in the spec, clearly labelled).**
  - The rate in levels, which the paper's Table I implies.
  - Excluding the two crash days, 19–20 Oct 1987.

---

## 5. Results vs the paper

Numbers below are from the Python reference (1000 draws).

- **Point estimates** (Tables I–II, roots, GMM, extension and rolling) are identical in MATLAB.
- **Bootstrap columns** will differ in MATLAB by Monte Carlo noise, typically ±0.0002 for the means.
- **Specifications:** S0 has no surprises; S1 has them.

### Table I – rate equation by OLS, ignoring endogeneity (replication sample)

| | S0 | S1 | paper |
|---|---|---|---|
| N | 3,710 | 3,710 | 2,733 |
| S&P 500: impact of 1 SD (bp), t | +0.08 (t = 0.82) | +0.11 (t = 1.22) | −0.21 (t = −1.90) |
| NFPAY: impact of 1 SD (bp), t | – | 4.05 (t = 9.60) | 3.88 (t = 8.75) |
| CPI / PPI / RETL / NAPM / GDP (bp) | – | 1.13 / 0.30 / 0.43 / −0.83 / −0.70 | 1.09 / 0.04 / 1.65 / 0.10 / 0.08 |

- **Payroll surprise:** the statistical-plus-Bloomberg payroll surprise reproduces the paper's strongest effect almost exactly.
- **Other five releases:** they only enter from Nov-1996 (36 releases each; 11 for GDP), so their estimates are imprecise.
- **S&P sign:** the S&P coefficient is not negative, against the paper's −1.90. The **October 1987 crash** drives this: dropping 19–20 Oct 1987 alone gives −0.0019 (**t = −1.93**).
- **Levels:** in levels, Table I has R² = 0.9985 and SD(dep. var.) = 1.474. These are close to the paper's 0.99 and 1.43, which indicates that the paper's Table I is in levels. β is unchanged at 0.0180.

### Table II – regimes (S0; S1 almost identical)

| regime | var(v_i) | var(v_s) | cov | freq. | paper var(v_i) / var(v_s) / cov / freq. |
|---|---|---|---|---|---|
| 1 both low | 0.00230 | 0.741 | −0.00365 | 91.9% | 0.00226 / 0.524 / −0.00262 / 90.2% |
| 2 stock high | 0.00476 | 3.827 | 0.04910 | 1.7% | 0.00374 / 2.473 / 0.02757 / 3.1% |
| 3 both high | 0.02345 | 12.586 | 0.18023 | 2.1% | 0.02326 / 4.542 / 0.03907 / 2.6% |
| 4 rate high | 0.00999 | 0.872 | −0.01501 | 4.3% | 0.01059 / 0.466 / −0.02462 / 4.1% |

- **The paper's key pattern is reproduced:** the covariance turns positive when stock volatility rises.
- **Without 19–20 Oct 1987:** the frequencies become 89.2 / 3.0 / 2.7 / 5.2%, very close to the paper, and regime-3 var(v_s) drops from 12.6 to 4.9 (paper 4.5).

### Table III – β (replication sample)

| | {1,2,3} | {1,2,4} | {1,3,4} | {2,3,4} | All (GMM) |
|---|---|---|---|---|---|
| point estimate S0 | 0.0179 | 0.0179 | 0.0181 | 0.0181 | **0.0181** |
| point estimate S1 | 0.0172 | 0.0177 | 0.0186 | 0.0183 | **0.0183** |
| bootstrap mean (SD) S1 | 0.0160 (0.0111) | 0.0179 (0.0056) | 0.0186 (0.0050) | 0.0183 (0.0040) | 0.0181 (0.0040) |
| mass below zero S1 | 5.7% | 0.0% | 0.0% | 0.0% | 0.0% |
| paper mean (SD) | 0.0214 (0.0058) | 0.0211 (0.0052) | 0.0273 (0.3137) | 0.1402 (3.8123) | 0.0210 (0.0052) |
| paper mass below zero | 0.0% | 0.0% | 1.4% | 1.4% | 0.0% |
| *paper's own Table II → eq. (7)* | *0.0161* | *0.0167* | *0.0221* | *0.0199* | *0.0189* |

- **Main result reproduced:** β ≈ 0.018, positive and significant. It is remarkably stable across subsets; ours are in fact more stable than the paper's {1,3,4} and {2,3,4}.
- **Paper inconsistency:** feeding the paper's **own Table II** into eq. (7) gives 0.016–0.019, not 0.021. The published Table II is therefore not exactly the input of Table III. Our 0.018 lies between the two, and third-decimal agreement is impossible even in principle.
- **Bootstrap validated:** run on the paper's own Table II (n_j = 2,733 × frequency), our bootstrap reproduces the paper's **dispersion**. The SDs are 0.0062 / 0.0054 / 0.0056 for {1,2,3} / {1,2,4} / All, against the paper's 0.0058 / 0.0052 / 0.0052, and the mass below zero for {1,3,4} is 1.4%, as in the paper (`paper_inputs_check.csv`). Only the *level* differs.
- **Overidentification test (Fig. V):** 52.6% (S0) and 56.8% (S1) of the β(1,2,3) − β(1,2,4) draws are negative (paper 61.8%), so the restrictions are **not rejected**. No pair of the five estimates rejects (`overid_tests_*.csv`).
- **Interpretation (S0, {1,2,3}):** a 5% S&P rise moves the T-bill by 8.9 bp and the expected fed funds rate by 11.9 bp, giving a **48%** chance of a 25 bp move (paper: 10.7 → 14.3 → 57%). The gap comes entirely from the smaller β.

### Robustness (replication sample; GMM, all regimes; S0)

| check | β point | bootstrap mean (SD), mass < 0 | paper |
|---|---|---|---|
| main | 0.0181 | 0.0179 (0.0041), 0% | 0.0210 (0.0052), 0% |
| 0.5 SD threshold | 0.0161 | 0.0161 (0.0033), 0% | 0.0095 (0.0029), 0% |
| 2 SD threshold (regime 2: 8 obs) | 0.0229 | 0.0170 (0.0229), 7.6% | 0.0318 (0.0099), 0% |
| centred window | 0.0159 | 0.0158 (0.0037), 0% | – |
| 3-month blocks, each a regime (A) | 0.0164 | 0.0161 (0.0045), 0% | 0.0333 (0.1896), 31.8% |
| 3-month blocks, random 4 regimes (B) | 0.0231 | 0.0115 (0.0248), 15.4% | 0.0333 (0.1896), 31.8% |
| 6-month blocks, each a regime (A) | 0.0159 | 0.0158 (0.0037), 0% | 0.0360 (0.2141), 45.1% |
| 6-month blocks, random 4 regimes (B) | 0.0095 | 0.0076 (0.0197), 31.5% | 0.0360 (0.2141), 45.1% |
| weekly, 1 SD (6-week window) | −0.0071 | −0.0082 (0.0120), 81% | 0.0148 (0.4748), 27.2% |
| weekly, 0.5 SD (6-week window) | −0.0019 | 0.0011 (0.0183), 57% | 0.0239 (0.0111), 0.3% |
| EXTRA rate in levels | 0.0180 | 0.0178 (0.0041), 0% | – |
| EXTRA excl. 19–20 Oct 1987 | 0.0170 | 0.0170 (0.0042), 0% | – |

- **Thresholds and windows:** the daily result is robust to the threshold and window choices.
- **Random regimes:** reading **(B)** reproduces the paper's message that badly specified regimes give very noisy estimates. Reading (A) does not, because calendar blocks still differ in volatility and so still identify β.
- **Weekly data:** the paper's weekly result does **not** replicate. With both the 6-week and the 30-week window, β is negative or about zero and imprecise (paper 0.0239 at 0.5 SD). Weekly data have too few high-variance weeks for this method.
- **No common shock (two regimes, S0):**
  - Estimates: β{1,2} = 0.0206, β{1,3} = 0.0296 (larger, as in the paper), β{1,4} ≈ 0.
  - Overidentification test {1,2} vs {1,3}: 80% of draws are negative (two-sided p ≈ 0.4). Unlike in the paper, the restriction is **not rejected** in our data.
  - The paper's own Table II implies β{1,3} = 0.104 vs β{1,2} = 0.018, which is a clear rejection.

### Extension 1985–2026 (S0; S1 almost identical; GMM β with 5–95% band)

| sample | 3-month T-bill | 2-year Treasury | ZLB days |
|---|---|---|---|
| Full 1985–2026 | 0.0062 [0.0011, 0.0105] | 0.0107 [0.0073, 0.0141] | 22% |
| 1985–1999 | 0.0181 [0.0108, 0.0245] | 0.0087 [0.0006, 0.0164] | 0% |
| 2000–2008 | 0.0040 [−0.0034, 0.0114] | 0.0125 [0.0075, 0.0172] | 1% |
| 2009–2015 | −0.0002 [−0.0013, 0.0010] | 0.0054 [0.0014, 0.0092] | 99.5% |
| 2016–2019 (T-bill regime 3: 10 obs) | 0.0084 [−0.0100, 0.0113] | 0.0107 [0.0063, 0.0150] | 0% |
| 2020–2026 (DGS2: no regime-3 day) | 0.0045 [0.0005, 0.0090] | 0.0085 [0.0049, 0.0121] | 29% |

- **The T-bill reaction falls after 1999:**
  - Not significant in 2000–08.
  - **Zero at the zero lower bound** in 2009–15.
  - Since 2016 it is a quarter to a half of its 1985–99 size: 0.0084 in 2016–19 (regime 3 has only 10 days) and 0.0045 in 2020–26.
- **The 2-year yield** reacts positively in **every** subsample, including the ZLB years; in S0 the 5% bound is above zero in all of them. This is consistent with policy expectations being priced further out the curve since 2000 (forward guidance, expected path of policy).
- **Rolling windows** (`fig_rolling_beta_*.png`) show the same break:
  - The T-bill β is ≈0.019–0.020 in windows centred 1988–91, then ≈0.002–0.009 and mostly insignificant, and ≈0 around the zero lower bound.
  - The 2-year β peaks at ≈0.02 in windows centred 1996–2004.
  - Its 5% bound is above zero in 77% of windows, against 30% for the T-bill.

---

## 6. How the code was verified

- **Python check.** `python_check/rs_replication_check.py` re-implements every step independently, including a line-by-line port of MATLAB's `fminsearch`, and writes the same CSV files.
- **Octave test.** The `.m` files were run **unchanged in GNU Octave 8.4**, end to end with reduced draws (see `tests/octave/`).
  - All deterministic outputs agreed with Python to ~1e-9 relative, which is just the CSV rounding.
  - The files compared: Tables I–II, every point estimate, root and GMM, regime counts, warnings, 24 extension runs, 280 rolling windows and the surprise construction.
- **Bootstrap numbers.** MATLAB's `randn` (ziggurat) and numpy's normal generator give different streams from the same seed, so bootstrap statistics differ between the two by Monte Carlo noise only.
- **Random-regime reading (B).** It uses `rand` (Mersenne Twister), which should give the same numbers in MATLAB and numpy. The note column of `robustness_summary.csv` should read "first block assignments: 4 2 1 1 3" in both.
- **Paper numbers.** They are stored only in `rs_paper_benchmark.m` and used only for side-by-side comparison.

## 7. Points to be ready to defend

- **Why heteroskedasticity identifies β:**
  - When the stock-shock variance rises while the policy-shock variance is constant, the residuals trace out the policy reaction function.
  - The quadratic (7) uses the changes in the covariance matrix, in which the policy-shock variance cancels.
- **Why the second root is discarded:** it is 1/θ, the solution of the system written "the other way round" (Appendix 1, footnote 23).
- **Why Table I is "wrong":** stock prices fall when rates rise (α < 0), which biases the OLS slope downwards. In our data the crash days dominate the sign.
- **Why the common shock matters:**
  - Without z, regimes 1 and 3 imply a larger β.
  - Unobserved macro news, as in the fall of 1998, moves rates and stocks in the same direction.
- **Why the extension uses the 2-year yield:** at the ZLB the T-bill cannot move. The 2-year yield is the better gauge of expected policy after 2008.
