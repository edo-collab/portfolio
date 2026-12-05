#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
rs_replication_check.py
=======================
Independent Python mirror of the MATLAB replication of

    Rigobon, R. and B. Sack (2003), "Measuring the Reaction of Monetary Policy
    to the Stock Market", Quarterly Journal of Economics 118(2), 639-669.

Purpose: check the logic of the MATLAB code step by step (same algorithms, same
conventions, same order of operations, a line-by-line port of MATLAB's
fminsearch). Deterministic numbers (Tables I-II, point estimates, roots, GMM,
interpretation) should coincide with MATLAB up to floating-point noise.
Bootstrap statistics differ slightly because MATLAB's randn (ziggurat) and
numpy's normal generator produce different streams even with the same seed
(12345): the difference is pure Monte-Carlo noise (about SD/sqrt(1000)).

Usage (from the project root):
    python3 -I python_check/rs_replication_check.py [--nboot 1000]
            [--nboot-rolling 1000] [--sd-excl-covid] [--quick]

Outputs: python_check/output_python/*.csv, *.png and printed_results.txt
"""
import argparse
import os
import time
import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore", category=RuntimeWarning)

# ----------------------------------------------------------------------------
# 0. Configuration (mirrors cfg in run_all.m)
# ----------------------------------------------------------------------------
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)

ap = argparse.ArgumentParser()
ap.add_argument("--nboot", type=int, default=1000)
ap.add_argument("--nboot-rolling", type=int, default=1000)
ap.add_argument("--sd-excl-covid", action="store_true")
ap.add_argument("--quick", action="store_true", help="skip rolling windows")
ap.add_argument("--no-figures", action="store_true")
ap.add_argument("--outdir", default=os.path.join(HERE, "output_python"))
args, _unknown = ap.parse_known_args()

CFG = dict(
    data_dir=os.path.join(ROOT, "data"),
    out_dir=args.outdir,
    seed=12345,
    nboot=args.nboot,
    nboot_rolling=args.nboot_rolling,
    nlags=5,
    roll_window=30,          # observations (trading days; weeks for weekly data)
    thr_k=1.0,               # high variance: rolling variance > mean + k * SD
    min_regime_obs=40,       # warning threshold for small regimes
    repl_start="1985-03-01",
    repl_end="1999-12-31",
    covid_start="2020-03-01",
    covid_end="2020-12-31",
    crash_days=["1987-10-19", "1987-10-20"],
    sd_excl_covid=args.sd_excl_covid,
    ext_samples=[("Full 1985-2026", "1985-03-01", "2026-11-30"),
                 ("1985-1999", "1985-03-01", "1999-12-31"),
                 ("2000-2008", "2000-01-01", "2008-12-31"),
                 ("2009-2015", "2009-01-01", "2015-12-31"),
                 ("2016-2019", "2016-01-01", "2019-12-31"),
                 ("2020-2026", "2020-01-01", "2026-11-30")],
    rolling_years=7,
    rolling_step_months=6,
    zlb_level=0.25,          # DFF <= 0.25% -> zero-lower-bound day
    tolx=1e-10, tolf=1e-15, maxiter=20000, maxfev=40000,   # fminsearch options
)
os.makedirs(CFG["out_dir"], exist_ok=True)
LOG = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.append(s)


def dn(ts):
    """MATLAB datenum of a date."""
    return pd.Timestamp(ts).toordinal() + 366


# ----------------------------------------------------------------------------
# Line-by-line port of MATLAB fminsearch (Lagarias et al. Nelder-Mead)
# ----------------------------------------------------------------------------
def fminsearch(fun, x0):
    tolx, tolf, maxiter, maxfev = CFG["tolx"], CFG["tolf"], CFG["maxiter"], CFG["maxfev"]
    n = len(x0)
    rho, chi, psi, sigma = 1.0, 2.0, 0.5, 0.5
    xin = np.array(x0, float)
    v = np.zeros((n, n + 1))
    fv = np.zeros(n + 1)
    v[:, 0] = xin
    fv[0] = fun(xin)
    for j in range(n):
        y = xin.copy()
        y[j] = 1.05 * y[j] if y[j] != 0 else 0.00025
        v[:, j + 1] = y
        fv[j + 1] = fun(y)
    o = np.argsort(fv, kind="stable")
    fv, v = fv[o], v[:, o]
    itercount, fevals, conv = 1, n + 1, False
    while fevals < maxfev and itercount < maxiter:
        if (np.max(np.abs(fv[0] - fv[1:])) <= max(tolf, 10 * np.spacing(abs(fv[0]))) and
                np.max(np.abs(v[:, 1:] - v[:, [0]])) <= max(tolx, 10 * np.spacing(abs(np.max(v[:, 0]))))):
            conv = True
            break
        xbar = v[:, :n].sum(1) / n
        xr = (1 + rho) * xbar - rho * v[:, -1]
        fxr = fun(xr)
        fevals += 1
        if fxr < fv[0]:
            xe = (1 + rho * chi) * xbar - rho * chi * v[:, -1]
            fxe = fun(xe)
            fevals += 1
            if fxe < fxr:
                v[:, -1], fv[-1] = xe, fxe
            else:
                v[:, -1], fv[-1] = xr, fxr
        else:
            if fxr < fv[n - 1]:
                v[:, -1], fv[-1] = xr, fxr
            else:
                shrink = False
                if fxr < fv[-1]:
                    xc = (1 + psi * rho) * xbar - psi * rho * v[:, -1]
                    fxc = fun(xc)
                    fevals += 1
                    if fxc <= fxr:
                        v[:, -1], fv[-1] = xc, fxc
                    else:
                        shrink = True
                else:
                    xcc = (1 - psi) * xbar + psi * v[:, -1]
                    fxcc = fun(xcc)
                    fevals += 1
                    if fxcc < fv[-1]:
                        v[:, -1], fv[-1] = xcc, fxcc
                    else:
                        shrink = True
                if shrink:
                    for j in range(1, n + 1):
                        v[:, j] = v[:, 0] + sigma * (v[:, j] - v[:, 0])
                        fv[j] = fun(v[:, j])
                    fevals += n
        o = np.argsort(fv, kind="stable")
        fv, v = fv[o], v[:, o]
        itercount += 1
    return v[:, 0].copy(), fv[0], conv, itercount


# ----------------------------------------------------------------------------
# 1. Data loading and alignment  (MATLAB: s01_load_and_align_data.m)
# ----------------------------------------------------------------------------
def load_fred(name, sub="rates_stocks"):
    df = pd.read_csv(os.path.join(CFG["data_dir"], sub, name + ".csv"))
    d = pd.to_datetime(df.iloc[:, 0])
    v = pd.to_numeric(df.iloc[:, 1], errors="coerce")
    return pd.Series(v.values, index=d, name=name)


def build_daily(rate):
    r = load_fred(rate).dropna()
    sp = pd.read_csv(os.path.join(CFG["data_dir"], "rates_stocks", "SP500_1985_2026.csv"))
    sp = pd.Series(pd.to_numeric(sp["SP500_Close"], errors="coerce").values, index=pd.to_datetime(sp["Date"])).dropna()
    common = r.index.intersection(sp.index).sort_values()
    D = pd.DataFrame(index=common)
    D["level"] = r.loc[common].values
    D["price"] = sp.loc[common].values
    D["i"] = D["level"].diff()
    D["s"] = 100 * np.log(D["price"]).diff()
    D["dff"] = load_fred("DFF").reindex(common).values
    return D


# ----------------------------------------------------------------------------
# 2. Macro surprises  (MATLAB: s02_macro_surprises.m)
# ----------------------------------------------------------------------------
IND_NAMES = ["NAPM", "NFPAY", "CPI", "PPI", "RETL", "GDP"]
IND_TICKERS = {"NAPM": ["NAPMPMI Index"], "NFPAY": ["NFP TCH Index"], "CPI": ["CPUPXCHG Index"],
               "PPI": ["PXFECHNG Index", "FDIDSGMO Index"], "RETL": ["RTSDCHNG Index", "RSTAMOM Index"],
               "GDP": ["GDP CQOQ Index"]}
MONTHS = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]


def num(x):
    return pd.to_numeric(x, errors="coerce")


def load_bloomberg():
    b = pd.read_excel(os.path.join(CFG["data_dir"], "bloomberg", "1996-2026_ECO.xlsx"), sheet_name=0)
    b["Ticker"] = b["Ticker"].astype(str).str.strip()
    b["Periodo"] = b["Periodo"].astype(str).str.strip()
    out, notes = {}, []
    for k in IND_NAMES:
        x = b[b["Ticker"].isin(IND_TICKERS[k])].copy()
        if k == "GDP":
            keep = x["Periodo"].str.endswith("A") | ((x["Data/Ora"].dt.year == 1996) & x["Periodo"].str.endswith("P"))
            x = x[keep]
        x["rdate"] = x["Data/Ora"].dt.normalize()
        x["rtime"] = x["Data/Ora"].dt.hour + x["Data/Ora"].dt.minute / 60
        dup = x.duplicated(subset=["Ticker", "rdate", "Periodo"], keep="first")
        for _, rr in x[dup].iterrows():
            notes.append(f"{k}: duplicate row dropped ({rr['Ticker']} {rr['rdate'].date()} {rr['Periodo']})")
        x = x[~dup]
        if k != "GDP":
            ref = x["Periodo"].map({m: i + 1 for i, m in enumerate(MONTHS)})
            bad = ((x["rdate"].dt.month - ref) % 12) == 0
            for _, rr in x[bad].iterrows():
                notes.append(f"{k}: misdated row dropped (reference month {rr['Periodo']} released {rr['rdate'].date()})")
            x = x[~bad]
        x["raw"] = (num(x["Eff"]) - num(x["Sond(Mdn)"])).values
        x["actual"] = num(x["Eff"]).values
        x = x.sort_values("Data/Ora", kind="stable")
        out[k] = x[["rdate", "rtime", "Periodo", "Ticker", "raw", "actual"]].reset_index(drop=True)
    return out, notes


def first_release_payrolls():
    a = pd.read_excel(os.path.join(CFG["data_dir"], "macro_free", "PAYEMS_ALFRED_vintages.xlsx"),
                      sheet_name="Obs. By Real-Time Period")
    a["realtime_end_date"] = a["realtime_end_date"].fillna(pd.Timestamp("2262-01-01"))
    periods = np.sort(a["period_start_date"].unique())
    rows = []
    for k in range(1, len(periods)):
        t, tm1 = periods[k], periods[k - 1]
        at = a[a["period_start_date"] == t]
        j = at["realtime_start_date"].values.argmin()
        r = at["realtime_start_date"].values[j]
        am = a[(a["period_start_date"] == tm1) & (a["realtime_start_date"] <= r) & (a["realtime_end_date"] >= r)]
        Ltm1 = am["PAYEMS"].values[0] if len(am) >= 1 else np.nan
        rows.append((pd.Timestamp(t), pd.Timestamp(r), float(at["PAYEMS"].values[j] - Ltm1)))
    return pd.DataFrame(rows, columns=["period", "release", "y"])


def statistical_payroll_surprise(fr):
    """AR(3) on past first-release changes; rolling window of the last 120 monthly
    observations released strictly before the current release (expanding at the start)."""
    y = fr["y"].values
    rel = fr["release"].values
    n = len(y)
    yhat = np.full(n, np.nan)
    nobs = np.zeros(n, int)
    okrow = np.array([s_ >= 3 and not np.isnan(y[s_ - 3:s_ + 1]).any() for s_ in range(n)])
    for t in range(3, n):
        if fr["release"].iloc[t] < pd.Timestamp("1985-01-01"):
            continue
        rows = np.where(okrow & (rel < rel[t]))[0][-120:]
        nobs[t] = len(rows)
        if len(rows) < 24 or np.isnan(y[t - 3:t]).any():
            continue
        Xm = np.column_stack([np.ones(len(rows)), y[rows - 1], y[rows - 2], y[rows - 3]])
        bcoef = np.linalg.lstsq(Xm, y[rows], rcond=None)[0]
        yhat[t] = bcoef @ np.array([1.0, y[t - 1], y[t - 2], y[t - 3]])
    fr = fr.copy()
    fr["yhat"], fr["u"], fr["nobs_ar"] = yhat, fr["y"] - yhat, nobs
    return fr


def place_on_days(dates_common, rdates, rtimes, values, valid):
    dc = np.array([dn(x) for x in dates_common])
    x = np.zeros(len(dc))
    v = np.zeros(len(dc), bool)
    for rd, rt, val, ok in zip(rdates, rtimes, values, valid):
        d = dn(rd) + (1 if rt >= 16 else 0)
        j = np.searchsorted(dc, d, side="left")
        if j >= len(dc):
            continue
        x[j] += val
        v[j] = v[j] or ok
    return x, v


def build_surprises(bbg, fr_stat, dates_common, sd_excl_covid):
    n = len(dates_common)
    X, V = np.zeros((n, 6)), np.zeros((n, 6), bool)
    summ = []
    first_bbg_nfp = bbg["NFPAY"]["rdate"].min()
    for c, k in enumerate(IND_NAMES):
        x = bbg[k]
        raw = x["raw"].values
        ok = ~np.isnan(raw)
        use = ok.copy()
        if sd_excl_covid:
            use &= ~((x["rdate"] >= CFG["covid_start"]) & (x["rdate"] <= CFG["covid_end"])).values
        sd = np.std(raw[use], ddof=1)
        z = np.where(ok, raw / sd, 0.0)
        xb, vb = place_on_days(dates_common, x["rdate"], x["rtime"], z, ok)
        if k == "NFPAY":
            st = fr_stat[(fr_stat["release"] >= pd.Timestamp(CFG["repl_start"])) & (fr_stat["release"] < first_bbg_nfp)]
            okst = ~np.isnan(st["u"].values)
            sdst = np.std(st["u"].values[okst], ddof=1)
            zst = np.where(okst, st["u"].values / sdst, 0.0)
            xs, vs = place_on_days(dates_common, st["release"], np.full(len(st), 8.5), zst, okst)
            X[:, c], V[:, c] = xb + xs, vb | vs
            summ.append(dict(indicator="NFPAY_statistical", n_releases=len(st), n_valid=int(okst.sum()),
                             first=str(st["release"].min().date()), last=str(st["release"].max().date()),
                             sd_raw_surprise=sdst, units="thousands of persons"))
        else:
            X[:, c], V[:, c] = xb, vb
        summ.append(dict(indicator=k + "_Bloomberg", n_releases=len(x), n_valid=int(ok.sum()),
                         first=str(x["rdate"].min().date()), last=str(x["rdate"].max().date()), sd_raw_surprise=sd,
                         units="persons" if k == "NFPAY" else ("index points" if k == "NAPM" else "decimal (0.003=0.3%)")))
    return X, V, pd.DataFrame(summ), first_bbg_nfp


# ----------------------------------------------------------------------------
# 3. Core estimation functions (MATLAB: functions/*.m)
# ----------------------------------------------------------------------------
def lagmat(x, p):
    n = len(x)
    L = np.full((n, p), np.nan)
    for k in range(1, p + 1):
        L[k:, k - 1] = x[:-k]
    return L


def ols(y, X):
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    return b, y - X @ b


def prepare_sample(D, Xs, Vs, start, end, spec, levels=False, drop_dates=()):
    """MATLAB: rs_prepare_sample.m"""
    nl = CFG["nlags"]
    ivar = D["level"].values if levels else D["i"].values
    s = D["s"].values
    Li, Ls = lagmat(ivar, nl), lagmat(s, nl)
    dates = D.index
    ok = (dates >= pd.Timestamp(start)) & (dates <= pd.Timestamp(end))
    ok &= ~np.isnan(ivar) & ~np.isnan(s) & ~np.isnan(Li).any(1) & ~np.isnan(Ls).any(1)
    for dd in drop_dates:
        ok &= dates != pd.Timestamp(dd)
    idx = np.where(ok)[0]
    Z = np.column_stack([np.ones(len(idx)), Li[idx], Ls[idx]])
    xnames, xvalid = [], np.zeros((len(idx), 0), bool)
    if spec == "S1":
        keep = [c for c in range(6) if np.any(Xs[idx, c] != 0)]
        Z = np.column_stack([Z, Xs[idx][:, keep]])
        xnames, xvalid = [IND_NAMES[c] for c in keep], Vs[idx][:, keep]
    return dict(idx=idx, dates=dates[idx], yi=ivar[idx], ys=s[idx], Z=Z, xnames=xnames, xvalid=xvalid,
                nx=len(xnames), levels=levels)


def reduced_form(P):
    _, ei = ols(P["yi"], P["Z"])
    _, es = ols(P["ys"], P["Z"])
    return np.column_stack([ei, es])


def table1(P):
    """MATLAB: rs_table1.m"""
    X = np.column_stack([P["Z"], P["ys"]])
    y = P["yi"]
    n, k = X.shape
    b, e = ols(y, X)
    s2 = e @ e / (n - k)
    XtXi = np.linalg.inv(X.T @ X)
    se = np.sqrt(np.diag(s2 * XtXi))
    se_w = np.sqrt(np.diag(XtXi @ (X.T * e ** 2) @ X @ XtXi))
    nz = P["Z"].shape[1]
    T = dict(names=list(P["xnames"]) + ["S&P500"], coef=[], impact_bp=[], t_ols=[], t_white=[], sd_regr=[], n_events=[])
    for j in range(P["nx"]):
        col = nz - P["nx"] + j
        sdx = np.std(P["Z"][P["xvalid"][:, j], col], ddof=1)
        for kk, v in zip(["coef", "impact_bp", "t_ols", "t_white", "sd_regr", "n_events"],
                         [b[col], 100 * b[col] * sdx, b[col] / se[col], b[col] / se_w[col], sdx, int(P["xvalid"][:, j].sum())]):
            T[kk].append(v)
    sds = np.std(P["ys"], ddof=1)
    for kk, v in zip(["coef", "impact_bp", "t_ols", "t_white", "sd_regr", "n_events"],
                     [b[-1], 100 * b[-1] * sds, b[-1] / se[-1], b[-1] / se_w[-1], sds, n]):
        T[kk].append(v)
    ssr = e @ e
    T.update(N=n, sd_dep=np.std(y, ddof=1), se_est=np.sqrt(s2), R2=1 - ssr / np.sum((y - y.mean()) ** 2),
             DW=np.sum(np.diff(e) ** 2) / ssr, first=P["dates"][0], last=P["dates"][-1])
    return T


def rolling_var(v, w, kind="trailing"):
    n = len(v)
    rv = np.full(n, np.nan)
    if kind == "trailing":
        for t in range(w - 1, n):
            rv[t] = np.var(v[t - w + 1:t + 1], ddof=1)
    else:
        h1 = w // 2
        h2 = w - h1 - 1
        for t in range(h1, n - h2):
            rv[t] = np.var(v[t - h1:t + h2 + 1], ddof=1)
    return rv


def define_regimes(V, w, k, kind="trailing"):
    rvi, rvs = rolling_var(V[:, 0], w, kind), rolling_var(V[:, 1], w, kind)
    ok = ~np.isnan(rvi) & ~np.isnan(rvs)
    thr_i = np.mean(rvi[ok]) + k * np.std(rvi[ok], ddof=1)
    thr_s = np.mean(rvs[ok]) + k * np.std(rvs[ok], ddof=1)
    hi, hs = rvi > thr_i, rvs > thr_s
    reg = np.zeros(len(rvi), int)
    reg[ok & ~hi & ~hs] = 1
    reg[ok & ~hi & hs] = 2
    reg[ok & hi & hs] = 3
    reg[ok & hi & ~hs] = 4
    return reg, rvi, rvs, thr_i, thr_s


def cov2(X):
    Xc = X - X.mean(0)
    return Xc.T @ Xc / (X.shape[0] - 1)


def regime_cov(V, reg, R):
    """Om rows = [Omega_11, Omega_12, Omega_22]"""
    Om = np.full((R, 3), np.nan)
    nn = np.zeros(R, int)
    for j in range(1, R + 1):
        sel = reg == j
        nn[j - 1] = sel.sum()
        if sel.sum() >= 3:
            C = cov2(V[sel])
            Om[j - 1] = [C[0, 0], C[0, 1], C[1, 1]]
    return Om, nn


def usable(Om, nn):
    ok = np.zeros(len(nn), bool)
    for j in range(len(nn)):
        if nn[j] >= 3 and not np.isnan(Om[j]).any():
            ok[j] = (Om[j, 0] > 0) and (Om[j, 0] * Om[j, 2] - Om[j, 1] ** 2 > 0)
    return ok


def beta_subset(Om, ib, ij, ik):
    """MATLAB: rs_beta_subset.m (0-based regime indices here)"""
    d2 = Om[ij] - Om[ib]
    d3 = Om[ik] - Om[ib]
    qa = d3[2] * d2[1] - d2[2] * d3[1]
    qb = d3[2] * d2[0] - d2[2] * d3[0]
    qc = d3[1] * d2[0] - d2[1] * d3[0]
    disc = qb ** 2 - 4 * qa * qc
    S = dict(beta=np.nan, theta=np.nan, root_other=np.nan, a=qa, b=qb, c=qc, disc=disc, is_complex=False)
    if np.isnan(disc):
        return S
    if qa == 0:
        r1 = r2 = qc / qb
    elif disc < 0:
        S["is_complex"] = True
        return S
    else:
        r1, r2 = (qb + np.sqrt(disc)) / (2 * qa), (qb - np.sqrt(disc)) / (2 * qa)
    if abs(r1) <= abs(r2):
        S["beta"], S["root_other"] = r1, r2
    else:
        S["beta"], S["root_other"] = r2, r1
    S["theta"] = (d2[1] - S["beta"] * d2[2]) / (d2[0] - S["beta"] * d2[1])
    return S


def gmm_obj(p, Dm):
    g = Dm[:, 1] - p[0] * Dm[:, 2] - p[1] * (Dm[:, 0] - p[0] * Dm[:, 1])
    return float(g @ g)


def beta_gmm(Om, start, demean=False):
    """MATLAB: rs_beta_gmm.m"""
    Dm = Om - Om.mean(0) if demean else Om[1:] - Om[0]
    x, f, conv, nit = fminsearch(lambda p: gmm_obj(p, Dm), start)
    return dict(beta=x[0], theta=x[1], fval=f, exitflag=int(conv), iterations=nit)


SUBS = [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]
NAMES5 = ["1,2,3", "1,2,4", "1,3,4", "2,3,4", "All"]


def estimate_all(Om, nn):
    """MATLAB: rs_estimate_all.m"""
    E = dict(usable=usable(Om, nn), beta=np.full(5, np.nan), theta=np.full(5, np.nan), root_other=np.full(4, np.nan),
             is_complex=np.zeros(4, bool), quad=np.full((4, 4), np.nan), regimes_used="",
             gmm=dict(beta=np.nan, theta=np.nan, fval=np.nan, exitflag=np.nan, iterations=np.nan))
    for s_, r in enumerate(SUBS):
        if all(E["usable"][list(r)]):
            S = beta_subset(Om, *r)
            E["beta"][s_], E["theta"][s_], E["root_other"][s_] = S["beta"], S["theta"], S["root_other"]
            E["is_complex"][s_] = S["is_complex"]
            E["quad"][s_] = [S["a"], S["b"], S["c"], S["disc"]]
    use = np.where(E["usable"])[0]
    if E["usable"][0] and len(use) >= 3:
        start = (0.01, -1.0)
        for s_ in range(4):
            if not (np.isnan(E["beta"][s_]) or np.isnan(E["theta"][s_])):
                start = (E["beta"][s_], E["theta"][s_])
                break
        E["gmm"] = beta_gmm(Om[use], start)
        E["beta"][4], E["theta"][4] = E["gmm"]["beta"], E["gmm"]["theta"]
        E["regimes_used"] = ",".join(str(u + 1) for u in use)
    return E


def two_regime_beta(O1, Oj):
    """MATLAB: rs_two_regime_beta.m"""
    qA = O1[2] * Oj[1] - Oj[2] * O1[1]
    qB = Oj[2] * O1[0] - O1[2] * Oj[0]
    qC = O1[1] * Oj[0] - Oj[1] * O1[0]
    disc = qB ** 2 - 4 * qA * qC
    S = dict(beta=np.nan, alpha=np.nan, root_other=np.nan, beta_smaller_root=np.nan, is_complex=bool(disc < 0), rule="none")
    if np.isnan(disc) or disc < 0 or qA == 0:
        return S
    r = np.array([(-qB + np.sqrt(disc)) / (2 * qA), (-qB - np.sqrt(disc)) / (2 * qA)])
    al = (r * O1[2] - O1[1]) / (r * O1[1] - O1[0])
    neg = al < 0
    if neg[0] != neg[1]:
        m = 0 if neg[0] else 1
        S["rule"] = "alpha<0"
    else:
        m = int(np.argmin(np.abs(r)))
        S["rule"] = "smaller|root| (fallback)"
    S.update(beta=r[m], alpha=al[m], root_other=r[1 - m], beta_smaller_root=r[int(np.argmin(np.abs(r)))])
    return S


def draw_cov(row, n, rng):
    C = np.array([[row[0], row[1]], [row[1], row[2]]])
    R = np.linalg.cholesky(C).T
    S = cov2(rng.standard_normal((n, 2)) @ R)
    return np.array([S[0, 0], S[0, 1], S[1, 1]])


def bootstrap(Om, nn, B, E, two_regime=False, subsets=True, demean=False, start=None):
    """MATLAB: rs_bootstrap.m (generator re-seeded with 12345 at the start)"""
    rng = np.random.default_rng(CFG["seed"])
    R = Om.shape[0]
    ok = usable(Om, nn)
    use = np.where(ok)[0]
    BT = dict(draws=np.full((B, 5), np.nan), draws2=np.full((B, 3), np.nan), ncomplex=np.zeros(5, int), inverted=0)
    do_gmm = (not subsets) or E["regimes_used"] != ""
    for b in range(B):
        Ob = np.full((R, 3), np.nan)
        for j in range(R):
            if ok[j]:
                Ob[j] = draw_cov(Om[j], nn[j], rng)
        if subsets:
            st = (E["beta"][4], E["theta"][4])
            got = False
            for s_, r in enumerate(SUBS):
                if all(ok[list(r)]):
                    S = beta_subset(Ob, *r)
                    BT["draws"][b, s_] = S["beta"]
                    BT["ncomplex"][s_] += S["is_complex"]
                    if not got and not (np.isnan(S["beta"]) or np.isnan(S["theta"])):
                        st, got = (S["beta"], S["theta"]), True
        else:
            st = start
        if do_gmm:
            G = beta_gmm(Ob[use], st, demean)
            BT["draws"][b, 4] = G["beta"]
            if G["theta"] != 0 and abs(G["beta"]) > abs(1 / G["theta"]):
                BT["inverted"] += 1
        if two_regime:
            for j in range(1, 4):
                if ok[0] and ok[j]:
                    BT["draws2"][b, j - 1] = two_regime_beta(Ob[0], Ob[j])["beta"]
    return BT


def my_prctile(x, p):
    x = np.sort(x[~np.isnan(x)])
    n = len(x)
    if n == 0:
        return np.nan
    pos = n * p / 100 + 0.5
    if pos <= 1:
        return x[0]
    if pos >= n:
        return x[-1]
    lo = int(np.floor(pos))
    return x[lo - 1] + (pos - lo) * (x[lo] - x[lo - 1])


def dist_stats(x):
    v = x[~np.isnan(x)]
    if len(v) < 2:
        return dict(mean=np.nan, sd=np.nan, median=np.nan, mass_below_zero=np.nan, p05=np.nan, p95=np.nan, n_valid=len(v))
    return dict(mean=v.mean(), sd=np.std(v, ddof=1), median=np.median(v), mass_below_zero=np.mean(v < 0),
                p05=my_prctile(v, 5), p95=my_prctile(v, 95), n_valid=len(v))


def interp(beta):
    bp = 5 * beta * 100
    return dict(bp_tbill=bp, bp_fedfunds=bp * 4 / 3, prob_25bp=bp * 4 / 3 / 25)


def regime_warning(nn, E):
    w = [f"regime {j + 1} has {nn[j]} obs" for j in range(len(nn)) if nn[j] < CFG["min_regime_obs"]]
    if E["regimes_used"] == "":
        w.append("GMM not estimable")
    elif E["regimes_used"] != "1,2,3,4":
        w.append("GMM uses regimes " + E["regimes_used"])
    return "; ".join(w)


def run_sample(D, Xs, Vs, start, end, spec, nboot, k=None, kind="trailing", window=None, levels=False,
               drop_dates=(), two_regime=False):
    """MATLAB: rs_run_sample.m"""
    k = CFG["thr_k"] if k is None else k
    w = CFG["roll_window"] if window is None else window
    R = dict(spec=spec)
    R["P"] = prepare_sample(D, Xs, Vs, start, end, spec, levels=levels, drop_dates=drop_dates)
    R["V"] = reduced_form(R["P"])
    R["T1"] = table1(R["P"])
    R["reg"], R["rvi"], R["rvs"], R["thr_i"], R["thr_s"] = define_regimes(R["V"], w, k, kind)
    R["Om"], R["nn"] = regime_cov(R["V"], R["reg"], 4)
    R["E"] = estimate_all(R["Om"], R["nn"])
    R["ok"] = R["E"]["regimes_used"] != ""
    R["warn"] = regime_warning(R["nn"], R["E"])
    if two_regime:
        R["two"] = [two_regime_beta(R["Om"][0], R["Om"][j]) if (R["E"]["usable"][0] and R["E"]["usable"][j])
                    else two_regime_beta(np.full(3, np.nan), np.full(3, np.nan)) for j in range(1, 4)]
        R["ratio"] = [(R["Om"][j, 1] - R["Om"][0, 1]) / (R["Om"][j, 2] - R["Om"][0, 2]) for j in range(1, 4)]
    if nboot > 0 and R["ok"]:
        R["BT"] = bootstrap(R["Om"], R["nn"], nboot, R["E"], two_regime=two_regime)
        R["stats"] = [dist_stats(R["BT"]["draws"][:, s_]) for s_ in range(5)]
        d = R["BT"]["draws"][:, 0] - R["BT"]["draws"][:, 1]
        d = d[~np.isnan(d)]
        R["overid_share"] = float(np.mean(d < 0)) if len(d) else np.nan
    return R


def weekly_data(Dd, Xd, Vd):
    """MATLAB: rs_weekly_data.m"""
    dnum = np.array([dn(x) for x in Dd.index])
    wk = np.floor((dnum - dn("1985-01-05")) / 7).astype(int)
    last = np.r_[wk[1:] != wk[:-1], True]
    W = pd.DataFrame(index=Dd.index[last])
    W["level"] = Dd["level"].values[last]
    W["price"] = Dd["price"].values[last]
    W["i"] = W["level"].diff()
    W["s"] = 100 * np.log(W["price"]).diff()
    W["dff"] = Dd["dff"].values[last]
    pos = np.searchsorted(wk[last], wk)
    Xw = np.zeros((len(W), Xd.shape[1]))
    Vw = np.zeros((len(W), Xd.shape[1]), bool)
    np.add.at(Xw, pos, Xd)
    for c in range(Xd.shape[1]):
        np.logical_or.at(Vw[:, c], pos, Vd[:, c])
    return W, Xw, Vw


def random_blocks(dates, t0, months):
    t0 = pd.Timestamp(t0)
    return np.asarray(((dates.year - t0.year) * 12 + (dates.month - t0.month)) // months) + 1


# ----------------------------------------------------------------------------
# Paper benchmark (MATLAB: rs_paper_benchmark.m) - comparison only
# ----------------------------------------------------------------------------
PB = dict(table1_vars=["NAPM", "NFPAY", "CPI", "PPI", "RETL", "GDP", "S&P500"],
          table1_impact=[0.10, 3.88, 1.09, 0.04, 1.65, 0.08, -0.21],
          table1_t=[0.53, 8.75, 1.74, -0.65, 3.53, 0.13, -1.90],
          table1_stats=dict(N=2733, sd_dep=1.43, se_est=0.05, R2=0.99, DW=2.08),
          table2=np.array([[0.00226, 0.5238, -0.00262, 90.2], [0.00374, 2.4732, 0.02757, 3.1],
                           [0.02326, 4.5422, 0.03907, 2.6], [0.01059, 0.4659, -0.02462, 4.1]]),
          table3=np.array([[0.0214, 0.0211, 0.0273, 0.1402, 0.0210], [0.0058, 0.0052, 0.3137, 3.8123, 0.0052],
                           [0.0212, 0.0208, 0.0169, 0.0191, 0.0208], [0.000, 0.000, 0.014, 0.014, 0.000]]),
          fig5=0.618, interp=dict(bp_tbill=10.7, bp_fedfunds=14.3, prob_25bp=0.57),
          table4_3m=[0.0333, 0.1896, 0.0449, 0.318], table4_6m=[0.0360, 0.2141, 0.0248, 0.451],
          table5_05=[0.0095, 0.0029, 0.0096, 0.000], table5_2=[0.0318, 0.0099, 0.0313, 0.000],
          table6_1=[0.0148, 0.4748, 0.0247, 0.272], table6_05=[0.0239, 0.0111, 0.0226, 0.003])


def write_csv(name, header, rows):
    pd.DataFrame(rows, columns=header).to_csv(os.path.join(OUT, name), index=False)


def t1_rows(T):
    rows = []
    for j, nm in enumerate(T["names"]):
        pj = PB["table1_vars"].index(nm)
        rows.append([nm, T["coef"][j], T["impact_bp"][j], T["t_ols"][j], T["t_white"][j], T["sd_regr"][j],
                     T["n_events"][j], PB["table1_impact"][pj], PB["table1_t"][pj]])
    return rows


T1H = ["variable", "coef", "impact_1sd_bp", "t_ols", "t_white", "sd_regressor", "n_events", "paper_impact_bp", "paper_t"]

# ============================================================================
# MAIN
# ============================================================================
T0 = time.time()
OUT = CFG["out_dir"]
say("=" * 78)
say(f"Python check of the Rigobon & Sack (2003) replication | nboot={CFG['nboot']} "
    f"nboot_rolling={CFG['nboot_rolling']} sd_excl_covid={CFG['sd_excl_covid']}")
say("=" * 78)

# --- s01 ----------------------------------------------------------------------
DAILY = {r: build_daily(r) for r in ["DTB3", "DGS2"]}
D = DAILY["DTB3"]
for r in DAILY:
    say(f"[s01] {r} & S&P500: {len(DAILY[r])} common days ({DAILY[r].index[0].date()} .. {DAILY[r].index[-1].date()})")

# --- s02 ----------------------------------------------------------------------
BBG, BBG_NOTES = load_bloomberg()
for nline in BBG_NOTES:
    say("[s02] " + nline)
FR = statistical_payroll_surprise(first_release_payrolls())
SURP = {r: build_surprises(BBG, FR, DAILY[r].index, CFG["sd_excl_covid"]) for r in DAILY}
Xs, Vs, SUMM, FIRST_BBG_NFP = SURP["DTB3"]
say(SUMM.to_string(index=False))
SUMM.to_csv(os.path.join(OUT, "surprises_summary.csv"), index=False)
nb = BBG["NFPAY"].copy()
fr2 = FR.copy()
fr2["Periodo"] = fr2["period"].dt.strftime("%b")
m = fr2.merge(nb, left_on=["release", "Periodo"], right_on=["rdate", "Periodo"])
has_act = ~np.isnan(m["actual"])
same = has_act & (np.abs(m["y"] - m["actual"] / 1000) <= 0.5)
okv = ~np.isnan(m["u"]) & ~np.isnan(m["raw"])
excl = okv & ~((m["rdate"] >= CFG["covid_start"]) & (m["rdate"] <= CFG["covid_end"]))
cor_all = np.corrcoef(m["u"][okv], m["raw"][okv])[0, 1]
cor_ex = np.corrcoef(m["u"][excl], m["raw"][excl])[0, 1]
say(f"[s02] validation: first-release = Bloomberg actual {same.sum()}/{has_act.sum()}; "
    f"corr = {cor_all:.3f} (N={okv.sum()}), excl. 2020 = {cor_ex:.3f} (N={excl.sum()})")
write_csv("payroll_validation.csv", ["n_matched_releases", "n_with_actual", "n_identical", "share_identical", "corr_all",
                                     "n_corr", "corr_excl_covid", "n_corr_excl_covid"],
          [[len(m), int(has_act.sum()), int(same.sum()), same.sum() / has_act.sum(), cor_all, int(okv.sum()), cor_ex,
            int(excl.sum())]])

# --- s03-s06: replication sample ----------------------------------------------------
REP = {}
stats_rows, int_rows = [], []
for spec in ["S0", "S1"]:
    say("\n" + "-" * 78 + f"\nREPLICATION {CFG['repl_start']}..{CFG['repl_end']}  spec {spec}\n" + "-" * 78)
    R = run_sample(D, Xs, Vs, CFG["repl_start"], CFG["repl_end"], spec, CFG["nboot"], two_regime=True)
    REP[spec] = R
    T = R["T1"]
    write_csv(f"table1_{spec}.csv", T1H, t1_rows(T))
    stats_rows.append([spec, T["N"], T["sd_dep"], T["se_est"], T["R2"], T["DW"], str(T["first"].date()),
                       str(T["last"].date()), "changes"])
    say(f"[s03] Table I: N={T['N']} R2={T['R2']:.4f} DW={T['DW']:.3f}; S&P coef={T['coef'][-1]:.5f} "
        f"impact={T['impact_bp'][-1]:.3f}bp t={T['t_ols'][-1]:.2f} White t={T['t_white'][-1]:.2f}")
    for j, nm in enumerate(T["names"][:-1]):
        say(f"      {nm:6s} impact={T['impact_bp'][j]:6.2f}bp t={T['t_ols'][j]:6.2f} events={T['n_events'][j]}")
    ncl = (R["reg"] > 0).sum()
    rows = []
    for j in range(4):
        O = R["Om"][j]
        rows.append([j + 1, O[0], O[2], O[1], R["nn"][j], 100 * R["nn"][j] / ncl, *PB["table2"][j]])
        say(f"[s04] regime {j + 1}: var_i={O[0]:.5f} var_s={O[2]:.4f} cov={O[1]:.5f} n={R['nn'][j]} "
            f"({100 * R['nn'][j] / ncl:.1f}%)")
    write_csv(f"table2_{spec}.csv", ["regime", "var_rate_resid", "var_stock_resid", "covariance", "n_obs", "freq_pct",
                                     "paper_var_rate", "paper_var_stock", "paper_cov", "paper_freq_pct"], rows)
    E = R["E"]
    rows = []
    for s_ in range(4):
        rows.append([NAMES5[s_], E["beta"][s_], E["theta"][s_], E["root_other"][s_], 1 / E["theta"][s_],
                     *E["quad"][s_], int(E["is_complex"][s_]), np.nan, np.nan])
        say(f"[s05] {{{NAMES5[s_]}}}: beta={E['beta'][s_]:.6f} theta={E['theta'][s_]:.4f} other={E['root_other'][s_]:.5f}")
    rows.append(["All (GMM)", E["beta"][4], E["theta"][4], np.nan, 1 / E["theta"][4], np.nan, np.nan, np.nan, np.nan, 0,
                 E["gmm"]["fval"], E["gmm"]["exitflag"]])
    say(f"[s05] All (GMM): beta={E['beta'][4]:.6f} theta={E['theta'][4]:.4f} fval={E['gmm']['fval']:.3e} "
        f"iterations={E['gmm']['iterations']}")
    write_csv(f"beta_point_estimates_{spec}.csv", ["subset", "beta_selected", "theta", "other_root", "one_over_theta", "a",
                                                   "b", "c", "discriminant", "complex_roots", "gmm_objective",
                                                   "gmm_exitflag"], rows)
    st = R["stats"]
    BT = R["BT"]
    lab = ["point_estimate", "mean", "sd", "median", "mass_below_zero", "p05", "p95", "n_valid_draws", "n_complex_draws",
           "paper_mean", "paper_sd", "paper_median", "paper_mass_below_zero"]
    rows = []
    for lb in lab:
        row = [lb]
        for s_ in range(5):
            row.append({"point_estimate": E["beta"][s_], "n_valid_draws": st[s_]["n_valid"],
                        "n_complex_draws": BT["ncomplex"][s_], "paper_mean": PB["table3"][0, s_],
                        "paper_sd": PB["table3"][1, s_], "paper_median": PB["table3"][2, s_],
                        "paper_mass_below_zero": PB["table3"][3, s_]}.get(lb, st[s_].get(lb)))
        rows.append(row)
    write_csv(f"table3_{spec}.csv", ["statistic", "regimes_123", "regimes_124", "regimes_134", "regimes_234", "all_GMM"], rows)
    for s_ in range(5):
        say(f"[s06] {NAMES5[s_]:6s} point={E['beta'][s_]:.4f} mean={st[s_]['mean']:.4f} sd={st[s_]['sd']:.4f} "
            f"median={st[s_]['median']:.4f} mass<0={100 * st[s_]['mass_below_zero']:.1f}% complex={BT['ncomplex'][s_]}")
    say(f"[s06] Figure V: share(beta123 - beta124 < 0) = {100 * R['overid_share']:.1f}% (paper 61.8%); "
        f"inverted GMM draws {BT['inverted']}")
    orow = []
    for a in range(5):
        for b in range(a + 1, 5):
            dd = BT["draws"][:, a] - BT["draws"][:, b]
            dd = dd[~np.isnan(dd)]
            sh = np.mean(dd < 0)
            orow.append([f"{NAMES5[a]} vs {NAMES5[b]}", sh, 2 * min(sh, 1 - sh), len(dd)])
    write_csv(f"overid_tests_{spec}.csv", ["pair", "share_below_zero", "two_sided_p", "n_draws"], orow)
    write_csv(f"bootstrap_draws_{spec}.csv", ["beta_123", "beta_124", "beta_134", "beta_234", "beta_all"], BT["draws"])
    for lab_, bval in [("{1,2,3} point", E["beta"][0]), ("{1,2,3} bootstrap mean", st[0]["mean"]),
                       ("All (GMM) point", E["beta"][4]), ("All (GMM) bootstrap mean", st[4]["mean"])]:
        it = interp(bval)
        int_rows.append([spec, lab_, bval, it["bp_tbill"], it["bp_fedfunds"], 100 * it["prob_25bp"], ""])
    it = interp(E["beta"][0])
    say(f"[s06] 5% S&P -> {it['bp_tbill']:.2f} bp T-bill -> {it['bp_fedfunds']:.2f} bp FF -> {100 * it['prob_25bp']:.1f}%")
stats_rows.append(["paper", 2733, 1.43, 0.05, 0.99, 2.08, "1985-03", "1999-12", "levels (implied)"])
write_csv("table1_stats.csv", ["spec", "N", "sd_dep_var", "se_estimate", "R2", "DW", "first", "last", "rate_variable"],
          stats_rows)
int_rows.append(["paper", "beta = 0.0214", 0.0214, 10.7, 14.3, 57.0, "paper p. 656"])
write_csv("interpretation.csv", ["spec", "estimate", "beta", "bp_tbill_per_5pct", "bp_fedfunds_per_5pct",
                                 "prob_25bp_move_pct", "note"], int_rows)

# paper inputs check
OmP = PB["table2"][:, [0, 2, 1]]
nnP = np.round(2733 * PB["table2"][:, 3] / 100).astype(int)
EP = estimate_all(OmP, nnP)
BTP = bootstrap(OmP, nnP, CFG["nboot"], EP, two_regime=True)
prow = []
say("\n[s05] CHECK paper Table II -> estimator: " + " ".join(f"{NAMES5[s_]}={EP['beta'][s_]:.4f}" for s_ in range(5)))
for s_ in range(5):
    sp = dist_stats(BTP["draws"][:, s_])
    prow.append([NAMES5[s_], EP["beta"][s_], sp["mean"], sp["sd"], sp["median"], sp["mass_below_zero"], PB["table3"][0, s_]])
for j in range(1, 4):
    prow.append([f"no common shock {{1,{j + 1}}}", two_regime_beta(OmP[0], OmP[j])["beta"], np.nan, np.nan, np.nan, np.nan,
                 np.nan])
write_csv("paper_inputs_check.csv", ["estimate", "point_from_paper_table2", "boot_mean", "boot_sd", "boot_median",
                                     "boot_mass_below_zero", "paper_reported_mean"], prow)

# --- s07: robustness -------------------------------------------------------------------
say("\n" + "-" * 78 + "\nROBUSTNESS\n" + "-" * 78)
ROWS = []


def rob_row(name, spec, R, pb, note):
    beta = R["E"]["beta"] if "E" in R else np.full(5, np.nan)
    st = R.get("stats", [dict(mean=np.nan, sd=np.nan, median=np.nan, mass_below_zero=np.nan)] * 5)
    pb = pb if pb is not None else [np.nan] * 4
    w = R.get("warn", "")
    if note:
        w = (w + " " + note).strip()
    nn = list(R["nn"]) + [np.nan] * (4 - len(R["nn"]))
    return [name, spec, len(R["P"]["yi"]), *nn[:4], *beta, st[0]["mean"], st[0]["sd"], st[0]["mass_below_zero"],
            st[4]["mean"], st[4]["sd"], st[4]["median"], st[4]["mass_below_zero"], R.get("overid_share", np.nan), *pb, w]


ROB = {}
for spec in ["S0", "S1"]:
    M = REP[spec]
    ROB[spec] = {}
    ROWS.append(rob_row("main (1 SD, trailing 30-day)", spec, M, list(PB["table3"][:, 4]), ""))
    R = run_sample(D, Xs, Vs, CFG["repl_start"], CFG["repl_end"], spec, CFG["nboot"], k=0.5)
    ROWS.append(rob_row("threshold 0.5 SD", spec, R, PB["table5_05"], ""))
    R = run_sample(D, Xs, Vs, CFG["repl_start"], CFG["repl_end"], spec, CFG["nboot"], k=2)
    ROWS.append(rob_row("threshold 2 SD", spec, R, PB["table5_2"], ""))
    R = run_sample(D, Xs, Vs, CFG["repl_start"], CFG["repl_end"], spec, CFG["nboot"], kind="centred")
    ROWS.append(rob_row("centred 30-day window", spec, R, None, ""))
    for months in (3, 6):
        pbm = PB["table4_3m"] if months == 3 else PB["table4_6m"]
        blk = random_blocks(M["P"]["dates"], CFG["repl_start"], months)
        nbk = int(blk.max())
        Ob, nbo = regime_cov(M["V"], blk, nbk)
        okb = usable(Ob, nbo)
        Ob, nbo = Ob[okb], nbo[okb]
        G = beta_gmm(Ob, (M["E"]["beta"][0], M["E"]["theta"][0]), demean=True)
        Eb = dict(beta=np.array([np.nan] * 4 + [G["beta"]]), theta=np.array([np.nan] * 4 + [G["theta"]]), regimes_used="")
        BTb = bootstrap(Ob, nbo, CFG["nboot"], Eb, subsets=False, demean=True, start=(G["beta"], G["theta"]))
        RA = dict(P=M["P"], nn=np.array([nbk, nbo.min(), nbo.max(), np.nan]), E=Eb, warn="",
                  stats=[dist_stats(BTb["draws"][:, s_]) for s_ in range(5)])
        ROWS.append(rob_row(f"{months}-month blocks, each a regime", spec, RA, pbm,
                            f"{nbk} blocks; n1 = number of blocks, n2/n3 = min/max obs per block"))
        u = np.random.RandomState(CFG["seed"]).random_sample(nbk)
        assign = np.ceil(4 * u).astype(int)
        OB, nB = regime_cov(M["V"], assign[blk - 1], 4)
        EB = estimate_all(OB, nB)
        BTB = bootstrap(OB, nB, CFG["nboot"], EB)
        dd = BTB["draws"][:, 0] - BTB["draws"][:, 1]
        dd = dd[~np.isnan(dd)]
        RB = dict(P=M["P"], nn=nB, E=EB, warn=regime_warning(nB, EB), overid_share=np.mean(dd < 0),
                  stats=[dist_stats(BTB["draws"][:, s_]) for s_ in range(5)])
        ROWS.append(rob_row(f"{months}-month blocks, random 4 regimes", spec, RB, pbm,
                            "first block assignments: " + " ".join(str(x) for x in assign[:5])))
    W, Xw, Vw = weekly_data(D, Xs, Vs)
    for w in (6, 30):
        for kk in (1.0, 0.5):
            R = run_sample(W, Xw, Vw, CFG["repl_start"], CFG["repl_end"], spec, CFG["nboot"], k=kk, window=w)
            ROWS.append(rob_row(f"weekly {kk:g} SD ({w}-week window)", spec, R,
                                PB["table6_1"] if kk == 1 else PB["table6_05"], ""))
    R = run_sample(D, Xs, Vs, CFG["repl_start"], CFG["repl_end"], spec, CFG["nboot"], levels=True)
    ROWS.append(rob_row("EXTRA: T-bill in levels", spec, R, None, ""))
    write_csv(f"table1_levels_{spec}.csv", T1H, t1_rows(R["T1"]))
    say(f"   {spec} levels Table I: R2={R['T1']['R2']:.4f} sd(dep)={R['T1']['sd_dep']:.3f}; beta_all={R['E']['beta'][4]:.4f}")
    R = run_sample(D, Xs, Vs, CFG["repl_start"], CFG["repl_end"], spec, CFG["nboot"], drop_dates=CFG["crash_days"])
    ROWS.append(rob_row("EXTRA: excl. 19-20 Oct 1987", spec, R, None, ""))
    write_csv(f"table1_excl_crash_{spec}.csv", T1H, t1_rows(R["T1"]))
    say(f"   {spec} excl. crash: S&P coef={R['T1']['coef'][-1]:.5f} t={R['T1']['t_ols'][-1]:.2f}; "
        f"freq={np.round(100 * R['nn'] / R['nn'].sum(), 1)}; beta_all={R['E']['beta'][4]:.4f}")
RH = ["variant", "spec", "N", "n1", "n2", "n3", "n4", "point_123", "point_124", "point_134", "point_234", "point_all",
      "boot_mean_123", "boot_sd_123", "boot_mass_below_zero_123", "boot_mean_all", "boot_sd_all", "boot_median_all",
      "boot_mass_below_zero_all", "overid_share_123_vs_124", "paper_mean_all", "paper_sd_all", "paper_median_all",
      "paper_mass_below_zero_all", "warning_or_note"]
write_csv("robustness_summary.csv", RH, ROWS)
for r in ROWS:
    say(f"   {r[0]:<36s} {r[1]}: beta_all={r[11]:7.4f} boot mean={r[15]:7.4f} sd={r[16]:6.4f} "
        f"mass<0={100 * r[18]:5.1f}%  {r[24]}")
nrows = []
for spec in ["S0", "S1"]:
    M = REP[spec]
    dd = M["BT"]["draws2"][:, 0] - M["BT"]["draws2"][:, 1]
    dd = dd[~np.isnan(dd)]
    sh = np.mean(dd < 0)
    for j in range(3):
        T2 = M["two"][j]
        s2 = dist_stats(M["BT"]["draws2"][:, j])
        nrows.append([spec, f"1,{j + 2}", T2["beta"], T2["alpha"], T2["root_other"], T2["rule"], T2["beta_smaller_root"],
                      M["ratio"][j], s2["mean"], s2["sd"], s2["median"], s2["mass_below_zero"], sh, 2 * min(sh, 1 - sh)])
        say(f"   no common shock {spec} {{1,{j + 2}}}: beta={T2['beta']:.4f} alpha={T2['alpha']:.2f} [{T2['rule']}] "
            f"boot mean={s2['mean']:.4f}")
    say(f"   no common shock {spec}: overid {{1,2}} vs {{1,3}} share<0 = {100 * sh:.1f}%")
write_csv("robustness_no_common_shock.csv", ["spec", "regimes", "beta", "alpha", "other_root", "selection_rule",
                                             "beta_smaller_root_rule", "beta_ratio_homosk_policy", "boot_mean", "boot_sd",
                                             "boot_median", "boot_mass_below_zero", "overid_12_vs_13_share_below_zero",
                                             "overid_two_sided_p"], nrows)

# --- s08: extension ------------------------------------------------------------------------
say("\n" + "-" * 78 + "\nEXTENSION\n" + "-" * 78)
EROWS, T1ROWS = [], []
for rate in ["DTB3", "DGS2"]:
    Dr = DAILY[rate]
    Xr, Vr, _, _ = SURP[rate]
    for (lab, a_, b_) in CFG["ext_samples"]:
        for spec in ["S0", "S1"]:
            R = run_sample(Dr, Xr, Vr, a_, b_, spec, CFG["nboot"])
            zlb = np.mean(Dr["dff"].values[R["P"]["idx"]] <= CFG["zlb_level"])
            cis = np.corrcoef(R["P"]["yi"], R["P"]["ys"])[0, 1]
            row = [lab, rate, spec, str(R["P"]["dates"][0].date()), str(R["P"]["dates"][-1].date()), len(R["P"]["yi"]),
                   *R["nn"], 100 * zlb, cis, R["T1"]["coef"][-1], R["T1"]["t_ols"][-1], *R["E"]["beta"]] + [np.nan] * 9 + \
                  [R["E"]["regimes_used"], R["warn"]]
            if R["ok"]:
                S5 = R["stats"][4]
                it = interp(R["E"]["beta"][4])
                row[19:28] = [S5["mean"], S5["sd"], S5["median"], S5["p05"], S5["p95"], S5["mass_below_zero"],
                              R["overid_share"], it["bp_tbill"], 100 * it["prob_25bp"] if rate == "DTB3" else np.nan]
            EROWS.append(row)
            for j, nm in enumerate(R["T1"]["names"]):
                T1ROWS.append([lab, rate, spec, nm, R["T1"]["coef"][j], R["T1"]["impact_bp"][j], R["T1"]["t_ols"][j],
                               R["T1"]["t_white"][j], R["T1"]["n_events"][j], R["T1"]["N"]])
            say(f"   {lab:15s} {rate} {spec}: N={row[5]:5d} n={R['nn'][0]}/{R['nn'][1]}/{R['nn'][2]}/{R['nn'][3]} "
                f"ZLB={100 * zlb:5.1f}% beta_all={R['E']['beta'][4]:7.4f} [{row[22]:7.4f}, {row[23]:7.4f}] {R['warn']}")
write_csv("extension_table.csv", ["sample", "rate", "spec", "first", "last", "N", "n1", "n2", "n3", "n4", "zlb_share_pct",
                                  "corr_i_s", "table1_sp_coef", "table1_sp_t", "point_123", "point_124", "point_134",
                                  "point_234", "point_all", "boot_mean_all", "boot_sd_all", "boot_median_all",
                                  "boot_p05_all", "boot_p95_all", "boot_mass_below_zero_all", "overid_share_123_vs_124",
                                  "bp_per_5pct_sp_all", "prob_25bp_pct_all", "gmm_regimes_used", "warning"], EROWS)
write_csv("extension_table1.csv", ["sample", "rate", "spec", "variable", "coef", "impact_1sd_bp", "t_ols", "t_white",
                                   "n_events", "N"], T1ROWS)
ROLL = []
if not args.quick:
    starts = []
    s0 = pd.Timestamp(CFG["repl_start"])
    last_day = min(DAILY["DTB3"].index[-1], DAILY["DGS2"].index[-1])
    w = 0
    while True:
        a_ = s0 + pd.DateOffset(months=CFG["rolling_step_months"] * w)
        b_ = a_ + pd.DateOffset(years=CFG["rolling_years"]) - pd.Timedelta(days=1)
        if b_ > last_day:
            break
        starts.append((a_, b_))
        w += 1
    say(f"\n[s08] rolling: {len(starts)} windows, {CFG['nboot_rolling']} draws each")
    for rate in ["DTB3", "DGS2"]:
        Dr = DAILY[rate]
        Xr, Vr, _, _ = SURP[rate]
        for spec in ["S0", "S1"]:
            t_r = time.time()
            for (a_, b_) in starts:
                R = run_sample(Dr, Xr, Vr, a_, b_, spec, CFG["nboot_rolling"])
                mid = a_ + (b_ - a_) / 2
                row = [rate, spec, str(a_.date()), str(b_.date()), str(mid.date()), len(R["P"]["yi"]), *R["nn"],
                       R["E"]["beta"][0], R["E"]["beta"][1], R["E"]["beta"][4], np.nan, np.nan, np.nan, np.nan,
                       R["E"]["regimes_used"], R["warn"], dn(a_) + (dn(b_) - dn(a_)) / 2]
                if R["ok"]:
                    row[13:17] = [R["stats"][4]["p05"], R["stats"][4]["p95"], R["stats"][4]["median"],
                                  R["stats"][4]["mass_below_zero"]]
                ROLL.append(row)
            say(f"   rolling {rate} {spec} done ({time.time() - t_r:.0f}s)")
    write_csv("rolling_beta.csv", ["rate", "spec", "start", "end", "mid", "N", "n1", "n2", "n3", "n4", "beta_123", "beta_124",
                                   "beta_all", "p05_all", "p95_all", "boot_median_all", "mass_below_zero_all",
                                   "gmm_regimes_used", "warning", "mid_datenum"], ROLL)

say(f"\n[time] total {time.time() - T0:.0f}s")
with open(os.path.join(OUT, "printed_results.txt"), "w") as f:
    f.write("\n".join(LOG) + "\n")
