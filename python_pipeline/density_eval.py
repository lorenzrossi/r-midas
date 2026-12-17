#!/usr/bin/env python3
# =============================================================================
# PYTHON PIPELINE - DENSITY-FORECAST EVALUATION
# Port of r_pipeline/midas_codes/density_eval.R.
#
# Every model is a Gaussian linear model on the transformed scale z = g(P)
# selected by VST_MODE (normalised asinh with the origin's window (a, b);
# plain asinh; log; level), so its h-step predictive distribution is
# z ~ N(mu_h, sigma2_h), mu_h = g(median point forecast), sigma2_h the
# horizon-specific error variance (forecasts/<fam>_<cc>_h<h>_sd.csv).  On
# the PRICE scale P(u) = Phi((g(u) - mu_h)/sigma_h), density
# phi(.)/sigma_h * g'(u): the density is mapped exactly.  VST_MODE must be
# the one the forecasts were produced with.
#
# Scores (price scale; "+" = higher is better):
#   logS        log predictive likelihood                                 (+)
#   CRPS        EXACT continuous ranked probability score                 (-)
#               (closed form for level / log, K-point quantile rule else)
#   CRPS_trunc  the same integral truncated to [umin, umax] (threshold-
#               weighted CRPS with indicator weight, Gneiting-Ranjan 2011) (-)
#   ACPS_c      asymmetric continuous probability score, Iacopini,
#               Ravazzolo & Rossini (2023, JBES), eq. (1), truncated to
#               [umin, umax] as in their eq. (2)                         (+)
#   PIT         P(y): mean, sd, KS p-value, 90% central coverage.
# Tests per period (full / pre / crisis / post, >= max(30, 10h) obs) vs the
# AR benchmark ar_dum: DM-HLN (Amisano-Giacomini) and GW (2006) on the score
# differential; NEGATIVE dm = model better (loss = -score); gw_dbar < 0 =
# model better.  REPORT_TWINS=1 adds the daily-only-twin comparisons.
#
# DENSITY_RECAL=1: sigma_h,t is rescaled by c_h,t = sqrt(sum u^2 / sum
# sigma^2) over the last RECAL_WINDOW resolved origins (>= RECAL_MIN), see
# common_utils.recal_sigma; uncorrected scores of the same rows kept as
# *_nocal; median c per (family, h) in recal_factor_<cc>.csv.
#
# OUTPUT (RESULT_SUBDIR, default results/): density_scores_<cc>.csv,
#   crps_summary_<cc>.csv, density_top5_per_country_h_<cc...>.csv,
#   recal_factor_<cc>.csv (DENSITY_RECAL=1), density_tests_vs_twin_<cc>.csv
#   and crps_twin_summary_<cc>.csv (REPORT_TWINS=1).
# Env: ACPS_C, CRPS_K, DENSITY_FAMILIES, COUNTRY_NAME, DENSITY_RECAL,
#      RECAL_WINDOW, RECAL_MIN, RESULT_SUBDIR, REPORT_TWINS.
# =============================================================================

import os
import time
import numpy as np
import pandas as pd
from scipy import stats as st
from scipy.stats import norm

import common_utils as cu

DENSITY_RECAL = int(os.environ.get("DENSITY_RECAL", "0"))
RECAL_WINDOW = int(os.environ.get("RECAL_WINDOW", "365"))
RECAL_MIN = int(os.environ.get("RECAL_MIN", "180"))
REPORT_TWINS = os.environ.get("REPORT_TWINS", "0") == "1"

ACPS_C = [float(v) for v in os.environ.get("ACPS_C", "0.05,0.25,0.5,0.75,0.95").split(",")]
ACPS_C = [c for c in ACPS_C if np.isfinite(c) and 0 < c < 1]
FAMS = [f.strip() for f in os.environ.get("DENSITY_FAMILIES",
                                           "ar,arx,r_midas,r_midas_l7").split(",")]
FAM_LABEL = {"ar": "AR", "arx": "ARX", "r_midas": "R_MIDAS",
             "r_midas_l7": "R_MIDAS_L7"}
BENCH = "ar_dum"



def _pks2(x, tol=1e-6):
    """Kolmogorov limit cdf exactly as R's C_pKS2 (stats/src/ks.c, tol = 1e-6),
    which ks.test uses for the asymptotic one-sample p-value; for x < 1 R's
    truncated series differs from the exact law by up to ~3e-5, so this
    replicates R rather than scipy.stats.kstwobign."""
    if x <= 0:
        return 0.0
    if x < 1:
        k_max = int(np.sqrt(2 - np.log(tol)))
        z = -(np.pi / 2 * np.pi / 4) / (x * x)
        w = np.log(x)
        s = sum(np.exp(k * k * z - w) for k in range(1, k_max, 2))
        return s / (1 / np.sqrt(2 * np.pi))
    z = -2 * x * x
    sgn, k, old, new = -1.0, 1, 0.0, 1.0
    while abs(old - new) > tol:
        old = new
        new += 2 * sgn * np.exp(z * k * k)
        sgn *= -1
        k += 1
    return new

def _fmt_c(c):
    """R's as.character for the ACPS column names (0.05 -> "0.05", 0.5 -> "0.5")."""
    return repr(float(c)).rstrip("0").rstrip(".") if "." in repr(float(c)) else repr(c)


ACPS_NAMES = [f"ACPS_{_fmt_c(c)}" for c in ACPS_C]
SCORE_COLS = ["logS", "CRPS", "CRPS_trunc"] + ACPS_NAMES
LOSS_COLS = ("CRPS", "CRPS_trunc")                  # negatively oriented

PERIODS = {
    "full":   ("1900-01-01", "2100-01-01"),
    "pre":    ("1900-01-01", "2020-12-31"),
    "crisis": ("2021-01-01", "2022-12-31"),
    "post":   ("2023-01-01", "2100-01-01"),
}

# Fixed z-grid; nodes at Phi^-1(c) so the ACPS weight switch sits on a node.
ZGRID = np.unique(np.concatenate([np.round(np.arange(-160, 161) * 0.05, 10),
                                  norm.ppf(ACPS_C)]))
PGRID = norm.cdf(ZGRID)
G = len(ZGRID)


def _g_crps():
    return {"L": lambda P: P ** 2, "R": lambda P: (1 - P) ** 2}


def _g_acps(c):
    def w(P):
        return np.where(P > c, 1 / (1 - c) ** 2, 1 / c ** 2)
    return {"L": lambda P: (c ** 2 - P ** 2) * w(P),
            "R": lambda P: ((1 - c) ** 2 - (1 - P) ** 2) * w(P)}


GFUNS = {"CRPS_trunc": _g_crps()}
for _c, _nm in zip(ACPS_C, ACPS_NAMES):
    GFUNS[_nm] = _g_acps(_c)


def unit_tests():
    old = cu.VST_MODE
    cu.set_vst_mode("level")
    assert abs(cu.crps_quantile(71, 50, 12, 0, 1)[0] - cu.crps_norm(71, 50, 12)) < 1e-3
    cu.set_vst_mode("log")
    assert abs(cu.crps_quantile(95, np.log(60), .35, 0, 1)[0] -
               cu.crps_lnorm(95, np.log(60), .35)) < 1e-3
    cu.set_vst_mode(old)
    print(f"CRPS unit tests passed (K = {cu.CRPS_K}); VST_MODE = {cu.VST_MODE}")
    if DENSITY_RECAL == 1:
        cu.set_vst_mode("level")
        rng = np.random.default_rng(1)
        n = 3000
        od = pd.date_range("2015-01-01", periods=n, freq="D")
        td = od + pd.Timedelta(days=7)
        y = rng.normal(0, 2, n)
        s_, _ = cu.recal_sigma(np.zeros(n), np.ones(n), np.zeros(n), np.ones(n),
                               y, od, td, R=365, Rmin=180)
        assert abs(np.nanmedian(s_) - 2) < 0.1
        # first Rmin + h - 1 = 186 rows NaN, row 187 the first scored one
        assert np.isnan(s_).sum() == 186 and np.isnan(s_[:186]).all() and \
            not np.isnan(s_[186])
        cu.set_vst_mode(old)
        print(f"recal_sigma unit test passed (R = {RECAL_WINDOW}, Rmin = "
              f"{RECAL_MIN}): median rescaled sd {np.nanmedian(s_):.3f} for true 2")


def integrate_scores(mu, sigma, a, b, y, umin, umax):
    """Integral over [umin, umax] of the side-dependent integrand (trapezoid
    on the z-grid, the segment containing y split at y, constant tails added
    analytically) for a block of forecasts."""
    n_ok = len(y)
    U = cu.vst_inv0(mu[:, None] + sigma[:, None] * ZGRID[None, :], a, b)
    U = np.clip(U, umin, umax)
    dU = U[:, 1:] - U[:, :-1]
    z_y = (cu.vst_z(y, a, b) - mu) / sigma
    P_y = norm.cdf(z_y)
    k_y = np.searchsorted(ZGRID, z_y, side="right")     # = R findInterval
    seg = np.arange(1, G)[None, :]
    left_seg = seg < k_y[:, None]
    right_seg = seg > k_y[:, None]
    im = np.where((k_y >= 1) & (k_y <= G - 1))[0]
    Uk = np.full(n_ok, np.nan)
    Uk1 = np.full(n_ok, np.nan)
    Uk[im] = U[im, k_y[im] - 1]
    Uk1[im] = U[im, k_y[im]]
    yc = np.clip(y, umin, umax)
    U1, UG = U[:, 0], U[:, -1]
    lo, hi = k_y == 0, k_y == G
    out = {}
    for s, g in GFUNS.items():
        gL, gR = g["L"](PGRID), g["R"](PGRID)
        trapL = 0.5 * (gL[:-1] + gL[1:])
        trapR = 0.5 * (gR[:-1] + gR[1:])
        val = (dU * left_seg * trapL[None, :]).sum(axis=1) + \
              (dU * right_seg * trapR[None, :]).sum(axis=1)
        gLy, gRy = g["L"](P_y), g["R"](P_y)
        val[im] += (0.5 * (gL[k_y[im] - 1] + gLy[im]) * (yc[im] - Uk[im]) +
                    0.5 * (gRy[im] + gR[k_y[im]]) * (Uk1[im] - yc[im]))
        gL0, gR0 = g["L"](0.0), g["R"](0.0)
        gL1, gR1 = g["L"](1.0), g["R"](1.0)
        val = val + np.where(lo, gL0 * (yc - umin) + gR0 * (U1 - yc), gL0 * (U1 - umin)) \
                  + np.where(hi, gL1 * (yc - UG) + gR1 * (umax - yc), gR1 * (umax - UG))
        out[s] = val
    return out, P_y, z_y


def score_one(mu, sigma, a, b, y, umin, umax, ok):
    tr, pit, z_y = integrate_scores(mu[ok], sigma[ok], a[ok], b[ok], y[ok], umin, umax)
    return {"logS": norm.logpdf(z_y) - np.log(sigma[ok]) + cu.vst_logjac(y[ok], a[ok], b[ok]),
            "trunc": tr,
            "CRPS": cu.crps_exact(y[ok], mu[ok], sigma[ok], a[ok], b[ok]),
            "PIT": pit}


def score_block(point, sigma, a, b, y, umin, umax, od=None, td=None):
    """Per-observation scores of one model: DataFrame (SCORE_COLS, PIT
    [, *_nocal]); point = MEDIAN forecast.  Returns (S, c_median)."""
    n = len(y)
    nocal = ["logS_nocal", "CRPS_nocal", "PIT_nocal"] if DENSITY_RECAL == 1 else []
    S = pd.DataFrame(np.nan, index=range(n), columns=SCORE_COLS + ["PIT"] + nocal)
    point = np.asarray(point, float)
    sigma0 = np.asarray(sigma, float)
    sigma = sigma0
    c_med = None
    if DENSITY_RECAL == 1:
        sigma, cc = cu.recal_sigma(point, sigma0, a, b, y, od, td,
                                   R=RECAL_WINDOW, Rmin=RECAL_MIN)
        c_med = float(np.nanmedian(cc)) if np.isfinite(cc).any() else np.nan
    with np.errstate(invalid="ignore"):
        mu = cu.vst_z(point, a, b)
        ok = (np.isfinite(mu) & np.isfinite(sigma) & (sigma > 0) & np.isfinite(y)
              & np.isfinite(a) & np.isfinite(b))
    if not ok.any():
        return S, c_med
    r = score_one(mu, sigma, a, b, y, umin, umax, ok)
    S.loc[ok, "logS"] = r["logS"]
    for k, v in r["trunc"].items():
        S.loc[ok, k] = v
    S.loc[ok, "CRPS"] = r["CRPS"]
    S.loc[ok, "PIT"] = r["PIT"]
    if DENSITY_RECAL == 1:                       # uncorrected scores, SAME rows
        r0 = score_one(mu, sigma0, a, b, y, umin, umax, ok)
        S.loc[ok, "logS_nocal"] = r0["logS"]
        S.loc[ok, "CRPS_nocal"] = r0["CRPS"]
        S.loc[ok, "PIT_nocal"] = r0["PIT"]
    return S, c_med


def period_rows(S, S_ref, td, h, base, with_pit=True, scores=SCORE_COLS):
    out = []
    for pn, (d0, d1) in PERIODS.items():
        sel = (td >= np.datetime64(d0)) & (td <= np.datetime64(d1))
        ok = sel & np.isfinite(S["logS"].to_numpy()) & np.isfinite(S_ref["logS"].to_numpy())
        n_ok = int(ok.sum())
        if n_ok < 5:
            continue
        n_min = max(30, 10 * h)
        row = dict(base)
        row.update({"period": pn, "n": n_ok})
        if with_pit and "logS_nocal" in S.columns:
            row["logS_nocal_mean"] = S["logS_nocal"].to_numpy()[ok].mean()
            row["CRPS_nocal_mean"] = S["CRPS_nocal"].to_numpy()[ok].mean()
            pit0 = S["PIT_nocal"].to_numpy()[ok]
            row["pit_sd_nocal"] = np.std(pit0, ddof=1)
            row["share_in_90_nocal"] = np.mean((pit0 > 0.05) & (pit0 < 0.95))
        for sc in scores:
            sign_ = 1.0 if sc in LOSS_COLS else -1.0        # loss = -score
            xm = S[sc].to_numpy(float)
            xr = S_ref[sc].to_numpy(float)
            row[f"{sc}_mean"] = xm[ok].mean()
            row[f"{sc}_ref"] = xr[ok].mean()
            row[f"{sc}_diff"] = xm[ok].mean() - xr[ok].mean()
            if n_ok >= n_min:
                dm = cu.dm_hln_loss(sign_ * xm[ok], sign_ * xr[ok], h)
                gw = cu.gw_test_loss(sign_ * xm, sign_ * xr, h, keep=ok)
            else:
                dm = gw = {"stat": np.nan, "pvalue": np.nan, "dbar": np.nan}
            row[f"{sc}_dm_stat"] = dm["stat"]
            row[f"{sc}_dm_pval"] = dm["pvalue"]
            row[f"{sc}_gw_stat"] = gw["stat"]
            row[f"{sc}_gw_pval"] = gw["pvalue"]
            row[f"{sc}_gw_dbar"] = gw["dbar"]
        if with_pit:
            pit = S["PIT"].to_numpy()[ok]
            row["pit_mean"] = pit.mean()
            row["pit_sd"] = np.std(pit, ddof=1)
            try:
                # R ks.test: exact p-value only for n < 100 (no ties),
                # asymptotic Kolmogorov distribution otherwise
                # (1 - pKS2(sqrt(n) D), the Kolmogorov limit law)
                if len(pit) < 100:
                    row["pit_ks_pval"] = st.kstest(pit, "uniform", method="exact").pvalue
                else:
                    D = st.kstest(pit, "uniform").statistic
                    row["pit_ks_pval"] = 1.0 - _pks2(np.sqrt(len(pit)) * D)
            except Exception:
                row["pit_ks_pval"] = np.nan
            row["share_in_90"] = np.mean((pit > 0.05) & (pit < 0.95))
        out.append(row)
    return out


def twin_map(d):
    lf = d["lf_vars"].fillna("").astype(str)
    hf = d["hf_vars"].fillna("").astype(str)
    twins = pd.DataFrame({"hf_vars": hf[lf == ""], "twin_id": d["spec_id"][lf == ""]})
    macro = pd.DataFrame({"spec_id": d["spec_id"][lf != ""], "hf_vars": hf[lf != ""],
                          "lf_vars": lf[lf != ""]})
    return macro.merge(twins, on="hf_vars", how="left")


AR_DESC = {"ar_dum": "AR(1,2,3,7) + calendar dummies [BENCHMARK]",
           "ar_dum_gas": "AR(1,2,3,7) + calendar + gas lag1",
           "ar_dum_brent": "AR(1,2,3,7) + calendar + brent lag1",
           "ar_dum_gas_brent": "AR(1,2,3,7) + calendar + gas lag1 + brent lag1"}


def _aligned(fp, key):
    d = pd.read_csv(fp)
    k = d["origin_date"].astype(str) + " " + d["target_date"].astype(str)
    i = pd.Index(k).get_indexer(key)
    out = d.iloc[np.where(i >= 0, i, 0)].reset_index(drop=True)
    out.loc[i < 0, :] = np.nan
    return out


def run_country(cc):
    print(f"\n=== Density evaluation - {cc.upper()} (VST_MODE = {cu.VST_MODE}) ===")
    ys = []
    for h in cu.HORIZONS:
        fp = os.path.join(cu.FORECAST_DIR, f"ar_{cc}_h{h:02d}.csv")
        if os.path.exists(fp):
            ys.append(pd.read_csv(fp)["y_actual"].to_numpy(float))
    y_all = np.concatenate(ys) if ys else np.array([])
    y_all = y_all[np.isfinite(y_all)]
    if not len(y_all):
        print("  no AR forecasts found - skipped")
        return None
    umin = np.floor(y_all.min()) - 100
    umax = np.ceil(y_all.max()) + 200
    print(f"  ACPS / CRPS_trunc range [{umin:g}, {umax:g}] euros/MWh; c = "
          f"{', '.join(_fmt_c(c) for c in ACPS_C)}")

    rows, twin_rows, c_rows = [], [], []
    n_viol = n_tot = 0
    for h in cu.HORIZONS:
        ar_fp = os.path.join(cu.FORECAST_DIR, f"ar_{cc}_h{h:02d}.csv")
        ar_sd = os.path.join(cu.FORECAST_DIR, f"ar_{cc}_h{h:02d}_sd.csv")
        if not (os.path.exists(ar_fp) and os.path.exists(ar_sd)):
            print(f"  missing AR files for h = {h}")
            continue
        ar = pd.read_csv(ar_fp)
        ar = ar.iloc[np.argsort(pd.to_datetime(ar["origin_date"]).to_numpy(),
                                kind="stable")].reset_index(drop=True)
        key = (ar["origin_date"].astype(str) + " " + ar["target_date"].astype(str)).to_numpy()
        ars = _aligned(ar_sd, key)
        y = ar["y_actual"].to_numpy(float)
        td = pd.to_datetime(ar["target_date"]).to_numpy()
        od = pd.to_datetime(ar["origin_date"]).to_numpy()
        vp = cu.load_vst_params(cu.FORECAST_DIR, cc, ar["origin_date"])
        a, b = vp["a"], vp["b"]
        S_bench, cb = score_block(ar[BENCH], ars[BENCH], a, b, y, umin, umax, od=od, td=td)
        if DENSITY_RECAL == 1:
            print(f"  h={h:02d} benchmark: median c = {cb:.3f}, "
                  f"{int(np.isfinite(S_bench['logS']).sum())} of {len(y)} rows "
                  "scored after the burn-in")
        for fam in FAMS:
            fp = os.path.join(cu.FORECAST_DIR, f"{fam}_{cc}_h{h:02d}.csv")
            sp = os.path.join(cu.FORECAST_DIR, f"{fam}_{cc}_h{h:02d}_sd.csv")
            if not (os.path.exists(fp) and os.path.exists(sp)):
                print(f"  missing {os.path.basename(fp)} / _sd - skipped")
                continue
            fc = _aligned(fp, key)
            fcs = _aligned(sp, key)
            models = [c for c in fc.columns if c not in
                      ("origin_date", "target_date", "y_actual")
                      and not c.endswith("__bc") and c in fcs.columns]
            t_start = time.time()
            S_all, cm = {}, {}
            for m in models:
                S_all[m], cm[m] = score_block(fc[m].to_numpy(float),
                                              fcs[m].to_numpy(float),
                                              a, b, y, umin, umax, od=od, td=td)
            famlab = FAM_LABEL[fam]
            if DENSITY_RECAL == 1:
                c_rows += [{"country": cc, "h": h, "family": famlab, "model": m,
                            "c_median": cm[m] if cm[m] is not None else np.nan}
                           for m in models]
            # the exact CRPS adds the tails: it cannot fall below the
            # truncated one beyond the integration noise
            for m in models:
                d = S_all[m]["CRPS"].to_numpy() - S_all[m]["CRPS_trunc"].to_numpy()
                tol = 2e-3 * S_all[m]["CRPS_trunc"].to_numpy() + 1e-3
                n_tot += int(np.isfinite(d).sum())
                n_viol += int(np.nansum(d < -tol))
            desc = {m: None for m in models}
            dct = None
            dp = os.path.join(cu.FORECAST_DIR, f"{fam}_spec_dictionary_{cc}.csv")
            if os.path.exists(dp):
                dct = pd.read_csv(dp, keep_default_na=False).set_index("spec_id")
                for m in models:
                    if m in dct.index:
                        hf, lf = str(dct.at[m, "hf_vars"]), str(dct.at[m, "lf_vars"])
                        desc[m] = f"HF: {hf or 'none'} + LF: {lf or 'none'}"
            for m in models:
                if m in AR_DESC:
                    desc[m] = AR_DESC[m]
            for m in models:
                base = {"country": cc, "h": h, "family": famlab, "model": m,
                        "variables": desc[m],
                        "hf_vars": dct.at[m, "hf_vars"] if dct is not None and m in dct.index else None,
                        "lf_vars": dct.at[m, "lf_vars"] if dct is not None and m in dct.index else None}
                rows += period_rows(S_all[m], S_bench, td, h, base)
            if REPORT_TWINS and dct is not None:
                tm = twin_map(dct.reset_index())
                tm = tm[tm["spec_id"].isin(models) & tm["twin_id"].isin(models)]
                for r in tm.itertuples():
                    base = {"country": cc, "h": h, "family": famlab, "model": r.spec_id,
                            "twin": r.twin_id, "hf_vars": r.hf_vars, "lf_vars": r.lf_vars}
                    twin_rows += period_rows(S_all[r.spec_id], S_all[r.twin_id], td, h,
                                             base, with_pit=False, scores=["logS", "CRPS"])
            print(f"  h={h:02d} {famlab:<10s} {len(models):3d} models scored in "
                  f"{time.time() - t_start:.0f}s")
    print(f"  exact CRPS < truncated CRPS in {n_viol} of {n_tot} observations (expected 0)")
    df = pd.DataFrame(rows)
    df.columns = [c[:-4] + "_bench" if c.endswith("_ref") else c for c in df.columns]
    df["acps_umin"] = umin
    df["acps_umax"] = umax
    df["vst_mode"] = cu.VST_MODE
    df["density_recal"] = DENSITY_RECAL
    if DENSITY_RECAL == 1:
        df["recal_window"] = RECAL_WINDOW
        df["recal_min"] = RECAL_MIN
        CF = pd.DataFrame(c_rows)
        outf = os.path.join(cu.RESULT_DIR, f"recal_factor_{cc}.csv")
        CF.to_csv(outf, index=False)
        print(f"  wrote {outf}  (rows = {len(CF)})")
        print("\n  median rescaling factor c (over origins, then over the models of "
              "the family; > 1 = model densities too narrow):")
        print(f"    {'family':<10s} " + "   ".join(f"h={h:02d}" for h in cu.HORIZONS))
        for fam in CF["family"].unique():
            v = [np.nanmedian(CF.loc[(CF.family == fam) & (CF.h == h), "c_median"])
                 if ((CF.family == fam) & (CF.h == h)).any() else np.nan
                 for h in cu.HORIZONS]
            print(f"    {fam:<10s} " + "  ".join(f"{x:.3f}" for x in v))
    out = os.path.join(cu.RESULT_DIR, f"density_scores_{cc}.csv")
    df.to_csv(out, index=False)
    print(f"  wrote {out}  (rows = {len(df)})")
    tw = None
    if REPORT_TWINS and twin_rows:
        tw = pd.DataFrame(twin_rows)
        tw.columns = [c[:-4] + "_twin" if c.endswith("_ref") else c for c in tw.columns]
        outt = os.path.join(cu.RESULT_DIR, f"density_tests_vs_twin_{cc}.csv")
        tw.to_csv(outt, index=False)
        print(f"  wrote {outt}  (rows = {len(tw)})")

    # ---- CRPS tables for the paper ----------------------------------------
    cs = df[["country", "h", "period", "family", "model", "variables", "hf_vars",
             "lf_vars", "n", "CRPS_mean", "CRPS_bench", "CRPS_dm_stat", "CRPS_dm_pval",
             "CRPS_gw_stat", "CRPS_gw_pval", "CRPS_gw_dbar", "pit_sd", "share_in_90",
             "pit_ks_pval"]].copy()
    cs.columns = ["country", "h", "period", "family", "model", "variables", "hf_vars",
                  "lf_vars", "n", "crps_mean", "crps_bench", "dm_stat", "dm_pval",
                  "gw_stat", "gw_pval", "gw_dbar", "pit_sd", "share_in_90", "pit_ks_pval"]
    cs["crps_ratio"] = cs["crps_mean"] / cs["crps_bench"]
    cs["crps_skill"] = 1 - cs["crps_ratio"]
    if DENSITY_RECAL == 1:
        cs["crps_nocal_mean"] = df["CRPS_nocal_mean"]
        cs["logS_nocal_mean"] = df["logS_nocal_mean"]
        cs["pit_sd_nocal"] = df["pit_sd_nocal"]
        cs["share_in_90_nocal"] = df["share_in_90_nocal"]
        cs["logS_mean"] = df["logS_mean"]
    if tw is not None:
        tt = tw[["h", "period", "family", "model", "twin", "CRPS_twin", "CRPS_dm_stat",
                 "CRPS_dm_pval", "CRPS_gw_stat", "CRPS_gw_pval", "CRPS_gw_dbar"]].copy()
        tt.columns = ["h", "period", "family", "model", "twin", "crps_twin",
                      "dm_stat_vs_twin", "dm_pval_vs_twin", "gw_stat_vs_twin",
                      "gw_pval_vs_twin", "gw_dbar_vs_twin"]
        cs = cs.merge(tt, on=["h", "period", "family", "model"], how="left")
        cs["crps_ratio_vs_twin"] = cs["crps_mean"] / cs["crps_twin"]
    cs["_p"] = cs["period"].map({k: i for i, k in enumerate(PERIODS)})
    cs = cs.sort_values(["h", "_p", "family", "crps_ratio"], kind="mergesort",
                        na_position="last").drop(columns="_p")
    outc = os.path.join(cu.RESULT_DIR, f"crps_summary_{cc}.csv")
    cs.to_csv(outc, index=False)
    print(f"  wrote {outc}  (rows = {len(cs)})")

    if tw is not None:
        B = cs[cs["model"].str.startswith("spec_") & cs["twin"].notna()]
        indicators = sorted({v for s in B["lf_vars"] for v in str(s).split("|") if v})

        def summ(g):
            def sh(x):
                return float(np.mean(x)) if len(x) else np.nan
            r = g["crps_ratio_vs_twin"]
            return {"n_specs": len(g),
                    "median_crps_ratio_vs_twin": r.median(),
                    "share_beat_twin": sh((r < 1)[r.notna()]),
                    "share_dm_sig_better": sh(((g.dm_pval_vs_twin < .05) & (g.dm_stat_vs_twin < 0))[g.dm_pval_vs_twin.notna()]),
                    "share_gw_sig_better": sh(((g.gw_pval_vs_twin < .05) & (g.gw_dbar_vs_twin < 0))[g.gw_pval_vs_twin.notna()]),
                    "share_dm_sig_worse": sh(((g.dm_pval_vs_twin < .05) & (g.dm_stat_vs_twin > 0))[g.dm_pval_vs_twin.notna()]),
                    "share_gw_sig_worse": sh(((g.gw_pval_vs_twin < .05) & (g.gw_dbar_vs_twin > 0))[g.gw_pval_vs_twin.notna()])}
        out_rows = []
        for (cc_, h, pn, fam), g in B.groupby(["country", "h", "period", "family"], sort=False):
            k = {"country": cc_, "h": h, "period": pn, "family": fam}
            out_rows.append({**k, "indicator": "all", **summ(g)})
            for v in indicators:
                gi = g[g["lf_vars"].astype(str).str.split("|").apply(lambda s: v in s)]
                if len(gi):
                    out_rows.append({**k, "indicator": v, **summ(gi)})
        TS = pd.DataFrame(out_rows)
        outs = os.path.join(cu.RESULT_DIR, f"crps_twin_summary_{cc}.csv")
        TS.to_csv(outs, index=False)
        print(f"  wrote {outs}  (rows = {len(TS)})")

    print("\n  full-sample digest (best logS per family; logS diff vs ar_dum, DM p, "
          "exact CRPS ratio, 90% coverage):")
    full = df[df["period"] == "full"]
    for h in cu.HORIZONS:
        for fam in full["family"].unique():
            g = full[(full.h == h) & (full.family == fam) & np.isfinite(full.logS_mean)]
            if not len(g):
                continue
            g = g.sort_values("logS_mean", ascending=False, kind="mergesort").iloc[0]
            print(f"    h={h:02d} {fam:<10s} {g.model:<18s} logS {g.logS_diff:+.4f} "
                  f"(p={g.logS_dm_pval:.3f})  CRPS {g.CRPS_mean:.2f} ratio "
                  f"{g.CRPS_mean / g.CRPS_bench:.3f}  cov90 {g.share_in_90:.2f}")
    if DENSITY_RECAL == 1:
        print("\n  benchmark ar_dum, full sample, rescaled vs uncorrected on the SAME "
              "days (logS | CRPS | cov90 | PIT sd):")
        for h in cu.HORIZONS:
            g = full[(full.h == h) & (full.model == BENCH)]
            if not len(g):
                continue
            g = g.iloc[0]
            print(f"    h={h:02d}  rescaled {g.logS_mean:.4f} | {g.CRPS_mean:.3f} | "
                  f"{g.share_in_90:.3f} | {g.pit_sd:.4f}    uncorrected "
                  f"{g.logS_nocal_mean:.4f} | {g.CRPS_nocal_mean:.3f} | "
                  f"{g.share_in_90_nocal:.3f} | {g.pit_sd_nocal:.4f}")
    return df


def main():
    unit_tests()
    dfs = [d for d in (run_country(cc) for cc in cu.eval_countries()) if d is not None]
    if dfs:
        all_df = pd.concat(dfs, ignore_index=True)
        full = all_df[(all_df.period == "full") & np.isfinite(all_df.logS_mean)]
        best = (full.sort_values("logS_mean", ascending=False, kind="mergesort")
                .groupby(["country", "h"], sort=True).head(5)
                .sort_values(["h", "country"], kind="mergesort"))
        bp = os.path.join(cu.RESULT_DIR, "density_top5_per_country_h_"
                          f"{'_'.join(cu.eval_countries())}.csv")
        best.to_csv(bp, index=False)
        print(f"\nwrote {bp}  (rows = {len(best)})")
    print("\nDensity evaluation done.")


if __name__ == "__main__":
    main()
