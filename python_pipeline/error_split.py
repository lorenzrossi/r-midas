#!/usr/bin/env python3
# =============================================================================
# PYTHON PIPELINE - BIAS-VARIANCE SPLIT OF THE FORECAST ERRORS
# Port of r_pipeline/midas_codes/error_split.R (error_split_step1.md,
# fixes_tests_and_hamilton.md Part A).
#
# Post-processing only: nothing is re-estimated.  For every country, horizon
# and sub-period the exact identities
#   point    MSE = bias^2 + var            (divisor T; EUR and transformed scale)
#   density  mean logS_m - mean logS_b = sharpness + location + dispersion
#            sharpness  = -(mean log s_m - mean log s_b)
#            location   = -1/2 (mean(z_m)^2 - mean(z_b)^2)
#            dispersion = -1/2 (var(z_m)  - var(z_b)),   z = u / s
#            (Gaussian on the transformed scale; the Jacobian log g'(P) is
#            common to every model at a given outcome and cancels)
# with s = the RESCALED predictive sd (recal_sigma, R = 365, Rmin = 180;
# main) and the nominal sd (appendix).
#
# Models (per country and h): benchmark ar_dum, ar_dum_gas, the best and the
# median ARX / R_MIDAS / R_MIDAS_L7 specification (total-sample RMSE ratio in
# results/tests_vs_benchmark_<cc>.csv among the specs with a monthly
# indicator).  SPLIT_COMB=1 adds the equal-weight R_MIDAS_L7 combination.
#
# Tests.  The squared and standardised errors and the differences of two
# models' errors are far more persistent than the MA(h-1) loss differentials
# for which the DM truncation h-1 is designed, so the split terms use
# fixed-b inference with the equal-weighted cosine (EWC) long-run variance
# of Lazarus, Lewis, Stock & Watson (2018, JBES): nu = floor(0.4 T^(2/3))
# cosine projections, t ~ t(nu) (EWC_NU > 0 fixes nu, e.g. 12; Mueller 2014).
#   bias       EWC t of mean(e_m) = 0
#   bias_diff  EWC t of mean(e_m - e_b) = 0
#   bias2      intersection-union test (Berger 1982) of H0: mu_m^2 = mu_b^2:
#              reject only if the EWC tests on e_m - e_b AND e_m + e_b both
#              reject; p = max(p_diff, p_sum); direction sign(mean e_m^2 - ...)
#   var_diff   EWC t of mean((e_m - mean e_m)^2 - (e_b - mean e_b)^2) = 0
#   loc        IUT on the squared means of z_m, z_b; EWC t of mean(z_m - z_b)
#   disp       EWC t of mean((z_m - mean z_m)^2 - (z_b - mean z_b)^2) = 0
#   sharp      DM-variance t (truncation h-1) of mean(log s_b - log s_m):
#              INDICATIVE ONLY (the rescaled sd are 365-day moving quantities)
#   dlogS      DM as in density_eval (same test as the rest of the paper)
# The previous DM versions are kept in the *_dm columns.
#
# Checks (split_check_<cc>.txt): bias^2 + var = MSE; the three density parts
# add up to dlogS, which equals logS_diff (results_recal/density_scores_<cc>)
# for the same (h, period, model).
#
# Inputs: SPLIT_RUNS = "de=estimation_v4_crps@normalized,it=estimation_v4_it_log@log"
#         (run folders relative to SPLIT_BASE, default r_pipeline/midas_codes;
#         each holds forecasts/, results/, results_recal/)
# Output: SPLIT_OUT (default python_pipeline/results_split): split_point_<cc>.csv,
#         split_density_<cc>.csv, split_rolling_<cc>_h28.csv, split_models_<cc>.csv,
#         split_check_<cc>.txt and the figures (PNG + PDF; PDF copied to
#         SPLIT_IMG_DIR when that folder exists, "" disables).
# Env: RECAL_WINDOW (365), RECAL_MIN (180), SPLIT_CC ("de,it"), EWC_NU (0).
# =============================================================================

import os
import json
import numpy as np
import pandas as pd
from scipy import stats as st
from scipy.stats import norm
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import common_utils as cu

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.environ.get("SPLIT_BASE", os.path.normpath(
    os.path.join(HERE, "..", "r_pipeline", "midas_codes")))
RUNS = {}
for part in os.environ.get("SPLIT_RUNS", "de=estimation_v4_crps@normalized,"
                           "it=estimation_v4_it_log@log").split(","):
    cc_, rest = part.split("=")
    d_, m_ = rest.split("@")
    RUNS[cc_.strip()] = {"dir": os.path.join(BASE, d_.strip()), "mode": m_.strip()}
CCS = [c.strip() for c in os.environ.get("SPLIT_CC", "de,it").split(",")]
RECAL_WINDOW = int(os.environ.get("RECAL_WINDOW", "365"))
RECAL_MIN = int(os.environ.get("RECAL_MIN", "180"))
OUT = os.environ.get("SPLIT_OUT", os.path.join(HERE, "results_split"))
os.makedirs(OUT, exist_ok=True)
PAPER_IMG = os.environ.get("SPLIT_IMG_DIR", os.path.normpath(
    os.path.join(HERE, "..", "..", "img")))
PERIODS = {"full": ("1900-01-01", "2100-01-01"), "pre": ("1900-01-01", "2020-12-31"),
           "crisis": ("2021-01-01", "2022-12-31"), "post": ("2023-01-01", "2100-01-01")}
FAMS = {"ARX": "arx", "R_MIDAS": "r_midas", "R_MIDAS_L7": "r_midas_l7"}
BENCH = "ar_dum"
EWC_NU = int(os.environ.get("EWC_NU", "0"))


# ---- tests -----------------------------------------------------------------
def hac_t(x, h):
    """HAC t-test of E[x] = 0: the pipeline's HLN-corrected DM with the
    second loss series set to zero (rectangular kernel, truncation h-1)."""
    x = np.asarray(x, float)
    r = cu.dm_hln_loss(x, 0 * x, h)
    return {"t": r["stat"], "p": r["pvalue"]}


def ewc_t(x):
    """EWC (Lazarus, Lewis, Stock & Watson 2018): long-run variance from
    nu = floor(0.4 T^(2/3)) cosine projections of the demeaned series;
    t = sqrt(T) mean(x) / sqrt(omega) ~ t(nu)."""
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    T = len(x)
    nu = EWC_NU if EWC_NU > 0 else max(1, int(np.floor(0.4 * T ** (2 / 3))))
    if T < 10:
        return {"t": np.nan, "p": np.nan, "nu": nu}
    xc = x - x.mean()
    tt = (np.arange(1, T + 1) - 0.5) / T
    j = np.arange(1, nu + 1)
    lam = np.sqrt(2 / T) * (np.cos(np.pi * j[:, None] * tt[None, :]) @ xc)
    omega = np.mean(lam ** 2)
    if not np.isfinite(omega) or omega <= 0:
        return {"t": np.nan, "p": np.nan, "nu": nu}
    t = np.sqrt(T) * x.mean() / np.sqrt(omega)
    return {"t": t, "p": 2 * st.t.sf(abs(t), df=nu), "nu": nu}


def iut_sq(xm, xb):
    """IUT of H0: mean(xm)^2 = mean(xb)^2 (Berger 1982): both EWC tests reject."""
    d, s_ = ewc_t(xm - xb), ewc_t(xm + xb)
    return {"p": max(d["p"], s_["p"]), "t_diff": d["t"], "t_sum": s_["t"],
            "dir": np.sign(np.mean(xm) ** 2 - np.mean(xb) ** 2)}


def split_mse(e):
    b = e.mean()
    return {"mse": np.mean(e ** 2), "bias": b, "bias2": b ** 2, "var": np.mean((e - b) ** 2)}


def vz(z):
    return np.mean((z - z.mean()) ** 2)


def split_logS(u_m, s_m, u_b, s_b):
    zm, zb = u_m / s_m, u_b / s_b
    return {"sharpness": -(np.mean(np.log(s_m)) - np.mean(np.log(s_b))),
            "location": -0.5 * (zm.mean() ** 2 - zb.mean() ** 2),
            "dispersion": -0.5 * (vz(zm) - vz(zb)),
            "mean_z_m": zm.mean(), "var_z_m": vz(zm), "mean_log_s_m": np.mean(np.log(s_m)),
            "mean_z_b": zb.mean(), "var_z_b": vz(zb), "mean_log_s_b": np.mean(np.log(s_b))}


def roll_stats(x, width=365):
    """Rolling mean / sd (divisor n) over the last `width` rows."""
    x = np.asarray(x, float)
    n = len(x)
    ok = np.isfinite(x)
    x0 = np.where(ok, x, 0.0)
    cs = np.concatenate([[0], np.cumsum(x0)])
    cs2 = np.concatenate([[0], np.cumsum(x0 ** 2)])
    cn = np.concatenate([[0], np.cumsum(ok)])
    i = np.arange(1, n + 1)
    i0 = np.maximum(0, i - width)
    cnt = cn[i] - cn[i0]
    with np.errstate(divide="ignore", invalid="ignore"):
        m = (cs[i] - cs[i0]) / cnt
        v = (cs2[i] - cs2[i0]) / cnt - m ** 2
    sd = np.sqrt(np.maximum(v, 0))
    bad = (i < width) | (cnt < width / 2)
    m[bad] = np.nan
    sd[bad] = np.nan
    return m, sd


def read_al(fp, key):
    if not os.path.exists(fp):
        return None
    d = pd.read_csv(fp)
    k = d["origin_date"].astype(str) + " " + d["target_date"].astype(str)
    i = pd.Index(k).get_indexer(key)
    out = d.iloc[np.where(i >= 0, i, 0)].reset_index(drop=True)
    out.loc[i < 0, :] = np.nan
    return out


# ---- model selection: best and median spec per family ------------------------
def select_models(cc, d):
    t = pd.read_csv(os.path.join(d, "results", f"tests_vs_benchmark_{cc}.csv"),
                    keep_default_na=False, na_values=["NA", ""])
    t["lf_vars"] = t["lf_vars"].fillna("").astype(str)
    sel = []
    for h in cu.HORIZONS:
        for fam in FAMS:
            g = t[(t.h == h) & (t.period == "full") & (t.family == fam) &
                  (t.lf_vars != "") & np.isfinite(t.rmse_ratio.astype(float))]
            g = g.sort_values("rmse_ratio", kind="mergesort")
            im = int(np.ceil(len(g) / 2)) - 1
            for role, i in (("best", 0), ("median", im)):
                sel.append({"h": h, "family": fam, "role": role, "model": g.model.iloc[i],
                            "rmse_ratio": g.rmse_ratio.iloc[i], "lf_vars": g.lf_vars.iloc[i],
                            "hf_vars": g.hf_vars.iloc[i]})
    return pd.DataFrame(sel)


def _rnum(x):
    """write.csv-like float formatting is left to pandas (15 sig. digits)."""
    return x


def run_country(cc):
    r = RUNS[cc]
    d = r["dir"]
    cu.set_vst_mode(r["mode"])
    print(f"\n=== Error split - {cc.upper()} ({os.path.basename(d)}, VST_MODE = {cu.VST_MODE}) ===")
    fd = os.path.join(d, "forecasts")
    SEL = select_models(cc, d)
    SEL.to_csv(os.path.join(OUT, f"split_models_{cc}.csv"), index=False)
    sj = os.path.expanduser("~/an/sel.json")
    if os.path.exists(sj):
        S = json.load(open(sj)).get(cc, {})
        keys = {"NM": "ARX", "RM": "R_MIDAS", "L7": "R_MIDAS_L7"}
        mism = 0
        for h in cu.HORIZONS:
            for kk, fam in keys.items():
                ours = SEL.loc[(SEL.h == h) & (SEL.family == fam) & (SEL.role == "best"), "model"].iloc[0]
                try:
                    theirs = S[str(h)][kk][1]
                except Exception:
                    theirs = None
                if ours != theirs:
                    mism += 1
                    print(f"  best {fam} h={h}: here {ours}, sel.json {theirs}")
        print(f"  best specs vs ~/an/sel.json: {mism} mismatches")
    dens_fp = os.path.join(d, "results_recal", f"density_scores_{cc}.csv")
    DENS = pd.read_csv(dens_fp) if os.path.exists(dens_fp) else None
    chk, P_rows, D_rows, ROLL = [], [], [], {}

    for h in cu.HORIZONS:
        ar = pd.read_csv(os.path.join(fd, f"ar_{cc}_h{h:02d}.csv"))
        ar = ar.iloc[np.argsort(pd.to_datetime(ar["origin_date"]).to_numpy(),
                                kind="stable")].reset_index(drop=True)
        key = (ar["origin_date"].astype(str) + " " + ar["target_date"].astype(str)).to_numpy()
        ars = read_al(os.path.join(fd, f"ar_{cc}_h{h:02d}_sd.csv"), key)
        vp = cu.load_vst_params(fd, cc, ar["origin_date"])
        a, b = vp["a"], vp["b"]
        y = ar["y_actual"].to_numpy(float)
        td = pd.to_datetime(ar["target_date"]).to_numpy()
        od = pd.to_datetime(ar["origin_date"]).to_numpy()
        M = {"AR benchmark": {"fam": "AR", "id": BENCH, "point": ar[BENCH].to_numpy(float),
                              "sd": ars[BENCH].to_numpy(float)},
             "AR + gas": {"fam": "AR", "id": "ar_dum_gas", "point": ar["ar_dum_gas"].to_numpy(float),
                          "sd": ars["ar_dum_gas"].to_numpy(float)}}
        for fam, pre in FAMS.items():
            fc = read_al(os.path.join(fd, f"{pre}_{cc}_h{h:02d}.csv"), key)
            fs = read_al(os.path.join(fd, f"{pre}_{cc}_h{h:02d}_sd.csv"), key)
            for role in ("best", "median"):
                sid = SEL.loc[(SEL.h == h) & (SEL.family == fam) & (SEL.role == role), "model"].iloc[0]
                M[f"{role} {fam}"] = {"fam": fam, "id": sid, "point": fc[sid].to_numpy(float),
                                      "sd": fs[sid].to_numpy(float)}
        if os.environ.get("SPLIT_COMB", "0") == "1":
            cb = read_al(os.path.join(fd, f"comb_r_midas_l7_{cc}_h{h:02d}.csv"), key)
            if cb is not None:
                M["comb_eq R_MIDAS_L7"] = {"fam": "COMB_R_MIDAS_L7", "id": "comb_eq",
                                           "point": cb["comb_eq"].to_numpy(float), "sd": None}
        # ---- errors and standardised errors -------------------------------
        jac = cu.vst_logjac(y, a, b)
        for nm, m in M.items():
            m["e"] = y - m["point"]                          # EUR, actual minus forecast
            with np.errstate(invalid="ignore"):
                m["u"] = cu.vst_z(y, a, b) - cu.vst_z(m["point"], a, b)
            if m["sd"] is not None:
                s_r, _ = cu.recal_sigma(m["point"], m["sd"], a, b, y, od, td,
                                        R=RECAL_WINDOW, Rmin=RECAL_MIN)
                m["s_recal"], m["s_nom"] = s_r, m["sd"]
                with np.errstate(invalid="ignore", divide="ignore"):
                    m["logS"] = norm.logpdf(m["u"] / s_r) - np.log(s_r) + jac
                    m["logS_nom"] = norm.logpdf(m["u"] / m["s_nom"]) - np.log(m["s_nom"]) + jac
        B = M["AR benchmark"]
        for pn, (d0, d1) in PERIODS.items():
            sel = (td >= np.datetime64(d0)) & (td <= np.datetime64(d1))
            for nm, m in M.items():
                base = {"country": cc, "h": h, "period": pn, "model": nm,
                        "family": m["fam"], "spec": m["id"]}
                for sc in ("eur", "tr"):
                    em = m["e"] if sc == "eur" else m["u"]
                    eb = B["e"] if sc == "eur" else B["u"]
                    ok = sel & np.isfinite(em) & np.isfinite(eb)
                    if ok.sum() < max(30, 10 * h):
                        continue
                    sm, sb = split_mse(em[ok]), split_mse(eb[ok])
                    chk.append(abs(sm["bias2"] + sm["var"] - sm["mse"]))
                    dvar = (em[ok] - sm["bias"]) ** 2 - (eb[ok] - sb["bias"]) ** 2
                    tb, tbd, tv = ewc_t(em[ok]), ewc_t(em[ok] - eb[ok]), ewc_t(dvar)
                    iu = iut_sq(em[ok], eb[ok])
                    tbd_dm, tv_dm = hac_t(em[ok] - eb[ok], h), hac_t(dvar, h)
                    P_rows.append({**base, "scale": sc, "n": int(ok.sum()),
                        "mse": sm["mse"], "bias": sm["bias"], "bias2": sm["bias2"], "var": sm["var"],
                        "mse_bench": sb["mse"], "bias_bench": sb["bias"], "bias2_bench": sb["bias2"],
                        "var_bench": sb["var"], "mse_ratio": sm["mse"] / sb["mse"],
                        "rmse_ratio": np.sqrt(sm["mse"] / sb["mse"]),
                        "bias2_share": sm["bias2"] / sb["mse"], "var_share": sm["var"] / sb["mse"],
                        "d_mse": sm["mse"] - sb["mse"], "d_bias2": sm["bias2"] - sb["bias2"],
                        "d_var": sm["var"] - sb["var"],
                        "bias_t": tb["t"], "bias_p": tb["p"], "bias_diff_t": tbd["t"],
                        "bias_diff_p": tbd["p"], "var_diff_t": tv["t"], "var_diff_p": tv["p"],
                        "bias2_iut_p": iu["p"], "bias2_t_sum": iu["t_sum"], "bias2_dir": iu["dir"],
                        "ewc_nu": tv["nu"], "bias_diff_p_dm": tbd_dm["p"], "var_diff_p_dm": tv_dm["p"]})
                # ---- density split (rescaled and nominal sd), same rows ------
                if m["sd"] is not None and nm != "AR benchmark":
                    with np.errstate(invalid="ignore"):
                        ok = (sel & np.isfinite(m["u"]) & np.isfinite(B["u"]) &
                              np.isfinite(m["s_recal"]) & np.isfinite(B["s_recal"]) &
                              (m["s_recal"] > 0) & (B["s_recal"] > 0))
                    if ok.sum() < max(30, 10 * h):
                        continue
                    for ver in ("recal", "nominal"):
                        sm_ = m["s_recal"] if ver == "recal" else m["s_nom"]
                        sb_ = B["s_recal"] if ver == "recal" else B["s_nom"]
                        ls_m = m["logS"] if ver == "recal" else m["logS_nom"]
                        ls_b = B["logS"] if ver == "recal" else B["logS_nom"]
                        sp = split_logS(m["u"][ok], sm_[ok], B["u"][ok], sb_[ok])
                        dls = ls_m[ok].mean() - ls_b[ok].mean()
                        zm, zb = m["u"][ok] / sm_[ok], B["u"][ok] / sb_[ok]
                        ts = hac_t(np.log(sb_[ok]) - np.log(sm_[ok]), h)
                        tl, il = ewc_t(zm - zb), iut_sq(zm, zb)
                        dd = (zm - zm.mean()) ** 2 - (zb - zb.mean()) ** 2
                        tdp = ewc_t(dd)
                        tl_dm, tdp_dm = hac_t(zm - zb, h), hac_t(dd, h)
                        tls = hac_t(ls_m[ok] - ls_b[ok], h)          # = logS_dm
                        ref = np.nan
                        if DENS is not None:
                            dr = DENS[(DENS.h == h) & (DENS.period == pn) &
                                      (DENS.model == m["id"]) & (DENS.family == m["fam"])]
                            db = DENS[(DENS.h == h) & (DENS.period == pn) &
                                      (DENS.model == BENCH) & (DENS.family == "AR")]
                            if len(dr) == 1 and len(db) == 1:
                                ref = (dr.logS_diff.iloc[0] if ver == "recal" else
                                       dr.logS_nocal_mean.iloc[0] - db.logS_nocal_mean.iloc[0])
                        D_rows.append({**base, "sd": ver, "n": int(ok.sum()),
                            "first_date": str(pd.Timestamp(td[ok].min()).date()),
                            "logS": ls_m[ok].mean(), "logS_bench": ls_b[ok].mean(), "d_logS": dls,
                            "sharpness": sp["sharpness"], "location": sp["location"],
                            "dispersion": sp["dispersion"],
                            "sum_parts": sp["sharpness"] + sp["location"] + sp["dispersion"],
                            "d_logS_pipeline": ref,
                            "mean_z": sp["mean_z_m"], "var_z": sp["var_z_m"],
                            "mean_log_sd": sp["mean_log_s_m"], "mean_z_bench": sp["mean_z_b"],
                            "var_z_bench": sp["var_z_b"], "mean_log_sd_bench": sp["mean_log_s_b"],
                            "dlogS_t": tls["t"], "dlogS_p": tls["p"],
                            "sharp_t": ts["t"], "sharp_p": ts["p"], "loc_t": tl["t"], "loc_p": tl["p"],
                            "disp_t": tdp["t"], "disp_p": tdp["p"],
                            "loc_iut_p": il["p"], "loc_t_sum": il["t_sum"], "loc_dir": il["dir"],
                            "ewc_nu": tdp["nu"], "loc_p_dm": tl_dm["p"], "disp_p_dm": tdp_dm["p"]})
        # ---- rolling split at h = 28 (ordered by target date) ---------------
        if h == max(cu.HORIZONS):
            o = np.argsort(td, kind="stable")
            for nm, m in M.items():
                re_m, re_s = roll_stats(m["e"][o])
                ru_m, ru_s = roll_stats(m["u"][o])
                df = pd.DataFrame({"country": cc, "h": h, "model": nm,
                                   "target_date": pd.to_datetime(td[o]).strftime("%Y-%m-%d"),
                                   "bias_eur": re_m, "sd_eur": re_s, "bias_tr": ru_m, "sd_tr": ru_s})
                if m["sd"] is not None:
                    with np.errstate(invalid="ignore", divide="ignore"):
                        z = (m["u"] / m["s_recal"])[o]
                        rl, _ = roll_stats(np.log(m["s_recal"])[o])
                    rz_m, rz_s = roll_stats(z)
                    df["mean_log_sd"], df["mean_z"], df["var_z"] = rl, rz_m, rz_s ** 2
                else:
                    df["mean_log_sd"] = df["mean_z"] = df["var_z"] = np.nan
                ROLL[nm] = df
        print(f"  h={h:02d}: {len(M)} models, point rows {int(np.isfinite(B['e']).sum())}, "
              f"density rows {int(np.isfinite(B['s_recal']).sum())}")
    Pd, Dd = pd.DataFrame(P_rows), pd.DataFrame(D_rows)
    Pd.to_csv(os.path.join(OUT, f"split_point_{cc}.csv"), index=False)
    Dd.to_csv(os.path.join(OUT, f"split_density_{cc}.csv"), index=False)
    RL = pd.concat(ROLL.values(), ignore_index=True)
    RL.to_csv(os.path.join(OUT, f"split_rolling_{cc}_h28.csv"), index=False)

    # ---- checks ---------------------------------------------------------------
    Dd["gap_parts"] = Dd["sum_parts"] - Dd["d_logS"]
    Dd["gap_pipe"] = Dd["d_logS"] - Dd["d_logS_pipeline"]
    gr, gn = Dd.loc[Dd.sd == "recal", "gap_pipe"], Dd.loc[Dd.sd == "nominal", "gap_pipe"]
    lines = [f"{cc}: max |bias^2 + var - MSE| = {max(chk):.2e}",
             f"{cc}: max |sharpness + location + dispersion - dlogS| = {Dd.gap_parts.abs().max():.2e}",
             f"{cc}: max |dlogS - density_eval (results_recal)| = {gr.abs().max():.2e} over "
             f"{int(np.isfinite(gr).sum())} rows (rescaled), {gn.abs().max():.2e} (nominal, *_nocal)",
             f"{cc}: density sample starts {Dd.loc[Dd.h == 1, 'first_date'].min()} (h=1) .. "
             f"{Dd.loc[Dd.h == 28, 'first_date'].min()} (h=28); point sample starts "
             f"{RL.target_date.min()}"]
    pp = Pd[(Pd.period == "full") & (Pd.scale == "eur") & (Pd.model != "AR benchmark")]

    def agree(x, y_):
        ok = x.notna() & y_.notna()
        return 100 * np.mean((x[ok] < 0.05) == (y_[ok] < 0.05))
    lines.append(f"{cc}: same 5% decision, DM vs EWC (variance) "
                 f"{agree(pp.var_diff_p_dm, pp.var_diff_p):.0f}%; equal means vs IUT (bias^2) "
                 f"{agree(pp.bias_diff_p_dm, pp.bias2_iut_p):.0f}%")
    with open(os.path.join(OUT, f"split_check_{cc}.txt"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print("  " + "\n  ".join(lines))

    print("\n  point split, full sample, EUR (model: RMSE ratio | bias^2 and var as shares of "
          "the benchmark MSE | p of the variance difference (EWC), p of bias^2 (IUT)):")
    for h in (7, 28):
        for nm in Pd.model.unique():
            g = Pd[(Pd.h == h) & (Pd.period == "full") & (Pd.scale == "eur") & (Pd.model == nm)]
            if len(g):
                g = g.iloc[0]
                print(f"    h={h:02d} {nm:<22s} {g.rmse_ratio:.3f} | {g.bias2_share:.3f} + "
                      f"{g.var_share:.3f} | p_var {g.var_diff_p:.3f}  p_bias2 {g.bias2_iut_p:.3f}  "
                      f"(bias {g.bias:+.2f}, p {g.bias_p:.3f})")
    print("\n  density split, full sample, rescaled sd (dlogS = sharpness + location + "
          "dispersion; var z, cov):")
    for h in (7, 28):
        for nm in Dd.model.unique():
            g = Dd[(Dd.h == h) & (Dd.period == "full") & (Dd.sd == "recal") & (Dd.model == nm)]
            if len(g):
                g = g.iloc[0]
                print(f"    h={h:02d} {nm:<22s} {g.d_logS:+.4f} = {g.sharpness:+.4f} "
                      f"{g.location:+.4f} {g.dispersion:+.4f}   var z {g.var_z:.3f} "
                      f"(bench {g.var_z_bench:.3f})")
    plots(cc, Pd, Dd, RL)


# ---- plots -----------------------------------------------------------------------
SHOW = ["AR benchmark", "AR + gas", "best ARX", "best R_MIDAS", "best R_MIDAS_L7"]
SHORT = dict(zip(SHOW, ["AR(7)", "AR + gas", "ARX", "R-MIDAS", "R-MIDAS-L7"]))
COLS = dict(zip(SHOW, ["black", "grey", "#1b9e77", "#d95f02", "#7570b3"]))


def fig(name, w, h, code):
    """Every figure as PNG and PDF in OUT; the PDF also into the paper's img/."""
    f = plt.figure(figsize=(w, h))
    code(f)
    f.tight_layout()
    f.savefig(os.path.join(OUT, name + ".png"), dpi=130)
    f.savefig(os.path.join(OUT, name + ".pdf"))
    plt.close(f)
    if PAPER_IMG and os.path.isdir(PAPER_IMG):
        import shutil
        shutil.copyfile(os.path.join(OUT, name + ".pdf"), os.path.join(PAPER_IMG, name + ".pdf"))


def grouped(ax, mat, comps, sh, colv, ylab, title, ref, legend_lab):
    """mat: rows = components, columns = model x period (period fastest);
    stacked bars, negative parts below zero."""
    mat = np.nan_to_num(mat)
    pos, neg = np.maximum(mat, 0), np.minimum(mat, 0)
    nper = len(PERIODS)
    x, xt = [], []
    pos_x = 0.0
    for i in range(len(sh)):
        pos_x += 0.8
        for j in range(nper):
            x.append(pos_x + 0.5)
            pos_x += 1.15
    x = np.array(x)
    bot_p = np.zeros(mat.shape[1])
    bot_n = np.zeros(mat.shape[1])
    for k in range(mat.shape[0]):
        ax.bar(x, pos[k], bottom=bot_p, width=1, color=colv[k], label=legend_lab[k],
               edgecolor="black", lw=0.3)
        ax.bar(x, neg[k], bottom=bot_n, width=1, color=colv[k], edgecolor="black", lw=0.3)
        bot_p += pos[k]
        bot_n += neg[k]
    yl = [min(bot_n.min(), 0, ref), max(bot_p.max(), 0, ref)]
    yl[1] += 0.30 * (yl[1] - yl[0])
    ax.set_ylim(yl)
    ax.axhline(ref, ls="--", color="grey", lw=0.8)
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels(list(PERIODS) * len(sh), rotation=90, fontsize=7)
    for i in range(len(sh)):
        ax.text(x[i * nper:(i + 1) * nper].mean(), yl[1] - 0.14 * (yl[1] - yl[0]),
                SHORT[sh[i]], ha="center", fontsize=7, fontweight="bold")
    ax.set_ylabel(ylab)
    ax.set_title(title, fontsize=9)
    ax.legend(loc="upper center", ncol=len(legend_lab), frameon=False, fontsize=7)


def _mat(g, sh, col):
    piv = g.pivot_table(index="model", columns="period", values=col, aggfunc="mean")
    piv = piv.reindex(index=sh, columns=list(PERIODS))
    return piv.to_numpy().ravel()            # model-major, period fastest


def plots(cc, Pd, Dd, RL):
    CN = "Germany" if cc == "de" else "Italy"

    def bars(f, ver):
        for r, h in enumerate((7, 28)):
            g = Pd[(Pd.h == h) & (Pd.scale == "eur") & Pd.model.isin(SHOW)]
            mat = np.vstack([_mat(g, SHOW, "bias2_share"), _mat(g, SHOW, "var_share")])
            ax = f.add_subplot(2, 2, 2 * r + 1)
            grouped(ax, mat, None, SHOW, ["#fc8d62", "#8da0cb"], "share of the benchmark MSE",
                    f"{CN}, h = {h}: MSE = squared bias + variance (EUR), benchmark MSE = 1",
                    1, ["squared bias", "variance"])
            d = Dd[(Dd.h == h) & (Dd.sd == ver) & Dd.model.isin(SHOW)]
            sh = [s for s in SHOW if s in set(d.model)]
            mat2 = np.vstack([_mat(d, sh, c) for c in ("sharpness", "location", "dispersion")])
            ax = f.add_subplot(2, 2, 2 * r + 2)
            grouped(ax, mat2, None, sh, ["#66c2a5", "#fc8d62", "#8da0cb"],
                    "log-score difference vs benchmark",
                    f"{CN}, h = {h}: log-score gain = sharpness + location + dispersion "
                    f"({'rescaled' if ver == 'recal' else 'nominal'} sd)", 0,
                    ["sharpness", "location", "dispersion"])
    for ver in ("recal", "nominal"):
        fig(f"split_bars{'' if ver == 'recal' else '_nominal'}_{cc}", 12.5, 8.5,
            lambda f, ver=ver: bars(f, ver))

    def rplot(ax, col, ylab, title, ref=None, mods=SHOW):
        ax.axvspan(pd.Timestamp("2021-01-01"), pd.Timestamp("2022-12-31"), color="#fde0dd", lw=0)
        if ref is not None:
            ax.axhline(ref, color="grey", ls="--", lw=0.8)
        for nm in mods:
            g = RL[RL.model == nm]
            ax.plot(pd.to_datetime(g.target_date), g[col], color=COLS[nm],
                    lw=2 if nm == "AR benchmark" else 1.3, label=SHORT[nm])
        ax.set_xlabel("target date")
        ax.set_ylabel(ylab)
        ax.set_title(title, fontsize=9)

    def rolling(f):
        axs = f.subplots(2, 2)
        rplot(axs[0, 0], "bias_eur", "rolling 365-day mean error (EUR/MWh)", f"{CN}, h = 28: bias, EUR", 0)
        axs[0, 0].legend(loc="upper left", frameon=False, fontsize=7)
        rplot(axs[0, 1], "sd_eur", "rolling 365-day error sd (EUR/MWh)", f"{CN}, h = 28: error sd, EUR")
        rplot(axs[1, 0], "bias_tr", "rolling 365-day mean error, transformed scale",
              f"{CN}, h = 28: bias, transformed scale", 0)
        rplot(axs[1, 1], "sd_tr", "rolling 365-day error sd, transformed scale",
              f"{CN}, h = 28: error sd, transformed scale")
    fig(f"split_rolling_{cc}_h28", 12.5, 8.5, rolling)

    def rolling_d(f):
        axs = f.subplots(1, 3)
        rplot(axs[0], "mean_log_sd", "rolling 365-day mean of log rescaled sd",
              f"{CN}, h = 28: sharpness (rescaled sd)")
        axs[0].legend(loc="upper left", frameon=False, fontsize=7)
        rplot(axs[1], "mean_z", "rolling 365-day mean of z", f"{CN}, h = 28: location", 0)
        rplot(axs[2], "var_z", "rolling 365-day variance of z", f"{CN}, h = 28: dispersion", 1)
    fig(f"split_rolling_density_{cc}_h28", 12.5, 4.6, rolling_d)


def main():
    for cc in CCS:
        run_country(cc)
    print(f"\nError split done: {OUT}")


if __name__ == "__main__":
    main()
