#!/usr/bin/env python3
# =============================================================================
# PYTHON PIPELINE - FORECAST COMBINATION, SUBPERIOD EVALUATION AND
#                   GIACOMINI-ROSSI FLUCTUATION TEST
# Port of r_pipeline/midas_codes/combination_subperiod_gr.R.
# Post-processing only: reads the forecast CSVs (Python or R generated, same
# layout), no re-estimation.  Applied identically to Germany and Italy.
#
# 1. Combinations across the specs WITH a monthly indicator (252 of 256;
#    COMB_MACRO_ONLY=1, default): comb_eq (equal weights), comb_trim
#    (20% trimmed mean), comb_invmse (real-time inverse-MSE, Bates-Granger,
#    90-day trailing window of RESOLVED errors, min 30 resolved errors).
# 2. Subperiod evaluation vs ar_dum: full / pre (..2020) / crisis (2021-22) /
#    post (2023..); RMSE-MAE-transformed-scale ratios, DM-HLN (squared and
#    absolute errors) in every period (minimum sample length max(30, 10*h)),
#    and the Giacomini-White (2006) conditional test (instruments: constant
#    and d_{t-h}, built on the FULL origin sequence, period applied after)
#    on squared and absolute errors, EUR and transformed scale.  The
#    transformed scale is the run's VST_MODE with each origin's (a, b).
# 3. Giacomini-Rossi (2010) two-sided fluctuation test (mu = 0.3):
#    TRAILING windows, each statistic timestamped by the window END
#    date (instability dates = window endpoints, not centres); HAC
#    variance with rectangular kernel truncated at h-1.
#    NOTE: critical values transcribed from GR (2010) Table 1; verify against
#    the published table before final use in the paper.
#
# Outputs: forecasts/comb_<family>_<cc>_h<h>.csv,
#          results/summary_subperiod_<cc>.csv, results/gr_fluctuation_<cc>.csv
# =============================================================================

import os
import numpy as np
import pandas as pd

import common_utils as cu

# NOTE: FAMILIES is read at call time (inside run_country), not at import
# time, so orchestrators can set it after importing this module.
def _families():
    return [f.strip() for f in
            os.environ.get("FAMILIES", "r_midas,r_midas_extended").split(",")
            if f.strip()]


# Combinations average ONLY the specifications with at least one monthly
# indicator (TODO_v4c item 4a); COMB_MACRO_ONLY=0 restores the all-spec
# average.  Every individual spec in the file is still evaluated.
COMB_MACRO_ONLY = os.environ.get("COMB_MACRO_ONLY", "1") == "1"
TRAIL_DAYS   = int(os.environ.get("TRAIL_DAYS", "90"))
TOP_N_SPECS  = int(os.environ.get("TOP_N_SPECS", "0"))  # 0 = ALL specs
MIN_RESOLVED = int(os.environ.get("MIN_RESOLVED", "30"))
TRIM         = float(os.environ.get("TRIM", "0.2"))
GR_MU        = float(os.environ.get("GR_MU", "0.3"))
BENCH_COL    = "ar_dum"


def _comb_include_ar():
    """AR candidates added to the inverse-MSE combination POOL (not to the
    benchmark, which stays ar_dum, and not to comb_eq / comb_trim, which
    remain family-only averages).  With the AR forecasts in the pool the
    real-time inverse-MSE weights migrate towards the pure AR whenever the
    macro block turns harmful and back when it pays off.  No look-ahead.
    Set COMB_INCLUDE_AR="" to disable.  Read at call time so orchestrators
    can set the env var after import."""
    raw = os.environ.get("COMB_INCLUDE_AR", "ar_dum,ar_dum_gas")
    return [v.strip() for v in raw.split(",") if v.strip()]

PERIODS = {
    "full":   ("1900-01-01", "2100-01-01"),
    "pre":    ("1900-01-01", "2020-12-31"),
    "crisis": ("2021-01-01", "2022-12-31"),
    "post":   ("2023-01-01", "2100-01-01"),
}

GR_CV = pd.DataFrame({
    "mu":   np.arange(0.1, 1.0, 0.1),
    "cv05": [3.393, 3.179, 3.012, 2.890, 2.779, 2.634, 2.560, 2.433, 2.331],
    "cv10": [3.170, 2.948, 2.766, 2.626, 2.500, 2.356, 2.252, 2.130, 2.020],
})


def rmse_(e):
    e = e[np.isfinite(e)]
    return np.sqrt(np.mean(e**2)) if len(e) else np.nan


def mae_(e):
    e = e[np.isfinite(e)]
    return np.mean(np.abs(e)) if len(e) else np.nan


def trim_mean_rows(F, trim=TRIM):
    out = np.full(F.shape[0], np.nan)
    for i in range(F.shape[0]):
        x = F[i][np.isfinite(F[i])]
        if x.size == 0:
            continue
        x = np.sort(x)
        k = int(np.floor(trim * x.size))
        out[i] = x[k:x.size - k].mean()
    return out


def combine_invmse(F, y, odates, h, trail=TRAIL_DAYS, min_res=MIN_RESOLVED,
                   return_weights=False):
    n, S = F.shape
    E2 = (F - y[:, None])**2
    ok = np.isfinite(E2)
    E2z = np.where(ok, E2, 0.0)
    CS = np.cumsum(E2z, axis=0)
    CN = np.cumsum(ok, axis=0)
    od = odates.astype("datetime64[D]").astype(int)
    out = np.full(n, np.nan)
    eqm = np.nanmean(F, axis=1)
    Wm = np.full((n, S), np.nan) if return_weights else None
    for i in range(n):
        fi = F[i]
        b = np.searchsorted(od, od[i] - h, side="right") - 1
        a = np.searchsorted(od, od[i] - h - trail, side="right") - 1
        if b <= a or b < 0:
            out[i] = eqm[i]
            if return_weights:
                fin = np.isfinite(fi)
                if fin.any():
                    Wm[i, fin] = 1.0 / fin.sum()
            continue
        cnt = CN[b] - (CN[a] if a >= 0 else 0)
        sse = CS[b] - (CS[a] if a >= 0 else 0)
        with np.errstate(divide="ignore", invalid="ignore"):
            mse = np.where(cnt >= min_res, sse / np.maximum(cnt, 1), np.nan)
            w = 1.0 / mse
        use = np.isfinite(fi) & np.isfinite(w) & (w > 0)
        if use.any():
            out[i] = np.sum(w[use] * fi[use]) / np.sum(w[use])
            if return_weights:
                Wm[i, use] = w[use] / np.sum(w[use])
        else:
            out[i] = eqm[i]
            if return_weights:
                fin = np.isfinite(fi)
                if fin.any():
                    Wm[i, fin] = 1.0 / fin.sum()
    return (out, Wm) if return_weights else out


AR_DESC = {
    "ar_dum":           "AR(1,2,3,7) + calendar dummies [BENCHMARK]",
    "ar_dum_gas":       "AR(1,2,3,7) + calendar + gas lag1",
    "ar_dum_brent":     "AR(1,2,3,7) + calendar + brent lag1",
    "ar_dum_gas_brent": "AR(1,2,3,7) + calendar + gas lag1 + brent lag1",
}
COMB_DESC = {
    "comb_eq":         "equal-weight comb. of all R-MIDAS specs",
    "comb_trim":       "20%-trimmed-mean comb. of all R-MIDAS specs",
    "comb_invmse_fam": "inverse-MSE comb. of all R-MIDAS specs (90d trail)",
    "comb_invmse":     "two-stage inverse-MSE comb.: "
                       "{family comb., ar_dum, ar_dum_gas}",
}


def apply_weights_bc(W, Fbc):
    """Weighted combination of the members' bias-corrected forecasts using
    the weights estimated from ORDINARY errors (renormalised over members
    with an available bc forecast).  Same weights, corrected members."""
    ok = np.isfinite(Fbc)
    num = np.nansum(np.where(ok, W * Fbc, np.nan), axis=1)
    den = np.nansum(np.where(ok, W, np.nan), axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        out = num / den
    out[~np.isfinite(out)] = np.nan
    return out


def gr_fluctuation(e_bench, e_model, tdates, h, mu=GR_MU):
    ok = np.isfinite(e_bench) & np.isfinite(e_model)
    d = e_bench[ok]**2 - e_model[ok]**2        # > 0  ->  model better
    td = np.asarray(tdates)[ok]
    n = len(d)
    if n < 100:
        return None
    m = max(20, int(np.floor(mu * n)))
    dbar = d.mean()
    s = ((d - dbar)**2).mean()
    for k in range(1, h):
        s += 2 * np.sum((d[k:] - dbar) * (d[:-k] - dbar)) / n
    if not np.isfinite(s) or s <= 0:
        return None
    cs = np.concatenate([[0.0], np.cumsum(d)])
    Ft = (cs[m:n + 1] - cs[0:n - m + 1]) / (np.sqrt(s) * np.sqrt(m))
    ends = td[m - 1:n]
    i_max, i_min = int(np.argmax(Ft)), int(np.argmin(Ft))
    mu_eff = m / n
    cv05 = float(np.interp(mu_eff, GR_CV["mu"], GR_CV["cv05"]))
    cv10 = float(np.interp(mu_eff, GR_CV["mu"], GR_CV["cv10"]))
    return {"stat_max": float(Ft[i_max]), "date_max": str(ends[i_max])[:10],
            "stat_min": float(Ft[i_min]), "date_min": str(ends[i_min])[:10],
            "mu": mu_eff, "m": m, "n": n, "cv05": cv05, "cv10": cv10}


def eval_model(label, family, h, yhat, y, ybench, tdates,
               yhat_bc=None, ybench_bc=None, variables="", a=None, b=None):
    """a, b: normalised-asinh location / scale of each row's origin window
    (None = plain asinh).  Rows must be in origin order (GW lag)."""
    yhat = np.asarray(yhat, float)
    if a is None:
        a = np.zeros(len(y))
    if b is None:
        b = np.ones(len(y))
    e_m = yhat - y
    e_b = ybench - y
    with np.errstate(invalid="ignore"):
        ea_m = cu.vst_z(yhat, a, b) - cu.vst_z(y, a, b)   # model's own scale
        ea_b = cu.vst_z(ybench, a, b) - cu.vst_z(y, a, b)
    has_bc = yhat_bc is not None and ybench_bc is not None
    if has_bc:
        eb_m = np.asarray(yhat_bc, float) - y
        eb_b = np.asarray(ybench_bc, float) - y
    rows = []
    for pn, (d0, d1) in PERIODS.items():
        sel = (tdates >= np.datetime64(d0)) & (tdates <= np.datetime64(d1))
        if not sel.any():
            continue
        ok_l = sel & np.isfinite(e_m) & np.isfinite(e_b)
        ok_a = sel & np.isfinite(ea_m) & np.isfinite(ea_b)
        ok_b = (sel & np.isfinite(eb_m) & np.isfinite(eb_b)) if has_bc \
            else np.zeros_like(sel)
        if not ok_l.any():
            continue
        # DM-HLN computed within EVERY period (unconditional test on the
        # subsample, same h-1 HAC truncation); GR covers time variation.
        # Minimum sample length (referee point 10): overlapping h-step
        # errors make short-subsample HAC variances unreliable.
        n_min_dm = max(30, 10 * h)
        dm_lvl = (cu.dm_hln(e_m[ok_l], e_b[ok_l], h)
                  if ok_l.sum() >= n_min_dm
                  else {"stat": np.nan, "pvalue": np.nan})
        dm_as = (cu.dm_hln(ea_m[ok_a], ea_b[ok_a], h)
                 if ok_a.sum() >= n_min_dm
                 else {"stat": np.nan, "pvalue": np.nan})
        dm_bc = (cu.dm_hln(eb_m[ok_b], eb_b[ok_b], h)
                 if ok_b.sum() >= n_min_dm
                 else {"stat": np.nan, "pvalue": np.nan})
        dm_mae = (cu.dm_hln(e_m[ok_l], e_b[ok_l], h, loss="abserr")
                  if ok_l.sum() >= n_min_dm
                  else {"stat": np.nan, "pvalue": np.nan})
        gw_sq = cu.gw_test(e_m, e_b, h, "sqerr", keep=ok_l)
        gw_ab = cu.gw_test(e_m, e_b, h, "abserr", keep=ok_l)
        gw_sqa = cu.gw_test(ea_m, ea_b, h, "sqerr", keep=ok_a)
        gw_aba = cu.gw_test(ea_m, ea_b, h, "abserr", keep=ok_a)
        rows.append({
            "family": family, "model": label, "variables": variables,
            "h": h, "period": pn,
            "n": int(np.sum(ok_l)),
            "rmse": rmse_(e_m[ok_l]), "rmse_bench": rmse_(e_b[ok_l]),
            "rmse_ratio": rmse_(e_m[ok_l]) / rmse_(e_b[ok_l]),
            "mae_ratio": mae_(e_m[ok_l]) / mae_(e_b[ok_l]),
            # Explicit guard (referee point 7): NA when no valid pair of
            # transformed-scale observations remains in the subsample.
            "rmse_ratio_asinh": (rmse_(ea_m[ok_a]) / rmse_(ea_b[ok_a])
                                 if ok_a.any() else np.nan),
            "mae_ratio_asinh": (mae_(ea_m[ok_a]) / mae_(ea_b[ok_a])
                                if ok_a.any() else np.nan),
            "rmse_bc_ratio": (rmse_(eb_m[ok_b]) / rmse_(eb_b[ok_b])
                              if ok_b.any() else np.nan),
            "dm_stat": dm_lvl["stat"], "dm_pval": dm_lvl["pvalue"],
            "dm_mae_stat": dm_mae["stat"], "dm_mae_pval": dm_mae["pvalue"],
            "dm_stat_asinh": dm_as["stat"], "dm_pval_asinh": dm_as["pvalue"],
            "dm_bc_stat": dm_bc["stat"], "dm_bc_pval": dm_bc["pvalue"],
            "gw_stat": gw_sq["stat"], "gw_pval": gw_sq["pvalue"],
            "gw_dbar": gw_sq["dbar"],
            "gw_mae_stat": gw_ab["stat"], "gw_mae_pval": gw_ab["pvalue"],
            "gw_mae_dbar": gw_ab["dbar"],
            "gw_stat_asinh": gw_sqa["stat"], "gw_pval_asinh": gw_sqa["pvalue"],
            "gw_dbar_asinh": gw_sqa["dbar"],
            "gw_mae_stat_asinh": gw_aba["stat"],
            "gw_mae_pval_asinh": gw_aba["pvalue"],
            "gw_mae_dbar_asinh": gw_aba["dbar"],
        })
    return rows


def run_country(country):
    cc = "de" if country == "Germany" else "it"
    print(f"\n=== Combination + subperiod + GR fluctuation - {country} ===")
    sum_rows, gr_rows = [], []
    w1_rows = []   # stage-1 average combination weights (diagnostics)

    for h in cu.HORIZONS:
        ar_fp = os.path.join(cu.FORECAST_DIR, f"ar_{cc}_h{h:02d}.csv")
        if not os.path.exists(ar_fp):
            print(f"  missing {ar_fp} - skipped")
            continue
        ar = pd.read_csv(ar_fp, parse_dates=["origin_date", "target_date"])
        # consecutive origins (GW lag) and (a, b) of each origin window
        ar = ar.sort_values("origin_date", kind="stable").reset_index(drop=True)
        vp = cu.load_vst_params(cu.FORECAST_DIR, cc, ar["origin_date"])
        ar["vst_a"] = vp["a"]
        ar["vst_b"] = vp["b"]

        # AR variants vs ar_dum
        y = ar["y_actual"].to_numpy(float)
        yb = ar[BENCH_COL].to_numpy(float)
        td = ar["target_date"].to_numpy()
        bench_bc = (ar["ar_dum__bc"].to_numpy(float)
                    if "ar_dum__bc" in ar.columns else None)
        for mcol in [c for c in ar.columns
                     if c not in ("origin_date", "target_date",
                                  "y_actual", BENCH_COL, "vst_a", "vst_b")
                     and not c.endswith("__bc")]:
            ym = ar[mcol].to_numpy(float)
            mdesc = AR_DESC.get(mcol, mcol)
            mbc = (ar[f"{mcol}__bc"].to_numpy(float)
                   if f"{mcol}__bc" in ar.columns else None)
            sum_rows += eval_model(mcol, "AR", h, ym, y, yb, td,
                                   yhat_bc=mbc, ybench_bc=bench_bc,
                                   variables=mdesc,
                                   a=ar["vst_a"].to_numpy(float),
                                   b=ar["vst_b"].to_numpy(float))
            gr = gr_fluctuation(yb - y, ym - y, td, h)
            if gr:
                gr_rows.append({"family": "AR", "model": mcol,
                                "variables": mdesc, "h": h, **gr})

        for fam in _families():
            fp = os.path.join(cu.FORECAST_DIR, f"{fam}_{cc}_h{h:02d}.csv")
            if not os.path.exists(fp):
                print(f"  missing {fp} - skipped")
                continue
            fc = pd.read_csv(fp, parse_dates=["origin_date", "target_date"])
            ar_pool = [c for c in _comb_include_ar()
                       if c in ar.columns and not c.endswith("__bc")]
            ar_bc_cols = [f"{c}__bc" for c in [BENCH_COL] + ar_pool
                          if f"{c}__bc" in ar.columns]
            ar_cols = list(dict.fromkeys(
                ["origin_date", "target_date", "y_actual", BENCH_COL]
                + ar_pool + ar_bc_cols + ["vst_a", "vst_b"]))
            mg = ar[ar_cols] \
                .merge(fc.drop(columns=["y_actual"]),
                       on=["origin_date", "target_date"]) \
                .sort_values("origin_date", kind="stable") \
                .reset_index(drop=True)
            specs = [c for c in mg.columns if c.startswith("spec_")
                     and not c.endswith("__bc")]  # exclude bias-corrected twins
            if not specs:
                continue
            # members of the combinations: the specs with a monthly
            # indicator (every individual spec is still evaluated below)
            comb_specs = specs
            dict_fp = os.path.join(
                cu.FORECAST_DIR, f"{fam}_spec_dictionary_{cc}.csv")
            if COMB_MACRO_ONLY and os.path.exists(dict_fp):
                dct = pd.read_csv(dict_fp, keep_default_na=False)
                macro_ids = set(dct.loc[dct["lf_vars"].astype(str) != "",
                                        "spec_id"])
                comb_specs = [s_ for s_ in specs if s_ in macro_ids]
                if h == cu.HORIZONS[0]:
                    print(f"  {fam}: combinations over the {len(comb_specs)} "
                          f"specs with a monthly indicator (of {len(specs)} "
                          "in the file)")
            if not comb_specs:
                continue
            F_all = mg[specs].to_numpy(float)       # individual evaluations
            F = mg[comb_specs].to_numpy(float)      # combination members
            y2 = mg["y_actual"].to_numpy(float)
            yb2 = mg[BENCH_COL].to_numpy(float)
            td2 = mg["target_date"].to_numpy()

            # comb_eq / comb_trim: R-MIDAS family only.
            # comb_invmse_fam: inverse-MSE combination of the family only.
            # comb_invmse: TWO-STAGE.  Stage 1 = comb_invmse_fam.  Stage 2 =
            # inverse-MSE over the SMALL pool {stage-1 combo, AR candidates};
            # with 3 candidates the weights can concentrate on the AR when
            # the macro block hurts (in a 258-strong pool the AR weight is
            # diluted to ~2/258 and the fallback never bites).
            comb_eq = np.nanmean(F, axis=1)
            comb_trim = trim_mean_rows(F)
            comb_invmse_fam, W1 = combine_invmse(
                F, y2, mg["origin_date"].to_numpy(), h, return_weights=True)
            # Diagnostics: average stage-1 weight per spec across origins —
            # shows which specs de facto drive the family combination.
            w1_rows += [{"family": fam, "h": h, "spec": sname,
                         "avg_weight": aw}
                        for sname, aw in zip(comb_specs,
                                             np.nanmean(W1, axis=0))]
            # Bias-corrected combinations: same weights (from ordinary
            # errors), applied to the members' __bc forecasts.
            spec_bc_cols = [f"{sp}__bc" for sp in comb_specs]
            have_spec_bc = all(c in mg.columns for c in spec_bc_cols)
            if have_spec_bc:
                Fbc = mg[spec_bc_cols].to_numpy(float)
                comb_eq_bc = np.nanmean(Fbc, axis=1)
                comb_trim_bc = trim_mean_rows(Fbc)
                comb_fam_bc = apply_weights_bc(W1, Fbc)
            else:
                comb_eq_bc = comb_trim_bc = comb_fam_bc = \
                    np.full(len(y2), np.nan)
            comb_invmse_bc = np.full(len(y2), np.nan)

            if ar_pool:
                F_pool = np.column_stack(
                    [comb_invmse_fam, mg[ar_pool].to_numpy(float)])
                comb_invmse, W2 = combine_invmse(
                    F_pool, y2, mg["origin_date"].to_numpy(), h,
                    return_weights=True)
                pool_bc = [f"{c}__bc" for c in ar_pool]
                if have_spec_bc and all(c in mg.columns for c in pool_bc):
                    F_pool_bc = np.column_stack(
                        [comb_fam_bc, mg[pool_bc].to_numpy(float)])
                    comb_invmse_bc = apply_weights_bc(W2, F_pool_bc)
                # Diagnostics: full stage-2 weight path (3 candidates) —
                # shows WHEN the combination migrates to the AR and back.
                w2 = pd.DataFrame(
                    W2, columns=["comb_fam"] + ar_pool)
                w2.insert(0, "origin_date",
                          mg["origin_date"].dt.strftime("%Y-%m-%d").to_numpy())
                w2.to_csv(os.path.join(
                    cu.FORECAST_DIR, f"comb_w2_{fam}_{cc}_h{h:02d}.csv"),
                    index=False)
            else:
                comb_invmse = comb_invmse_fam
                comb_invmse_bc = comb_fam_bc

            combo = pd.DataFrame({
                "origin_date": mg["origin_date"].dt.strftime("%Y-%m-%d"),
                "target_date": mg["target_date"].dt.strftime("%Y-%m-%d"),
                "y_actual": y2, "comb_eq": comb_eq,
                "comb_trim": comb_trim,
                "comb_invmse_fam": comb_invmse_fam,
                "comb_invmse": comb_invmse,
                "comb_eq__bc": comb_eq_bc,
                "comb_trim__bc": comb_trim_bc,
                "comb_invmse_fam__bc": comb_fam_bc,
                "comb_invmse__bc": comb_invmse_bc})
            cfp = os.path.join(cu.FORECAST_DIR,
                               f"comb_{fam}_{cc}_h{h:02d}.csv")
            combo.to_csv(cfp, index=False)

            # TOP_N_SPECS <= 0 (default): evaluate ALL specs with plain
            # labels (no selection, no "_expost" flag).  N > 0: only the N
            # best full-sample specs, "_expost"-labelled because the ranking
            # uses the whole evaluation sample (look-ahead; disclose).
            # Spec composition lookup for the `variables` column.
            spec_desc = {sp: "" for sp in specs}
            if os.path.exists(dict_fp):
                dd = pd.read_csv(dict_fp).fillna("")
                for r in dd.itertuples():
                    hf = r.hf_vars if str(r.hf_vars) else "none"
                    lf = r.lf_vars if str(r.lf_vars) else "none"
                    spec_desc[r.spec_id] = f"HF: {hf} + LF: {lf}"

            full_rmse = {s: rmse_(F_all[:, j] - y2)
                         for j, s in enumerate(specs)}
            ranked = sorted(full_rmse, key=full_rmse.get)
            all_mode = TOP_N_SPECS <= 0 or TOP_N_SPECS >= len(specs)
            sel_specs = specs if all_mode else ranked[:TOP_N_SPECS]
            best_spec = ranked[0]
            models, models_bc, desc = {}, {}, {}
            for sp in sel_specs:
                lbl = sp if all_mode else f"{sp}_expost"
                models[lbl] = F_all[:, specs.index(sp)]
                bc_col = f"{sp}__bc"
                models_bc[lbl] = (mg[bc_col].to_numpy(float)
                                  if bc_col in mg.columns else None)
                desc[lbl] = spec_desc.get(sp, "")
            models.update({
                "comb_eq": comb_eq, "comb_trim": comb_trim,
                "comb_invmse_fam": comb_invmse_fam,
                "comb_invmse": comb_invmse})
            models_bc.update({
                "comb_eq": comb_eq_bc, "comb_trim": comb_trim_bc,
                "comb_invmse_fam": comb_fam_bc,
                "comb_invmse": comb_invmse_bc})
            desc.update(COMB_DESC)
            bench_bc2 = (mg["ar_dum__bc"].to_numpy(float)
                         if "ar_dum__bc" in mg.columns else None)
            for lbl, ym in models.items():
                sum_rows += eval_model(lbl, fam, h, ym, y2, yb2, td2,
                                       yhat_bc=models_bc.get(lbl),
                                       ybench_bc=bench_bc2,
                                       variables=desc.get(lbl, ""),
                                       a=mg["vst_a"].to_numpy(float),
                                       b=mg["vst_b"].to_numpy(float))
                gr = gr_fluctuation(yb2 - y2, ym - y2, td2, h)
                if gr:
                    gr_rows.append({"family": fam, "model": lbl,
                                    "variables": desc.get(lbl, ""),
                                    "h": h, **gr})
            print(f"  {fam} h={h:02d}: {len(sel_specs)} specs evaluated "
                  f"(best full-sample: {best_spec}); combos written")

    sum_df = pd.DataFrame(sum_rows)
    sum_df["country"] = cc
    sp = os.path.join(cu.RESULT_DIR, f"summary_subperiod_{cc}.csv")
    sum_df.to_csv(sp, index=False)
    print(f"  wrote {sp}  (rows = {len(sum_df)})")

    if w1_rows:
        w1_df = pd.DataFrame(w1_rows)
        w1_df["country"] = cc
        w1_df.to_csv(os.path.join(
            cu.RESULT_DIR, f"comb_weights_stage1_{cc}.csv"), index=False)

    if gr_rows:
        gr_df = pd.DataFrame(gr_rows)
        gr_df["country"] = cc
        gr_df["reject_05"] = np.maximum(
            gr_df["stat_max"], -gr_df["stat_min"]) > gr_df["cv05"]
        gp = os.path.join(cu.RESULT_DIR, f"gr_fluctuation_{cc}.csv")
        gr_df.to_csv(gp, index=False)
        print(f"  wrote {gp}  (rows = {len(gr_df)})")


def main():
    country_arg = os.environ.get("COUNTRY_NAME", "ALL")
    countries = (["Germany", "Italy"] if country_arg.upper() == "ALL"
                 else [country_arg])
    for cn in countries:
        run_country(cn)
    print("\nCombination + subperiod + GR fluctuation done.")


if __name__ == "__main__":
    main()
