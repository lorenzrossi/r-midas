#!/usr/bin/env python3
# =============================================================================
# PYTHON PIPELINE - SUMMARY TABLE (AR + ARX + R-MIDAS + R-MIDAS-L7 + COMBOS)
# Port of r_pipeline/midas_codes/summary_table_ar_r_midas.R (the "summary"
# stage of run_all; summary_table.py remains the all-family "summary_all").
#
# Full-sample point-forecast metrics of every model against the AR
# benchmark ar_dum: RMSE / MAE on EUR/MWh and on the run's transformed scale
# (VST_MODE with each origin's (a, b) from forecasts/vst_params_<cc>.csv),
# bias-corrected (mean) forecasts, SEs and DM-HLN statistics.
#
# Outputs (RESULT_SUBDIR, default results/):
#   summary_table_ar_r_midas.csv
#   summary_top5_ar_r_midas_per_country_h.csv
# =============================================================================

import os
import numpy as np
import pandas as pd

import common_utils as cu

FAMILY_PATTERNS = {
    "R_MIDAS":         "r_midas_{cc}_h{h:02d}.csv",
    # R-MIDAS with the Almon polynomial on the consecutive lags 1..7
    "R_MIDAS_L7":      "r_midas_l7_{cc}_h{h:02d}.csv",
    # Free-lag ARX control (arx_free_lags): same spec ids as R_MIDAS
    "ARX":             "arx_{cc}_h{h:02d}.csv",
    # Real-time combinations (combination_subperiod_gr; run it first)
    "COMB_R_MIDAS":    "comb_r_midas_{cc}_h{h:02d}.csv",
    "COMB_R_MIDAS_L7": "comb_r_midas_l7_{cc}_h{h:02d}.csv",
    "COMB_ARX":        "comb_arx_{cc}_h{h:02d}.csv",
}
DICT_FILES = {
    "R_MIDAS":    "r_midas_spec_dictionary_{cc}.csv",
    "R_MIDAS_L7": "r_midas_l7_spec_dictionary_{cc}.csv",
    "ARX":        "arx_spec_dictionary_{cc}.csv",
}
AR_DESC_S = {
    "ar_dum":           "AR(1,2,3,7) + calendar dummies [BENCHMARK]",
    "ar_dum_gas":       "AR(1,2,3,7) + calendar + gas lag1",
    "ar_dum_brent":     "AR(1,2,3,7) + calendar + brent lag1",
    "ar_dum_gas_brent": "AR(1,2,3,7) + calendar + gas lag1 + brent lag1",
}
COMB_DESC_S = {
    "comb_eq":         "equal-weight comb. of all specs of the family",
    "comb_trim":       "20%-trimmed-mean comb. of all specs of the family",
    "comb_invmse_fam": "inverse-MSE comb. of all specs of the family (90d trail)",
    "comb_invmse":     "two-stage inverse-MSE comb.: {family comb., ar_dum, ar_dum_gas}",
}
NA_BLOCK_R = {"rmse": np.nan, "rmse_se": np.nan, "rmse_ratio": np.nan,
              "dm_stat": np.nan, "dm_pval": np.nan}


def _rmse_block(e_t, e_b, h):
    n = len(e_t)
    if n < 5:
        return dict(NA_BLOCK_R)
    rmse = np.sqrt(np.mean(e_t ** 2))
    rmse_b = np.sqrt(np.mean(e_b ** 2))
    v_e2 = np.var(e_t ** 2, ddof=1)
    rmse_se = np.sqrt(v_e2 / (n * 4 * rmse ** 2)) if rmse > 0 else np.nan
    dm = cu.dm_hln(e_t, e_b, h, loss="sqerr")
    return {"rmse": rmse, "rmse_se": rmse_se,
            "rmse_ratio": rmse / rmse_b if rmse_b > 0 else np.nan,
            "dm_stat": dm["stat"], "dm_pval": dm["pvalue"]}


def _mae_block(e_t, e_b, h):
    n = len(e_t)
    if n < 5:
        return {"mae": np.nan, "mae_se": np.nan, "mae_ratio": np.nan,
                "dm_stat": np.nan, "dm_pval": np.nan}
    mae = np.mean(np.abs(e_t))
    mae_b = np.mean(np.abs(e_b))
    dm = cu.dm_hln(e_t, e_b, h, loss="abserr")
    return {"mae": mae, "mae_se": np.std(np.abs(e_t), ddof=1) / np.sqrt(n),
            "mae_ratio": mae / mae_b if mae_b > 0 else np.nan,
            "dm_stat": dm["stat"], "dm_pval": dm["pvalue"]}


def compute_metrics(y_actual, y_hat_test, y_hat_bench, h,
                    y_hat_test_bc=None, y_hat_bench_bc=None, a=None, b=None):
    """a, b: normalised-asinh location / scale of each row's ORIGIN window,
    so transformed-scale errors use the same scale for every model at that
    origin (None -> plain asinh)."""
    y_actual = np.asarray(y_actual, float)
    y_hat_test = np.asarray(y_hat_test, float)
    y_hat_bench = np.asarray(y_hat_bench, float)
    n0 = len(y_actual)
    a = np.zeros(n0) if a is None else np.asarray(a, float)
    b = np.ones(n0) if b is None else np.asarray(b, float)
    ok = (np.isfinite(y_actual) & np.isfinite(y_hat_test) &
          np.isfinite(y_hat_bench) & np.isfinite(a) & np.isfinite(b))
    y_a, y_t, y_b, a_k, b_k = (v[ok] for v in (y_actual, y_hat_test,
                                               y_hat_bench, a, b))
    rmse_lev = _rmse_block(y_a - y_t, y_a - y_b, h)
    mae_lev = _mae_block(y_a - y_t, y_a - y_b, h)
    # errors on the model's own transformed scale (VST_MODE)
    za = cu.vst_z(y_a, a_k, b_k)
    e_t_a = za - cu.vst_z(y_t, a_k, b_k)
    e_b_a = za - cu.vst_z(y_b, a_k, b_k)
    rmse_a = _rmse_block(e_t_a, e_b_a, h)
    mae_a = _mae_block(e_t_a, e_b_a, h)
    # Feasible bias-corrected (mean) forecasts, produced at each origin with
    # that rolling window's residual variance.
    if y_hat_test_bc is None or y_hat_bench_bc is None:
        rmse_bc = dict(NA_BLOCK_R)
    else:
        tb = np.asarray(y_hat_test_bc, float)[ok]
        bb = np.asarray(y_hat_bench_bc, float)[ok]
        okbc = np.isfinite(y_a) & np.isfinite(tb) & np.isfinite(bb)
        rmse_bc = _rmse_block(y_a[okbc] - tb[okbc], y_a[okbc] - bb[okbc], h)
    return {
        "n": len(y_a),
        "rmse": rmse_lev["rmse"], "rmse_se": rmse_lev["rmse_se"],
        "rmse_ratio": rmse_lev["rmse_ratio"],
        "dm_stat": rmse_lev["dm_stat"], "dm_pval": rmse_lev["dm_pval"],
        "rmse_asinh": rmse_a["rmse"], "rmse_se_asinh": rmse_a["rmse_se"],
        "rmse_ratio_asinh": rmse_a["rmse_ratio"],
        "dm_stat_asinh": rmse_a["dm_stat"], "dm_pval_asinh": rmse_a["dm_pval"],
        "mae": mae_lev["mae"], "mae_se": mae_lev["mae_se"],
        "mae_ratio": mae_lev["mae_ratio"],
        "dm_mae_stat": mae_lev["dm_stat"], "dm_mae_pval": mae_lev["dm_pval"],
        "mae_asinh": mae_a["mae"], "mae_se_asinh": mae_a["mae_se"],
        "mae_ratio_asinh": mae_a["mae_ratio"],
        "dm_mae_stat_asinh": mae_a["dm_stat"],
        "dm_mae_pval_asinh": mae_a["dm_pval"],
        "rmse_bc": rmse_bc["rmse"], "rmse_bc_se": rmse_bc["rmse_se"],
        "rmse_bc_ratio": rmse_bc["rmse_ratio"],
        "dm_bc_stat": rmse_bc["dm_stat"], "dm_bc_pval": rmse_bc["dm_pval"],
        "sigma2_asinh_test": np.nan, "sigma2_asinh_bench": np.nan,
    }


def _col(df, name):
    return df[name].to_numpy(float) if name in df.columns else None


def process_country_h(cc, h):
    ar_path = os.path.join(cu.FORECAST_DIR, f"ar_{cc}_h{h:02d}.csv")
    if not os.path.exists(ar_path):
        raise FileNotFoundError(f"Missing AR forecasts: {ar_path}")
    ar = pd.read_csv(ar_path)
    vp = cu.load_vst_params(cu.FORECAST_DIR, cc, ar["origin_date"])
    bench = ar["ar_dum"].to_numpy(float)
    rows = []
    ar_specs = [c for c in ar.columns if c not in
                ("origin_date", "target_date", "y_actual")
                and not c.endswith("__bc")]
    for sp in ar_specs:
        m = compute_metrics(ar["y_actual"], ar[sp], bench, h,
                            _col(ar, f"{sp}__bc"), _col(ar, "ar_dum__bc"),
                            a=vp["a"], b=vp["b"])
        rows.append({"country": cc, "h": h, "family": "AR", "model": sp, **m})

    ar_td = ar["target_date"].astype(str)
    for fam, pat in FAMILY_PATTERNS.items():
        fp = os.path.join(cu.FORECAST_DIR, pat.format(cc=cc, h=h))
        if not os.path.exists(fp):
            continue
        mi = pd.read_csv(fp)
        mi_td = mi["target_date"].astype(str)
        common = [d for d in ar_td if d in set(mi_td)]   # R intersect(): ar order
        if not common:
            print(f"  warning: no overlap for {fam} {cc} h={h}")
            continue
        mi_a = mi.iloc[pd.Index(mi_td).get_indexer(common)].reset_index(drop=True)
        ar_a = ar.iloc[pd.Index(ar_td).get_indexer(common)].reset_index(drop=True)
        vp_a = cu.load_vst_params(cu.FORECAST_DIR, cc, ar_a["origin_date"])
        prefix = "comb_" if fam.startswith("COMB") else "spec_"
        spec_cols = [c for c in mi_a.columns if c.startswith(prefix)
                     and not c.endswith("__bc")]
        for sp in spec_cols:
            m = compute_metrics(mi_a["y_actual"], mi_a[sp], ar_a["ar_dum"], h,
                                _col(mi_a, f"{sp}__bc"), _col(ar_a, "ar_dum__bc"),
                                a=vp_a["a"], b=vp_a["b"])
            rows.append({"country": cc, "h": h, "family": fam, "model": sp, **m})
    return rows


def main():
    rows = []
    for cc in cu.eval_countries():
        for h in cu.HORIZONS:
            print(f"processing {cc}  h={h} ...")
            try:
                rows += process_country_h(cc, h)
            except Exception as e:          # same tolerance as the R tryCatch
                print(f"  skipping {cc} h={h}: {e}")
    if not rows:
        raise SystemExit("No forecast blocks processed - check forecasts/.")
    df = pd.DataFrame(rows)

    df["hf_vars"] = None
    df["lf_vars"] = None
    for cc in cu.eval_countries():
        for fam, pat in DICT_FILES.items():
            dp = os.path.join(cu.FORECAST_DIR, pat.format(cc=cc))
            if not os.path.exists(dp):
                continue
            d = pd.read_csv(dp, keep_default_na=False).set_index("spec_id")
            sel = (df["country"] == cc) & (df["family"] == fam)
            if not sel.any():
                continue
            df.loc[sel, "hf_vars"] = df.loc[sel, "model"].map(d["hf_vars"])
            df.loc[sel, "lf_vars"] = df.loc[sel, "model"].map(d["lf_vars"])

    # unified `variables` column (no blank cells): empty HF/LF sets -> "none"
    blank_hf = df["hf_vars"].isna() | (df["hf_vars"].astype(str) == "")
    spec_fams = ["R_MIDAS", "R_MIDAS_L7", "ARX", "RU_MIDAS",
                 "R_MIDAS_extended", "R_MIDAS_surveys"]
    df.loc[blank_hf, "hf_vars"] = np.where(df.loc[blank_hf, "family"].isin(spec_fams),
                                           "none", None)
    blank_lf = (df["hf_vars"] == "none") & (df["lf_vars"].isna() |
                                            (df["lf_vars"].astype(str) == ""))
    df.loc[blank_lf, "lf_vars"] = "none"
    df["variables"] = None
    has = df["hf_vars"].notna() & df["lf_vars"].notna()
    df.loc[has, "variables"] = ("HF: " + df.loc[has, "hf_vars"].astype(str) +
                                " + LF: " + df.loc[has, "lf_vars"].astype(str))
    is_ar = df["model"].isin(AR_DESC_S)
    df.loc[is_ar, "variables"] = df.loc[is_ar, "model"].map(AR_DESC_S)
    is_cb = df["model"].isin(COMB_DESC_S)
    df.loc[is_cb, "variables"] = df.loc[is_cb, "model"].map(COMB_DESC_S)

    df = df.sort_values(["country", "h", "family", "rmse_ratio"],
                        kind="mergesort", na_position="last")
    out = os.path.join(cu.RESULT_DIR, "summary_table_ar_r_midas.csv")
    df.to_csv(out, index=False)
    print(f"\nwrote {out}  (rows = {len(df)})")

    fin = df[np.isfinite(df["rmse_ratio"].astype(float))]
    best = (fin.sort_values("rmse_ratio", kind="mergesort")
            .groupby(["country", "h"], sort=True).head(5)
            .sort_values(["h", "country"], kind="mergesort"))
    bp = os.path.join(cu.RESULT_DIR, "summary_top5_ar_r_midas_per_country_h.csv")
    best.to_csv(bp, index=False)
    print(f"wrote {bp}  (rows = {len(best)})")


if __name__ == "__main__":
    main()
