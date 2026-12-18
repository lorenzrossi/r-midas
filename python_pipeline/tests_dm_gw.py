#!/usr/bin/env python3
# =============================================================================
# PYTHON PIPELINE - PREDICTIVE-ABILITY TESTS: EVERY MODEL vs THE AR
#                   BENCHMARK (Table A) [AND vs ITS DAILY-ONLY TWIN, Table B]
# Port of r_pipeline/midas_codes/tests_dm_gw.R.
#
# Families: AR (ar_dum_gas, ar_dum_brent, ar_dum_gas_brent), ARX, R_MIDAS,
# R_MIDAS_L7 and the real-time combinations of every family (COMB_<family>).
# Per (country, h, period, model): n, rmse, mae, rmse_ratio, mae_ratio,
# rmse_bc_ratio, rmse_ratio_asinh, mae_ratio_asinh and, for each loss
# {squared, absolute} x {EUR/MWh, transformed scale}, DM-HLN stat / p and
# GW stat / p / dbar (suffixes "", _mae, _asinh, _mae_asinh), plus logS_mean,
# CRPS_mean, share_in_90 from density_scores_<cc>.csv when available.
#   -> RESULT_SUBDIR/tests_vs_benchmark_<cc>.csv, tests_l7_vs_benchmark_<cc>.csv
# Table B only with REPORT_TWINS=1 (twin = same family and fuel set, no
# monthly indicator): tests_vs_twin_<cc>.csv, tests_l7_vs_twin_<cc>.csv,
# tests_vs_twin_summary_<cc...>.csv.
# Signs: DM negative = model better; GW chi2(2) has no sign, read gw_dbar
# (negative = model better).  Transformed-scale errors use the run's
# VST_MODE with each origin's (a, b).
# =============================================================================

import os
import time
import numpy as np
import pandas as pd

import common_utils as cu

REPORT_TWINS = os.environ.get("REPORT_TWINS", "0") == "1"
BENCH = "ar_dum"
FAM_FILES = {"ARX": "arx", "R_MIDAS": "r_midas", "R_MIDAS_L7": "r_midas_l7"}
PERIODS = {
    "full":   ("1900-01-01", "2100-01-01"),
    "pre":    ("1900-01-01", "2020-12-31"),
    "crisis": ("2021-01-01", "2022-12-31"),
    "post":   ("2023-01-01", "2100-01-01"),
}
AR_DESC = {"ar_dum_gas": "gas", "ar_dum_brent": "brent", "ar_dum_gas_brent": "gas|brent"}
NA_T = {"stat": np.nan, "pvalue": np.nan, "dbar": np.nan}


def rmse_(e):
    e = e[np.isfinite(e)]
    return np.sqrt(np.mean(e ** 2)) if len(e) else np.nan


def mae_(e):
    e = e[np.isfinite(e)]
    return np.mean(np.abs(e)) if len(e) else np.nan


def twin_map(d):
    lf = d["lf_vars"].astype(str)
    hf = d["hf_vars"].astype(str)
    twins = pd.DataFrame({"hf_vars": hf[lf == ""], "twin_id": d["spec_id"][lf == ""]})
    macro = pd.DataFrame({"spec_id": d["spec_id"][lf != ""], "hf_vars": hf[lf != ""],
                          "lf_vars": lf[lf != ""]})
    return macro.merge(twins, on="hf_vars", how="left")


def test_rows(f, r, y, a, b, td, h, f_bc, r_bc, base, suffix=""):
    """All tests of forecast f against reference r (both EUR/MWh), per
    period; full sequences in origin order (the GW lag)."""
    f, r = np.asarray(f, float), np.asarray(r, float)
    e_m, e_r = f - y, r - y
    with np.errstate(invalid="ignore"):
        ya = cu.vst_z(y, a, b)
        ea_m = cu.vst_z(f, a, b) - ya
        ea_r = cu.vst_z(r, a, b) - ya
    has_bc = f_bc is not None and r_bc is not None
    out = []
    for pn, (d0, d1) in PERIODS.items():
        sel = (td >= np.datetime64(d0)) & (td <= np.datetime64(d1))
        ok = sel & np.isfinite(e_m) & np.isfinite(e_r)
        oka = ok & np.isfinite(ea_m) & np.isfinite(ea_r)
        n_ok = int(ok.sum())
        if n_ok < 5:
            continue
        n_min = max(30, 10 * h)
        row = dict(base)
        row.update({"period": pn, "n": n_ok, "rmse": rmse_(e_m[ok]), "mae": mae_(e_m[ok])})
        row[f"rmse_ratio{suffix}"] = rmse_(e_m[ok]) / rmse_(e_r[ok])
        row[f"mae_ratio{suffix}"] = mae_(e_m[ok]) / mae_(e_r[ok])
        if has_bc:
            okb = ok & np.isfinite(f_bc) & np.isfinite(r_bc)
            row[f"rmse_bc_ratio{suffix}"] = rmse_((f_bc - y)[okb]) / rmse_((r_bc - y)[okb])
        else:
            row[f"rmse_bc_ratio{suffix}"] = np.nan
        with np.errstate(invalid="ignore", divide="ignore"):
            row[f"rmse_ratio_asinh{suffix}"] = rmse_(ea_m[oka]) / rmse_(ea_r[oka])
            row[f"mae_ratio_asinh{suffix}"] = mae_(ea_m[oka]) / mae_(ea_r[oka])
        for sfx, e1, e2, loss, k in (("", e_m, e_r, "sqerr", ok),
                                     ("_mae", e_m, e_r, "abserr", ok),
                                     ("_asinh", ea_m, ea_r, "sqerr", oka),
                                     ("_mae_asinh", ea_m, ea_r, "abserr", oka)):
            if k.sum() >= n_min:
                dm = cu.dm_hln(e1[k], e2[k], h, loss=loss)
                gw = cu.gw_test(e1, e2, h, loss=loss, keep=k)
            else:
                dm = gw = NA_T
            row[f"dm_stat{sfx}"] = dm["stat"]
            row[f"dm_pval{sfx}"] = dm["pvalue"]
            row[f"gw_stat{sfx}"] = gw["stat"]
            row[f"gw_pval{sfx}"] = gw["pvalue"]
            row[f"gw_dbar{sfx}"] = gw["dbar"]
        out.append(row)
    return out


def _aligned(fp, key):
    d = pd.read_csv(fp)
    k = d["origin_date"].astype(str) + " " + d["target_date"].astype(str)
    i = pd.Index(k).get_indexer(key)
    out = d.iloc[np.where(i >= 0, i, 0)].reset_index(drop=True)
    out.loc[i < 0, :] = np.nan
    return out


def _sort(df):
    df = df.copy()
    df["_p"] = df["period"].map({k: i for i, k in enumerate(PERIODS)})
    return df.sort_values(["h", "family", "model", "_p"], kind="mergesort").drop(columns="_p")


def run_country(cc):
    print(f"\n=== DM / GW tests - {cc.upper()} ===")
    dens_fp = os.path.join(cu.RESULT_DIR, f"density_scores_{cc}.csv")
    dens = pd.read_csv(dens_fp) if os.path.exists(dens_fp) else None
    A_rows, B_rows = [], []
    for h in cu.HORIZONS:
        ar_fp = os.path.join(cu.FORECAST_DIR, f"ar_{cc}_h{h:02d}.csv")
        if not os.path.exists(ar_fp):
            print(f"  missing {ar_fp}")
            continue
        ar = pd.read_csv(ar_fp)
        ar = ar.iloc[np.argsort(pd.to_datetime(ar["origin_date"]).to_numpy(),
                                kind="stable")].reset_index(drop=True)
        key = (ar["origin_date"].astype(str) + " " + ar["target_date"].astype(str)).to_numpy()
        y = ar["y_actual"].to_numpy(float)
        td = pd.to_datetime(ar["target_date"]).to_numpy()
        vp = cu.load_vst_params(cu.FORECAST_DIR, cc, ar["origin_date"])
        a, b = vp["a"], vp["b"]
        bench = ar[BENCH].to_numpy(float)
        bench_bc = ar[f"{BENCH}__bc"].to_numpy(float)
        t0 = time.time()
        for m, hfv in AR_DESC.items():
            if m in ar.columns:
                A_rows += test_rows(ar[m], bench, y, a, b, td, h,
                                    ar[f"{m}__bc"].to_numpy(float), bench_bc,
                                    {"country": cc, "h": h, "family": "AR", "model": m,
                                     "hf_vars": hfv, "lf_vars": ""})
        for famlab, fam in FAM_FILES.items():
            fp = os.path.join(cu.FORECAST_DIR, f"{fam}_{cc}_h{h:02d}.csv")
            dp = os.path.join(cu.FORECAST_DIR, f"{fam}_spec_dictionary_{cc}.csv")
            if not (os.path.exists(fp) and os.path.exists(dp)):
                print(f"  missing {os.path.basename(fp)} - skipped")
                continue
            fc = _aligned(fp, key)
            dct = pd.read_csv(dp, keep_default_na=False)
            dct["hf_vars"] = dct["hf_vars"].astype(str)
            dct["lf_vars"] = dct["lf_vars"].astype(str)
            specs = [s for s in dct["spec_id"] if s in fc.columns]
            tm = twin_map(dct)
            tm = tm[tm["spec_id"].isin(specs) & tm["twin_id"].isin(specs)]
            twin_of = dict(zip(tm["spec_id"], tm["twin_id"])) if REPORT_TWINS else {}
            di = dct.set_index("spec_id")
            for s in specs:
                base = {"country": cc, "h": h, "family": famlab, "model": s,
                        "hf_vars": di.at[s, "hf_vars"], "lf_vars": di.at[s, "lf_vars"]}
                f_bc = fc[f"{s}__bc"].to_numpy(float)
                A_rows += test_rows(fc[s], bench, y, a, b, td, h, f_bc, bench_bc, base)
                if s in twin_of:
                    t = twin_of[s]
                    B_rows += test_rows(fc[s], fc[t], y, a, b, td, h, f_bc,
                                        fc[f"{t}__bc"].to_numpy(float),
                                        {**base, "twin": t}, suffix="_vs_twin")
            # the family's combinations: vs benchmark (and vs the daily-only
            # gas+brent spec with REPORT_TWINS=1)
            cfp = os.path.join(cu.FORECAST_DIR, f"comb_{fam}_{cc}_h{h:02d}.csv")
            if os.path.exists(cfp):
                cb = _aligned(cfp, key)
                twin_gb = list(dct.loc[(dct.hf_vars == "gas|brent") & (dct.lf_vars == ""),
                                       "spec_id"])
                jt = twin_gb[0] if REPORT_TWINS and twin_gb and twin_gb[0] in specs else None
                for m in [c for c in ("comb_eq", "comb_trim", "comb_invmse_fam",
                                      "comb_invmse") if c in cb.columns]:
                    base = {"country": cc, "h": h, "family": f"COMB_{famlab}", "model": m,
                            "hf_vars": "comb", "lf_vars": "comb"}
                    mbc = cb[f"{m}__bc"].to_numpy(float) if f"{m}__bc" in cb.columns else None
                    A_rows += test_rows(cb[m], bench, y, a, b, td, h, mbc, bench_bc, base)
                    if jt is not None:
                        B_rows += test_rows(cb[m], fc[jt], y, a, b, td, h, mbc,
                                            fc[f"{jt}__bc"].to_numpy(float),
                                            {**base, "twin": jt}, suffix="_vs_twin")
        print(f"  h={h:02d} done in {time.time() - t0:.0f}s")
    A = pd.DataFrame(A_rows)
    B = pd.DataFrame(B_rows) if B_rows else None
    if dens is not None:
        dk = dens[["h", "period", "family", "model", "logS_mean", "CRPS_mean", "share_in_90"]]
        A = A.merge(dk, on=["h", "period", "family", "model"], how="left")
        keys = ["h", "period", "family", "model"]          # R's merge() puts the keys first
        A = A[keys + [c for c in A.columns if c not in keys]]
    A = _sort(A)
    A.to_csv(os.path.join(cu.RESULT_DIR, f"tests_vs_benchmark_{cc}.csv"), index=False)
    A[A.family.isin(["R_MIDAS_L7", "COMB_R_MIDAS_L7"])].to_csv(
        os.path.join(cu.RESULT_DIR, f"tests_l7_vs_benchmark_{cc}.csv"), index=False)
    if B is not None:
        B = _sort(B)
        B.to_csv(os.path.join(cu.RESULT_DIR, f"tests_vs_twin_{cc}.csv"), index=False)
        B[B.family.isin(["R_MIDAS_L7", "COMB_R_MIDAS_L7"])].to_csv(
            os.path.join(cu.RESULT_DIR, f"tests_l7_vs_twin_{cc}.csv"), index=False)
    print(f"  wrote tests_vs_benchmark_{cc}.csv ({len(A)} rows)" +
          (" (no twin table: REPORT_TWINS=0 or no daily-only specs)" if B is None
           else f", tests_vs_twin_{cc}.csv ({len(B)} rows)"))
    return A, B


def main():
    res = [run_country(cc) for cc in cu.eval_countries()]
    Bl = [r[1] for r in res if r[1] is not None]
    if REPORT_TWINS and Bl:
        B = pd.concat(Bl, ignore_index=True)
        B = B[B["model"].str.startswith("spec_")]
        indicators = sorted({v for s in B["lf_vars"] for v in str(s).split("|") if v})

        def share(cond, valid):
            v = cond[valid]
            return float(v.mean()) if len(v) else np.nan

        def summ(g):
            r = g["rmse_ratio_vs_twin"]
            return {"n_specs": len(g),
                    "median_rmse_ratio_vs_twin": r.median(),
                    "share_beat_twin": share(r < 1, r.notna()),
                    "share_dm_sig_better": share((g.dm_pval < .05) & (g.dm_stat < 0), g.dm_pval.notna()),
                    "share_gw_sig_better": share((g.gw_pval < .05) & (g.gw_dbar < 0), g.gw_pval.notna()),
                    "share_dm_sig_worse": share((g.dm_pval < .05) & (g.dm_stat > 0), g.dm_pval.notna()),
                    "share_gw_sig_worse": share((g.gw_pval < .05) & (g.gw_dbar > 0), g.gw_pval.notna())}
        rows = []
        for (cc, h, pn, fam), g in B.groupby(["country", "h", "period", "family"], sort=False):
            k = {"country": cc, "h": h, "period": pn, "family": fam}
            rows.append({**k, "indicator": "all", **summ(g)})
            for v in indicators:
                gi = g[g["lf_vars"].astype(str).str.split("|").apply(lambda s: v in s)]
                if len(gi):
                    rows.append({**k, "indicator": v, **summ(gi)})
        S = pd.DataFrame(rows)
        sfile = f"tests_vs_twin_summary_{'_'.join(cu.eval_countries())}.csv"
        S.to_csv(os.path.join(cu.RESULT_DIR, sfile), index=False)
        print(f"\nwrote {sfile} ({len(S)} rows)")
    print("\nDM / GW tests done.")


if __name__ == "__main__":
    main()
