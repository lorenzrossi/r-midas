#!/usr/bin/env python3
# =============================================================================
# PYTHON PIPELINE - CUMULATIVE SUM OF SQUARED-ERROR DIFFERENCES
# (Welch-Goyal 2008).  Port of r_pipeline/midas_codes/cssed_plots.R.
#
# One panel per country x horizon, x-axis = target date; a RISING line means
# the model is beating its reference.  Curves:
#   1. AR + gas + brent (ar_dum_gas_brent) vs AR benchmark
#   2. comb_invmse of each family (ARX, R_MIDAS, R_MIDAS_L7) vs AR benchmark
#   3. [REPORT_TWINS=1] each comb_invmse vs its family's daily-only gas+brent
#      twin (dashed)
#   4. R_MIDAS_L7 spec_000 (no macro) vs AR benchmark (absent with
#      SPEC_REQUIRE_LF=1)
# Subperiods shaded: crisis 2021-2022, post >= 2023.
# Outputs: RESULT_SUBDIR/cssed/cssed_<cc>_h<hh>.png and cssed_<cc>.csv
# (long: country, h, target_date, curve, value).  The Giacomini-Rossi
# fluctuation test (gr_fluctuation_<cc>.csv) gives the formal critical values.
# =============================================================================

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import common_utils as cu

OUT_DIR = os.path.join(cu.RESULT_DIR, "cssed")
os.makedirs(OUT_DIR, exist_ok=True)
REPORT_TWINS = os.environ.get("REPORT_TWINS", "0") == "1"
FAMS = {"ARX": "arx", "R_MIDAS": "r_midas", "R_MIDAS_L7": "r_midas_l7"}
COLS = {"ARX": "#1b9e77", "R_MIDAS": "#d95f02", "R_MIDAS_L7": "#7570b3"}
LTY = {1: "-", 2: "--", 3: ":"}


def read_aligned(fp, key):
    if not os.path.exists(fp):
        return None
    d = pd.read_csv(fp)
    k = d["origin_date"].astype(str) + " " + d["target_date"].astype(str)
    i = pd.Index(k).get_indexer(key)
    out = d.iloc[np.where(i >= 0, i, 0)].reset_index(drop=True)
    out.loc[i < 0, :] = np.nan
    return out


def run_country(cc):
    print(f"\n=== CSSED plots - {cc.upper()} ===")
    long = []
    for h in cu.HORIZONS:
        ar_fp = os.path.join(cu.FORECAST_DIR, f"ar_{cc}_h{h:02d}.csv")
        if not os.path.exists(ar_fp):
            continue
        ar = pd.read_csv(ar_fp)
        ar["target_date"] = pd.to_datetime(ar["target_date"])
        ar = ar.iloc[np.argsort(ar["target_date"].to_numpy(), kind="stable")].reset_index(drop=True)
        key = (ar["origin_date"].astype(str) + " " +
               ar["target_date"].dt.strftime("%Y-%m-%d")).to_numpy()
        y = ar["y_actual"].to_numpy(float)
        td = ar["target_date"]
        e_b = ar["ar_dum"].to_numpy(float) - y
        curves = {}
        if "ar_dum_gas_brent" in ar.columns:
            curves["AR + gas + brent vs AR"] = (cu.cssed(e_b, ar["ar_dum_gas_brent"] - y),
                                               "black", 1, 2)
        for famlab, fam in FAMS.items():
            cb = read_aligned(os.path.join(cu.FORECAST_DIR, f"comb_{fam}_{cc}_h{h:02d}.csv"), key)
            fc = read_aligned(os.path.join(cu.FORECAST_DIR, f"{fam}_{cc}_h{h:02d}.csv"), key)
            dp = os.path.join(cu.FORECAST_DIR, f"{fam}_spec_dictionary_{cc}.csv")
            if cb is None or fc is None or not os.path.exists(dp):
                continue
            d = pd.read_csv(dp, keep_default_na=False)
            tg = d.loc[(d.hf_vars.astype(str) == "gas|brent") & (d.lf_vars.astype(str) == ""),
                       "spec_id"]
            twin_gb = tg.iloc[0] if len(tg) else None
            if "comb_invmse" in cb.columns:
                curves[f"{famlab} comb_invmse vs AR"] = (
                    cu.cssed(e_b, cb["comb_invmse"].to_numpy(float) - y), COLS[famlab], 1, 2)
                if REPORT_TWINS and twin_gb is not None and twin_gb in fc.columns:
                    curves[f"{famlab} comb_invmse vs own gas+brent twin"] = (
                        cu.cssed(fc[twin_gb].to_numpy(float) - y,
                                 cb["comb_invmse"].to_numpy(float) - y), COLS[famlab], 2, 1.5)
            if famlab == "R_MIDAS_L7" and "spec_000" in fc.columns:
                curves["R_MIDAS_L7 spec_000 (no macro) vs AR"] = (
                    cu.cssed(e_b, fc["spec_000"].to_numpy(float) - y), COLS[famlab], 3, 2)
        if not curves:
            continue
        for nm, (v, *_r) in curves.items():
            long.append(pd.DataFrame({"country": cc, "h": h,
                                      "target_date": td.dt.strftime("%Y-%m-%d"),
                                      "curve": nm, "value": v}))
        fig, ax = plt.subplots(figsize=(1400 / 130, 800 / 130), dpi=130)
        ax.axvspan(pd.Timestamp("2021-01-01"), pd.Timestamp("2022-12-31"), color="#fde0dd", lw=0)
        ax.axvspan(pd.Timestamp("2023-01-01"), td.max(), color="#edf8e9", lw=0)
        ax.axhline(0, color="grey", lw=0.8)
        for nm, (v, col, lty, lwd) in curves.items():
            ax.plot(td, v, color=col, ls=LTY[lty], lw=lwd, label=nm)
        ax.set_xlabel("target date")
        ax.set_ylabel("cumulative (e_ref^2 - e_model^2), (EUR/MWh)^2")
        ax.set_title(f"{cc.upper()}, h = {h}: cumulative squared-error differences "
                     "(rising = model better)", fontsize=10)
        ax.legend(loc="upper left", frameon=False, fontsize=8)
        fig.tight_layout()
        fig.savefig(os.path.join(OUT_DIR, f"cssed_{cc}_h{h:02d}.png"))
        plt.close(fig)
        print(f"  h={h:02d}: {len(curves)} curves")
    if long:
        L = pd.concat(long, ignore_index=True)
        fp = os.path.join(OUT_DIR, f"cssed_{cc}.csv")
        L.to_csv(fp, index=False)
        print(f"  wrote {fp}")


def main():
    for cc in cu.eval_countries():
        run_country(cc)
    print("\nCSSED plots done.")


if __name__ == "__main__":
    main()
