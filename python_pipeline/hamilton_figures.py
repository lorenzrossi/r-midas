#!/usr/bin/env python3
# =============================================================================
# PYTHON PIPELINE - co-movement figures with the Hamilton (2018) regression filter
# Port of r_pipeline/midas_codes/hamilton_figures.R (fixes_tests_and_hamilton.md,
# Part B).  Replaces the HP-filter figures bci_hodaily_de / bci_hpdaly_it,
# ipi_hpdaily_{de,it}, pmi_hpdaily_{de,it}.
#
#   cycle_{t+h} = residual of y_{t+h} on (1, y_t, ..., y_{t-p+1}),  h = 24, p = 12
#   (Hamilton 2018, REStat: two-year horizon, one year of lags, monthly data;
#   with p = 12 lags and h a multiple of 12 the projection also absorbs a
#   deterministic seasonal pattern).
#
# Price: log of the MONTHLY AVERAGE of the daily price (data_v4/prices_<cc>_daily.csv),
# cycle in 100 x log points.  Surveys (ifo, IESI, PMIs): levels, as they enter
# the models.  IPI sub-indices: Hamilton cycle of the log index, same h, p.
# Shading: euro-area recessions of the CEPR-EABCN Euro Area Business Cycle
# Dating Committee (peak excluded, trough included): 2008Q2-2009Q2,
# 2011Q4-2013Q1, 2020Q1-2020Q2; no recession dated after 2020Q2 (statement of
# 14 March 2024).  The Committee dates the euro area only, not single countries.
#
# Usage: python hamilton_figures.py   -> <project>/img/*_hamilton_<cc>.{pdf,png}
# Env: HAM_DATA (r_pipeline/midas_codes/data_v4), HAM_OUT (project img/ folder),
#      HAM_CSV=1 also writes the plotted series (<name>.csv) for checks.
# =============================================================================
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.environ.get("HAM_DATA", os.path.normpath(
    os.path.join(HERE, "..", "r_pipeline", "midas_codes", "data_v4")))
OUT = os.environ.get("HAM_OUT", os.path.normpath(os.path.join(HERE, "..", "..", "img")))
os.makedirs(OUT, exist_ok=True)
H_HAM, P_HAM = 24, 12
WRITE_CSV = os.environ.get("HAM_CSV", "0") == "1"


def hamilton_cycle(y, h=H_HAM, p=P_HAM):
    """Hamilton (2018) regression filter, aligned with y: NaN for the first
    p + h - 1 months.  OLS of y_{t+h} on (1, y_t, ..., y_{t-p+1})."""
    y = np.asarray(y, float)
    n = len(y)
    assert np.all(np.isfinite(y)) and n > p + h + p
    rows = np.arange(n - p - h + 1)                          # 0-based start of each lag block
    X = np.column_stack([np.ones(len(rows))] +
                        [y[rows + p - 1 - k] for k in range(p)])   # y_t, ..., y_{t-p+1}
    yy = y[rows + p - 1 + h]
    beta, *_ = np.linalg.lstsq(X, yy, rcond=None)
    return np.concatenate([np.full(p + h - 1, np.nan), yy - X @ beta])


REC = [("2008-04-01", "2009-06-30"), ("2011-10-01", "2013-03-31"), ("2020-01-01", "2020-06-30")]
LAB = {"ifo_bci_de": "ifo Business Climate Index", "iesi_it": "Istat Economic Sentiment Indicator (IESI)",
       "pmi_mfg_de": "PMI manufacturing", "pmi_serv_de": "PMI services",
       "pmi_mfg_it": "PMI manufacturing", "pmi_serv_it": "PMI services",
       "Manufacturing": "IPI manufacturing", "Consumer_Goods": "IPI consumer goods",
       "Electricity_Gas_Steam": "IPI energy (electricity, gas, steam)"}
COLS = ["#d95f02", "#1b9e77", "#7570b3"]


def monthly_price(cc):
    d = pd.read_csv(os.path.join(DATA, f"prices_{cc}_daily.csv"))
    d["month"] = pd.to_datetime(d["date"]).dt.to_period("M").dt.to_timestamp()
    pm = d.groupby("month")["elec_price"].mean()
    return pd.DataFrame({"month": pm.index, "price": pm.to_numpy(float)})


def monthly_ind(cc):
    m = pd.read_csv(os.path.join(DATA, f"dataset_{cc}_m.csv"))
    m["month"] = pd.to_datetime(m["date"]).dt.to_period("M").dt.to_timestamp()
    return m


def one_panel(fig, cc, vars_, cyc_ind, right_lab, main):
    pr, mi = monthly_price(cc), monthly_ind(cc)
    assert (pr.price > 0).all()
    pr["cycle"] = 100 * hamilton_cycle(np.log(pr.price.to_numpy()))
    df = pr.merge(mi[["month"] + vars_], on="month", how="left")
    R = np.column_stack([100 * hamilton_cycle(np.log(df[v].to_numpy(float))) if cyc_ind
                         else df[v].to_numpy(float) for v in vars_])
    keep = np.isfinite(df.cycle.to_numpy())
    df, R = df[keep].reset_index(drop=True), R[keep]
    ax = fig.add_subplot(111)
    for s, e in REC:
        ax.axvspan(pd.Timestamp(s), pd.Timestamp(e), color="#e0e0e0", lw=0)
    ax.axhline(0, color="grey", ls=":", lw=0.8)
    l0, = ax.plot(df.month, df.cycle, color="black", lw=1.4,
                  label="electricity price, Hamilton cycle (left axis)")
    ax.set_ylabel("electricity price cycle (100 x log deviation)")
    ax.set_title(main, fontsize=10)
    ax.xaxis.set_major_locator(mdates.YearLocator())
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    ax.tick_params(axis="x", labelsize=8)
    ax.set_xlim(df.month.min(), df.month.max())
    ax2 = ax.twinx()
    hs = [l0]
    for j, v in enumerate(vars_):
        l, = ax2.plot(df.month, R[:, j], color=COLS[j], lw=1.4, label=LAB[v])
        hs.append(l)
    ax2.set_ylabel(right_lab)
    ax.legend(handles=hs, loc="lower left", frameon=False, fontsize=7.5)
    out = df[["month", "price", "cycle"]].copy()
    for j, v in enumerate(vars_):
        out[v] = R[:, j]
    return out


def figure(name, code, w=9, h=4.2):
    f = plt.figure(figsize=(w, h))
    df = code(f)
    f.tight_layout()
    f.savefig(os.path.join(OUT, name + ".pdf"))
    f.savefig(os.path.join(OUT, name + ".png"), dpi=150)
    plt.close(f)
    if WRITE_CSV:
        df.assign(month=df.month.dt.strftime("%Y-%m-%d")).to_csv(
            os.path.join(OUT, name + ".csv"), index=False)
    print(f"{name}: {df.month.min():%b %Y} -- {df.month.max():%b %Y} ({len(df)} months)")


CN = {"de": "Germany", "it": "Italy"}


def main():
    figure("bci_hamilton_de", lambda f: one_panel(f, "de", ["ifo_bci_de"], False, "ifo index",
                                                  "Germany: ifo Business Climate Index"))
    figure("bci_hamilton_it", lambda f: one_panel(f, "it", ["iesi_it"], False, "IESI (2021 = 100)",
                                                  "Italy: Istat Economic Sentiment Indicator (IESI)"))
    for cc in ("de", "it"):
        figure(f"ipi_hamilton_{cc}", lambda f, cc=cc: one_panel(
            f, cc, ["Manufacturing", "Consumer_Goods", "Electricity_Gas_Steam"], True,
            "IPI, Hamilton cycle (100 x log deviation)", f"{CN[cc]}: industrial production sub-indices"))
        figure(f"pmi_hamilton_{cc}", lambda f, cc=cc: one_panel(
            f, cc, [f"pmi_mfg_{cc}", f"pmi_serv_{cc}"], False, "PMI (50 = no change)",
            f"{CN[cc]}: Purchasing Managers' Indices"))


if __name__ == "__main__":
    main()
