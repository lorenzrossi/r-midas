#!/usr/bin/env python3
# =============================================================================
# PYTHON PIPELINE - AR(1,2,3,7) BENCHMARK FAMILY
# Port of r_pipeline/midas_codes/ar_benchmark.R.
#
# Four specifications per country and horizon h in {1,7,14,21,28}:
#   ar_dum            : AR(1,2,3,7) + calendar dummies              [BENCHMARK]
#   ar_dum_gas        : ar_dum + lag 1 of log(gas)
#   ar_dum_brent      : ar_dum + lag 1 of log(brent)
#   ar_dum_gas_brent  : ar_dum + lag 1 of both fuels
#
# Transform (v4): normalised asinh INSIDE each rolling window,
#   y = asinh((P - a) / b), a = median, b = MAD of the window's prices
# (VST_MODE selects the transform, see common_utils).  The lag matrix is
# built once on raw prices and transformed per origin with that origin's
# (a, b); forecasts are mapped back with P = a + b sinh(y_hat) (median) and
# a + b sinh(y_hat) exp(s2_h/2) (mean, "__bc").
# OLS on the rolling window; iterated multi-step (option c.1) with calendar
# refresh at the target row.
# Outputs (same layout as the R script):
#   forecasts/ar_<cc>_h<h>.csv      point forecasts (+ __bc twins)
#   forecasts/ar_<cc>_h<h>_sd.csv   predictive sd (transformed scale)
#   forecasts/vst_params_<cc>.csv   (a, b) per origin
# =============================================================================

import os
# one BLAS thread per worker process (the parallelism is over specs, as
# with R's mclapply); must be set before numpy is imported
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import time
import numpy as np

import common_utils as cu


def run_ar_country(country):
    cc = "de" if country == "Germany" else "it"
    print(f"\n=== AR benchmark - {country} (vst={cu.VST_MODE}) ===")
    dat = cu.load_country_data(country)
    daily = dat["daily"]
    dates = daily["date"]
    n = len(daily)
    P = daily["elec_price"].to_numpy(float)   # RAW prices; transformed per window

    ar_mat, ar_cols   = cu.build_ar_lags(P, cu.AR_LAGS)   # raw lagged prices
    cal_mat, cal_cols = cu.build_calendar_dummies(dates, country)
    gas_mat, gas_cols = cu.build_hf_exo_lags(daily["gas_log"].to_numpy(),
                                             "gas", 1)
    brt_mat, brt_cols = cu.build_hf_exo_lags(daily["brent_log"].to_numpy(),
                                             "brent", 1)
    hol_set = cu.country_holidays(dates.dt.year.unique(), country)

    X_full = np.hstack([np.ones((n, 1)), cal_mat, ar_mat, gas_mat, brt_mat])
    all_cols = ["intercept"] + cal_cols + ar_cols + gas_cols + brt_cols
    cidx = {c: i for i, c in enumerate(all_cols)}
    base_cols = ["intercept"] + cal_cols + ar_cols

    specs = {
        "ar_dum":           [],
        "ar_dum_gas":       gas_cols,
        "ar_dum_brent":     brt_cols,
        "ar_dum_gas_brent": gas_cols + brt_cols,
    }

    # Max lag actually used: AR {1,2,3,7} + fuel lag 1 -> 7 pre-sample days
    # suffice (referee point 11; was 14 via Q_HF).
    origins = cu.make_origins(n, cu.WINDOW_DAYS,
                              pre_lag_max=max(cu.AR_LAGS),
                              h_max=cu.H_MAX)
    n_orig = len(origins)
    print(f"  rolling origins: {n_orig} "
          f"(from {dates.iloc[origins[0]].date()} "
          f"to {dates.iloc[origins[-1]].date()})")

    # Window location / scale of the normalised asinh, one pair per origin
    # (identical for every model estimated on that window).
    VP = cu.vst_params_by_origin(P, origins, cu.WINDOW_DAYS)
    cu.write_vst_params(dates, origins, VP, cc)
    print(f"  vst params: median a = {np.median(VP['a']):.2f}, "
          f"median b = {np.median(VP['b']):.2f}")

    results = {}
    t0c = time.time()
    for spec_name, extra in specs.items():
        cols = base_cols + extra
        sel = [cidx[c] for c in cols]
        Xs = X_full[:, sel]
        ar_lag_idx = [cols.index(c) for c in ar_cols]
        yhat_mat = np.full((n_orig, cu.H_MAX), np.nan)
        # Horizon-specific forecast-error variances (referee point 3).
        sigma2_mat = np.full((n_orig, cu.H_MAX), np.nan)
        for oi, t0 in enumerate(origins):
            lo = t0 - cu.WINDOW_DAYS + 1
            p = {"a": VP["a"][oi], "b": VP["b"][oi]}
            Xtr = Xs[lo:t0 + 1].copy()
            # lags on the window's transformed scale
            Xtr[:, ar_lag_idx] = cu.vst(Xtr[:, ar_lag_idx], p)
            ytr = cu.vst(P[lo:t0 + 1], p)
            ok = np.isfinite(Xtr).all(axis=1) & np.isfinite(ytr)
            if ok.sum() < Xtr.shape[1] + 5:
                continue
            beta, _, rank, _ = np.linalg.lstsq(Xtr[ok], ytr[ok], rcond=None)
            if rank < Xtr.shape[1]:
                continue
            # One-step residual variance propagated to each horizon via
            # the fitted AR dynamics (MA psi-weights).
            res = ytr[ok] - Xtr[ok] @ beta
            phi = [beta[cols.index(c)] for c in ar_cols]
            sigma2_mat[oi] = cu.iterated_error_variance(
                cu.AR_LAGS, phi, float(np.mean(res**2)), cu.H_MAX)
            target_dates = [dates.iloc[t0 + 1 + s] for s in range(cu.H_MAX)]
            frow = Xs[t0 + 1].copy()
            frow[ar_lag_idx] = 0.0       # AR cells are filled by the iterator
            yhat_mat[oi] = cu.iterated_forecast_linear(
                beta, cols, cu.vst(P[:t0 + 1], p), frow, ar_lag_idx, cu.AR_LAGS,
                target_dates, cu.H_MAX, hol_set)
        results[spec_name] = (yhat_mat, sigma2_mat)
    print(f"  fitting done in {time.time() - t0c:.1f}s")

    y_lvl = daily["elec_price"].to_numpy(float)
    for h in cu.HORIZONS:
        cols = {}
        sds = {}
        for nm, (ymat, s2) in results.items():
            mu = ymat[:, h - 1]
            cols[nm] = cu.vst_inv(mu, VP)                  # median, EUR/MWh
            # Mean forecast: bias correction with the h-step error variance.
            cols[f"{nm}__bc"] = cu.vst_inv(mu, VP, s2[:, h - 1])
            sds[nm] = np.sqrt(s2[:, h - 1])
        fp = os.path.join(cu.FORECAST_DIR, f"ar_{cc}_h{h:02d}.csv")
        nrows = cu.write_forecast_csv(fp, dates, origins, h, y_lvl, cols)
        cu.write_sd_csv(os.path.join(cu.FORECAST_DIR, f"ar_{cc}_h{h:02d}_sd.csv"),
                        dates, origins, h, y_lvl, sds)
        print(f"  wrote {fp}  (rows = {nrows})")


def main():
    country_arg = os.environ.get("COUNTRY_NAME", "ALL")
    countries = (["Germany", "Italy"] if country_arg.upper() == "ALL"
                 else [country_arg])
    for c in countries:
        run_ar_country(c)
    print("\nAR benchmark family done.")


if __name__ == "__main__":
    main()
