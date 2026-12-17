#!/usr/bin/env python3
# =============================================================================
# PYTHON PIPELINE - ARX FREE-LAG CONTROL FAMILY
# Port of r_pipeline/midas_codes/arx_free_lags.R.
#
# Same specifications (fuel lag-1 x monthly LF indicators; SPEC_REQUIRE_LF=1
# keeps the 252 with a monthly indicator), same information set, same
# rolling window and the same iterated multi-step scheme as r_midas.py, but
# the four AR coefficients on lags {1, 2, 3, 7} are FREE and the whole model
# is estimated by OLS.  Family: "ARX".
#
# Purpose: with four lags the exp-Almon block saves only one parameter
# (delta, theta1, theta2 instead of four phi_j) and forces every implied phi_j
# to share the sign of delta.  Comparing ARX with R_MIDAS spec by spec
# separates the forecasting value of the monthly indicators from the effect
# of the lag restriction.
#
# Design per spec (all linear, OLS on the WINDOW_DAYS rolling window, on the
# window's normalised-asinh scale):
#   intercept + 18 calendar dummies + y_lag{1,2,3,7}
#   [+ one release-aware daily column per LF variable]
#   [+ gas_lag1] [+ brent_lag1]
# Multi-step: LF frozen at the origin row t0 (latest released value), fuel
# lag-1 frozen at row t0+1 (price observed at t0), calendar refreshed at
# each target date, AR cells fed with realised / previous-step values.
#
# OUTPUTS:
#   forecasts/arx_<cc>_h<h>.csv             point forecasts (+ __bc twins)
#   forecasts/arx_<cc>_h<h>_sd.csv          predictive sd (transformed scale)
#   forecasts/arx_spec_dictionary_<cc>.csv  spec -> variable membership
#   results/coefficients/arx_<cc>.csv       rolling phi_1, phi_2, phi_3, phi_7,
#                                           sum_phi, min_root_mod, <each LF>
# =============================================================================

import os
# one BLAS thread per worker process (the parallelism is over specs, as
# with R's mclapply); must be set before numpy is imported
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import time
import numpy as np
import pandas as pd
from concurrent.futures import ProcessPoolExecutor

import common_utils as cu

_CTX = {}


def _build_context(country):
    cc = "de" if country == "Germany" else "it"
    dat = cu.load_country_data(country)
    daily, monthly = dat["daily"], dat["monthly"]
    dates = daily["date"]
    n = len(daily)
    P = daily["elec_price"].to_numpy(float)   # RAW prices; transformed per window

    ar_mat, ar_cols = cu.build_ar_lags(P, cu.AR_LAGS)
    gas_lag1 = np.concatenate([[np.nan], daily["gas_log"].to_numpy()[:-1]])
    brt_lag1 = np.concatenate([[np.nan], daily["brent_log"].to_numpy()[:-1]])

    lf_names = (cu.LF_CANDIDATES_DE if country == "Germany"
                else cu.LF_CANDIDATES_IT)
    lf_mat = np.column_stack([
        cu.make_daily_lf(dates, monthly, v, cu.LF_PUB[v],
                         locf=(cu.LF_PUB[v] == cu.PUB_LAG_SURVEY))
        for v in lf_names])

    cal_mat, cal_cols = cu.build_calendar_dummies(dates, country)
    base_cols = ["intercept"] + cal_cols
    hol_set = cu.country_holidays(dates.dt.year.unique(), country)

    # Full regressor pool; each spec selects its columns.
    X_all = np.hstack([np.ones((n, 1)), cal_mat, ar_mat, lf_mat,
                       gas_lag1[:, None], brt_lag1[:, None]])
    all_cols = base_cols + ar_cols + list(lf_names) + ["gas_lag1", "brent_lag1"]

    masks = cu.build_spec_grid(cu.HF_CANDIDATES, lf_names)
    if cu.spec_require_lf() == 1:
        masks = masks[masks[lf_names].sum(axis=1) > 0]
    lim = cu.spec_limit()
    if lim < len(masks):
        masks = masks.iloc[:lim]

    origins = cu.make_origins(n, cu.WINDOW_DAYS, pre_lag_max=max(cu.AR_LAGS),
                              h_max=cu.H_MAX)
    VP = cu.vst_params_by_origin(P, origins, cu.WINDOW_DAYS)
    return {"cc": cc, "country": country, "daily": daily, "dates": dates,
            "n": n, "P": P, "VP": VP, "ar_cols": ar_cols, "lf_names": lf_names,
            "lf_mat": lf_mat, "X_all": X_all, "all_cols": all_cols,
            "base_cols": base_cols, "hol_set": hol_set, "origins": origins,
            "masks": masks}


def _init_worker(country):
    global _CTX
    _CTX = _build_context(country)


def coef_columns(lf_names):
    return [f"phi_{L}" for L in cu.AR_LAGS] + ["sum_phi", "min_root_mod"] + \
        list(lf_names)


def fit_one_spec(si):
    c = _CTX
    mk = c["masks"].iloc[si]
    lf_names = c["lf_names"]
    hf_used = [nm for v, nm in (("gas", "gas_lag1"), ("brent", "brent_lag1"))
               if mk[v] == 1]
    lf_used = [v for v in lf_names if mk[v] == 1]
    ar_cols = c["ar_cols"]
    cols = list(c["base_cols"]) + ar_cols + lf_used + hf_used
    cidx = {nm: j for j, nm in enumerate(c["all_cols"])}
    sel = [cidx[nm] for nm in cols]
    ar_idx = [cols.index(nm) for nm in ar_cols]
    lf_idx = [cols.index(nm) for nm in lf_used]
    lf_src = [lf_names.index(v) for v in lf_used]

    origins, P, VP = c["origins"], c["P"], c["VP"]
    Xs = c["X_all"][:, sel]
    n_orig = len(origins)
    coef_cols = coef_columns(lf_names)
    ci = {nm: j for j, nm in enumerate(coef_cols)}
    yhat_mat = np.full((n_orig, cu.H_MAX), np.nan)
    sigma2_mat = np.full((n_orig, cu.H_MAX), np.nan)
    coef_mat = np.full((n_orig, len(coef_cols)), np.nan)

    for oi, t0 in enumerate(origins):
        lo = t0 - cu.WINDOW_DAYS + 1
        p = {"a": VP["a"][oi], "b": VP["b"][oi]}
        Xtr = Xs[lo:t0 + 1].copy()
        Xtr[:, ar_idx] = cu.vst(Xtr[:, ar_idx], p)   # lags on the window's scale
        ytr = cu.vst(P[lo:t0 + 1], p)
        ok = cu.rows_all_finite(Xtr) & np.isfinite(ytr)
        if ok.sum() < Xtr.shape[1] + 5:
            continue
        beta, _, rank, _ = np.linalg.lstsq(Xtr[ok], ytr[ok], rcond=None)
        if rank < Xtr.shape[1]:
            continue
        res = ytr[ok] - Xtr[ok] @ beta
        phi = beta[ar_idx]
        sigma2_mat[oi] = cu.iterated_error_variance(
            cu.AR_LAGS, phi, float(np.mean(res ** 2)), cu.H_MAX)
        for j, L in enumerate(cu.AR_LAGS):
            coef_mat[oi, ci[f"phi_{L}"]] = phi[j]
        coef_mat[oi, ci["sum_phi"]] = phi.sum()
        coef_mat[oi, ci["min_root_mod"]] = cu.ar_min_root_modulus(cu.AR_LAGS, phi)
        for v, j in zip(lf_used, lf_idx):
            coef_mat[oi, ci[v]] = beta[j]

        # Forecast row at the origin's information set: calendar at t0+1
        # (refreshed per step anyway), LF frozen at row t0, fuel lag-1 at row
        # t0+1 (= price observed at t0); AR cells filled by the iterator.
        frow = Xs[t0 + 1].copy()
        if lf_used:
            frow[lf_idx] = c["lf_mat"][t0, lf_src]
        frow[ar_idx] = 0.0
        if not np.isfinite(frow).all():
            continue
        target_dates = [c["dates"].iloc[t0 + 1 + s] for s in range(cu.H_MAX)]
        yhat_mat[oi] = cu.iterated_forecast_linear(
            beta, cols, cu.vst(P[:t0 + 1], p), frow, ar_idx, cu.AR_LAGS,
            target_dates, cu.H_MAX, c["hol_set"])
    return si, yhat_mat, coef_mat, sigma2_mat


def run_country(country):
    global _CTX
    _CTX = _build_context(country)
    c = _CTX
    cc, masks, lf_names = c["cc"], c["masks"], c["lf_names"]
    spec_ids = list(masks.index)
    n_cores = cu.get_n_cores()
    print(f"\n=== ARX free-lag control (OLS, AR lags {{1,2,3,7}} free) - "
          f"{country} (n_cores={n_cores}, vst={cu.VST_MODE}) ===")
    if cu.spec_require_lf() == 1:
        print(f"  SPEC_REQUIRE_LF=1: {len(masks)} specs with a monthly indicator")
    dict_df = cu.spec_dictionary(masks, cu.HF_CANDIDATES, lf_names)
    dp = os.path.join(cu.FORECAST_DIR, f"arx_spec_dictionary_{cc}.csv")
    dict_df.to_csv(dp, index=False)
    print(f"  wrote {dp}  (specs = {len(dict_df)})")
    origins = c["origins"]
    print(f"  rolling origins: {len(origins)} "
          f"(from {c['dates'].iloc[origins[0]].date()} "
          f"to {c['dates'].iloc[origins[-1]].date()})")
    VP = c["VP"]
    cu.write_vst_params(c["dates"], origins, VP, cc)

    t0c = time.time()
    results = [None] * len(spec_ids)
    if n_cores > 1 and len(spec_ids) > 1:
        with ProcessPoolExecutor(max_workers=n_cores, initializer=_init_worker,
                                 initargs=(country,)) as ex:
            for si, ym, cm, s2 in ex.map(fit_one_spec, range(len(spec_ids))):
                results[si] = (ym, cm, s2)
    else:
        for si in range(len(spec_ids)):
            _, ym, cm, s2 = fit_one_spec(si)
            results[si] = (ym, cm, s2)
    print(f"  fitting done in {time.time() - t0c:.1f}s")

    y_lvl = c["daily"]["elec_price"].to_numpy(float)
    for h in cu.HORIZONS:
        cols, bcs, sds = {}, {}, {}
        for si, sid in enumerate(spec_ids):
            mu = results[si][0][:, h - 1]
            s2 = results[si][2][:, h - 1]
            cols[sid] = cu.vst_inv(mu, VP)
            bcs[f"{sid}__bc"] = cu.vst_inv(mu, VP, s2)       # mean forecast
            sds[sid] = np.sqrt(s2)
        cols.update(bcs)
        fp = os.path.join(cu.FORECAST_DIR, f"arx_{cc}_h{h:02d}.csv")
        nrows = cu.write_forecast_csv(fp, c["dates"], origins, h, y_lvl, cols)
        cu.write_sd_csv(os.path.join(cu.FORECAST_DIR, f"arx_{cc}_h{h:02d}_sd.csv"),
                        c["dates"], origins, h, y_lvl, sds)
        print(f"  wrote {fp}  (rows = {nrows})")

    coef_cols = coef_columns(lf_names)
    odates = c["dates"].iloc[origins].dt.strftime("%Y-%m-%d").to_numpy()
    blocks = []
    for si, sid in enumerate(spec_ids):
        blk = pd.DataFrame({"origin_date": odates, "spec_id": sid})
        for j, col in enumerate(coef_cols):
            blk[col] = results[si][1][:, j]
        blocks.append(blk)
    coef_df = pd.concat(blocks, ignore_index=True)
    coef_df = coef_df[~coef_df[coef_cols].isna().all(axis=1)]
    cp = os.path.join(cu.COEF_DIR, f"arx_{cc}.csv")
    coef_df.to_csv(cp, index=False)
    print(f"  wrote {cp}  (rows = {len(coef_df)}, cols = {coef_df.shape[1]})")
    med = ", ".join(f"{np.nanmedian(coef_df[f'phi_{L}']):.3f}" for L in cu.AR_LAGS)
    print(f"  free AR coefficients, median over windows and specs: "
          f"phi(1,2,3,7) = ({med}); sum = {np.nanmedian(coef_df.sum_phi):.3f}; "
          f"min root modulus < 1 in "
          f"{100 * np.nanmean(coef_df.min_root_mod < 1):.1f}% of windows")


def main():
    country_arg = os.environ.get("COUNTRY_NAME", "ALL")
    countries = (["Germany", "Italy"] if country_arg.upper() == "ALL"
                 else [country_arg])
    for cn in countries:
        run_country(cn)
    print("\nARX free-lag control family done.")


if __name__ == "__main__":
    main()
