#!/usr/bin/env python3
# =============================================================================
# PYTHON PIPELINE - R-MIDAS (POOLED, EXP-ALMON ON y ONLY)
# Port of r_pipeline/midas_codes/r_midas.R (with fit_r_midas_fast).
#
# Almon polynomial on the AR lag set RMIDAS_LAGS of y (default J = {1,2,3,7},
# the AR benchmark's lags; "1:7" = consecutive lags, family R_MIDAS_L7, see
# r_midas_l7.py; the actual j values enter the Almon exponent);
# gas_log_lag1 and brent_log_lag1 enter linearly; LF columns linear
# (release-aware: each monthly value usable from its release date, carried
# forward); calendar controls 6 weekday + 11 month + 1 holiday; intercept.
# Response and lags on the normalised-asinh scale of each rolling window
# (VST_MODE, common_utils section 1b).
#
# NLS: concentrated (profiled), L-BFGS-B on [-8,8] x [-8, RMIDAS_THETA2_MAX]
# (default 8 = theta2 free, U-shaped weights admissible; 0 = the earlier
# log-concave restriction), warm start from the previous origin plus the
# deterministic canonical shapes inside the box (n_starts = 7).
# SPEC_REQUIRE_LF=1 (default): only the 252 specs with a monthly indicator.
#
# Iterated multi-step (option c.1): AR-Almon feedback; LF columns frozen
# at the ORIGIN row t0 (latest released value); fuel lag-1 columns frozen at
# row origin+1 (= fuel price observed at t0); calendar refreshed at target.
#
# Outputs (same layout as the R script; <prefix> = RMIDAS_PREFIX):
#   forecasts/<prefix>_<cc>_h<h>.csv             forecasts (+ __bc twins)
#   forecasts/<prefix>_<cc>_h<h>_sd.csv          predictive sd (transformed)
#   forecasts/<prefix>_spec_dictionary_<cc>.csv
#   forecasts/vst_params_<cc>.csv
#   results/coefficients/<prefix>_<cc>.csv       delta_y, theta1, theta2,
#       phi_<j> (implied AR coefs), min_root_mod, at_bound, flag_delta_small,
#       flag_degenerate, convergence, <each LF>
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

# 7 starts = warm start + 6 canonical shapes (flat, two U-shapes, fast and
# slow decay, hump) so that both log-convex restarts are always tried.
N_STARTS_R_MIDAS = 7


# Family parametrisation (r_midas_l7.py sets these before calling main):
#   RMIDAS_LAGS   "1,2,3,7" (standard) | "1:7" (R_MIDAS_L7)
#   RMIDAS_PREFIX file prefix of every output
#   RMIDAS_FAMILY label used in the summaries
def _parse_lags(x):
    if ":" in x:
        a, b = x.split(":")
        return list(range(int(a), int(b) + 1))
    return [int(v) for v in x.split(",")]


def family_params():
    return (_parse_lags(os.environ.get("RMIDAS_LAGS", "1,2,3,7")),
            os.environ.get("RMIDAS_PREFIX", "r_midas"),
            os.environ.get("RMIDAS_FAMILY", "R_MIDAS"))


def theta2_max():
    try:
        v = float(os.environ.get("RMIDAS_THETA2_MAX", "8"))
        return v if np.isfinite(v) else 8.0
    except ValueError:
        return 8.0


THETA_LOWER = (-8.0, -8.0)
BOUND_TOL = 1e-3      # |theta - bound| below this counts as "at the bound"
DELTA_SMALL = 0.05    # |delta_y| below this: theta weakly identified
W_DEGENERATE = 0.99   # max Almon weight above this: all mass on one lag

# One-step Huber-reweighted estimation (robust to crisis-day outliers):
# RMIDAS_HUBER=1 enables it; RMIDAS_HUBER_K sets the tuning constant
# (default 1.345 = 95% Gaussian efficiency).  Identical to the R runner.
HUBER_ON = os.environ.get("RMIDAS_HUBER", "0").lower() in ("1", "true", "yes")
try:
    HUBER_K = float(os.environ.get("RMIDAS_HUBER_K", "1.345"))
    if not np.isfinite(HUBER_K) or HUBER_K <= 0:
        HUBER_K = 1.345
except ValueError:
    HUBER_K = 1.345

_CTX = {}


def _build_context(country):
    cc = "de" if country == "Germany" else "it"
    dat = cu.load_country_data(country)
    daily = dat["daily"]
    monthly = dat["monthly"]
    dates = daily["date"]
    n = len(daily)
    P = daily["elec_price"].to_numpy(float)   # RAW prices; transformed per window
    rm_lags, prefix, family = family_params()

    # Almon AR block over the lag set RM_LAGS (raw lagged prices, transformed
    # per origin with that window's (a, b)).
    ar_mat, _ = cu.build_ar_lags(P, rm_lags)

    gas_lag1 = np.concatenate([[np.nan], daily["gas_log"].to_numpy()[:-1]])
    brt_lag1 = np.concatenate([[np.nan], daily["brent_log"].to_numpy()[:-1]])

    lf_names = (cu.LF_CANDIDATES_DE if country == "Germany"
                else cu.LF_CANDIDATES_IT)
    lf_mat = np.column_stack([
        cu.make_daily_lf(dates, monthly, v, cu.LF_PUB[v],
                         locf=(cu.LF_PUB[v] == cu.PUB_LAG_SURVEY))
        for v in lf_names])

    cal_mat, cal_cols = cu.build_calendar_dummies(dates, country)
    X_base = np.hstack([np.ones((n, 1)), cal_mat])
    base_cols = ["intercept"] + cal_cols
    hol_set = cu.country_holidays(dates.dt.year.unique(), country)

    # Max lag actually used: the Almon block on RM_LAGS and fuel lag 1.
    origins = cu.make_origins(n, cu.WINDOW_DAYS,
                              pre_lag_max=max(rm_lags),
                              h_max=cu.H_MAX)
    masks = cu.build_spec_grid(cu.HF_CANDIDATES, lf_names)
    if cu.spec_require_lf() == 1:
        masks = masks[masks[lf_names].sum(axis=1) > 0]
    lim = cu.spec_limit()
    if lim < len(masks):
        masks = masks.iloc[:lim]
    # Normalised-asinh location / scale per origin (identical to the values
    # written by ar_benchmark: same windows, same prices).
    VP = cu.vst_params_by_origin(P, origins, cu.WINDOW_DAYS)

    return {"cc": cc, "country": country, "daily": daily, "dates": dates,
            "n": n, "P": P, "VP": VP, "rm_lags": rm_lags, "prefix": prefix,
            "family": family, "theta_upper": (8.0, theta2_max()),
            "ar_mat": ar_mat, "gas_lag1": gas_lag1,
            "brt_lag1": brt_lag1, "lf_names": lf_names, "lf_mat": lf_mat,
            "X_base": X_base, "base_cols": base_cols, "hol_set": hol_set,
            "origins": origins, "masks": masks,
            "discount": cu.discount_lambda()}


def _init_worker(country):
    global _CTX
    _CTX = _build_context(country)


def fit_one_spec(si):
    c = _CTX
    masks = c["masks"]
    sid = masks.index[si]
    mk = masks.iloc[si]
    lf_names = c["lf_names"]
    hf_used = [v for v in ("gas", "brent") if mk[v] == 1]
    lf_used = [v for v in lf_names if mk[v] == 1]
    lf_idx = [lf_names.index(v) for v in lf_used]

    origins = c["origins"]
    P = c["P"]
    VP = c["VP"]
    rm_lags = c["rm_lags"]
    th_up = c["theta_upper"]
    n_orig = len(origins)
    coef_cols = coef_columns(rm_lags, lf_names)
    ci = {nm: j for j, nm in enumerate(coef_cols)}
    yhat_mat = np.full((n_orig, cu.H_MAX), np.nan)
    coef_mat = np.full((n_orig, len(coef_cols)), np.nan)
    # Horizon-specific forecast-error variances (referee point 3).
    sigma2_mat = np.full((n_orig, cu.H_MAX), np.nan)
    theta_warm = None

    lin_cols = list(c["base_cols"]) + lf_used + \
        ([f"{v}_lag1" for v in hf_used])

    for oi, t0 in enumerate(origins):
        lo = t0 - cu.WINDOW_DAYS + 1
        sl = slice(lo, t0 + 1)
        p_o = {"a": VP["a"][oi], "b": VP["b"][oi]}   # this window's (a, b)
        ywin = cu.vst(P[sl], p_o)                    # asinh((P - a)/b)
        Zwin = cu.vst(c["ar_mat"][sl], p_o)          # lags on the same scale

        parts = [c["X_base"][sl]]
        if lf_used:
            parts.append(c["lf_mat"][sl][:, lf_idx])
        if "gas" in hf_used:
            parts.append(c["gas_lag1"][sl].reshape(-1, 1))
        if "brent" in hf_used:
            parts.append(c["brt_lag1"][sl].reshape(-1, 1))
        X_lin = np.hstack(parts)

        keep = np.isfinite(X_lin).all(axis=1) & \
            np.isfinite(Zwin).all(axis=1) & np.isfinite(ywin)
        if keep.sum() < X_lin.shape[1] + 3:
            continue
        Xf = X_lin[keep]
        yf = ywin[keep]
        Zf = Zwin[keep]
        # Unweighted copies: the bias-correction variance is recomputed on
        # these raw rows after the (possibly weighted) fit (referee point 4).
        Xf_raw, yf_raw, Zf_raw = Xf, yf, Zf
        if c["discount"] < 1:
            sw = np.sqrt(c["discount"] ** (t0 - np.arange(lo, t0 + 1)))[keep]
            Xf = Xf * sw[:, None]
            yf = yf * sw
            Zf = Zf * sw[:, None]

        if theta_warm is not None and len(theta_warm) != 2:
            theta_warm = None
        fit = cu.fit_r_midas_fast(yf, {"y_lags": Zf}, Xf, lin_cols,
                                  theta_init=theta_warm,
                                  theta_upper_block=th_up,
                                  optim_maxit=2000, optim_factr=5e8,
                                  n_starts=N_STARTS_R_MIDAS,
                                  lag_sets={"y_lags": rm_lags})
        if fit is None:
            continue

        # Optional one-step Huber reweighting (RMIDAS_HUBER=1).  NOTE:
        # when RMIDAS_DISCOUNT is also active the Huber residuals are
        # computed on the DISCOUNTED observations (state explicitly in
        # the methodology if both are enabled).  Compute the
        # stage-1 in-window residuals, build Huber weights (k = HUBER_K *
        # MAD/0.6745) and refit ONCE with sqrt(w)-scaled rows (same WLS
        # row-scaling trick as the discount).  Warm-started single start.
        if HUBER_ON:
            w_alm = cu.exp_almon_weights_j(rm_lags,
                                           fit["theta"]["y_lags"])
            z_in = Zf @ w_alm
            beta_vec = np.array([fit["beta_lin"][cn] for cn in lin_cols])
            yhat_in = Xf @ beta_vec + fit["delta"]["y_lags"] * z_in
            hw = cu.huber_weights(yf - yhat_in, HUBER_K)
            if hw is not None:
                swh = np.sqrt(hw)
                fit2 = cu.fit_r_midas_fast(
                    yf * swh, {"y_lags": Zf * swh[:, None]},
                    Xf * swh[:, None], lin_cols,
                    theta_init=fit["theta"]["y_lags"],
                    theta_upper_block=th_up,
                    optim_maxit=2000, optim_factr=5e8, n_starts=1,
                    lag_sets={"y_lags": rm_lags})
                if fit2 is not None:
                    fit = fit2
        theta_warm = fit["theta"]["y_lags"]

        # Bias-correction variance (referee points 3 and 4): one-step
        # residual variance on the ORIGINAL unweighted rows, propagated to
        # each horizon through the fitted AR dynamics phi_j = delta*b(j).
        w_bc = cu.exp_almon_weights_j(rm_lags, fit["theta"]["y_lags"])
        z_bc = Zf_raw @ w_bc
        beta_v = np.array([fit["beta_lin"][cn] for cn in lin_cols])
        res_bc = yf_raw - (Xf_raw @ beta_v
                           + fit["delta"]["y_lags"] * z_bc)
        phi_bc = fit["delta"]["y_lags"] * w_bc
        sigma2_mat[oi] = cu.iterated_error_variance(
            rm_lags, phi_bc, float(np.mean(res_bc**2)), cu.H_MAX)

        # Rolling record: total AR loading, Almon shape, implied AR
        # coefficients phi_j = delta * b(j; theta), stability diagnostic
        # (min root modulus, > 1 = stationary), optimizer / identification
        # flags and the LF loadings.
        th = np.asarray(fit["theta"]["y_lags"], float)
        dlt = fit["delta"]["y_lags"]
        coef_mat[oi, ci["delta_y"]] = dlt
        coef_mat[oi, ci["theta1"]] = th[0]
        coef_mat[oi, ci["theta2"]] = th[1]
        for j, L in enumerate(rm_lags):
            coef_mat[oi, ci[f"phi_{L}"]] = phi_bc[j]
        coef_mat[oi, ci["min_root_mod"]] = cu.ar_min_root_modulus(rm_lags, phi_bc)
        coef_mat[oi, ci["at_bound"]] = float(
            np.any((np.abs(th - np.array(THETA_LOWER)) < BOUND_TOL) |
                   (np.abs(th - np.array(th_up)) < BOUND_TOL)))
        coef_mat[oi, ci["flag_delta_small"]] = float(abs(dlt) < DELTA_SMALL)
        coef_mat[oi, ci["flag_degenerate"]] = float(np.max(w_bc) > W_DEGENERATE)
        coef_mat[oi, ci["convergence"]] = fit["convergence"]
        for v in lf_used:
            b = fit["beta_lin"].get(v, np.nan)
            if np.isfinite(b):
                coef_mat[oi, ci[v]] = b

        row_parts = [c["X_base"][t0 + 1]]
        if lf_used:
            # Low-frequency information available at the forecast origin.
            row_parts.append(c["lf_mat"][t0][lf_idx])
        if "gas" in hf_used:
            row_parts.append([c["gas_lag1"][t0 + 1]])
        if "brent" in hf_used:
            row_parts.append([c["brt_lag1"][t0 + 1]])
        X_lin_row = np.concatenate([np.atleast_1d(p) for p in row_parts])
        if not np.isfinite(X_lin_row).all():
            continue

        target_dates = [c["dates"].iloc[t0 + 1 + s] for s in range(cu.H_MAX)]
        yhat_mat[oi] = cu.iterated_forecast_r_midas(
            fit, {"y_lags": c["ar_mat"]}, X_lin_row, lin_cols,
            cu.vst(P[:t0 + 1], p_o), t0, target_dates,   # origin's scale
            ar_block_name="y_lags", hf_block_names=(),
            h_max=cu.H_MAX, holiday_set=c["hol_set"],
            lag_sets={"y_lags": rm_lags})
    return si, yhat_mat, coef_mat, sigma2_mat


def coef_columns(rm_lags, lf_names):
    return (["delta_y", "theta1", "theta2"] + [f"phi_{L}" for L in rm_lags] +
            ["min_root_mod", "at_bound", "flag_delta_small", "flag_degenerate",
             "convergence"] + list(lf_names))


def run_country(country):
    global _CTX
    _CTX = _build_context(country)
    c = _CTX
    cc = c["cc"]
    masks = c["masks"]
    spec_ids = list(masks.index)
    lf_names = c["lf_names"]
    n_cores = cu.get_n_cores()
    rm_lags, prefix, family = c["rm_lags"], c["prefix"], c["family"]
    VP = c["VP"]
    print(f"\n=== {family} (Almon on y lags {{{','.join(map(str, rm_lags))}}}, "
          f"linear HF) - {country} (n_cores={n_cores}, n_starts={N_STARTS_R_MIDAS}, "
          f"theta2_max={c['theta_upper'][1]:g}, vst={cu.VST_MODE}) ===")
    if cu.spec_require_lf() == 1:
        print(f"  SPEC_REQUIRE_LF=1: {len(masks)} specs with a monthly indicator")

    dict_df = cu.spec_dictionary(masks, cu.HF_CANDIDATES, lf_names)
    dp = os.path.join(cu.FORECAST_DIR, f"{prefix}_spec_dictionary_{cc}.csv")
    dict_df.to_csv(dp, index=False)
    print(f"  wrote {dp}  (specs = {len(dict_df)})")
    origins = c["origins"]
    print(f"  rolling origins: {len(origins)} "
          f"(from {c['dates'].iloc[origins[0]].date()} "
          f"to {c['dates'].iloc[origins[-1]].date()})")
    cu.write_vst_params(c["dates"], origins, VP, cc)

    t0c = time.time()
    results = [None] * len(spec_ids)
    if n_cores > 1 and len(spec_ids) > 1:
        with ProcessPoolExecutor(max_workers=n_cores,
                                 initializer=_init_worker,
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
        cols = {}
        bcs = {}
        sds = {}
        for si, sid in enumerate(spec_ids):
            mu = results[si][0][:, h - 1]
            s2 = results[si][2]
            cols[sid] = cu.vst_inv(mu, VP)                     # median, EUR/MWh
            # Mean forecast: inverse-transform correction with the h-step
            # error variance (column h-1).
            bcs[f"{sid}__bc"] = cu.vst_inv(mu, VP, s2[:, h - 1])
            sds[sid] = np.sqrt(s2[:, h - 1])
        cols.update(bcs)                                       # R column order
        fp = os.path.join(cu.FORECAST_DIR, f"{prefix}_{cc}_h{h:02d}.csv")
        nrows = cu.write_forecast_csv(fp, c["dates"], origins, h, y_lvl, cols)
        cu.write_sd_csv(os.path.join(cu.FORECAST_DIR, f"{prefix}_{cc}_h{h:02d}_sd.csv"),
                        c["dates"], origins, h, y_lvl, sds)
        print(f"  wrote {fp}  (rows = {nrows})")

    coef_cols = coef_columns(rm_lags, lf_names)
    blocks = []
    odates = c["dates"].iloc[origins].dt.strftime("%Y-%m-%d").to_numpy()
    for si, sid in enumerate(spec_ids):
        cm = results[si][1]
        blk = pd.DataFrame({"origin_date": odates, "spec_id": sid})
        for j, col in enumerate(coef_cols):
            blk[col] = cm[:, j]
        blocks.append(blk)
    coef_df = pd.concat(blocks, ignore_index=True)
    coef_df = coef_df[~coef_df[coef_cols].isna().all(axis=1)]
    cp = os.path.join(cu.COEF_DIR, f"{prefix}_{cc}.csv")
    coef_df.to_csv(cp, index=False)
    print(f"  wrote {cp}  (rows = {len(coef_df)})")

    # Almon-shape / optimizer diagnostics across all (origin, spec) windows.
    def pct(x):
        x = np.asarray(x, float)
        return f"{100 * np.nanmean(x):.1f}%"
    cd = coef_df
    phis = ", ".join(f"{np.nanmedian(cd[f'phi_{L}']):.3f}" for L in rm_lags)
    print(f"  theta diagnostics ({len(cd)} windows): U-shape (theta2 > 0) "
          f"{pct(cd.theta2 > 0)} | at box bound {pct(cd.at_bound == 1)} | "
          f"delta_small {pct(cd.flag_delta_small == 1)} | degenerate weights "
          f"{pct(cd.flag_degenerate == 1)} | optim code 1 (iteration limit) "
          f"{pct(cd.convergence == 1)}")
    print(f"  median theta = ({np.nanmedian(cd.theta1):.2f}, "
          f"{np.nanmedian(cd.theta2):.2f}); median implied "
          f"phi({','.join(map(str, rm_lags))}) = ({phis}); median delta = "
          f"{np.nanmedian(cd.delta_y):.3f}; min root modulus < 1 in "
          f"{pct(cd.min_root_mod < 1)}")


def main():
    country_arg = os.environ.get("COUNTRY_NAME", "ALL")
    countries = (["Germany", "Italy"] if country_arg.upper() == "ALL"
                 else [country_arg])
    for cn in countries:
        run_country(cn)
    rm_lags, _, family = family_params()
    print(f"\n{family} (Almon on y lags {{{','.join(map(str, rm_lags))}}}, "
          "linear HF) done.")


if __name__ == "__main__":
    main()
