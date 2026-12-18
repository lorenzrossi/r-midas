# =============================================================================
# PYTHON PIPELINE - COMMON UTILITIES
#
# Line-by-line port of r_pipeline/midas_codes/common_utils.R (including
# fit_r_midas_fast.R).  Same constants, same transformations, same
# publication-aware LF alignment, same calendar controls, same DM-HLN test,
# same concentrated NLS (FWL-accelerated, deterministic shape restarts) and
# the same iterated multi-step forecasting conventions (option c.1).
#
# Transformations (Weron 2014 style):
#   elec_price   : variance-stabilising transform selected by VST_MODE
#                  (v4 default: normalised asinh inside each rolling window,
#                  asinh((P - a)/b), a = median, b = MAD of the window;
#                  Uniejewski-Weron-Ziel 2018), see section 1b
#   gas/brent    : log
#   IPI series   : dlog      PMI/IFO/ISTAT/IESI : full-sample z-score (ddof=1)
#
# Env knobs honoured (same names as the R pipeline):
#   WINDOW_DAYS      rolling window length in days     (default 3650)
#   N_CORES          worker processes                  (default cpu-1)
#   SPEC_LIMIT       truncate the spec grid            (default 256)
#   SPEC_REQUIRE_LF  1 = only the 252 specs with a monthly indicator (default 1)
#   RMIDAS_DISCOUNT  discounted WLS lambda             (default 1 = off)
#   VST_MODE         normalized | asinh (alias raw) | log | level
#   LF_IT_SURVEY     iesi_it (default) | istat_bci_it
#   RESULT_SUBDIR    output folder of the evaluation stages (default results)
#   COUNTRY_NAME     Germany | Italy | ALL
#   V2_DATA_DIR      input folder (default r_pipeline/midas_codes/data_v4)
#   PY_RUN_DIR       python-only: folder that receives forecasts/ and
#                    results/ (default: this folder), the counterpart of the
#                    R run folders estimation_v4*/
#   ORIGIN_LIMIT     python-only: use only the first N rolling origins
#                    (quick tests / validation against the R outputs)
# =============================================================================

import os
import numpy as np
import pandas as pd
from scipy.optimize import minimize

# -----------------------------------------------------------------------------
# 0. PATHS AND PARALLEL HELPERS
# -----------------------------------------------------------------------------
PIPE_DIR = os.path.dirname(os.path.abspath(__file__))


def default_data_dir():
    env = os.environ.get("V2_DATA_DIR", "")
    if env and os.path.isdir(env):
        return env
    # v4: data_v4 (real weekends, IESI for Italy), the folder the R run
    # folders estimation_v4*/ link to as data/
    cand = os.path.normpath(os.path.join(
        PIPE_DIR, "..", "r_pipeline", "midas_codes", "data_v4"))
    return cand


RUN_DIR      = os.environ.get("PY_RUN_DIR", "") or PIPE_DIR
FORECAST_DIR = os.path.join(RUN_DIR, "forecasts")
# Evaluation stages write into RESULT_SUBDIR (default "results"), as in R;
# the rolling coefficients always go to results/coefficients.
RESULT_DIR   = os.path.join(RUN_DIR, os.environ.get("RESULT_SUBDIR", "results"))
COEF_DIR     = os.path.join(RUN_DIR, "results", "coefficients")
for _d in (FORECAST_DIR, RESULT_DIR, COEF_DIR):
    os.makedirs(_d, exist_ok=True)


def get_n_cores():
    raw = os.environ.get("N_CORES", "")
    if raw:
        try:
            n = int(raw)
            if n >= 1:
                return n
        except ValueError:
            pass
    return max(1, (os.cpu_count() or 2) - 1)


# -----------------------------------------------------------------------------
# 1. CONSTANTS  (identical to common_utils.R)
# -----------------------------------------------------------------------------
AR_LAGS  = [1, 2, 3, 7]
HORIZONS = [1, 7, 14, 21, 28]
H_MAX    = max(HORIZONS)
Q_HF     = 14
PUB_LAG_IPI    = 2
PUB_LAG_SURVEY = 1

HF_CANDIDATES    = ["gas", "brent"]
LF_CANDIDATES_DE = ["pmi_mfg_de", "pmi_serv_de", "ifo_bci_de",
                    "Consumer_Goods", "Manufacturing", "Energy"]
# Italian survey indicator (v4): the ISTAT economic sentiment indicator
# (iesi_it, composite) by default; LF_IT_SURVEY=istat_bci_it switches back to
# the manufacturing confidence climate (robustness run / v3 data).
LF_IT_SURVEY = os.environ.get("LF_IT_SURVEY", "iesi_it")
if LF_IT_SURVEY not in ("iesi_it", "istat_bci_it"):
    LF_IT_SURVEY = "iesi_it"
LF_CANDIDATES_IT = ["pmi_mfg_it", "pmi_serv_it", LF_IT_SURVEY,
                    "Consumer_Goods", "Manufacturing", "Energy"]
# Publication-lag class of every monthly indicator (legacy calendar-lag mode
# of make_daily_lf and the survey / IPI distinction) = LF_PUB_LAG in R.
LF_PUB = {
    "pmi_mfg_de": PUB_LAG_SURVEY, "pmi_serv_de": PUB_LAG_SURVEY,
    "ifo_bci_de": PUB_LAG_SURVEY,
    "pmi_mfg_it": PUB_LAG_SURVEY, "pmi_serv_it": PUB_LAG_SURVEY,
    "istat_bci_it": PUB_LAG_SURVEY, "iesi_it": PUB_LAG_SURVEY,
    "Consumer_Goods": PUB_LAG_IPI, "Manufacturing": PUB_LAG_IPI,
    "Energy": PUB_LAG_IPI,
}


def window_days():
    raw = os.environ.get("WINDOW_DAYS", "")
    try:
        v = int(raw)
        if v >= 365:
            return v
    except ValueError:
        pass
    return 3650


WINDOW_DAYS = window_days()


def discount_lambda():
    try:
        v = float(os.environ.get("RMIDAS_DISCOUNT", "1"))
        if np.isfinite(v) and 0 < v <= 1:
            return v
    except ValueError:
        pass
    return 1.0


def spec_limit():
    try:
        v = int(os.environ.get("SPEC_LIMIT", "256"))
        if v > 0:
            return v
    except ValueError:
        pass
    return 256


def spec_require_lf():
    """SPEC_REQUIRE_LF=1 (default, TODO_v4c item 0): estimate only the specs
    with at least one monthly indicator (252 of 256); ids are not renumbered."""
    try:
        return int(os.environ.get("SPEC_REQUIRE_LF", "1"))
    except ValueError:
        return 1


def eval_countries():
    """Countries evaluated by the post-estimation stages (follows
    COUNTRY_NAME, so an Italy-only folder does not look for German files)."""
    c = os.environ.get("COUNTRY_NAME", "ALL")
    return {"Germany": ["de"], "Italy": ["it"]}.get(c, ["de", "it"])


# -----------------------------------------------------------------------------
# 1b. VARIANCE-STABILISING TRANSFORM z = g(P)  (= section 1b of common_utils.R)
#     Every model is linear and Gaussian on the z scale; VST_MODE selects g:
#       normalized  asinh((P - a)/b), a = median, b = MAD of the rolling
#                   window (Uniejewski-Weron-Ziel 2018; v4 default, no
#                   look-ahead: (a, b) use data up to the origin only)
#       asinh       asinh(P)        (v3 transform; alias "raw")
#       log         log(P)          (positive prices only)
#       level       P               (no transform, no retransformation bias)
#     Median forecast = g^-1(mu); mean forecast ("__bc") uses the h-step
#     variance s2 on the z scale: E[a + b sinh z] = a + b sinh(mu) e^{s2/2},
#     E[e^z] = e^{mu + s2/2}, level: mu.  (a, b) are 0, 1 outside normalized.
# -----------------------------------------------------------------------------
def _read_vst_mode():
    m = os.environ.get("VST_MODE", "normalized").lower()
    if m == "raw":
        m = "asinh"                                # backward-compatible alias
    if m not in ("normalized", "asinh", "log", "level"):
        raise ValueError(f"VST_MODE must be normalized|asinh|log|level, got {m}")
    return m


VST_MODE = _read_vst_mode()


def set_vst_mode(mode):
    """Switch the transform inside one process (error_split: one per country)."""
    global VST_MODE
    VST_MODE = "asinh" if mode == "raw" else mode


def _mad(x):
    """R stats::mad: 1.4826 * median(|x - median(x)|), NA removed."""
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if x.size == 0:
        return np.nan
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def vst_params(P):
    if VST_MODE != "normalized":
        return {"a": 0.0, "b": 1.0}                # (a, b) only used by normalized
    P = np.asarray(P, float)
    a = float(np.nanmedian(P))
    b = _mad(P)                                    # already scaled by 1.4826
    if not np.isfinite(b) or b <= 0:
        b = float(np.nanstd(P, ddof=1))
    if not np.isfinite(b) or b <= 0:
        b = 1.0
    return {"a": a, "b": b}


def vst(P, p):
    P = np.asarray(P, float)
    if VST_MODE == "normalized":
        return np.arcsinh((P - p["a"]) / p["b"])
    if VST_MODE == "asinh":
        return np.arcsinh(P)
    if VST_MODE == "log":
        if np.any(P[np.isfinite(P)] <= 0):
            raise ValueError("VST_MODE=log needs strictly positive prices")
        return np.log(P)
    return P.copy()


def vst_inv(z, p, s2=0.0):
    """g^-1 with the mean correction e^{s2/2}; p["a"], p["b"] may be arrays
    aligned with z (one pair per origin).  s2 = 0 gives the median."""
    z = np.asarray(z, float)
    s2 = np.asarray(s2, float)
    if VST_MODE == "normalized":
        return np.asarray(p["a"]) + np.asarray(p["b"]) * np.sinh(z) * np.exp(s2 / 2)
    if VST_MODE == "asinh":
        return np.sinh(z) * np.exp(s2 / 2)
    if VST_MODE == "log":
        return np.exp(z + s2 / 2)
    return z + 0 * s2


def _col(v, z):
    """(a, b) per origin recycled down the rows of a matrix z (R recycling)."""
    v = np.asarray(v, float)
    if z.ndim == 2 and v.ndim == 1 and v.size == z.shape[0]:
        return v[:, None]
    return v


def vst_inv0(z, a, b):
    """Inverse WITHOUT mean correction, vectorised over matrices."""
    z = np.asarray(z, float)
    if VST_MODE == "normalized":
        return _col(a, z) + _col(b, z) * np.sinh(z)
    if VST_MODE == "asinh":
        return np.sinh(z)
    if VST_MODE == "log":
        return np.exp(z)
    return z


def vst_logjac(u, a, b):
    """log g'(u): Jacobian of the density on the price scale (log score)."""
    u = np.asarray(u, float)
    if VST_MODE == "normalized":
        return -0.5 * np.log((u - a) ** 2 + np.asarray(b, float) ** 2)
    if VST_MODE == "asinh":
        return -0.5 * np.log(u ** 2 + 1)
    if VST_MODE == "log":
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(u > 0, -np.log(np.where(u > 0, u, 1.0)), -np.inf)
    return 0 * u


def vst_z(u, a, b):
    """z of a price, vectorised with per-origin (a, b)."""
    u = np.asarray(u, float)
    if VST_MODE == "normalized":
        return np.arcsinh((u - a) / b)
    if VST_MODE == "asinh":
        return np.arcsinh(u)
    if VST_MODE == "log":
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(u > 0, np.log(np.maximum(u, 1e-12)), -np.inf)
    return u


# -----------------------------------------------------------------------------
# 1c. EXACT CRPS of the price-scale predictive distribution, z ~ N(mu, s2)
#     on the g scale.  Closed forms for level (Gaussian) and log (lognormal,
#     Baran-Lerch 2015); quantile representation (Laio-Tamea 2007)
#       CRPS = 2 int_0^1 (1{y < Q(tau)} - tau)(Q(tau) - y) dtau
#     with a K-point midpoint rule for normalized / asinh (no closed form).
# -----------------------------------------------------------------------------
def crps_norm(y, mu, s):
    from scipy.stats import norm
    z = (y - mu) / s
    return s * (z * (2 * norm.cdf(z) - 1) + 2 * norm.pdf(z) - 1 / np.sqrt(np.pi))


def crps_lnorm(y, mu, s):                          # y > 0
    from scipy.stats import norm
    w = (np.log(y) - mu) / s
    return (y * (2 * norm.cdf(w) - 1)
            - 2 * np.exp(mu + s ** 2 / 2) * (norm.cdf(w - s) + norm.cdf(s / np.sqrt(2)) - 1))


def _crps_k():
    try:
        k = int(os.environ.get("CRPS_K", "1000"))
    except ValueError:
        k = 1000
    return k if k >= 50 else 1000


CRPS_K = _crps_k()
CRPS_TAU = (np.arange(1, CRPS_K + 1) - 0.5) / CRPS_K       # midpoint rule


def _crps_zq():
    from scipy.stats import norm
    return norm.ppf(CRPS_TAU)


CRPS_ZQ = _crps_zq()


def crps_quantile(y, mu, s, a, b, chunk=500):
    y, mu, s = (np.atleast_1d(np.asarray(v, float)) for v in (y, mu, s))
    n = len(y)
    a = np.broadcast_to(np.asarray(a, float), (n,))
    b = np.broadcast_to(np.asarray(b, float), (n,))
    out = np.empty(n)
    for st in range(0, n, chunk):                  # chunks keep memory at chunk x K
        i = slice(st, min(n, st + chunk))
        Q = vst_inv0(mu[i][:, None] + s[i][:, None] * CRPS_ZQ[None, :], a[i], b[i])
        I = (Q > y[i][:, None]).astype(float)      # y < Q(tau)
        out[i] = 2 * np.mean((I - CRPS_TAU[None, :]) * (Q - y[i][:, None]), axis=1)
    return out


def crps_exact(y, mu, s, a, b):
    if VST_MODE == "level":
        return crps_norm(y, mu, s)
    if VST_MODE == "log":
        return crps_lnorm(y, mu, s)
    return crps_quantile(y, mu, s, a, b)           # normalized / asinh


def logscore_price(y, point, s, a, b):
    """Gaussian log predictive density of price y (median forecast point,
    sd s on the z scale), the same formula as density_eval."""
    from scipy.stats import norm
    z = (vst_z(y, a, b) - vst_z(point, a, b)) / s
    return norm.logpdf(z) - np.log(s) + vst_logjac(y, a, b)


def recal_sigma(point, sigma, a, b, y, od, td, R=365, Rmin=180):
    """Real-time rescaling of the h-step predictive sd (TODO_v4c, item 1).
    At origin t, c2_t = sum u_tau^2 / sum sigma_tau^2 over the last R origins
    tau whose target tau+h is <= t (resolved errors only), sigma~_t = c_t
    sigma_t; u_tau = g(P_{tau+h}) - mu_tau with the (a, b) of origin tau.
    NaN with fewer than Rmin resolved errors.  Rows must be ordered by origin
    date.  Returns (sigma~, c)."""
    point, sigma, y = (np.asarray(v, float) for v in (point, sigma, y))
    mu = vst_z(point, a, b)
    with np.errstate(invalid="ignore"):
        u = vst_z(y, a, b) - mu                    # h-step error, transformed scale
    ok = np.isfinite(u) & np.isfinite(sigma) & (sigma > 0)
    e2 = np.where(ok, u ** 2, 0.0)
    s2 = np.where(ok, sigma ** 2, 0.0)
    n1 = ok.astype(float)
    ce = np.concatenate([[0.0], np.cumsum(e2)])
    cs = np.concatenate([[0.0], np.cumsum(s2)])
    cn = np.concatenate([[0.0], np.cumsum(n1)])
    od_n = pd.to_datetime(pd.Series(od)).to_numpy("datetime64[D]").astype("int64")
    td_n = pd.to_datetime(pd.Series(td)).to_numpy("datetime64[D]").astype("int64")
    j = np.searchsorted(td_n, od_n, side="right")  # = R findInterval(od, td)
    i0 = np.maximum(0, j - R)                      # window = rows (i0+1):j
    n = cn[j] - cn[i0]
    with np.errstate(divide="ignore", invalid="ignore"):
        c2 = (ce[j] - ce[i0]) / (cs[j] - cs[i0])
        cc = np.sqrt(c2)
    cc[(n < Rmin) | ~np.isfinite(cc)] = np.nan
    out = sigma * cc
    out[~np.isfinite(out)] = np.nan
    return out, cc


def vst_params_by_origin(P, origins, window=None):
    """(a, b) of every rolling window ending at the given (0-based) origins."""
    if window is None:
        window = WINDOW_DAYS
    P = np.asarray(P, float)
    a = np.empty(len(origins))
    b = np.empty(len(origins))
    for i, o in enumerate(origins):
        p = vst_params(P[o - window + 1:o + 1])
        a[i], b[i] = p["a"], p["b"]
    return {"a": a, "b": b}


def write_vst_params(dates, origins, VP, cc):
    pd.DataFrame({"origin_date": dates.iloc[origins].dt.strftime("%Y-%m-%d").to_numpy(),
                  "a": VP["a"], "b": VP["b"]}).to_csv(
        os.path.join(FORECAST_DIR, f"vst_params_{cc}.csv"), index=False)


def load_vst_params(forecast_dir, cc, origin_dates):
    """(a, b) aligned with the given origin dates (a = 0, b = 1 when the
    file is absent, i.e. raw asinh)."""
    fp = os.path.join(forecast_dir, f"vst_params_{cc}.csv")
    n = len(origin_dates)
    if not os.path.exists(fp):
        return {"a": np.zeros(n), "b": np.ones(n)}
    vp = pd.read_csv(fp)
    key = pd.to_datetime(vp["origin_date"]).dt.strftime("%Y-%m-%d")
    idx = pd.Index(key)
    q = pd.to_datetime(pd.Series(origin_dates)).dt.strftime("%Y-%m-%d")
    i = idx.get_indexer(q)
    a = np.where(i >= 0, vp["a"].to_numpy(float)[i], np.nan)
    b = np.where(i >= 0, vp["b"].to_numpy(float)[i], np.nan)
    return {"a": a, "b": b}


# -----------------------------------------------------------------------------
# 2. DATA LOADING + TRANSFORMATION  (= load_country_data in R)
# -----------------------------------------------------------------------------
def load_country_data(country, data_dir=None):
    assert country in ("Germany", "Italy")
    if data_dir is None:
        data_dir = default_data_dir()
    cc = "de" if country == "Germany" else "it"
    daily_path   = os.path.join(data_dir, f"prices_{cc}_daily.csv")
    monthly_path = os.path.join(data_dir, f"dataset_{cc}_m.csv")
    for p in (daily_path, monthly_path):
        if not os.path.exists(p):
            raise FileNotFoundError(p)

    daily   = pd.read_csv(daily_path)
    monthly = pd.read_csv(monthly_path)
    daily["date"]   = pd.to_datetime(daily["date"])
    monthly["date"] = pd.to_datetime(monthly["date"])
    daily   = daily.sort_values("date").reset_index(drop=True)
    monthly = monthly.sort_values("date").reset_index(drop=True)

    daily["y_asinh"]   = np.arcsinh(daily["elec_price"].to_numpy(float))
    daily["gas_log"]   = np.log(daily["gas_price"].to_numpy(float))
    daily["brent_log"] = np.log(daily["brent_price"].to_numpy(float))

    monthly = monthly.rename(columns={"Electricity_Gas_Steam": "Energy"})
    for col in ("Consumer_Goods", "Manufacturing", "Energy"):
        if col not in monthly.columns:
            raise KeyError(f"Missing monthly column: {col}")
        x = np.log(monthly[col].to_numpy(float))
        monthly[col] = np.concatenate([[0.0], np.diff(x)])
    # z-score every survey column present (v4 Italy files carry both the
    # manufacturing climate istat_bci_it and the composite iesi_it; v3 files
    # only the former).  The candidate actually used is LF_CANDIDATES_IT.
    if country == "Germany":
        survey_cols = ["pmi_mfg_de", "pmi_serv_de", "ifo_bci_de"]
        required = survey_cols
    else:
        survey_cols = [c for c in ("pmi_mfg_it", "pmi_serv_it", "istat_bci_it",
                                   "iesi_it") if c in monthly.columns]
        required = ["pmi_mfg_it", "pmi_serv_it", LF_IT_SURVEY]
    for col in required:
        if col not in monthly.columns:
            raise KeyError(f"Missing monthly column: {col} (set "
                           "LF_IT_SURVEY=istat_bci_it for pre-v4 Italian files)")
    for col in survey_cols:
        x = monthly[col].to_numpy(float)
        monthly[col] = (x - np.nanmean(x)) / np.nanstd(x, ddof=1)  # R scale()
    monthly["ref_month"] = monthly["date"].dt.to_period("M").dt.to_timestamp()
    return {"daily": daily, "monthly": monthly, "country": country}


# -----------------------------------------------------------------------------
# 3. PUBLICATION-AWARE DAILY LF SERIES
# -----------------------------------------------------------------------------
# Preferred mode: assign each monthly observation its usual public release
# date and carry the latest released value forward.  An exact historical
# column named <variable>_release_date takes precedence when supplied.
# Set LF_RELEASE_MODE=calendar_lag to reproduce the former whole-month shift.


def _roll_weekend_forward(dates):
    x = pd.DatetimeIndex(pd.to_datetime(dates))
    add = np.where(x.weekday == 5, 2, np.where(x.weekday == 6, 1, 0))
    return pd.DatetimeIndex(x + pd.to_timedelta(add, unit="D"))


def _nth_workday(month_first, n):
    out = []
    for d in pd.DatetimeIndex(pd.to_datetime(month_first)):
        days = pd.date_range(d, d + pd.offsets.MonthEnd(0), freq="B")
        out.append(days[n - 1] if len(days) >= n else pd.NaT)
    return pd.DatetimeIndex(out)


def usual_lf_release_date(ref_month, lf_col):
    ref = pd.DatetimeIndex(pd.to_datetime(ref_month)).to_period("M").to_timestamp()
    next_month = ref + pd.offsets.MonthBegin(1)
    month_end = ref + pd.offsets.MonthEnd(0)

    def env_int(name, default):
        try:
            return int(os.environ.get(name, str(default)))
        except ValueError:
            return default

    if lf_col.startswith("pmi_mfg_"):
        return _nth_workday(next_month, env_int("LF_PMI_MFG_WORKDAY", 1))
    if lf_col.startswith("pmi_serv_"):
        return _nth_workday(next_month, env_int("LF_PMI_SERV_WORKDAY", 3))
    if lf_col == "ifo_bci_de":
        day = env_int("LF_IFO_DAY", 25)
        return _roll_weekend_forward(ref + pd.to_timedelta(day - 1, unit="D"))
    if lf_col == "istat_bci_it":
        day = env_int("LF_ISTAT_BCI_DAY", 27)
        return _roll_weekend_forward(ref + pd.to_timedelta(day - 1, unit="D"))
    if lf_col == "iesi_it":                # ISTAT sentiment: same release as the BCI
        day = env_int("LF_IESI_DAY", 27)
        return _roll_weekend_forward(ref + pd.to_timedelta(day - 1, unit="D"))
    if lf_col in ("Consumer_Goods", "Manufacturing", "Energy"):
        delay = env_int("LF_IPI_DELAY_DAYS", 45)
        return _roll_weekend_forward(month_end + pd.to_timedelta(delay, unit="D"))
    raise KeyError(f"No usual release-date rule defined for LF variable: {lf_col}")


def make_daily_lf(daily_dates, monthly_df, lf_col, pub_lag, locf=False):
    mode = os.environ.get("LF_RELEASE_MODE", "usual_release").lower()
    vals = monthly_df[lf_col].to_numpy(float).copy()

    if mode in ("calendar_lag", "legacy"):
        if locf:
            last = np.nan
            for i in range(len(vals)):
                if np.isnan(vals[i]):
                    if not np.isnan(last):
                        vals[i] = last
                else:
                    last = vals[i]
        ref = monthly_df["ref_month"].dt.to_period("M")
        ref_index = pd.Series(np.arange(len(ref)), index=ref)
        target = pd.Series(pd.to_datetime(daily_dates)).dt.to_period("M") - pub_lag
        idx = ref_index.reindex(target).to_numpy()
        out = np.full(len(daily_dates), np.nan)
        ok = ~pd.isna(idx)
        out[ok] = vals[idx[ok].astype(int)]
        return out

    exact_col = f"{lf_col}_release_date"
    if exact_col in monthly_df.columns:
        release = pd.to_datetime(monthly_df[exact_col], errors="coerce")
    else:
        release = usual_lf_release_date(monthly_df["ref_month"], lf_col)

    rel = pd.DataFrame({
        "release_date": pd.to_datetime(release),
        "value": vals,
        "row_id": np.arange(len(vals)),
    })
    rel = rel[np.isfinite(rel["value"]) & rel["release_date"].notna()]
    rel = rel.sort_values(["release_date", "row_id"]).drop_duplicates(
        "release_date", keep="last")
    if rel.empty:
        return np.full(len(daily_dates), np.nan)

    # Availability convention: a value released on day t is usable for
    # forecasts produced ON day t (backward asof = release_date <= date).
    left = pd.DataFrame({"date": pd.to_datetime(daily_dates),
                         "row_id": np.arange(len(daily_dates))})
    joined = pd.merge_asof(left.sort_values("date"),
                           rel[["release_date", "value"]],
                           left_on="date", right_on="release_date",
                           direction="backward")
    return joined.sort_values("row_id")["value"].to_numpy(float)


# -----------------------------------------------------------------------------
# 4. DESIGN-MATRIX BUILDING BLOCKS
# -----------------------------------------------------------------------------
def build_ar_lags(y, lags=AR_LAGS):
    n = len(y)
    out = np.full((n, len(lags)), np.nan)
    for j, L in enumerate(lags):
        if L < n:
            out[L:, j] = y[:n - L]
    cols = [f"y_lag{L}" for L in lags]
    return out, cols


def build_hf_exo_lags(x, prefix, Q=Q_HF):
    n = len(x)
    out = np.full((n, Q), np.nan)
    for j in range(1, Q + 1):
        out[j:, j - 1] = x[:n - j]
    cols = [f"{prefix}_lag{j}" for j in range(1, Q + 1)]
    return out, cols


def build_month_dummies(dates):
    m = dates.dt.month.to_numpy()
    M = np.zeros((len(m), 11), dtype=float)
    for k in range(2, 13):
        M[:, k - 2] = (m == k).astype(float)
    cols = [f"mon{k:02d}" for k in range(2, 13)]
    return M, cols


# Easter Sunday, Anonymous Gregorian (Butcher/Meeus) algorithm.
def easter_sunday(year):
    a = year % 19
    b = year // 100
    c = year % 100
    d = b // 4
    e = b % 4
    f = (b + 8) // 25
    g = (b - f + 1) // 3
    h = (19 * a + b - d - g + 15) % 30
    i = c // 4
    k = c % 4
    l = (32 + 2 * e + 2 * i - h - k) % 7
    m = (a + 11 * h + 22 * l) // 451
    month = (h + l - 7 * m + 114) // 31
    day   = ((h + l - 7 * m + 114) % 31) + 1
    return pd.Timestamp(year=year, month=month, day=day)


def country_holidays(years, country):
    assert country in ("Germany", "Italy")
    out = set()
    for y in years:
        e = easter_sunday(int(y))
        if country == "Germany":
            ds = [pd.Timestamp(y, 1, 1), e - pd.Timedelta(days=2),
                  e + pd.Timedelta(days=1), pd.Timestamp(y, 5, 1),
                  e + pd.Timedelta(days=39), e + pd.Timedelta(days=50),
                  pd.Timestamp(y, 10, 3), pd.Timestamp(y, 12, 25),
                  pd.Timestamp(y, 12, 26)]
        else:
            ds = [pd.Timestamp(y, 1, 1), pd.Timestamp(y, 1, 6),
                  pd.Timestamp(y, 4, 25), e + pd.Timedelta(days=1),
                  pd.Timestamp(y, 5, 1), pd.Timestamp(y, 6, 2),
                  pd.Timestamp(y, 8, 15), pd.Timestamp(y, 11, 1),
                  pd.Timestamp(y, 12, 8), pd.Timestamp(y, 12, 25),
                  pd.Timestamp(y, 12, 26)]
        out.update(ds)
    return out


def build_calendar_dummies(dates, country):
    n = len(dates)
    wd = dates.dt.dayofweek.to_numpy() + 1          # ISO 1=Mon..7=Sun
    W = np.zeros((n, 6))
    for k in range(1, 7):
        W[:, k - 1] = (wd == k).astype(float)
    wd_cols = ["wd_mon", "wd_tue", "wd_wed", "wd_thu", "wd_fri", "wd_sat"]
    M, mon_cols = build_month_dummies(dates)
    years = dates.dt.year.unique()
    hol = country_holidays(years, country)
    H = dates.isin(hol).to_numpy(float).reshape(-1, 1)
    X = np.hstack([W, M, H])
    cols = wd_cols + mon_cols + ["holiday"]
    return X, cols


# -----------------------------------------------------------------------------
# 5. ROLLING-ORIGIN INDEX GENERATOR  (0-based, = make_origins in R minus 1)
# -----------------------------------------------------------------------------
def make_origins(n_rows, window=None, pre_lag_max=None, h_max=H_MAX):
    if window is None:
        window = WINDOW_DAYS
    if pre_lag_max is None:
        pre_lag_max = max(AR_LAGS + [Q_HF])
    # R: min_o = window + pre_lag_max (1-based)  ->  0-based subtract 1
    min_o = window + pre_lag_max - 1
    max_o = n_rows - h_max - 1
    if min_o > max_o:
        raise ValueError(f"Insufficient data: min_origin={min_o} max={max_o}")
    origins = np.arange(min_o, max_o + 1)
    lim = os.environ.get("ORIGIN_LIMIT", "")
    if lim:
        try:
            L = int(lim)
            if L > 0:
                origins = origins[:L]
        except ValueError:
            pass
    return origins


# -----------------------------------------------------------------------------
# 6. DIEBOLD-MARIANO HARVEY-LEYBOURNE-NEWBOLD TEST  (= dm_hln in R)
# -----------------------------------------------------------------------------
def dm_hln(e1, e2, h, loss="sqerr"):
    from scipy import stats as st
    e1 = np.asarray(e1, float)
    e2 = np.asarray(e2, float)
    ok = np.isfinite(e1) & np.isfinite(e2)
    e1, e2 = e1[ok], e2[ok]
    T = len(e1)
    if T < 1:
        return {"stat": np.nan, "pvalue": np.nan, "T": T}
    d = e1**2 - e2**2 if loss == "sqerr" else np.abs(e1) - np.abs(e2)
    dbar = d.mean()
    g0 = ((d - dbar)**2).mean()
    acov = 0.0
    if h > 1:
        for k in range(1, h):
            gk = np.sum((d[k:] - dbar) * (d[:-k] - dbar)) / T
            acov += 2 * gk
    v = (g0 + acov) / T
    if not np.isfinite(v) or v <= 0:
        return {"stat": np.nan, "pvalue": np.nan, "T": T}
    dm = dbar / np.sqrt(v)
    corr = np.sqrt((T + 1 - 2 * h + h * (h - 1) / T) / T)
    stat = dm * corr
    pval = 2 * st.t.sf(abs(stat), df=T - 1)
    return {"stat": stat, "pvalue": pval, "T": T, "dbar": dbar}


def dm_hln_loss(l1, l2, h):
    """Same HLN-corrected DM test on an ARBITRARY pair of per-period loss
    series (negative log scores, CRPS, ...): d_t = l1_t - l2_t, so a NEGATIVE
    statistic means model 1 has the lower loss (= dm_hln_loss in R)."""
    from scipy import stats as st
    l1 = np.asarray(l1, float)
    l2 = np.asarray(l2, float)
    ok = np.isfinite(l1) & np.isfinite(l2)
    d = l1[ok] - l2[ok]
    T = len(d)
    if T < 2:
        return {"stat": np.nan, "pvalue": np.nan, "T": T, "dbar": np.nan}
    dbar = d.mean()
    g0 = ((d - dbar) ** 2).mean()
    acov = 0.0
    if h > 1:
        for k in range(1, h):
            if k >= T:
                break
            acov += 2 * np.sum((d[k:] - dbar) * (d[:T - k] - dbar)) / T
    v = (g0 + acov) / T
    if not np.isfinite(v) or v <= 0:
        return {"stat": np.nan, "pvalue": np.nan, "T": T, "dbar": dbar}
    corr = np.sqrt((T + 1 - 2 * h + h * (h - 1) / T) / T)
    stat = dbar / np.sqrt(v) * corr
    return {"stat": stat, "pvalue": 2 * st.t.sf(abs(stat), df=T - 1),
            "T": T, "dbar": dbar}


# -----------------------------------------------------------------------------
# 6b. GIACOMINI-WHITE (2006) CONDITIONAL PREDICTIVE-ABILITY TEST
# -----------------------------------------------------------------------------
# Valid with a fixed-length rolling window and nested models.  Instruments:
# the constant and d_{t-h} (only the loss differential of the forecast made
# h days earlier has been realised at origin t).  l1 / l2 must be ordered by
# CONSECUTIVE daily origins over the FULL sequence; `keep` selects the rows
# of a subperiod AFTER the lag is built.  d = l1 - l2: negative dbar ->
# model 1 more accurate.  Statistic T m' Omega^-1 m ~ chi2(2) under H0
# (Newey-West, Bartlett weights, truncation h-1).
def gw_test_loss(l1, l2, h, keep=None):
    from scipy import stats as st
    d = np.asarray(l1, float) - np.asarray(l2, float)
    n = len(d)
    dl = np.concatenate([np.full(min(h, n), np.nan), d[:max(n - h, 0)]])
    Z = np.column_stack([np.ones(n), dl])
    ok = np.isfinite(d) & np.isfinite(dl)
    if keep is not None:
        ok &= np.asarray(keep, bool)
    d = d[ok]
    Z = Z[ok]
    T, q = len(d), Z.shape[1]
    if T < 50:
        return {"stat": np.nan, "pvalue": np.nan, "T": T, "dbar": np.nan}
    Zd = Z * d[:, None]
    m = Zd.mean(axis=0)
    Om = Zd.T @ Zd / T
    if h > 1:
        for l in range(1, h):                     # Bartlett, truncation h-1: PSD
            if l >= T:
                break
            G = Zd[l:].T @ Zd[:T - l] / T
            Om = Om + (1 - l / h) * (G + G.T)
    try:
        stat = float(T * m @ np.linalg.solve(Om, m))
    except np.linalg.LinAlgError:
        stat = np.nan
    pval = st.chi2.sf(stat, q) if np.isfinite(stat) else np.nan
    return {"stat": stat, "pvalue": pval, "T": T, "dbar": float(d.mean())}


def gw_test(e1, e2, h, loss="sqerr", keep=None):
    e1 = np.asarray(e1, float)
    e2 = np.asarray(e2, float)
    if loss == "sqerr":
        return gw_test_loss(e1 ** 2, e2 ** 2, h, keep)
    return gw_test_loss(np.abs(e1), np.abs(e2), h, keep)


def cssed(e_bench, e_model):
    """Cumulative sum of squared-error differences (Welch-Goyal 2008):
    rising = model beating the reference."""
    e_bench = np.asarray(e_bench, float)
    e_model = np.asarray(e_model, float)
    ok = np.isfinite(e_bench) & np.isfinite(e_model)
    return np.cumsum(np.where(ok, e_bench ** 2 - e_model ** 2, 0.0))


# -----------------------------------------------------------------------------
# 7. CALENDAR REFRESH AT TARGET ROW  (= refresh_calendar_row in R)
# -----------------------------------------------------------------------------
def iterated_error_variance(ar_lags, phi, sigma2, h_max=H_MAX):
    """Horizon-specific forecast-error variance of an ITERATED linear AR
    (referee point: the inverse-asinh bias correction must use the h-step
    forecast-error variance, not the one-step disturbance variance).
    psi_0 = 1, psi_s = sum_j phi_j psi_{s-j};
    Var(e_h) = sigma2 * sum_{s=0}^{h-1} psi_s^2.
    Exact under the fitted linear dynamics with frozen exogenous terms."""
    psi = np.zeros(h_max)
    psi[0] = 1.0
    for s in range(1, h_max):
        acc = 0.0
        for L, p in zip(ar_lags, phi):
            if L <= s:
                acc += p * psi[s - L]
        psi[s] = acc
    return sigma2 * np.cumsum(psi**2)      # sigma2_h for h = 1..h_max


def ar_min_root_modulus(ar_lags, phi):
    """Stability diagnostic: minimum modulus of the roots of
    1 - sum_j phi_j z^j (lag positions ar_lags); > 1 = stationary."""
    phi = np.asarray(phi, float)
    if len(phi) != len(ar_lags) or not np.all(np.isfinite(phi)):
        return np.nan
    cf = np.zeros(max(ar_lags) + 1)               # increasing power of z
    cf[0] = 1.0
    for L, p in zip(ar_lags, phi):
        cf[L] = -p
    cf = np.trim_zeros(cf, "b")                   # R polyroot drops zero top terms
    if len(cf) < 2:
        return np.nan
    r = np.roots(cf[::-1])                        # np.roots: decreasing powers
    return float(np.min(np.abs(r))) if r.size else np.nan


def rows_all_finite(M):
    return np.isfinite(M).all(axis=1)


def huber_weights(resid, k_mult=1.345):
    """One-step Huber reweighting (RMIDAS_HUBER=1 in the runners).
    w = 1 for |e| <= k, w = k/|e| beyond, with k = k_mult * MAD/0.6745
    (robust scale; k_mult = 1.345 keeps 95% efficiency under Gaussian
    errors).  Returns None when the robust scale is degenerate."""
    resid = np.asarray(resid, float)
    s = np.median(np.abs(resid - np.median(resid))) / 0.6745
    if not np.isfinite(s) or s <= 0:
        return None
    k = k_mult * s
    a = np.abs(resid)
    w = np.ones_like(a)
    big = a > k
    w[big] = k / a[big]
    return w


WD_NAMES = ["wd_mon", "wd_tue", "wd_wed", "wd_thu", "wd_fri", "wd_sat"]


def refresh_calendar_row(row, colnames, target_date, holiday_set=None):
    row = row.copy()
    cidx = {c: i for i, c in enumerate(colnames)}
    mon_cols = [c for c in colnames if c.startswith("mon") and len(c) == 5
                and c[3:].isdigit()]
    if mon_cols:
        for c in mon_cols:
            row[cidx[c]] = 0.0
        m = target_date.month
        if m >= 2:
            c = f"mon{m:02d}"
            if c in cidx:
                row[cidx[c]] = 1.0
    wd_present = [c for c in WD_NAMES if c in cidx]
    if wd_present:
        for c in wd_present:
            row[cidx[c]] = 0.0
        wd_iso = target_date.dayofweek + 1
        if 1 <= wd_iso <= 6:
            c = WD_NAMES[wd_iso - 1]
            if c in cidx:
                row[cidx[c]] = 1.0
    if "holiday" in cidx and holiday_set is not None:
        row[cidx["holiday"]] = 1.0 if target_date in holiday_set else 0.0
    return row


# -----------------------------------------------------------------------------
# 8. EXP-ALMON + CONCENTRATED NLS  (= fit_r_midas_fast.R)
# -----------------------------------------------------------------------------
def exp_almon_weights_j(jvec, theta):
    """Exp-Almon weights over an arbitrary lag set (the actual j values enter
    the exponent), e.g. J = {1, 2, 3, 7} for the paper's AR block."""
    j = np.asarray(jvec, dtype=float)
    lw = theta[0] * j + theta[1] * j * j
    lw -= lw.max()
    w = np.exp(lw)
    return w / w.sum()


def exp_almon_weights(Q, theta):
    return exp_almon_weights_j(np.arange(1, Q + 1), theta)


# Canonical exp-Almon shapes used as deterministic restarts: flat, two
# U-shapes (log-convex: high lag 1, dip at lags 2-3, weekly revival at lag 7;
# admissible only when the theta2 upper bound is positive), fast geometric
# decay, slow decay, single hump, gentle decay.  Shapes outside the active
# theta box are dropped inside fit_r_midas_fast (as in R), so with
# theta2 <= 0 the restart set is the pre-relaxation one.
CANONICAL_SHAPES = np.array([
    [0.0,  0.00],
    [-3.5, 0.40],
    [-2.8, 0.32],
    [-1.0, 0.00],
    [-0.2, 0.00],
    [0.5, -0.10],
    [0.1, -0.02],
])

_EPS = np.finfo(float).eps


def _qr_rank(R):
    d = np.abs(np.diag(R))
    if d.size == 0:
        return 0
    tol = d.max() * max(R.shape) * _EPS
    return int((d > tol).sum())


def fit_r_midas_fast(y, Z_list, X_lin, lin_cols,
                     theta_init=None,
                     theta_lower_block=(-8.0, -8.0),
                     theta_upper_block=(8.0, 0.0),
                     optim_maxit=2000, optim_factr=5e8,
                     n_starts=1, deterministic_starts=True,
                     lag_sets=None):
    """Concentrated NLS for R-MIDAS; identical estimator to the R version.

    y       : (n,) response (already filtered if desired; refiltered here)
    Z_list  : dict name -> (n, Q_k) lag matrix (Almon blocks; first = AR)
    X_lin   : (n, p) linear design (intercept first)
    lin_cols: list of p column names
    lag_sets: optional dict name -> lag numbers of the block's columns
              (e.g. {"y_lags": [1, 2, 3, 7]}); defaults to consecutive 1..Q_k
    """
    names = list(Z_list.keys())
    K = len(names)
    if lag_sets is None:
        lag_sets = {}
    lag_sets = {nm: np.asarray(lag_sets.get(
        nm, np.arange(1, Z_list[nm].shape[1] + 1)), float) for nm in names}
    Qs = [Z_list[nm].shape[1] for nm in names]
    y = np.asarray(y, float)
    n = len(y)
    keep = np.isfinite(y) & np.isfinite(X_lin).all(axis=1)
    for nm in names:
        keep &= np.isfinite(Z_list[nm]).all(axis=1)
    if keep.sum() < X_lin.shape[1] + K + 5:
        return None
    Xk = X_lin[keep]
    yk = y[keep]
    Zk = [Z_list[nm][keep] for nm in names]

    # ---- one-off FWL pre-computation ----
    Qx, Rx = np.linalg.qr(Xk)
    if _qr_rank(Rx) < Xk.shape[1]:
        return None
    Zcat = np.hstack(Zk)                       # n x KQ
    Zt = Zcat - Qx @ (Qx.T @ Zcat)
    yt = yk - Qx @ (Qx.T @ yk)
    G  = Zt.T @ Zt
    cv = Zt.T @ yt
    yy = float(yt @ yt)
    Qtot = sum(Qs)
    offs = np.concatenate([[0], np.cumsum(Qs)])

    def obj(theta_v):
        W = np.zeros((Qtot, K))
        for k in range(K):
            W[offs[k]:offs[k + 1], k] = exp_almon_weights_j(
                lag_sets[names[k]], theta_v[2 * k:2 * k + 2])
        A = W.T @ G @ W
        b = W.T @ cv
        try:
            d = np.linalg.solve(A, b)
        except np.linalg.LinAlgError:
            return 1e12
        if not np.all(np.isfinite(d)):
            return 1e12
        sse = yy - float(b @ d)
        if not np.isfinite(sse) or sse < -1e-6 * yy:
            return 1e12
        return max(sse, 0.0)

    lower = list(theta_lower_block) * K
    upper = list(theta_upper_block) * K
    bounds = list(zip(lower, upper))
    dim = 2 * K
    n_starts = max(1, int(n_starts))
    lo_b, up_b = theta_lower_block, theta_upper_block
    shapes = CANONICAL_SHAPES[(CANONICAL_SHAPES[:, 0] >= lo_b[0]) &
                              (CANONICAL_SHAPES[:, 0] <= up_b[0]) &
                              (CANONICAL_SHAPES[:, 1] >= lo_b[1]) &
                              (CANONICAL_SHAPES[:, 1] <= up_b[1])]
    if deterministic_starts:
        n_starts = min(n_starts, 1 + len(shapes))
    starts = []
    if theta_init is not None and len(theta_init) == dim and \
            np.all(np.isfinite(theta_init)):
        starts.append(np.asarray(theta_init, float))
    else:
        starts.append(np.zeros(dim))
    for s in range(1, n_starts):
        if deterministic_starts:
            starts.append(np.tile(shapes[s - 1], K))
        else:
            starts.append(np.random.uniform(lower, upper))

    ftol = optim_factr * _EPS                  # R optim factr convention
    best = None
    best_val = np.inf
    for s0 in starts:
        try:
            res = minimize(obj, s0, method="L-BFGS-B", bounds=bounds,
                           options={"maxiter": optim_maxit, "ftol": ftol})
        except Exception:
            continue
        if not np.isfinite(res.fun) or res.fun >= 1e11:
            continue
        if res.status not in (0, 1):
            continue
        if res.fun < best_val:
            best_val = res.fun
            best = res
    if best is None:
        return None
    theta_hat = best.x

    # ---- final fit at theta_hat (same code path as R) ----
    zmat = np.column_stack([
        Zk[k] @ exp_almon_weights_j(lag_sets[names[k]],
                                    theta_hat[2 * k:2 * k + 2])
        for k in range(K)])
    Xfull = np.hstack([Xk, zmat])
    beta, _, rank, _ = np.linalg.lstsq(Xfull, yk, rcond=None)
    if rank < Xfull.shape[1]:
        return None
    res_v = yk - Xfull @ beta
    p_lin = Xk.shape[1]
    beta_lin = dict(zip(lin_cols, beta[:p_lin]))
    delta = dict(zip(names, beta[p_lin:p_lin + K]))
    theta_mat = {nm: theta_hat[2 * k:2 * k + 2].copy()
                 for k, nm in enumerate(names)}
    return {"theta": theta_mat, "beta_lin": beta_lin, "delta": delta,
            "sse": float(best.fun), "sigma2": float(np.mean(res_v**2)),
            # converged = optimizer code 0; code 1 (iteration limit) is kept
            # as an admissible candidate but not reported as converged
            "converged": best.status == 0, "convergence": int(best.status),
            "n_eff": int(keep.sum()),
            "n_starts": n_starts}


# -----------------------------------------------------------------------------
# 9. ITERATED MULTI-STEP FORECASTS  (option c.1, = R versions)
# -----------------------------------------------------------------------------
def iterated_forecast_r_midas(fit, Z_full, X_lin_row, lin_cols,
                              history_y, origin_idx, target_dates,
                              ar_block_name="y_lags", hf_block_names=(),
                              h_max=H_MAX, holiday_set=None, lag_sets=None):
    names = list(fit["theta"].keys())
    if lag_sets is None:
        lag_sets = {}
    lag_sets = {nm: np.asarray(lag_sets.get(
        nm, np.arange(1, Z_full[nm].shape[1] + 1)), int) for nm in names}
    W = {nm: exp_almon_weights_j(lag_sets[nm], fit["theta"][nm])
         for nm in names}
    delta = fit["delta"]
    beta_lin = np.array([fit["beta_lin"][c] for c in lin_cols])
    ar_lag_set = lag_sets[ar_block_name]
    max_ar_lag = int(ar_lag_set.max())

    frozen_z = {}
    for nm in hf_block_names:
        frozen_z[nm] = float(W[nm] @ Z_full[nm][origin_idx + 1])

    hist = list(np.asarray(history_y, float))
    out = np.full(h_max, np.nan)
    row0 = np.asarray(X_lin_row, float)
    for s in range(h_max):
        row = refresh_calendar_row(row0, lin_cols, target_dates[s],
                                   holiday_set)
        lin_part = float(beta_lin @ row)
        if len(hist) < max_ar_lag:
            hist.append(np.nan)
            continue
        lags = np.array([hist[-L] for L in ar_lag_set])
        z_y = float(W[ar_block_name] @ lags)
        hf_part = sum(delta[nm] * frozen_z[nm] for nm in hf_block_names)
        yh = lin_part + delta[ar_block_name] * z_y + hf_part
        out[s] = yh
        hist.append(yh)
    return out


def iterated_forecast_linear(coef, colnames, history_y, frozen_row,
                             ar_lag_idx, ar_lags, target_dates,
                             h_max=H_MAX, holiday_set=None):
    hist = list(np.asarray(history_y, float))
    out = np.full(h_max, np.nan)
    coef = np.asarray(coef, float)
    for s in range(h_max):
        row = np.asarray(frozen_row, float).copy()
        for jj, L in enumerate(ar_lags):
            row[ar_lag_idx[jj]] = hist[-L]
        row = refresh_calendar_row(row, colnames, target_dates[s],
                                   holiday_set)
        yh = float(coef @ row)
        out[s] = yh
        hist.append(yh)
    return out


# -----------------------------------------------------------------------------
# 10. SPEC GRID  (= masks construction in the R runners; spec_id = bit value)
# -----------------------------------------------------------------------------
def build_spec_grid(hf_names, lf_names, limit=None):
    """256 subsets of {gas, brent} x LF set, ordered exactly like the R
    scripts: integer value of the flag vector with the FIRST flag as the most
    significant bit, ascending; spec_id index equals that integer."""
    flags = list(hf_names) + list(lf_names)
    nf = len(flags)
    rows = []
    for v in range(2 ** nf):
        bits = [(v >> (nf - 1 - j)) & 1 for j in range(nf)]
        rows.append(bits)
    masks = pd.DataFrame(rows, columns=flags)
    masks.index = [f"spec_{i:03d}" for i in range(len(masks))]
    if limit is not None and limit < len(masks):
        masks = masks.iloc[:limit]
    return masks


def spec_dictionary(masks, hf_names, lf_names):
    recs = []
    for sid, row in masks.iterrows():
        hf = [v for v in hf_names if row[v] == 1]
        lf = [v for v in lf_names if row[v] == 1]
        recs.append({"spec_id": sid, "n_hf": len(hf), "n_lf": len(lf),
                     "hf_vars": "|".join(hf), "lf_vars": "|".join(lf)})
    return pd.DataFrame(recs)


# -----------------------------------------------------------------------------
# 11. OUTPUT HELPER  (forecast CSV with the same layout as the R scripts)
# -----------------------------------------------------------------------------
def write_forecast_csv(path, dates, origins, h, y_actual_level, yhat_cols):
    """yhat_cols: dict column_name -> (n_orig,) array (already in EUR/MWh)."""
    out = pd.DataFrame({
        "origin_date": dates.iloc[origins].dt.strftime("%Y-%m-%d").to_numpy(),
        "target_date": dates.iloc[origins + h].dt.strftime("%Y-%m-%d").to_numpy(),
        "y_actual":    y_actual_level[origins + h],
    })
    for cname, vals in yhat_cols.items():
        out[cname] = vals
    out = out[np.isfinite(out["y_actual"].to_numpy(float))]
    out.to_csv(path, index=False)
    return len(out)


def write_sd_csv(path, dates, origins, h, y_actual_level, sd_cols):
    """Predictive sd (transformed scale) of the h-step Gaussian density per
    model: origin_date, target_date, <model>...; same rows as the forecast
    CSV (rows with a missing actual dropped)."""
    out = pd.DataFrame({
        "origin_date": dates.iloc[origins].dt.strftime("%Y-%m-%d").to_numpy(),
        "target_date": dates.iloc[origins + h].dt.strftime("%Y-%m-%d").to_numpy(),
    })
    for cname, vals in sd_cols.items():
        out[cname] = vals
    out = out[np.isfinite(y_actual_level[origins + h])]
    out.to_csv(path, index=False)
    return len(out)
