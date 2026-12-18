# Python pipeline — port of the R forecasting code (v4c, Dec 2026)

This folder is a line-by-line Python port of the R scripts in
`r_pipeline/midas_codes/`. It reads the **same data files** (`data_v4`),
follows the **same methodology** (identical estimators, transforms, tests and
forecasting conventions) and writes **CSV outputs with the same names and
columns**, so results can be compared cell by cell with the R runs and the
downstream table scripts work on either set of outputs.

## Requirements

Python 3.9+ with `numpy`, `pandas`, `scipy`, `matplotlib`
(`pip install numpy pandas scipy matplotlib`).

## Files

| file | port of (R) | what it does |
|---|---|---|
| `common_utils.py` | `common_utils.R` + `fit_r_midas_fast.R` | data loading (data_v4, Italian survey switch `LF_IT_SURVEY`), publication-aware LF alignment, calendar dummies and holidays, rolling origins; window-normalised asinh VST and its inverse / Jacobian (`VST_MODE`); exact CRPS (Gaussian, lognormal, K = 1000 quantile rule), log score, real-time sd rescaling `recal_sigma`; DM-HLN, Giacomini–White, CSSED; exp-Almon weights on arbitrary lag sets; FWL-accelerated concentrated NLS (7 deterministic starts, theta box, convergence codes); iterated multi-step forecasts and forecast-error variances |
| `ar_benchmark.py` | `ar_benchmark.R` | AR(1,2,3,7) + calendar benchmark family (`ar_dum` = benchmark, `_gas`, `_brent`, `_gas_brent`), per-window VST, median and mean forecasts, predictive sd |
| `arx_free_lags.py` | `arx_free_lags.R` | ARX: same specs as R-MIDAS with the four AR coefficients free (OLS). Family `ARX` |
| `r_midas.py` | `r_midas.R` | standard R-MIDAS: exp-Almon on J = {1,2,3,7}, gas/Brent linear at lag 1, LF linear; theta diagnostics in the coefficient file |
| `r_midas_l7.py` | `r_midas_l7.R` | R-MIDAS with the Almon polynomial on lags 1..7. Family `R_MIDAS_L7` |
| `combination_subperiod_gr.py` | `combination_subperiod_gr.R` | combinations (equal / trimmed / real-time inverse-MSE, macro specs only by default), subperiod DM and GW tests (EUR and transformed scale), Giacomini–Rossi fluctuation test |
| `summary_table_ar_r_midas.py` | `summary_table_ar_r_midas.R` | point-forecast metrics for all families + top-5 table |
| `density_eval.py` | `density_eval.R` | log score, CRPS, ACPS, PIT / KS / coverage; DM + GW vs the benchmark; optional rescaled sd (`DENSITY_RECAL=1`) and twin tables (`REPORT_TWINS=1`) |
| `tests_dm_gw.py` | `tests_dm_gw.R` | Table A (vs benchmark) and Table B (vs daily-only twin), DM-HLN + GW by subperiod |
| `cssed_plots.py` | `cssed_plots.R` | cumulative squared-error-difference plots (Welch–Goyal) |
| `error_split.py` | `error_split.R` | bias–variance split of the point errors and sharpness / location / dispersion split of the log score; EWC fixed-b tests (Lazarus–Lewis–Stock–Watson 2018, nu = 0.4 T^(2/3), `EWC_NU` overrides) and intersection–union tests (Berger 1982) |
| `hamilton_figures.py` | `hamilton_figures.R` | co-movement figures with the Hamilton (2018) filter (h = 24, p = 12), CEPR-EABCN recession shading |
| `summary_table.py`, `ru_midas.py`, `r_midas_extended.py`, `r_midas_surveys_h.py` | same names | older families and the unified table (stages `summary_all`, `ru_midas`, `r_midas_ext`, `surveys_h`); not updated to the v4 VST |
| `run_all.py` | `run_all.R` | orchestrator, one process per stage |

Not ported (R-only diagnostics): `ols_coef_check.R`, `compare_vst_runs.R`,
`optimizer_comparison_r_midas.R`.

## How to run

```bash
cd python_pipeline
python3 run_all.py                                   # ar, arx, r_midas, r_midas_l7, combination,
                                                     # summary, density, tests, cssed
STAGES=ar,r_midas,summary python3 run_all.py         # subset of stages
COUNTRY_NAME=Italy VST_MODE=log python3 r_midas.py   # one family, one country
DENSITY_RECAL=1 RESULT_SUBDIR=results_recal STAGES=density python3 run_all.py
python3 error_split.py                               # reads the R run folders (SPLIT_RUNS)
python3 hamilton_figures.py
```

Data are read from `../r_pipeline/midas_codes/data_v4/` (override with
`V2_DATA_DIR`). Outputs go to `<run dir>/forecasts/` and
`<run dir>/<RESULT_SUBDIR>/`, where the run dir is this folder unless
`PY_RUN_DIR` is set, so nothing overwrites the R outputs.

Environment knobs (same names, defaults and meanings as in R):

| variable | default | meaning |
|---|---|---|
| `COUNTRY_NAME` | `ALL` | `Germany`, `Italy` or `ALL` |
| `VST_MODE` | `normalized` | `normalized` (window median/MAD asinh), `asinh`, `log`, `level` |
| `LF_IT_SURVEY` | `iesi_it` | Italian survey (`iesi_it` or `istat_bci_it`) |
| `SPEC_REQUIRE_LF` | 1 | keep only the 252 specs with a monthly indicator |
| `SPEC_LIMIT` | all | truncate the spec grid |
| `WINDOW_DAYS` | 3650 | rolling window length |
| `RMIDAS_THETA2_MAX` | 8 | upper bound of theta2 (0 = old restriction) |
| `RMIDAS_DISCOUNT`, `RMIDAS_HUBER` | off | discounted WLS / one-step Huber refit |
| `FAMILIES` | estimated families | families in the combination stage |
| `COMB_MACRO_ONLY` | 1 | combinations over the macro specs only |
| `DENSITY_RECAL`, `RECAL_WINDOW`, `RECAL_MIN` | 0, 365, 180 | real-time rescaling of the predictive sd |
| `RESULT_SUBDIR` | `results` | output folder of the evaluation stages |
| `REPORT_TWINS` | 0 | also write the "vs daily-only twin" tables |
| `N_CORES` | cpu−1 | worker processes (parallel over specs; one BLAS thread each) |
| `PY_RUN_DIR` | this folder | **python-only**: run folder for forecasts/results |
| `ORIGIN_LIMIT` | off | **python-only**: first N rolling origins only (quick tests) |
| error split | | `SPLIT_RUNS`, `SPLIT_BASE`, `SPLIT_CC`, `SPLIT_OUT`, `SPLIT_IMG_DIR`, `SPLIT_COMB`, `EWC_NU` |
| Hamilton | | `HAM_DATA`, `HAM_OUT`, `HAM_CSV=1` (also writes the plotted series) |

## Equivalence with R — validation (17 Dec 2026)

R 4.3.3 and the Python port were run on the same inputs (data_v4 truncated to
2018 onwards, `WINDOW_DAYS=730`, `SPEC_LIMIT=6`, both countries, 2,158 rolling
origins from 2020-01-07 to 2025-12-03, `VST_MODE=normalized`). Every output
CSV was compared cell by cell (relative difference, NA pattern):

| stage | result |
|---|---|
| AR benchmark (forecasts, `_sd`, `vst_params`) | max rel. diff 3e-11 |
| ARX (forecasts, `_sd`, coefficients) | max rel. diff 1e-11 |
| combination / subperiod DM+GW / GR fluctuation, combination forecasts | ≤ 4e-12 |
| summary table + top 5 | ≤ 6e-13 |
| density scores, CRPS summary, top 5, recal factors (nominal and `DENSITY_RECAL=1`) | ≤ 9e-12 |
| tests Table A (+ L7 subset) | ≤ 4e-12 |
| CSSED series | ≤ 1e-11 |
| error split on the slim v4c inputs (`split_point/density/rolling/models`, checks; EWC default and `EWC_NU=12`) vs the R reference outputs | ≤ 4e-12 |
| Hamilton cycles (6 figures, 217 months, Dec 2007 – Dec 2025) | ≤ 1e-11 |
| R-MIDAS / R-MIDAS-L7, Italy | theta diagnostics identical to R; forecasts differ by a median 0.002 EUR/MWh |
| R-MIDAS / R-MIDAS-L7, Germany | RMSE within 0.05 % of R for every spec and horizon; median forecast difference 0.02–0.04 EUR/MWh |

The only non-exact family is the nonlinear one, and the reason is the
optimiser, not the port. R's `optim(method = "L-BFGS-B")` is called without
a gradient, so it uses central finite differences with step `ndeps = 1e-3`;
SciPy uses forward differences with step ~1e-8. On the German windows the
concentrated SSE is very flat along a theta ridge, and R stops earlier. Re-
evaluating both solutions on the same 2,400 German windows, the Python theta
gives a lower SSE in 99.7 % of them (median −0.004 %, never higher than R's),
and it ends at the theta1 = −8 bound more often (28 % vs 9 %). Forecast
accuracy is unaffected (see the table). An analytic gradient, or a smaller
`ndeps`, in `fit_r_midas_fast.R` would bring R to the same minimum.

KS p-values of the PIT reproduce R's `ks.test` exactly: exact distribution for
n < 100, otherwise R's truncated Kolmogorov series (`C_pKS2`, tol 1e-6), which
differs from `scipy.stats.kstwobign` by up to 3e-5.

Remaining cosmetic difference: R's `write.csv` writes missing strings as `NA`,
pandas as an empty field; both read back as missing.

## Runtime notes

The NLS families use the FWL acceleration of the R code: the cross products
are computed once per window and each objective evaluation is O(K²Q²). On 4
cores the validation run above took about 1.5–2.5 min per country and family
(R: 1–1.5 min). Every estimation script pins BLAS to one thread per worker
process before importing numpy; without that, OpenBLAS threads oversubscribe
the cores and the NLS stages run about 10 times slower.
