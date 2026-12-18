# estimation_v4_crps — exact CRPS re-score of the v4 forecasts (README_v4b, section 3.2)

No re-estimation: `forecasts -> ../estimation_v4/forecasts` (read-only), `VST_MODE=normalized`
(the transformation the forecasts were produced with), both countries.  Stages run here:
`density` (log score, EXACT CRPS, truncated CRPS, ACPS, PIT; DM + GW vs benchmark and vs the
daily-only twin; `crps_summary_<cc>.csv`, `crps_twin_summary_<cc>.csv`) and `tests` (Tables A / B
with the exact CRPS merged).  Outputs in `results/` here; `estimation_v4/` is untouched.
