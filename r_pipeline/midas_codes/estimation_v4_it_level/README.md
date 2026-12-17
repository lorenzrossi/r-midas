# estimation_v4_it_level — Italy only, electricity price modelled with VST_MODE=level (README_v4b, section 3.1)

Same v4 data (`data -> ../data_v4`), same settings as `estimation_v4` (theta2 free, 7 starts,
window 3650, IESI, all four families, all stages), except the transformation of the price:
`level` instead of the normalised asinh.  Fuel prices stay in logs.  Orientation run: the
transformation must be chosen on a validation period for the paper (README_v4b, section 6).
Compare with the other variants only on the EUR scale (`results_compare/compare_vst_it.csv`).
