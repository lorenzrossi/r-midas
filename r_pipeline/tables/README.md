# Paper tables built from the pipeline outputs

Copies of the table scripts that live in `tables_v3/scripts/` of the project
folder (outside this repository). They import `common.py` from that folder
(paths `M`, `OUTP`, `marks()`), so run them from there:

| script | reads | writes |
|---|---|---|
| `tab_split.py` | `midas_codes/results_split/split_{point,density}_<cc>.csv` (from `error_split.R` or `python_pipeline/error_split.py`) | `tables_v3/tab_split_*.tex`, `tab_app_split_*.tex` |
