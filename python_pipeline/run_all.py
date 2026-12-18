#!/usr/bin/env python3
# =============================================================================
# PYTHON PIPELINE - ORCHESTRATOR (equivalent of r_pipeline/midas_codes/run_all.R)
#
# Every stage runs in its OWN Python process, as in run_all.R: the estimation
# stages leave large objects behind, and a fresh process also isolates the
# environment variables the family wrappers set (r_midas_l7).
#
# DEFAULT order (run_all.R minus ols_check, which is R-only):
#   ar           ar_benchmark.py      AR(1,2,3,7) + calendar; ar_dum = benchmark
#   arx          arx_free_lags.py     same specs as r_midas, AR coefficients free
#   r_midas      r_midas.py           standard R-MIDAS (exp-Almon on J = {1,2,3,7})
#   r_midas_l7   r_midas_l7.py        R-MIDAS with the Almon polynomial on 1..7
#   combination  combination_subperiod_gr.py   combos + subperiods (DM, GW) + GR
#   summary      summary_table_ar_r_midas.py   point-forecast metrics, all families
#   density      density_eval.py      log score / CRPS / ACPS / PIT, DM + GW
#   tests        tests_dm_gw.py       Table A (vs benchmark) / Table B (vs twin)
#   cssed        cssed_plots.py       cumulative squared-error-difference plots
#
# Other stages, selectable via STAGES: ru_midas, r_midas_ext, surveys_h,
# summary_all (summary_table.py), error_split, hamilton.
#
# Usage:
#   python3 run_all.py
#   STAGES=ar,r_midas,summary python3 run_all.py
#
# Knobs (forwarded to every stage): COUNTRY_NAME, N_CORES, SPEC_LIMIT,
# WINDOW_DAYS, VST_MODE, LF_IT_SURVEY, RMIDAS_THETA2_MAX, RMIDAS_DISCOUNT,
# SPEC_REQUIRE_LF, COMB_MACRO_ONLY, DENSITY_RECAL, RECAL_WINDOW, RECAL_MIN,
# RESULT_SUBDIR, REPORT_TWINS, V2_DATA_DIR, PY_RUN_DIR, FAMILIES (combination
# stage; default = the families whose estimation stages are in the run).
# =============================================================================

import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))

STAGE_FILES = {
    "ar": "ar_benchmark.py",
    "arx": "arx_free_lags.py",
    "r_midas": "r_midas.py",
    "r_midas_l7": "r_midas_l7.py",
    "ru_midas": "ru_midas.py",
    "r_midas_ext": "r_midas_extended.py",
    "surveys_h": "r_midas_surveys_h.py",
    "combination": "combination_subperiod_gr.py",
    "summary": "summary_table_ar_r_midas.py",
    "summary_all": "summary_table.py",
    "density": "density_eval.py",
    "tests": "tests_dm_gw.py",
    "cssed": "cssed_plots.py",
    "error_split": "error_split.py",
    "hamilton": "hamilton_figures.py",
}

DEFAULT_ORDER = ["ar", "arx", "r_midas", "r_midas_l7",
                 "combination", "summary", "density", "tests", "cssed"]

# families handed to the combination stage (unless FAMILIES is set)
FAM_STAGE = {"r_midas": "r_midas", "arx": "arx", "r_midas_l7": "r_midas_l7"}


def main():
    stages = os.environ.get("STAGES", "")
    order = [s.strip() for s in stages.split(",") if s.strip()] if stages else DEFAULT_ORDER
    families_default = ",".join(v for k, v in FAM_STAGE.items() if k in order) or "r_midas"
    t0 = time.time()
    print(f"=== Python pipeline start: {time.strftime('%Y-%m-%d %H:%M:%S')} ===")
    print("stages:", " -> ".join(order))
    g = os.environ.get
    print(f"settings: VST_MODE={g('VST_MODE', 'normalized')} LF_IT_SURVEY={g('LF_IT_SURVEY', 'iesi_it')} "
          f"RMIDAS_THETA2_MAX={g('RMIDAS_THETA2_MAX', '8')} WINDOW_DAYS={g('WINDOW_DAYS', '3650')} "
          f"N_CORES={g('N_CORES', 'auto')} FAMILIES={g('FAMILIES', families_default)}")
    print(f"          SPEC_REQUIRE_LF={g('SPEC_REQUIRE_LF', '1')} COMB_MACRO_ONLY={g('COMB_MACRO_ONLY', '1')} "
          f"DENSITY_RECAL={g('DENSITY_RECAL', '0')} RECAL_WINDOW={g('RECAL_WINDOW', '365')} "
          f"RECAL_MIN={g('RECAL_MIN', '180')} RESULT_SUBDIR={g('RESULT_SUBDIR', 'results')} "
          f"REPORT_TWINS={g('REPORT_TWINS', '0')}")
    failed = []
    for st in order:
        if st not in STAGE_FILES:
            print(f"\nUnknown stage '{st}' (known: {', '.join(STAGE_FILES)}) - skipped.")
            continue
        fp = os.path.join(HERE, STAGE_FILES[st])
        print(f"\n[{st}] {STAGE_FILES[st]}", flush=True)
        if not os.path.exists(fp):
            print("  file not found - stage skipped.")
            continue
        env = dict(os.environ)
        if st == "combination" and not env.get("FAMILIES"):
            env["FAMILIES"] = families_default
        ts = time.time()
        status = subprocess.call([sys.executable, fp], env=env, cwd=HERE)
        el = (time.time() - ts) / 60
        if status != 0:
            failed.append(st)
            print(f"  stage '{st}' FAILED (exit status {status}) after {el:.1f} mins")
        else:
            print(f"  stage '{st}' done in {el:.1f} mins")
    print(f"\n=== Python pipeline done in {(time.time() - t0) / 60:.1f} mins ===")
    if failed:
        print("FAILED stages:", ", ".join(failed))
        sys.exit(1)


if __name__ == "__main__":
    main()
