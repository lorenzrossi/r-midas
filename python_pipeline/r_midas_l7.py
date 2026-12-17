#!/usr/bin/env python3
# =============================================================================
# PYTHON PIPELINE - R-MIDAS-L7 (port of r_pipeline/midas_codes/r_midas_l7.R)
#
# R-MIDAS with the exponential Almon polynomial on the CONSECUTIVE daily lags
# 1..7 (family R_MIDAS_L7).  Same 252/256 specifications, theta box, starts,
# iterated forecasts, normalised asinh and calendar dummies as r_midas.py:
# this wrapper only sets the family parameters and calls the shared code, so
# the two families cannot drift apart.
#
# Why: the exp-Almon curve is designed for a run of consecutive lags; on the
# gappy set {1,2,3,7} the smoothness restriction has little meaning.  With
# lags 1..7 it compresses 7 coefficients into (delta, theta1, theta2) and
# uses the same information as the benchmark (prices up to one week back).
#
# Outputs carry the prefix r_midas_l7 (forecasts, _sd, spec dictionary,
# results/coefficients/r_midas_l7_<cc>.csv with phi_1 ... phi_7).
# =============================================================================
import os

FAMILY_ENV = {"RMIDAS_LAGS": "1:7", "RMIDAS_PREFIX": "r_midas_l7",
              "RMIDAS_FAMILY": "R_MIDAS_L7"}


def main():
    old = {k: os.environ.get(k) for k in FAMILY_ENV}
    os.environ.update(FAMILY_ENV)     # inherited by the worker processes
    try:
        import r_midas
        r_midas.main()
    finally:
        # restore, so a later stage in the same process is not affected
        for k, v in old.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v


if __name__ == "__main__":
    main()
