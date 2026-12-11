"""Monte Carlo error of the §9 median seed share (docs/14 §Scope: "consider R = 20 -> 40 only if the MCSE
of the median seed share is large"). Written 9 Oct 2026 (session 21), before d9_metrics.json existed.
Two bootstraps of the median-over-patients seed share, per arm|model, 2,000 replicates, rng seed 20261009:
  (a) over resamples r (rows of the R x K design, all K seeds kept): Monte Carlo error from using R = 20;
  (b) over patients (as worded in docs/14): how much the median moves with the 196 patients.
Reading fixed now (no threshold existed in docs/14): MCSE (a) > 0.05 on the share scale counts as "large" and
would make R = 40 a recommended follow-up; it is not run automatically.
Usage: python3 src/a_d9_mcse.py   (needs every §9 file; reuses arm_array/components from a_d9_metrics)
"""
import sys, json
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import a_d9_metrics as D

NB, SEED, LARGE = 2000, 20261009, 0.05


def med_share(P):
    share = D.components(P)[2]
    return float(np.nanmedian(share))


def main():
    rng = np.random.default_rng(SEED); out = {"n_boot": NB, "rng_seed": SEED, "large_if_mcse_r_gt": LARGE, "cells": {}}
    for arm, models in (("S1", ["M1", "M1r", "M2"]), ("SA6", ["M1", "M1r"])):
        for m in models:
            P = D.arm_array(arm, m, False)
            R, K, n = P.shape
            est = med_share(P)
            br = [med_share(P[rng.integers(0, R, R)]) for _ in range(NB)]
            bp = [med_share(P[:, :, rng.integers(0, n, n)]) for _ in range(NB)]
            out["cells"][f"{arm}|{m}"] = {"median_share": est, "mcse_over_resamples": float(np.std(br, ddof=1)),
                                          "se_over_patients": float(np.std(bp, ddof=1)),
                                          "large": bool(np.std(br, ddof=1) > LARGE)}
    od = D.OUT / "D9"; od.mkdir(parents=True, exist_ok=True)
    (od / "d9_mcse.json").write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
