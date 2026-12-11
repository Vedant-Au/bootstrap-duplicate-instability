"""Simulation arm: POST HOC estimands (labelled; not in A16). Written 14 Oct 2026 (session 26) after the R = 50
results were seen (they motivated it: every scheme reads low for M0 and M2) and BEFORE any R = 100 result.
Reads stored predictions only.

Why: A16's true instability compares two independent fits, |p_j - p0| (p0 = the D_r reference). Even a resampling
scheme that captured a fit's own sampling error exactly would read low against it: if p_j and p0 were independent
normal with the same SD, E|p_j - p0| = sqrt(2) x E|p_j - mean p|. Two alternative targets are computed here:
  (a) spread:  T_spread_r = mean_i mean_j |p_j,i - pbar_i|,  pbar_i = mean_j p_j,i   (sampling variability of a fit)
  (b) error:   T_err_r    = mean_i mean_j |p_j,i - pi_i|,    pi_i = true 5-y risk of patient i under the DGM
and, as a check of the sqrt(2) reading, the ratio A16-true / T_spread per model.
For each scheme x model: relative bias of the scheme's avg MAPE against (a) and (b), with the same delta-method MCSE
as sim_metrics. Descriptive; not used for any A16 expectation or rule.

  python3 -m src.sim_posthoc [--R 100]   # -> out/SIM/metrics/sim_posthoc_R<R>.json
"""
import sys, json, time, hashlib, argparse
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sim_metrics as SM
import sim_dgm as D


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--R", type=int, default=100); a = ap.parse_args()
    R, J, B, N = a.R, 500, 100, SM.N
    TR, _, _ = SM.load_truth(J)
    P = D.load_params()
    rows = {}
    for r in range(1, R + 1):
        ref, _, _ = SM.load_ref(r)
        z = np.load(D.DATA_DIR / f"D_r{r:03d}.npz")
        pi = D.true_risk5(z["eta"], P)
        sl = slice((r - 1) * N, r * N)
        for m in SM.MODELS:
            Tm = TR[m][:, sl]
            pbar = Tm.mean(0)
            t_a16 = float(np.abs(Tm - ref[m]).mean())
            t_spread = float(np.abs(Tm - pbar).mean())
            t_err = float(np.abs(Tm - pi).mean())
            rows.setdefault(("true", m), []).append((t_a16, t_spread, t_err))
            for s in (["S1", "S3", "S1g"] if m == "M1" else ["S1", "S3"]):
                Mx, _, _ = SM.load_cell(r, s, m, B)
                rows.setdefault((s, m), []).append(float(np.abs(Mx - ref[m]).mean()))
    out = {"R": R, "label": "POST HOC (not in A16)", "ratio_A16true_over_spread": {}, "cells": {}}
    for m in SM.MODELS:
        t = np.array(rows[("true", m)])
        out["ratio_A16true_over_spread"][m] = {"mean_ratio": float(np.mean(t[:, 0] / t[:, 1])), "sqrt2": float(np.sqrt(2)),
                                              "mean_T_A16": float(t[:, 0].mean()), "mean_T_spread": float(t[:, 1].mean()),
                                              "mean_T_err": float(t[:, 2].mean())}
        for s in (["S1", "S3", "S1g"] if m == "M1" else ["S1", "S3"]):
            est = np.array(rows[(s, m)])
            out["cells"][f"{s}|{m}"] = {"vs_spread": SM.perf(est, t[:, 1]), "vs_error": SM.perf(est, t[:, 2])}
    out["_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    out["_script_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    od = SM.OUT / "metrics"; od.mkdir(parents=True, exist_ok=True)
    (od / f"sim_posthoc_R{R}.json").write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps({"written": str(od / f"sim_posthoc_R{R}.json")}))


if __name__ == "__main__":
    main()
