"""Rule 3 error-layer check for the §9 decomposition (A12). Independent code path from src/a_d9_metrics.py:
builds a long table (pandas) from the .npz files and estimates the variance components with groupby on
population variances (law of total variance with a small-sample correction), then compares per-cell medians
with out/A/D9/d9_metrics.json. Written 9 Oct 2026 (session 20), before any §9 metric was computed.
Identity used: for balanced data, MSW = mean_r var_k(y, ddof=1); MSB = K * var_r(mean_r, ddof=1).
Usage: python3 src/d9_verify.py
"""
import sys, json
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
import a_core as A
OUT = A.ROOT / "out" / "A"
K0 = {"S1": {"M0": "G2", "M2": "G2", "M1": "G2_tol9_M1", "M1r": "G2_tol9_M1r"}, "SA6": {"M1": "G3_SA6", "M1r": "G3_SA6"}}


def long_table(arm, m):
    rows = []
    for k in range(10):
        run = K0[arm][m] if k == 0 else f"D9_{arm}_k{k}"
        for b in range(1, 21):
            with np.load(OUT / run / "S1" / f"b{b:03d}.npz", allow_pickle=True) as z:
                p = z[f"pred_{m}"]
            rows.append(pd.DataFrame({"r": b, "k": k, "i": np.arange(len(p)), "p": p}))
    return pd.concat(rows, ignore_index=True)


met = json.loads((OUT / "D9" / "d9_metrics.json").read_text())
res, worst = {}, 0.0
for arm, models in (("S1", ["M0", "M1", "M1r", "M2"]), ("SA6", ["M1", "M1r"])):
    for m in models:
        T = long_table(arm, m)
        assert T.groupby(["i", "r"]).size().eq(10).all()
        msw = T.groupby(["i", "r"]).p.var(ddof=1).groupby("i").mean()
        msb = 10 * T.groupby(["i", "r"]).p.mean().groupby("i").var(ddof=1)
        s_seed = msw; s_samp = ((msb - msw) / 10).clip(lower=0)
        tot = s_seed + s_samp
        share = (s_seed / tot).where(tot > 1e-20)   # same floating-point-zero rule as a_d9_metrics (D40)
        mine = {"median_share": float(share.median()), "median_sd_seed": float(np.sqrt(s_seed).median()),
                "median_sd_sample": float(np.sqrt(s_samp).median())}
        c = met["seed"][f"{arm}|{m}"]
        theirs = {"median_share": c["seed_share"]["median"] if c.get("seed_share") else float("nan"),
                  "median_sd_seed": c["sd_seed"]["median"], "median_sd_sample": c["sd_sample"]["median"]}
        d = max(abs(mine[k] - theirs[k]) for k in mine if np.isfinite(mine[k]) and np.isfinite(theirs[k]))
        worst = max(worst, d)
        res[f"{arm}|{m}"] = {"recomputed": mine, "metrics_script": theirs, "max_abs_diff": d}
out = {"cells": res, "max_abs_discrepancy": worst}
(OUT / "D9" / "d9_verification.json").write_text(json.dumps(out, indent=1))
print(json.dumps(out, indent=1))
