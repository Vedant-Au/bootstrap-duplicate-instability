"""Rule 3 error-layer check for the §10 SAs (session 22). Independent of a_sa_metrics / a_g3_metrics: pandas pivot of
predictions.parquet, own MAPE / CII / ratio / Q2 code. Compares with out/A/SA/sa_metrics*.json.
Usage: python3 src/sa_verify.py SA1_dmfs [SA2_excl2 ...] -> out/A/SA/sa_verification_<names>.json"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
O = Path(__file__).resolve().parents[1] / "out" / "A"
res = {}
for nm in sys.argv[1:]:
    mf = O / "SA" / f"sa_metrics_{nm}.json"
    if not mf.exists(): mf = O / "SA" / "sa_metrics.json"
    met = json.loads(mf.read_text())["sa"][nm]
    P = pd.read_parquet(O / nm / "predictions.parquet"); R = pd.read_parquet(O / nm / "resamples.parquet")
    worst = 0.0; A = {}; C = {}
    for key, c in met["cells"].items():
        s, m = key.split("|")
        good = R[(R.scheme == s) & (R.model == m) & (R.status != "excluded")].sort_values("b").b.to_numpy()[:200]
        W = P[(P.scheme == s) & (P.model == m) & P.b.isin(good)].pivot(index="b", columns="patient", values="pred").sort_index().to_numpy()
        ref = P[(P.scheme == "ref") & (P.model == m)].sort_values("patient").pred.to_numpy()
        A[key] = np.abs(W - ref).mean(); C[key] = (((W >= 0.10) != (ref >= 0.10)).mean(0) >= 0.2).mean()
        worst = max(worst, abs(A[key] - c["avg_MAPE"]), abs(C[key] - c["share_CII_ge_0.2_T1"]))
        assert W.shape == (200, met["n"]), (key, W.shape)
    if "Q2" in met:
        r1, r3 = A["S1|M1"] / A["S1|M0"], A["S3|M1"] / A["S3|M0"]
        worst = max(worst, abs(abs(r3 - r1) / r1 - met["Q2"]["2_ratio_rel_change"]))
        for mm in ("M0", "M1"):
            worst = max(worst, abs(100 * (C[f"S3|{mm}"] - C[f"S1|{mm}"]) - met["Q2"]["3_pp_diff_share_CII_ge_0.2_T1"][mm]))
    res[nm] = {"max_abs_discrepancy": float(worst), "cells": len(A)}
(O / "SA" / f"sa_verification_{'_'.join(sys.argv[1:])}.json").write_text(json.dumps(res, indent=1)); print(res)
