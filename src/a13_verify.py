"""Rule 3 error-layer check for A13 (session 21). Independent of a_a13_refseed.py / a_g3_metrics: reads
predictions.parquet / resamples.parquet with pandas and the reference npz files directly, own MAPE, CII and
batch-means code. Compares every cell x reference avg MAPE and CII share, the ratios and Test 1/3 relative changes.
Usage: python3 src/a13_verify.py -> out/A/A13/a13_verification.json
"""
import json
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / "out" / "A"
RUNS = {("S1", "M0"): ("G2", "S1"), ("S1", "M2"): ("G2", "S1"), ("S1", "M1"): ("G2_tol9_M1", "S1"), ("S1", "M1r"): ("G2_tol9_M1r", "S1"),
        ("S3", "M0"): ("G2", "S3"), ("S3", "M2"): ("G2", "S3"), ("S3", "M1"): ("G2_tol9_M1", "S3"), ("S3", "M1r"): ("G2_tol9_M1r", "S3"),
        **{("S2", m): ("G3_S2", "S2") for m in ["M0", "M1", "M1r", "M2"]},
        ("SA6", "M1"): ("G3_SA6", "S1"), ("SA6", "M1r"): ("G3_SA6", "S1"), ("SA6b", "M1"): ("G3_SA6b", "S2"), ("SA6b", "M1r"): ("G3_SA6b", "S2")}
K0 = {"M0": "G2", "M2": "G2", "M1": "G2_tol9_M1", "M1r": "G2_tol9_M1r"}


def refs(m):
    L = []
    for k in range(20):
        run = K0[m] if k == 0 else (f"D9_S1_k{k}" if k <= 9 else f"D9_ref_k{k}")
        L.append(np.load(OUT / run / "ref" / "b000.npz", allow_pickle=True)[f"pred_{m}"])
    L = np.array(L); return {**{"k%02d" % k: L[k] for k in range(20)}, "avg": L.mean(0)}


def bm(x):
    x = np.asarray(x); k = len(x) // 10; return np.std(x[:10 * k].reshape(10, k).mean(1), ddof=1) / np.sqrt(10)


met = json.loads((OUT / "A13" / "a13_metrics.json").read_text())
RF = {m: refs(m) for m in ["M0", "M1", "M1r", "M2"]}; mats = {}
for (arm, m), (run, sch) in RUNS.items():
    P = pd.read_parquet(OUT / run / "predictions.parquet", columns=["scheme", "model", "b", "patient", "pred"])
    R = pd.read_parquet(OUT / run / "resamples.parquet")
    st = R[(R.scheme == sch) & (R.model == m) & (R.status != "excluded")].sort_values("b").b.to_numpy()[:200]
    w = P[(P.scheme == sch) & (P.model == m) & P.b.isin(st)].pivot(index="b", columns="patient", values="pred").sort_index()
    mats[arm, m] = w.to_numpy()
worst = {"avg_MAPE": 0.0, "CII": 0.0, "ratios_and_rel": 0.0}; recomputed = {}
for r in list(RF["M1"].keys()):
    A = {}; D = {}
    for (arm, m), M in mats.items():
        p = RF[m][r]; ad = np.abs(M - p); A[arm, m] = ad.mean(); D[arm, m] = ad.mean(1)
        cii = (((M >= 0.10) != (p >= 0.10)).mean(0) >= 0.2).mean()
        if r == "k00":
            c = met["cells"][f"{arm}|{m}"]
            worst["avg_MAPE"] = max(worst["avg_MAPE"], abs(A[arm, m] - c["avg_MAPE_k0"])); worst["CII"] = max(worst["CII"], abs(cii - c["CII_k0"]))
        if r == "avg":
            c = met["cells"][f"{arm}|{m}"]
            worst["avg_MAPE"] = max(worst["avg_MAPE"], abs(A[arm, m] - c["avg_MAPE_avgref"])); worst["CII"] = max(worst["CII"], abs(cii - c["CII_avgref"]))
        recomputed.setdefault(f"{arm}|{m}", []).append(A[arm, m])
        CI = locals().setdefault("CI", {}); CI[arm, m] = cii
    mine = {"ratio_S1": A["S1", "M1"] / A["S1", "M0"], "ratio_S2": A["S2", "M1"] / A["S2", "M0"], "ratio_S3": A["S3", "M1"] / A["S3", "M0"],
            "Test1_M1_rel": (D["SA6", "M1"] - D["S1", "M1"]).mean() / A["S1", "M1"], "Test3_M1_rel": (D["SA6b", "M1"] - D["S2", "M1"]).mean() / A["S2", "M1"],
            "Test1_M1_z": (D["SA6", "M1"] - D["S1", "M1"]).mean() / bm(D["SA6", "M1"] - D["S1", "M1"]),
            "Test3_M1_z": (D["SA6b", "M1"] - D["S2", "M1"]).mean() / bm(D["SA6b", "M1"] - D["S2", "M1"])}
    mine["Q2_crit2_rel_change"] = abs(mine["ratio_S3"] - mine["ratio_S1"]) / mine["ratio_S1"]   # D42 check: base r_S1, as G2
    for mm in ("M0", "M1", "M2"):
        worst["ratios_and_rel"] = max(worst["ratios_and_rel"], abs(100 * (CI["S3", mm] - CI["S1", mm]) - met["per_reference"][r]["Q2_crit3_pp"][mm]))
    for k, v in mine.items():
        worst["ratios_and_rel"] = max(worst["ratios_and_rel"], abs(v - met["per_reference"][r][k]) / max(1.0, abs(v)))
for key, v in recomputed.items():
    v = np.array(v[:20]); c = met["cells"][key]
    for a, b in ((np.median(v), c["avg_MAPE_median"]), (v.min(), c["avg_MAPE_min"]), (v.max(), c["avg_MAPE_max"])):
        worst["avg_MAPE"] = max(worst["avg_MAPE"], abs(a - b))
out = {"max_abs_discrepancy": worst, "n_cells": len(mats), "n_refs": 21}
(OUT / "A13" / "a13_verification.json").write_text(json.dumps(out, indent=1)); print(out)
