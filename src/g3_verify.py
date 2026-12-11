"""Rule 3 error-layer checks for G3 (session 16). Independent code path: reads the .npz files directly
(not the parquet tables, not a_g3_metrics.py). Writes out/A/G3/g3_verification.json.
Usage: python3 -m src.g3_verify [--sa6]"""
import sys, json, glob, argparse
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import a_core as A
ROOT = A.ROOT / "out" / "A"
ap = argparse.ArgumentParser(); ap.add_argument("--sa6", action="store_true"); a = ap.parse_args()


def load(run, s, keys):
    fs = sorted(glob.glob(str(ROOT / run / s / "b*.npz")))
    Z = []
    for f in fs:
        with np.load(f, allow_pickle=True) as z:
            Z.append({k: z[k] for k in z.files if k in keys or k.split("_")[0] in keys})
    return Z


def pm(Z, m):
    return np.array([z[f"pred_{m}"] for z in Z])


KEYS = {"pred", "idx", "inbag", "n", "b", "status", "sel"}
out = {}
met = json.loads((ROOT / "G3" / "g3_metrics.json").read_text())["cells"]
ref_src = {"M0": "G2", "M2": "G2", "M1": "G2_tol9_M1", "M1r": "G2_tol9_M1r"}
ref = {m: pm(load(r, "ref", KEYS), m)[0] for m, r in ref_src.items()}
# 0. G3_S2's own reference fit equals the primary references (A9 item 1)
r2 = load("G3_S2", "ref", KEYS)[0]
out["S2_ref_equals_primary_max_abs"] = {m: float(np.abs(r2[f"pred_{m}"] - ref[m]).max()) for m in ref}
# 1. metric recomputation for S2 (and SA6)
arms = {"S2": ("G3_S2", "S2", ["M0", "M1", "M1r", "M2"])}
if a.sa6:
    arms["SA6"] = ("G3_SA6", "S1", ["M1", "M1r"])
rec, worst = {}, 0.0
for arm, (run, s, ms) in arms.items():
    Z = load(run, s, KEYS)
    assert [int(z["b"]) for z in Z] == list(range(1, 201)), f"{arm}: b values not 1..200"
    for m in ms:
        M = pm(Z, m); p = ref[m]; d = np.abs(M - p)
        r = {"avg_MAPE": float(d.mean()), "max_MAPE": float(d.mean(0).max()),
             "share_CII_ge_0.2_T1": float((((M >= 0.10) != (p >= 0.10)).mean(0) >= 0.2).mean()),
             "share_CII_ge_0.2_T2": float((((M >= 0.20) != (p >= 0.20)).mean(0) >= 0.2).mean())}
        if m in ("M1", "M1r"):
            r["n_selected_median"] = float(np.median([int(z[f"n_selected_{m}"]) for z in Z]))
            r["n_selected_zero"] = int(sum(int(z[f"n_selected_{m}"]) == 0 for z in Z))
        rec[f"{arm}|{m}"] = {k: [v, met[f"{arm}|{m}"][k]] for k, v in r.items()}
        worst = max(worst, max(abs(v - met[f"{arm}|{m}"][k]) for k, v in r.items()))
out["recompute_vs_metrics_script"] = rec
out["recompute_max_abs_discrepancy"] = worst
# 2. equal T2 shares across models (S1 M1/M2, S3 M1/M1r, S2 M1r/M2): same count, different patients?
Z2 = load("G3_S2", "S2", KEYS)
flag = {m: (((pm(Z2, m) >= 0.20) != (ref[m] >= 0.20)).mean(0) >= 0.2) for m in ("M1r", "M2")}
out["S2_T2_flagged_M1r_vs_M2"] = {"n_M1r": int(flag["M1r"].sum()), "n_M2": int(flag["M2"].sum()),
                                  "n_both": int((flag["M1r"] & flag["M2"]).sum())}
# 3. S2 composition (A10 caveat): distinct patients and events per resample
uniq = np.array([len(np.unique(z["idx"])) for z in Z2]); rows = np.array([len(z["idx"]) for z in Z2])
out["S2_rows_per_resample"] = sorted(set(rows.tolist()))
out["S2_distinct_patients_mean_min_max"] = [float(uniq.mean()), int(uniq.min()), int(uniq.max())]
# 4. null-gene fits under S2 should equal M0 on the same resample
nullchk = {}
for m in ("M1", "M1r"):
    k = [i for i, z in enumerate(Z2) if int(z[f"n_selected_{m}"]) == 0]
    nullchk[m] = {"n_null": len(k), "max_abs_diff_vs_M0": max([float(np.abs(Z2[i][f"pred_{m}"] - Z2[i]["pred_M0"]).max()) for i in k], default=None)}
out["S2_null_gene_equals_M0"] = nullchk
# 5. S1/S2 seed sharing (A9 item 1), recomputed from stored indices: share of S2 distinct patients present in S1 same b
Z1 = load("G2", "S1", KEYS)
same = [len(set(z2["idx"]) & set(z1["idx"])) / len(set(z2["idx"])) for z1, z2 in zip(Z1, Z2)]
out["S2_in_S1_same_b_share_mean"] = float(np.mean(same))
if a.sa6:
    Z6 = load("G3_SA6", "S1", KEYS)
    out["SA6_resamples_equal_S1"] = all(np.array_equal(z6["idx"], z1["idx"]) for z6, z1 in zip(Z6, Z1))
    out["SA6_ref_equals_primary_max_abs"] = {m: float(np.abs(load("G3_SA6", "ref", KEYS)[0][f"pred_{m}"] - ref[m]).max()) for m in ("M1", "M1r")}
    M0s1 = {int(z["b"]): z["pred_M0"] for z in Z1}
    out["SA6_null_gene_equals_M0"] = {m: {"n_null": sum(int(z[f"n_selected_{m}"]) == 0 for z in Z6),
                                          "max_abs_diff_vs_M0": max([float(np.abs(z[f"pred_{m}"] - M0s1[int(z["b"])]).max())
                                                                     for z in Z6 if int(z[f"n_selected_{m}"]) == 0], default=None)}
                                      for m in ("M1", "M1r")}
(ROOT / "G3" / "g3_verification.json").write_text(json.dumps(out, indent=1))
print(json.dumps(out, indent=1))
