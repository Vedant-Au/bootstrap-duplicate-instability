"""Rule 3 error-layer checks for SA6b (session 17, A11). Independent code path: reads the .npz files directly
(not the parquet tables, not a_sa6b_metrics.py). Writes out/A/G3/sa6b_verification.json.
Usage: python3 src/sa6b_verify.py   (written 8 Oct 2026, before any SA6b metric)"""
import sys, json, glob
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import a_core as A
ROOT = A.ROOT / "out" / "A"


def load(run, s):
    out = []
    for f in sorted(glob.glob(str(ROOT / run / s / "b*.npz"))):
        with np.load(f, allow_pickle=True) as z:
            out.append({k: z[k] for k in z.files})
    return out


ref_src = {"M0": "G2", "M2": "G2", "M1": "G2_tol9_M1", "M1r": "G2_tol9_M1r"}
ref = {m: load(r, "ref")[0][f"pred_{m}"] for m, r in ref_src.items()}
met = json.loads((ROOT / "G3" / "sa6b_metrics.json").read_text())
g3 = json.loads((ROOT / "G3" / "g3_metrics.json").read_text())["cells"]
Zb = [z for z in load("G3_SA6b", "S2") if int(z["b"]) <= 200]  # B = 200 cells (Test 3 pairing); b > 200 = A7 item 8 extension, checked under --b500
Z2 = load("G3_S2", "S2"); Z3 = load("G2", "S3")
out = {}
out["b_values_ok"] = [int(z["b"]) for z in Zb] == list(range(1, 201))
out["resamples_equal_S2"] = all(np.array_equal(a["idx"], b["idx"]) for a, b in zip(Zb, Z2))
out["machines"] = {str(k): int(v) for k, v in zip(*np.unique([str(z.get("machine", "?")) for z in Zb], return_counts=True))}
out["config_sha256"] = sorted(set(str(z["config_sha256"]) for z in Zb))
out["status"] = {m: sorted(set(str(z[f"status_{m}"]) for z in Zb)) for m in ("M1", "M1r")}
rec, worst, d_b = {}, 0.0, {}
for m in ("M1", "M1r"):
    M = np.array([z[f"pred_{m}"] for z in Zb]); p = ref[m]; d = np.abs(M - p)
    assert np.isfinite(M).all() and M.min() >= 0 and M.max() <= 1
    d_b[m] = d.mean(1)
    r = {"avg_MAPE": float(d.mean()), "max_MAPE": float(d.mean(0).max()),
         "share_CII_ge_0.2_T1": float((((M >= 0.10) != (p >= 0.10)).mean(0) >= 0.2).mean()),
         "share_CII_ge_0.2_T2": float((((M >= 0.20) != (p >= 0.20)).mean(0) >= 0.2).mean()),
         "n_selected_median": float(np.median([int(z[f"n_selected_{m}"]) for z in Zb])),
         "n_selected_zero": int(sum(int(z[f"n_selected_{m}"]) == 0 for z in Zb))}
    c = met["cells"][f"SA6b|{m}"]
    rec[m] = {k: [v, c[k]] for k, v in r.items()}; worst = max(worst, max(abs(v - c[k]) for k, v in r.items()))
out["recompute_vs_metrics_script"] = rec
out["recompute_max_abs_discrepancy"] = worst
# Test 3 recomputed: paired mean difference SA6b - S2 and relative change
t3 = {}
for m in ("M1", "M1r"):
    d2 = np.abs(np.array([z[f"pred_{m}"] for z in Z2]) - ref[m]).mean(1)
    diff = float((d_b[m] - d2).mean())
    t3[m] = {"diff": diff, "rel_change": diff / float(d2.mean()), "script_diff": met["A11_test3"][m]["diff"],
             "abs_discrepancy": abs(diff - met["A11_test3"][m]["diff"])}
out["test3_recomputed"] = t3
# g recomputed from the three arms' average MAPEs (M0 from S2 and S3 stored predictions)
mape = lambda Z, m: float(np.abs(np.array([z[f"pred_{m}"] for z in Z]) - ref[m]).mean())
rS2 = mape(Z2, "M1") / mape(Z2, "M0")
Z3m1 = load("G2_tol9_M1", "S3")  # A8: S3 M1 at tol 1e-9
rS3 = mape(Z3m1, "M1") / mape(Z3, "M0")
rB = float(d_b["M1"].mean()) / mape(Z2, "M0")
gg = (np.log(rB) - np.log(rS3)) / (np.log(rS2) - np.log(rS3))
out["g_recomputed"] = {"r_SA6b": rB, "r_S2": rS2, "r_S3": rS3, "g": float(gg), "script_g": met["A11_g"]["g"], "abs_discrepancy": abs(float(gg) - met["A11_g"]["g"])}
# null-gene SA6b fits should equal S2's M0 on the same resample (unpenalised clinical part; Coxnet tolerance)
M0 = {int(z["b"]): z["pred_M0"] for z in Z2}
out["null_gene_equals_M0"] = {m: {"n_null": sum(int(z[f"n_selected_{m}"]) == 0 for z in Zb),
                                  "max_abs_diff_vs_M0": max([float(np.abs(z[f"pred_{m}"] - M0[int(z["b"])]).max()) for z in Zb if int(z[f"n_selected_{m}"]) == 0], default=None)}
                              for m in ("M1", "M1r")}
refb = load("G3_SA6b", "ref")
out["SA6b_ref_equals_primary_max_abs"] = ({m: float(np.abs(refb[0][f"pred_{m}"] - ref[m]).max()) for m in ("M1", "M1r")} if refb else "no ref file")
(ROOT / "G3" / "sa6b_verification.json").write_text(json.dumps(out, indent=1))
print(json.dumps(out, indent=1))

# --- B = 500 extension check (A7 item 8; added session 18, before any b > 200 metric). Run: python3 src/sa6b_verify.py --b500
if "--b500" in sys.argv:
    Z5 = load("G3_SA6b", "S2")
    ext = {"b_values_1_500": [int(z["b"]) for z in Z5] == list(range(1, 501)),
           "config_sha256_by_range": {"1-200": sorted(set(str(z["config_sha256"]) for z in Z5 if int(z["b"]) <= 200)),
                                      "201-500": sorted(set(str(z["config_sha256"]) for z in Z5 if int(z["b"]) > 200))},
           "status": {m: sorted(set(str(z[f"status_{m}"]) for z in Z5)) for m in ("M1", "M1r")},
           "machines_201_500": {str(k): int(v) for k, v in zip(*np.unique([str(z.get("machine", "?")) for z in Z5 if int(z["b"]) > 200], return_counts=True))}}
    m5 = json.loads((ROOT / "G3" / "sa6b_metrics.json").read_text())["B500"]["cells"]
    worst = 0.0
    for m in ("M1", "M1r"):
        M = np.array([z[f"pred_{m}"] for z in Z5]); p = ref[m]; d = np.abs(M - p)
        assert np.isfinite(M).all() and M.min() >= 0 and M.max() <= 1
        r = {"avg_MAPE": float(d.mean()), "max_MAPE": float(d.mean(0).max()),
             "n_selected_median": float(np.median([int(z[f"n_selected_{m}"]) for z in Z5])),
             "n_selected_zero": int(sum(int(z[f"n_selected_{m}"]) == 0 for z in Z5))}
        ext[f"recompute_{m}"] = {k: [v, m5[f"SA6b|{m}"][k]] for k, v in r.items()}
        worst = max(worst, max(abs(v - m5[f"SA6b|{m}"][k]) for k, v in r.items()))
    ext["recompute_max_abs_discrepancy"] = worst
    out["B500"] = ext
    (ROOT / "G3" / "sa6b_verification.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(ext, indent=1))
