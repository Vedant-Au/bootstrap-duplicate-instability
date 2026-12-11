"""Rule 3 error-layer check for SA8 / SA8g (A15). Written 12 Oct 2026 (session 24), before any SA8 metric.
Independent of a_sa8_metrics / a_g3_metrics / a_g2_metrics: reads the raw .npz files (not the parquet tables), with its own
MAPE, CII, batch-means MCSE, paired-difference and verdict code. Compares with out/A/SA8/sa8_metrics.json.
Usage: python3 src/sa8_verify.py -> out/A/SA8/sa8_verification.json"""
import json
from pathlib import Path
import numpy as np
O = Path(__file__).resolve().parents[1] / "out" / "A"
met = json.loads((O / "SA8" / "sa8_metrics.json").read_text())
GRID = [(5, "sqrt"), (5, "0.1"), (15, "sqrt"), (15, "0.1"), (30, "sqrt"), (30, "0.1")]


def load(run, s, m):
    W = np.array([np.load(O / run / s / f"b{b:03d}.npz", allow_pickle=True)[f"pred_{m}"] for b in range(1, 201)])
    r = np.load(O / run / "ref" / "b000.npz", allow_pickle=True)[f"pred_{m}"]
    gi = (np.array([int(np.load(O / run / s / f"b{b:03d}.npz", allow_pickle=True)[f"m2t_grid_index_{m}"]) for b in range(1, 201)])
          if m == "M2t" else None)
    return W, r, gi


def mcse(x):
    bm = [np.mean(x[i * 20:(i + 1) * 20]) for i in range(10)]
    return float(np.std(bm, ddof=1) / np.sqrt(10))


src = {"M2t": "SA8_M2t", "M2": "SA8_M2t", "M0": "G2", "M1": "G2_tol9_M1"}
d, A, C, GI = {}, {}, {}, {}
for s in ("S1", "S3"):
    for m, run in src.items():
        W, r, gi = load(run, s, m)
        dev = np.abs(W - r)
        d[s, m] = dev.mean(axis=1); A[s, m] = float(dev.mean())
        C[s, m] = float(np.mean(np.mean((W >= 0.10) != (r >= 0.10), axis=0) >= 0.2))
        if gi is not None: GI[s] = gi
worst = 0.0
for (s, m), v in A.items():
    worst = max(worst, abs(v - met["cells"][f"{s}|{m}"]["avg_MAPE"]), abs(C[s, m] - met["cells"][f"{s}|{m}"]["share_CII_ge_0.2_T1"]),
                abs(mcse(d[s, m]) - met["cells"][f"{s}|{m}"]["MCSE_avg_MAPE"]))
res = {"cells_checked": len(A), "E5": {}}
for s in ("S1", "S3"):
    x = d[s, "M2t"] - d[s, "M2"]; diff, se = float(x.mean()), mcse(x)
    v = "holds" if diff > 2 * se else ("surprise" if diff < -2 * se else "within")
    mv = met["E5"][s]
    worst = max(worst, abs(diff - mv["diff"]), abs(se - mv["mcse"]), abs(diff / A[s, "M2"] - mv["rel_change"]))
    res["E5"][s] = {"diff": diff, "mcse": se, "verdict_agrees": v == {"E": "holds", "s": "surprise", "w": "within"}[mv["verdict"][0]]}
    rk = sorted(["M0", "M1", "M2t"], key=lambda m: A[s, m])
    res[f"ranking_{s}_agrees"] = rk == met["Q2_with_M2t"]["ranking_M0_M1_M2t"][s]
    cnt = {f"{GRID[k][0]}|{GRID[k][1]}": int((GI[s] == k).sum()) for k in range(6)}
    res[f"tuning_counts_{s}_agree"] = cnt == met["cells"][f"{s}|M2t"]["tuning"]["chosen_counts"]
dpp = 100 * (C["S3", "M2t"] - C["S1", "M2t"])
worst = max(worst, abs(dpp - met["Q2_with_M2t"]["3_pp_diff_share_CII_ge_0.2_T1"]["M2t"]))
if "test4" in met.get("SA8g", {}):
    W, r, gi = load("SA8g_M2t", "S1", "M2t")
    dg = np.abs(W - r).mean(axis=1); x = dg - d["S1", "M2t"]
    diff, se = float(x.mean()), mcse(x); rel = diff / A["S1", "M2t"]
    s5, s5g = float(np.isin(GI["S1"], [0, 1]).mean()), float(np.isin(gi, [0, 1]).mean())
    a_ok, b_ok = (rel < -0.25 and abs(diff) > 2 * se), s5g < s5
    v = ("not testable" if s5 < 0.10 else "supported" if (a_ok and b_ok) else ("mixed" if a_ok else "not supported"))
    t4 = met["SA8g"]["test4"]
    worst = max(worst, abs(diff - t4["diff"]), abs(se - t4["mcse"]), abs(rel - t4["rel_change"]), abs(s5g - t4["share_msl5_SA8g"]))
    res["test4"] = {"diff": diff, "mcse": se, "rel": rel, "verdict_agrees": t4["verdict"].startswith(v)}
res["max_abs_discrepancy"] = float(worst)
res["all_agree"] = bool(worst < 1e-12 and all(v["verdict_agrees"] for v in res["E5"].values())
                        and all(v for k, v in res.items() if k.endswith("_agrees") or k.endswith("_agree"))
                        and res.get("test4", {"verdict_agrees": True})["verdict_agrees"])
(O / "SA8" / "sa8_verification.json").write_text(json.dumps(res, indent=1)); print(json.dumps(res, indent=1))
