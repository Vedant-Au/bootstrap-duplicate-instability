"""File-level checks for the §9 runs (A12), written session 21 after the metric run, as part of the
Verification record (Fact layer). Reads .npz only; no metric is recomputed here.
Checks per D9 file: status ok, predictions finite and in [0, 1], inner seed = 1e6 + k*1e5 + b, one config hash per run,
machine counts. Also gene counts (n_selected) for M1/M1r per arm and seed, and for the 20 full-data fits.
Usage: python3 src/d9_checks.py  -> out/A/D9/d9_checks.json
"""
import sys, json
from pathlib import Path
from collections import Counter
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import a_core as A
OUT = A.ROOT / "out" / "A"
res = {"runs": {}, "problems": [], "genes": {}, "full_data_genes": {}}
for arm, models in (("S1", ["M0", "M1", "M1r", "M2"]), ("SA6", ["M1", "M1r"])):
    for k in range(1, 10):
        run = f"D9_{arm}_k{k}"; cfgs, mach = set(), Counter()
        for b in range(1, 21):
            f = OUT / run / "S1" / f"b{b:03d}.npz"
            with np.load(f, allow_pickle=True) as z:
                cfgs.add(str(z["config_sha256"])); mach[str(z["machine"])] += 1
                if int(z["inner_seed"]) != 1_000_000 + k * 100_000 + b: res["problems"].append(f"{run} b{b} inner_seed {int(z['inner_seed'])}")
                for m in models:
                    p = z[f"pred_{m}"]
                    if str(z[f"status_{m}"]) != "ok": res["problems"].append(f"{run} b{b} {m} status {z[f'status_{m}']}")
                    if not (np.isfinite(p).all() and p.min() >= 0 and p.max() <= 1): res["problems"].append(f"{run} b{b} {m} pred range")
                    if m in ("M1", "M1r"):
                        res["genes"].setdefault(f"{arm}|{m}", []).append(int(z[f"n_selected_{m}"]))
        res["runs"][run] = {"config_hashes": len(cfgs), "machines": dict(mach)}
for m in ("M1", "M1r"):
    g = []
    for k in range(20):
        run = {"M1": "G2_tol9_M1", "M1r": "G2_tol9_M1r"}[m] if k == 0 else (f"D9_S1_k{k}" if k <= 9 else f"D9_ref_k{k}")
        with np.load(OUT / run / "ref" / "b000.npz", allow_pickle=True) as z:
            g.append(int(z[f"n_selected_{m}"]))
    res["full_data_genes"][m] = g
for key, g in list(res["genes"].items()):
    g = np.array(g); res["genes"][key] = {"n_fits": int(len(g)), "median": float(np.median(g)), "null_fits": int((g == 0).sum()), "max": int(g.max())}
res["n_problems"] = len(res["problems"])
(OUT / "D9" / "d9_checks.json").write_text(json.dumps(res, indent=1))
print(json.dumps({k: res[k] for k in ("n_problems", "genes", "full_data_genes")}, indent=1))
print("machines:", sum((Counter(v["machines"]) for v in res["runs"].values()), Counter()), "| runs with >1 config hash:", [r for r, v in res["runs"].items() if v["config_hashes"] != 1])
