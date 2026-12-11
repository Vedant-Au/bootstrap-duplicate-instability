"""A13 detail for the write-up (session 21): which references fail (c) Test 3 M1 and (d) the ratio order, with the
reference's gene count; Spearman of reference gene count vs S1/S3/SA6 M1 avg MAPE. Reads JSON outputs only."""
import json
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from scipy.stats import spearmanr
O = Path(__file__).resolve().parents[1] / "out" / "A"
a = json.loads((O / "A13" / "a13_metrics.json").read_text()); g = json.loads((O / "D9" / "d9_checks.json").read_text())["full_data_genes"]["M1"]
P = a["per_reference"]; out = {"fail_Test3_M1": [], "fail_order": []}
for k in range(20):
    r = P["k%02d" % k]
    if not (r["Test3_M1_rel"] < -0.25 and abs(r["Test3_M1_z"]) > 2): out["fail_Test3_M1"].append({"k": k, "genes": g[k], "rel": r["Test3_M1_rel"], "z": r["Test3_M1_z"]})
    if not (r["ratio_S1"] > r["ratio_S2"] > r["ratio_S3"]): out["fail_order"].append({"k": k, "genes": g[k], "S1": r["ratio_S1"], "S2": r["ratio_S2"], "S3": r["ratio_S3"]})
mape = {c: [] for c in ["S1|M1", "S3|M1", "S2|M1"]}
# per-reference avg MAPE is not stored per k in a13_metrics.json except via ratios; recover it as ratio x M0 (M0 is seed-free)
M0 = {s: a["cells"][f"{s}|M0"]["avg_MAPE_k0"] for s in ["S1", "S2", "S3"]}
for k in range(20):
    r = P["k%02d" % k]
    mape["S1|M1"].append(r["ratio_S1"] * M0["S1"]); mape["S3|M1"].append(r["ratio_S3"] * M0["S3"]); mape["S2|M1"].append(r["ratio_S2"] * M0["S2"])
import a_core as A  # noqa
K0 = {"M1": "G2_tol9_M1", "M1r": "G2_tol9_M1r"}
for m in ("M1", "M1r"):
    R = [np.load(O / (K0[m] if k == 0 else (f"D9_S1_k{k}" if k <= 9 else f"D9_ref_k{k}")) / "ref" / "b000.npz", allow_pickle=True)[f"pred_{m}"] for k in range(20)]
    groups = []
    for k, x in enumerate(R):
        for gi in groups:
            if np.abs(R[gi[0]] - x).max() < 1e-9: gi.append(k); break
        else: groups.append([k])
    out[f"distinct_references_{m}"] = {"n": len(groups), "groups": groups}
out["spearman_genes_vs_M1_avgMAPE"] = {c: float(spearmanr(g, v).correlation) for c, v in mape.items() if v}
(O / "A13" / "a13_detail.json").write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1))
