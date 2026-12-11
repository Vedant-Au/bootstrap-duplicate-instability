"""A13 Fact check (session 21): k = 0 cells in a13_metrics.json vs the published G3 / SA6b metric files."""
import json
from pathlib import Path
O = Path(__file__).resolve().parents[1] / "out" / "A"
a = json.loads((O / "A13/a13_metrics.json").read_text())["cells"]
src = {f: json.loads((O / f).read_text()) for f in ["G3/g3_metrics.json", "G3/sa6b_metrics.json"]}
def find(d, key):
    if isinstance(d, dict):
        if key in d and isinstance(d[key], dict) and "avg_MAPE" in d[key]: return d[key]
        for v in d.values():
            r = find(v, key)
            if r: return r
res = {}
for k, c in a.items():
    for f, d in src.items():
        h = find(d, k)
        if h:
            res[k] = {"file": f, "B_used": h.get("B_used"), "d_MAPE": abs(h["avg_MAPE"] - c["avg_MAPE_k0"]), "d_MCSE": abs(h["MCSE_avg_MAPE"] - c["MCSE_k0"]),
                      "d_CII": abs(h["share_CII_ge_0.2_T1"] - c["CII_k0"])}; break
out = {"cells": res, "n_found": len(res), "max_diff": max(max(v["d_MAPE"], v["d_MCSE"], v["d_CII"]) for v in res.values())}
(O / "A13/a13_k0check.json").write_text(json.dumps(out, indent=1)); print(out["n_found"], out["max_diff"], {k: v["B_used"] for k, v in res.items() if k.startswith("SA6b")})
