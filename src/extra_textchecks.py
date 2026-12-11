"""Session 25: checks that numbers quoted in docs/16_extra_metrics.md match out/A/EXTRA/extra_metrics.json, and
recomputes the two supporting numbers that are not in the JSON (ER/age MAPE ratio ranges; mean reference risk by ER)."""
import json, re, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np, pandas as pd, a_core as A
R = A.ROOT; d = json.loads((R / "out/A/EXTRA/extra_metrics.json").read_text())["cells"]
doc = (R / "docs/16_extra_metrics.md").read_text()
def has(x, fmt): s = fmt.format(x); assert s in doc, f"{s} not in doc"; return s
c = d["S1|M1"]["inbag_split"]; has(c["avg_MAPE_inbag"], "{:.3f}"); has(c["avg_MAPE_oob"], "{:.3f}")
has(d["S1|M1"]["inbag_split"]["ratio_in_over_oob"], "×{:.2f}"); has(d["SA6|M1"]["inbag_split"]["ratio_in_over_oob"], "×{:.2f}")
has(d["SA8_S1|M2t"]["inbag_split"]["ratio_in_over_oob"], "×{:.2f}"); has(d["S1|M2"]["inbag_split"]["ratio_in_over_oob"], "×{:.2f}")
has(d["S3|M1"]["m6_T1"]["CII_mean_adjacent"], "{:.3f} adjacent"); has(d["S1|M1"]["m6_T1"]["CII_mean_other"], "vs {:.3f}")
has(100 * d["S1|M1"]["m5_shift_mean"]["share_decision_differs_T1"], "{:.1f}%"); has(100 * d["S3|M1"]["m5_shift_mean"]["share_decision_differs_T1"], "S3: {:.1f}%")
has(100 * d["S1|M1"]["m8_T1"]["share_flip_ge5pct"], "S1 M1 {:.1f}%"); has(100 * d["S1|M1"]["m9_T1"]["max_over_b"], "{:.1f}% of patients")
has(100 * d["S1|M1"]["m9_T1"]["median_over_b"], "median model {:.1f}%")
cox = [d[f"{s}|{m}"]["m10_ICI"]["median"] for s in ("S1", "S2", "S3") for m in ("M0", "M1", "M1r")]
has(min(cox), "{:.3f}–"); has(max(cox), "–{:.3f}")
rsf = [d[f"{s}|M2"]["m10_ICI"]["median"] for s in ("S1", "S2", "S3")]; has(min(rsf), "{:.3f}–"); has(max(rsf), "–{:.3f}")
prim = [k for k in d if not d[k]["supplementary"]]
er = [d[k]["subgroups"]["ER-"]["avg_MAPE"] / d[k]["subgroups"]["ER+"]["avg_MAPE"] for k in prim]
ag = [d[k]["subgroups"]["age<50"]["avg_MAPE"] / d[k]["subgroups"]["age>=50"]["avg_MAPE"] for k in prim]
has(min(er), "×{:.2f}–"); has(max(er), "–{:.2f}"); has(min(ag), "×{:.2f}–"); has(max(ag), "–{:.2f}")
Xc, _, t, e, _ = A.load_data(); erp = Xc.er.values == 1
for m, run in (("M0", "G2"), ("M1", "G2_tol9_M1"), ("M2", "G2")):
    P = pd.read_parquet(R / "out/A" / run / "predictions.parquet"); p = P[(P.scheme == "ref") & (P.model == m)].sort_values("patient").pred.values
    has(p[~erp].mean(), "{:.3f}"); has(p[erp].mean(), "{:.3f}")
print("text checks passed")
