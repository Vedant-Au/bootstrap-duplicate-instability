"""Session 28 (5 Nov 2026): Table 1 of the paper (TRIPOD+AI 20a/20b) from data/GSE7390_clinical.csv, analysis
population as a_core.load_data (n = 196). Descriptive only. -> out/PAPER/table1.json
Follow-up: reverse Kaplan-Meier median (censoring as the event) on TDM time, in years (365.25 d)."""
import json, numpy as np, pandas as pd
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; H = 1826.25
c = pd.read_csv(ROOT/"data"/"GSE7390_clinical.csv", index_col=0)
full = len(c); c = c[c[["age","size","er","grade"]].notna().all(axis=1)]
t, e = c["t.tdm"].to_numpy(float), c["e.tdm"].to_numpy(int).astype(bool)
def km_median(time, ev):
    o = np.argsort(time, kind="stable"); time, ev = time[o], ev[o]; s = 1.0; n = len(time)
    for u in np.unique(time):
        at = (time >= u).sum(); d = ((time == u) & ev).sum()
        if d: s *= 1 - d/at
        if s <= 0.5: return float(u)
    return float("nan")
q = lambda x: [float(np.percentile(x,25)), float(np.median(x)), float(np.percentile(x,75))]
out = {"n_series": full, "n_analysis": len(c), "excluded_missing_grade": full-len(c),
  "tdm_events": int(e.sum()), "tdm_events_5y": int((e & (t<=H)).sum()), "censored_before_5y": int((~e & (t<H)).sum()),
  "followup_reverseKM_median_y": km_median(t, ~e)/365.25, "tdm_time_max_y": float(t.max()/365.25),
  "age_q": q(c["age"]), "age_range": [float(c["age"].min()), float(c["age"].max())],
  "age_lt50": int((c["age"]<50).sum()), "size_q_cm": q(c["size"]),
  "grade_counts": {int(k): int(v) for k,v in c["grade"].value_counts().sort_index().items()},
  "er_pos": int((c["er"]==1).sum()), "er_neg": int((c["er"]==0).sum()),
  "events5y_er_neg": int(((c["er"]==0).to_numpy() & e & (t<=H)).sum()), "events5y_er_pos": int(((c["er"]==1).to_numpy() & e & (t<=H)).sum()),
  "events5y_age_lt50": int(((c["age"]<50).to_numpy() & e & (t<=H)).sum()), "events5y_age_ge50": int(((c["age"]>=50).to_numpy() & e & (t<=H)).sum())}
(ROOT/"out"/"PAPER").mkdir(parents=True, exist_ok=True)
json.dump(out, open(ROOT/"out"/"PAPER"/"table1.json","w"), indent=1); print(json.dumps(out))
