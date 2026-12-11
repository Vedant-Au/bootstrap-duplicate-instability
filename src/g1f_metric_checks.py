"""Code checks for the two metric helpers fixed by amendment A4 (no GSE7390 data touched).
 (a) uno_c (hand eq. 2.4) vs scikit-survival concordance_index_ipcw, on simulated data.
 (b) cox_fit vs lifelines on simulated data.
 (d) Noise floor of the RCS ICI at N = 196 (correct model).
 (c) Reproduce Austin et al. 2020 with calib_rcs: correct model (Fig 9, N = 1000, 0% censoring, RCS) and
     omitted quadratic term (Table 1, RCS, N = 1000), 1000 replicates, as Austin.
Run: python3 src/g1f_metric_checks.py [reps]  -> out/g1f_metric_checks.json
"""
import json, sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import a_metrics as AM

ROOT = Path(__file__).resolve().parents[1]
REPS = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
res = {"run_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "reps": REPS}

# (a) Uno's C
from sksurv.metrics import concordance_index_ipcw
from sksurv.util import Surv
rng = np.random.default_rng(1)
n = 300; x = rng.normal(size=n); T = rng.exponential(1 / np.exp(0.8 * x)); C = rng.exponential(1.2, n)
t = np.minimum(T, C); e = T <= C; score = x + 0.3 * rng.normal(size=n)
for tau in (0.5, 1.0, 2.0):
    mine = AM.uno_c(t, e, score, tau)
    y = Surv.from_arrays(e, t)
    sk = concordance_index_ipcw(y, y, score, tau=tau)[0]
    res[f"uno_tau{tau}"] = {"hand_eq2.4": mine, "sksurv": float(sk), "diff": float(abs(mine - sk))}
# risk-score ties: hand = strict (Uno), sksurv = 0.5 per tie
score_r = np.round(score, 1)
res["uno_tied_scores_tau1"] = {"hand_eq2.4": AM.uno_c(t, e, score_r, 1.0),
                               "sksurv": float(concordance_index_ipcw(Surv.from_arrays(e, t), Surv.from_arrays(e, t), score_r, tau=1.0)[0])}

# (b) Cox fitter vs lifelines
import pandas as pd
from lifelines import CoxPHFitter
X = np.column_stack([x, rng.normal(size=n)])
b = AM.cox_fit(X, t, e)
df = pd.DataFrame(X, columns=["a", "b"]); df["T"] = t; df["E"] = e.astype(int)
bl = CoxPHFitter().fit(df, "T", "E").params_.to_numpy()      # lifelines: Efron; no tied times here
res["cox_fit_vs_lifelines_max_abs_diff"] = float(np.max(np.abs(b - bl)))

# (c) Austin reproduction
lam, nu = 0.0000227, 1.75
def sim(N, quad, r):
    xx = r.normal(size=N); lp = np.log(1.5) * xx + (np.log(1.25) * xx ** 2 if quad else 0)
    return xx, (-np.log(r.uniform(size=N)) / (lam * np.exp(lp))) ** (1 / nu)
pct = [10, 25, 50, 75, 90]
out = {}
for quad in (False, True):
    sp = np.random.default_rng(99)
    _, Tsp = sim(1_000_000, quad, sp)
    tq = np.percentile(Tsp, pct)
    icis = np.zeros((REPS, len(pct)))
    r = np.random.default_rng(2020 + quad)
    for k in range(REPS):
        xx, TT = sim(1000, quad, r); ee = np.ones(1000, bool)
        bx = AM.cox_fit(xx[:, None], TT, ee)                      # fitted model: linear x only
        for j, t0 in enumerate(tq):
            H0 = AM.breslow_H0(xx[:, None], TT, ee, bx, t0)
            ph = 1 - np.exp(-H0 * np.exp(xx * bx[0]))
            icis[k, j] = AM.calib_rcs(TT, ee, ph, t0)["ICI"]
    out["quadratic_omitted" if quad else "correct"] = {
        "event_time_percentiles_days": tq.round(1).tolist(),
        "mean_ICI_by_percentile": icis.mean(0).round(4).tolist(),
        "mcse": (icis.std(0, ddof=1) / np.sqrt(REPS)).round(4).tolist()}
out["austin_targets"] = {"quadratic_omitted_RCS_N1000_Table1": [0.026, 0.052, 0.071, 0.063, 0.042],
                         "correct_RCS_N1000_0pc_censoring_Fig9": "read from figure: roughly 0.002-0.009 (not tabulated)"}
res["austin_reproduction"] = out

# (d) noise floor of the RCS ICI at our size: correctly specified model, N = 196, t0 at the 18th percentile
#     of event time (GSE7390: 35/189 = 18.5% five-year events), no censoring. Descriptive only.
sp = np.random.default_rng(99); _, Tsp = sim(1_000_000, False, sp); t0 = np.percentile(Tsp, 18)
r = np.random.default_rng(196); ic = np.zeros(REPS); e50 = np.zeros(REPS); e90 = np.zeros(REPS)
for k in range(REPS):
    xx, TT = sim(196, False, r); ee = np.ones(196, bool)
    bx = AM.cox_fit(xx[:, None], TT, ee); H0 = AM.breslow_H0(xx[:, None], TT, ee, bx, t0)
    cr = AM.calib_rcs(TT, ee, 1 - np.exp(-H0 * np.exp(xx * bx[0])), t0)
    ic[k], e50[k], e90[k] = cr["ICI"], cr["E50"], cr["E90"]
res["noise_floor_N196_correct_model_t18pct"] = {"mean_ICI": float(ic.mean()), "p95_ICI": float(np.percentile(ic, 95)),
    "mean_E50": float(e50.mean()), "mean_E90": float(e90.mean())}
(ROOT / "out/g1f_metric_checks.json").write_text(json.dumps(res, indent=2)); print(json.dumps(res, indent=2))
