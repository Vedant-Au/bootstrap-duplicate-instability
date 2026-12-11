"""D30 follow-up: effect of Coxnet solver tol at the CV-SELECTED lambda, on a GSE7390-shaped simulation
(n = 196, 5 unpenalised clinical + 1,000 correlated 'probes', ~51 events). No GSE7390 data touched.
Compares the 5-y risk from the full a_core M1r-style pipeline (3x5 VvH CV, alpha selection, Breslow risk)
run at tol = 1e-7 (default) vs 1e-9 vs 1e-11 (reference). Run: python3 src/g1e_tol_sim.py [seed]"""
import json, sys, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import a_core as A

seed = int(sys.argv[1]) if len(sys.argv) > 1 else 3
rng = np.random.default_rng(seed); n, p, nc = 196, 1005, 5
X = rng.normal(size=(n, p)); X[:, nc:] += 0.7 * rng.normal(size=(n, 1))
beta = np.r_[0.3, 0.4, 0.3, 0.2, -0.3, 0.4, -0.3, 0.3, np.zeros(p - 8)]
T = rng.exponential(12000 * np.exp(-X @ beta)); C = rng.uniform(1500, 5000, n)
t = np.minimum(T, C); e = T <= C
orig = A._coxnet
res = {"seed": seed, "events": int(e.sum()), "events_5y": int((e & (t <= A.HORIZON)).sum())}
risks = {}
for tol in (1e-7, 1e-9, 1e-11):
    A._coxnet = lambda *a, _tol=tol, **k: orig(*a, **k).set_params(tol=_tol)
    t0 = time.time()
    r, info = A.fit_predict_coxnet(X, t, e, X, n_clin=nc, seed=0)
    risks[tol] = r
    res[f"tol{tol:g}"] = {"time_s": round(time.time() - t0, 1), "alpha": info["alpha"], "n_selected": info["n_selected"]}
A._coxnet = orig
for tol in (1e-7, 1e-9):
    d = np.abs(risks[tol] - risks[1e-11])
    res[f"risk_diff_tol{tol:g}_vs_1e-11"] = {"max": float(d.max()), "mean": float(d.mean())}
out = A.ROOT / f"out/g1e_tol_sim_seed{seed}.json"; out.write_text(json.dumps(res, indent=2)); print(json.dumps(res, indent=2))
