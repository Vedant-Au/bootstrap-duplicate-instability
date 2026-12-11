"""D46 check (session 25): cox_fit_safe vs cox_fit (where cox_fit converges) and vs lifelines (all), on the RCS
designs of metric 10 for resamples 1-30 of S1|M1, S1|M2, S3|M2 and the four references."""
import sys, warnings
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import warnings; warnings.simplefilter("ignore")
import numpy as np, pandas as pd, a_core as A, a_metrics as AM
from a_g3_metrics import load_cell
from lifelines import CoxPHFitter
Xc, _, t, e, _ = A.load_data(); s = np.array(Xc.index)
vs_plain, vs_ll, n_plain_ok, n, n_ll_worse = 0.0, -np.inf, 0, 0, 0
assert int(e.sum()) == len(np.unique(t[e])), "tied event times"


def llB(X, b):
    o = np.argsort(-t, kind="mergesort"); Xs, ts, es = X[o], t[o], e[o]; last = np.searchsorted(-ts, -ts, side="right") - 1
    eta = Xs @ b; m = eta.max(); return float((eta[es] - m - np.log(np.cumsum(np.exp(eta - m))[last][es])).sum())

cases = []
for run, sch, m in [("G2_tol9_M1", "S1", "M1"), ("G2", "S1", "M2"), ("G2", "S3", "M2"), ("G2", "S1", "M0")]:
    M, I, good, rs, sel, p, st = load_cell(run, sch, m, s)
    cases += [p] + [M[k] for k in range(30)]
for pk in cases:
    x = np.log(-np.log(1 - np.clip(pk, 1e-10, 1 - 1e-10))); X = AM.rcs_basis(x, np.percentile(x, [10, 50, 90]))
    bs = AM.cox_fit_safe(X, t, e); n += 1
    with np.errstate(all="ignore"):
        bp = AM.cox_fit(X, t, e)
    if np.all(np.isfinite(bp)):
        n_plain_ok += 1; vs_plain = max(vs_plain, np.abs(bs - bp).max())
    c = CoxPHFitter().fit(pd.DataFrame({"a": X[:, 0], "b": X[:, 1], "T": t, "E": e.astype(int)}), "T", "E")
    # no tied event times, so lifelines' Efron = Breslow; judge by the log partial likelihood (lifelines' tolerance is looser)
    gap = llB(X, c.params_.values) - llB(X, bs)          # > 0 would mean lifelines found a higher maximum
    vs_ll = max(vs_ll, gap)
    if gap < -1e-6: n_ll_worse += 1
print(f"cases {n}; plain converged {n_plain_ok}; max|safe-plain| {vs_plain:.2e}; max(llB_lifelines - llB_safe) {vs_ll:.2e}; "
      f"cases where lifelines stopped at a lower likelihood: {n_ll_worse}")
assert vs_plain < 1e-8 and vs_ll < 1e-8
print("D46 test passed")
