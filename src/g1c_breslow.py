"""Gate G1, last check (protocol 02b §11): our Breslow-based 5-y risk from a Cox fit must match an
independent implementation to 4 decimals, on GSE7390 M0 (clinical model), FULL DATA ONLY.
No resampling and no instability metric is computed here.

Three implementations of the 5-y risk 1 - exp(-H0(5y) * exp(eta)):
  (a) a_core.fit_predict_M0  (scikit-survival CoxPHSurvivalAnalysis, ties='breslow')  <- the one we use
  (b) hand-coded numpy: Newton-Raphson on the Breslow partial likelihood + Breslow baseline hazard
  (c) lifelines CoxPHFitter (Efron ties; identical to Breslow when no event times are tied)
Run:  python3 src/g1c_breslow.py   -> out/g1c_breslow.json
"""
import json, sys, time, platform
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
import a_core as A

OUT = A.ROOT / "out/g1c_breslow.json"


def breslow_numpy(X, t, e, horizon):
    mu, sd = X.mean(0), X.std(0, ddof=1)
    Z = (X - mu) / sd
    beta = np.zeros(Z.shape[1])
    ev_times = np.unique(t[e])
    for _ in range(50):
        w = np.exp(Z @ beta)
        g = np.zeros_like(beta); H = np.zeros((len(beta), len(beta)))
        for s in ev_times:
            R = t >= s; D = (t == s) & e; d = D.sum()
            S0 = w[R].sum(); S1 = (w[R, None] * Z[R]).sum(0); S2 = (Z[R].T * w[R]) @ Z[R]
            g += Z[D].sum(0) - d * S1 / S0
            H -= d * (S2 / S0 - np.outer(S1, S1) / S0**2)
        step = np.linalg.solve(-H, g); beta += step
        if np.max(np.abs(step)) < 1e-12:
            break
    w = np.exp(Z @ beta)
    H0 = sum(((t == s) & e).sum() / w[t >= s].sum() for s in ev_times if s <= horizon)
    return 1 - np.exp(-H0 * w), beta, float(np.max(np.abs(g)))


def main():
    Xc, _, t, e, _ = A.load_data()
    X = Xc.to_numpy(float)
    ev = t[e]
    tied = int(len(ev) - len(np.unique(ev)))
    r_a, _ = A.fit_predict_M0(X, t, e, X)
    r_b, beta_b, grad_b = breslow_numpy(X, t, e, A.HORIZON)
    from lifelines import CoxPHFitter
    import lifelines
    df = pd.DataFrame((X - X.mean(0)) / X.std(0, ddof=1), columns=Xc.columns)
    df["T"], df["E"] = t, e.astype(int)
    cph = CoxPHFitter(penalizer=0.0).fit(df, "T", "E")
    r_c = 1 - cph.predict_survival_function(df[Xc.columns], times=[A.HORIZON]).to_numpy().ravel()
    d_ab, d_ac = float(np.max(np.abs(r_a - r_b))), float(np.max(np.abs(r_a - r_c)))
    res = {"check": "G1 Breslow 5-y risk", "run_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
           "n": len(t), "events_total": int(e.sum()), "tied_event_times": tied,
           "horizon_days": A.HORIZON, "risk_summary_a": {"min": float(r_a.min()), "median": float(np.median(r_a)),
                                                         "max": float(r_a.max())},
           "max_abs_diff_a_vs_numpy_breslow": d_ab, "max_abs_diff_a_vs_lifelines": d_ac,
           "numpy_breslow_beta_std": beta_b.tolist(), "numpy_max_abs_score": grad_b,
           "lifelines_beta_std": cph.params_.tolist(),
           "pass_4dp": bool(d_ab < 5e-5 and (d_ac < 5e-5 or tied > 0)),
           "env": {"python": platform.python_version(), "lifelines": lifelines.__version__}}
    OUT.write_text(json.dumps(res, indent=2)); print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
