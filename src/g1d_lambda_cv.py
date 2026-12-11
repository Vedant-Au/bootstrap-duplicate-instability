"""Gate G1, λ-CV check (protocol 02b §6 note: "checked against cv.glmnet on a toy case, or against a
hand computation"). R is not installed on the Mac VM, so this is the hand computation, on SIMULATED toy
data (no GSE7390 data touched):
  1. KKT optimality of every fit (penalty factors rescaled to sum to p, as sksurv/glmnet do) on the scikit-survival Coxnet path, checked with a brute-force Breslow
     gradient: objective -(1/n) l(beta) + alpha * sum pf_j [l1 |b_j| + (1-l1)/2 b_j^2] (glmnet's form).
  2. Brute-force (explicit risk-set loop) Breslow partial likelihood vs a_core.cox_loglik, with ties.
  3. One fold of the Verweij-van Houwelingen CV partial likelihood recomputed by hand, vs what
     a_core.tune_coxnet_cv accumulates; and the chosen alpha = argmax of the hand-computed mean CVPL.
Run:  python3 src/g1d_lambda_cv.py   -> out/g1d_lambda_cv.json
"""
import json, sys, time
from pathlib import Path
import numpy as np
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler
from sksurv.util import Surv
sys.path.insert(0, str(Path(__file__).resolve().parent))
import a_core as A

OUT = A.ROOT / "out/g1d_lambda_cv.json"


def toy(seed=7, n=80, p=30, n_clin=3):
    rng = np.random.default_rng(seed)
    X = rng.normal(size=(n, p))
    beta = np.r_[0.5, -0.4, 0.3, 0.8, -0.6, np.zeros(p - 5)]
    T = rng.exponential(1 / np.exp(X @ beta))
    C = rng.exponential(1.5, n)
    t = np.round(np.minimum(T, C), 1) + 0.1          # rounding creates tied times
    e = T <= C
    return X, t, e, n_clin


def loglik_brute(t, e, eta):
    return sum(eta[i] - np.log(np.exp(eta[t >= t[i]]).sum()) for i in range(len(t)) if e[i])


def grad_brute(Z, t, e, b):
    w = np.exp(Z @ b); g = np.zeros_like(b)
    for i in np.flatnonzero(e):
        R = t >= t[i]
        g += Z[i] - (w[R, None] * Z[R]).sum(0) / w[R].sum()
    return g


def main():
    X, t, e, n_clin = toy()
    n, p = X.shape
    l1 = 0.5
    res = {"check": "G1 lambda-CV (hand computation, simulated toy)", "n": n, "p": p, "events": int(e.sum()),
           "tied_event_times": int(e.sum() - len(np.unique(t[e])))}
    # 1. KKT on the full path
    sc = StandardScaler().fit(X); Z = sc.transform(X)
    m = A._coxnet(l1, n_clin, p).fit(Z, Surv.from_arrays(e, t))
    pf = np.r_[np.zeros(n_clin), np.ones(p - n_clin)]
    pf = pf * p / pf.sum()   # scikit-survival (like glmnet) rescales penalty factors to sum to n_features
                             # (Coxnet docstring, sksurv 0.25.0). First run omitted this: D29.
    worst_active, worst_inactive_excess = 0.0, -np.inf
    for j, a in enumerate(m.alphas_[:m.coef_.shape[1]]):
        b = m.coef_[:, j]; g = grad_brute(Z, t, e, b) / n
        act = (b != 0)
        resid = g[act] - a * pf[act] * (l1 * np.sign(b[act]) + (1 - l1) * b[act])
        worst_active = max(worst_active, float(np.max(np.abs(resid))) if act.any() else 0.0)
        ina = ~act
        if ina.any():
            worst_inactive_excess = max(worst_inactive_excess, float(np.max(np.abs(g[ina]) - a * l1 * pf[ina])))
    res["kkt_max_abs_residual_active"] = worst_active          # at scikit-survival's default tol (1e-7)
    # 1b. is the residual just solver tolerance? Refit with tol = 1e-13: residual must -> ~0, and the
    #     default-tol fit's linear predictors must be close to the tight fit's.
    mt = A._coxnet(l1, n_clin, p).set_params(tol=1e-13).fit(Z, Surv.from_arrays(e, t))
    k = min(m.coef_.shape[1], mt.coef_.shape[1])
    wt = 0.0
    for j in range(k):
        a = mt.alphas_[j]; b = mt.coef_[:, j]; g = grad_brute(Z, t, e, b) / n; act = b != 0
        if act.any():
            wt = max(wt, float(np.max(np.abs(g[act] - a * pf[act] * (l1 * np.sign(b[act]) + (1 - l1) * b[act])))))
    res["kkt_max_abs_residual_active_tol1e-13"] = wt
    d_eta = np.abs(Z @ m.coef_[:, :k] - Z @ mt.coef_[:, :k])
    res["max_abs_diff_linear_predictor_default_vs_tight"] = float(d_eta.max())
    res["max_abs_diff_rel_hazard_ratio_default_vs_tight"] = float(np.max(np.abs(np.exp(d_eta) - 1)))
    res["kkt_max_inactive_excess_over_bound"] = worst_inactive_excess   # <= ~0 means KKT holds
    res["path_len"] = int(m.coef_.shape[1])
    # 2. partial likelihood, brute force vs vectorised (tied data)
    eta = Z @ m.coef_[:, m.coef_.shape[1] // 2]
    res["loglik_vectorised"] = float(A.cox_loglik(t, e, eta)[0])
    res["loglik_brute"] = float(loglik_brute(t, e, eta))
    # 3. VvH CV partial likelihood by hand, same folds/grid as tune_coxnet_cv
    repeats, folds, seed = 3, 5, 11
    alpha_sel, full, _ = A.tune_coxnet_cv(X, t, e, n_clin, l1, repeats, folds, seed)
    alphas = full.alphas_
    cv = np.zeros((repeats, len(alphas)))
    for r in range(repeats):
        for tr, _te in StratifiedKFold(folds, shuffle=True, random_state=seed + r).split(X, e):
            sct = StandardScaler().fit(X[tr])
            mm = A._coxnet(l1, n_clin, p, alphas=alphas).fit(sct.transform(X[tr]), Surv.from_arrays(e[tr], t[tr]))
            for j in range(len(alphas)):
                if j >= mm.coef_.shape[1]:
                    cv[r, j] = -np.inf; continue
                b = mm.coef_[:, j]
                cv[r, j] += loglik_brute(t, e, sct.transform(X) @ b) - loglik_brute(t[tr], e[tr], sct.transform(X[tr]) @ b)
    hand_best = float(alphas[int(np.argmax(cv.mean(0)))])
    res["alpha_selected_a_core"] = float(alpha_sel)
    res["alpha_selected_hand"] = hand_best
    res["selected_index"] = int(np.argmax(cv.mean(0)))
    res["pass"] = bool(wt < 1e-5 and worst_inactive_excess < 1e-6
                       and abs(res["loglik_vectorised"] - res["loglik_brute"]) < 1e-8 and alpha_sel == hand_best)
    res["run_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    OUT.write_text(json.dumps(res, indent=2)); print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
