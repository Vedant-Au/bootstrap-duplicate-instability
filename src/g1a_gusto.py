"""Gate G1a (protocol 02b §11): reproduce Riley & Collins 2023 GUSTO-I full-data instability result.

Target [01 p. 10; N5 zip 'Section 4_1.do']: unpenalised logistic regression, 7 predictors
(htn sex age hyp hrt pmi ste, entered as numeric exactly as Stata's `logistic` does), all
40,830 patients (2,851 deaths), B = 500 bootstrap(n) refits, predictions in the ORIGINAL data,
MAPE_i = (1/B) sum_b |p_bi - p_i|.  Pass: average MAPE in [0.0025, 0.0029]; max MAPE ~ 0.02.

Reads gusto_frank.dta straight from the N5 supplement zip (nothing is extracted into the project).
Run:  python3 src/g1a_gusto.py      -> out/g1a_gusto.json
"""
import io, json, time, zipfile, platform
from pathlib import Path
import numpy as np, pandas as pd, sklearn
from sklearn.linear_model import LogisticRegression

ROOT = Path(__file__).resolve().parents[1]
ZIP = ROOT / "papers/1_gap_and_killchecks/N5_Riley_2023_suppCode.zip"
OUT = ROOT / "out/g1a_gusto.json"
PRED = ["htn", "sex", "age", "hyp", "hrt", "pmi", "ste"]
B, N_BATCH = 500, 10


def load():
    with zipfile.ZipFile(ZIP) as z:
        d = pd.read_stata(io.BytesIO(z.read("gusto_frank.dta")), convert_categoricals=False)
    y = d["day30"].to_numpy(float)
    X = np.column_stack([np.ones(len(d)), d[PRED].to_numpy(float)])
    return X, y


def fit_logit(X, y, tol=1e-10, max_iter=100):
    """Unpenalised logistic MLE by Newton-Raphson (what Stata `logistic` computes)."""
    beta = np.zeros(X.shape[1])
    for it in range(1, max_iter + 1):
        eta = X @ beta
        p = 1.0 / (1.0 + np.exp(-eta))
        g = X.T @ (y - p)
        H = (X * (p * (1 - p))[:, None]).T @ X
        step = np.linalg.solve(H, g)
        beta += step
        if np.max(np.abs(step)) < tol:
            break
    p = 1.0 / (1.0 + np.exp(-(X @ beta)))
    return beta, it, float(np.max(np.abs(X.T @ (y - p))))


def predict(X, beta):
    return 1.0 / (1.0 + np.exp(-(X @ beta)))


def main():
    t0 = time.time()
    X, y = load()
    n = len(y)
    beta0, it0, grad0 = fit_logit(X, y)
    p0 = predict(X, beta0)

    # independent check of the reference fit against scikit-learn (no penalty)
    sk = LogisticRegression(penalty=None, solver="newton-cholesky", tol=1e-12, max_iter=1000).fit(X[:, 1:], y)
    p_sk = sk.predict_proba(X[:, 1:])[:, 1]

    abs_sum_batch = np.zeros((N_BATCH, n))
    cls_change = np.zeros(n)            # classification instability index at 0.10 (Riley's example)
    iters, grads = [], []
    for i in range(1, B + 1):
        rng = np.random.default_rng(int(f"1234{i}"))   # mirrors Stata `set seed 1234`i'' (different RNG)
        idx = rng.integers(0, n, n)
        b, it, gr = fit_logit(X[idx], y[idx])
        iters.append(it); grads.append(gr)
        pb = predict(X, b)
        abs_sum_batch[(i - 1) // (B // N_BATCH)] += np.abs(pb - p0)
        cls_change += ((pb >= 0.1) != (p0 >= 0.1))

    mape_i = abs_sum_batch.sum(0) / B                          # denominator B (Section 4_1.do rowmean)
    batch_means = abs_sum_batch.sum(1) / (n * (B // N_BATCH))  # average MAPE per batch of 50
    mcse = float(np.std(batch_means, ddof=1) / np.sqrt(N_BATCH))
    avg = float(mape_i.mean())
    res = {
        "gate": "G1a", "run_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "n": n, "events": int(y.sum()), "B": B,
        "seed_scheme": "numpy default_rng(int('1234'+str(i))), i=1..500",
        "reference_fit": {"coef_intercept_then": ["const"] + PRED, "beta": beta0.tolist(),
                          "newton_iters": it0, "max_abs_score": grad0,
                          "max_abs_diff_vs_sklearn_pred": float(np.max(np.abs(p0 - p_sk)))},
        "bootstrap_fits": {"max_newton_iters": int(max(iters)), "max_abs_score": float(max(grads))},
        "average_MAPE": avg, "MCSE_batch_means": mcse,
        "MAPE_summary": {k: float(v) for k, v in zip(
            ["min", "p25", "median", "p75", "p95", "p99", "max"],
            np.quantile(mape_i, [0, .25, .5, .75, .95, .99, 1]))},
        "mean_original_risk": float(p0.mean()),
        "classification_instability_0.10": {"mean": float((cls_change / B).mean()),
                                            "max": float((cls_change / B).max())},
        "target": {"average_MAPE": 0.0027, "pass_range": [0.0025, 0.0029], "max_MAPE_approx": 0.02,
                   "source": "Riley & Collins 2023 Biom J p.10; N5 zip Section 4_1.do"},
        "pass_average": bool(0.0025 <= avg <= 0.0029),
        "env": {"python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__,
                "sklearn": sklearn.__version__, "machine": platform.machine()},
        "runtime_s": round(time.time() - t0, 1),
    }
    OUT.write_text(json.dumps(res, indent=2))
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
