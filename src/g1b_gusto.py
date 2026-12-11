"""Gate G1b (protocol 02b §11): distributional check against Riley & Collins 2023, LASSO, n = 752.

Riley [N5 zip 'Section 4_3.do']: 699 random survivors + 53 random deaths from GUSTO-I (Stata RNG,
seed 123456789 -- not reproducible in Python, D26); `lasso logit` with 7 predictors, Stata defaults;
B = 500 bootstrap refits; penalised predictions; MAPE_i = rowmean over B. Reported average MAPE 0.019
[N5 Fig S2]. G1b passes if 0.019 lies inside the 2.5-97.5 percentile range of our K = 20 subsamples.

Stata `lasso logit` defaults, checked against the Stata 19 [LASSO] lasso manual, 5 Oct 2026:
selection(cv), folds(10), 100-point log grid, ratio 1e-4 (p < N), stop(1e-5) relative deviance change,
lambda_max = smallest lambda with all coefficients zero, covariates standardised, loss averaged over N
(normalised weights), penalty lambda * sum|beta_j| with kappa_j = 1, `predict, pr` uses PENALISED coefs.
Not documented there (our assumption, labelled in the verification record): fold assignment is simple
random (not outcome-stratified); standardisation uses the population SD (ddof = 0).

Run:  python3 src/g1b_gusto.py [K] [B] [workers] [k-list, e.g. 1,2,3,4 for resumable chunks]   -> out/g1b_parts/k##.json, then out/g1b_gusto.json
"""
import io, json, sys, time, zipfile
from pathlib import Path
from multiprocessing import Pool
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[1]
ZIP = ROOT / "papers/1_gap_and_killchecks/N5_Riley_2023_suppCode.zip"
PARTS = ROOT / "out/g1b_parts"
OUT = ROOT / "out/g1b_gusto.json"
PRED = ["htn", "sex", "age", "hyp", "hrt", "pmi", "ste"]
N_LAMBDA, RATIO, STOP, FOLDS = 100, 1e-4, 1e-5, 10


def load_full():
    with zipfile.ZipFile(ZIP) as z:
        d = pd.read_stata(io.BytesIO(z.read("gusto_frank.dta")), convert_categoricals=False)
    return d[PRED].to_numpy(float), d["day30"].to_numpy(float)


def draw_752(y, k):
    rng = np.random.default_rng(123456789 + k)
    surv = rng.choice(np.flatnonzero(y == 0), 699, replace=False)
    dead = rng.choice(np.flatnonzero(y == 1), 53, replace=False)
    return np.concatenate([surv, dead])


def sig(e):
    return 1.0 / (1.0 + np.exp(-e))


def deviance(y, eta):
    return float(-2.0 * np.sum(y * eta - np.logaddexp(0.0, eta)))


def lasso_logit_at(Xs1, y, lam, beta, tol=1e-9, max_outer=100):
    """Proximal-Newton + coordinate descent on (1/N) sum logloss + lam*sum|b_j| (intercept free).
    Xs1 = [1, standardised X]. beta is the warm start (modified copy returned)."""
    n, q = Xs1.shape
    beta = beta.copy()
    for _ in range(max_outer):
        eta = Xs1 @ beta
        p = sig(eta)
        w = np.clip(p * (1 - p), 1e-5, None)
        z = eta + (y - p) / w
        A = ((Xs1 * w[:, None]).T @ Xs1 / n).tolist()
        c = (Xs1.T @ (w * z) / n).tolist()
        b = beta.tolist()
        old = b[:]
        for _sweep in range(1000):
            dmax = 0.0
            for j in range(q):
                Aj = A[j]
                r = c[j] - sum(Aj[k] * b[k] for k in range(q) if k != j)
                if j == 0:
                    nb = r / Aj[0]
                else:
                    nb = (r - lam if r > lam else (r + lam if r < -lam else 0.0)) / Aj[j]
                dmax = max(dmax, abs(nb - b[j]))
                b[j] = nb
            if dmax < tol:
                break
        beta = np.array(b)
        if max(abs(x - o) for x, o in zip(b, old)) < 1e-8:
            break
    return beta


def standardise(X):
    mu, sd = X.mean(0), X.std(0)
    sd[sd == 0] = 1.0
    return mu, sd


def path(Xs1, y, lams):
    betas, beta = [], np.zeros(Xs1.shape[1])
    beta[0] = np.log(y.mean() / (1 - y.mean()))
    for lam in lams:
        beta = lasso_logit_at(Xs1, y, lam, beta)
        betas.append(beta)
    return betas


def fit_stata_lasso(X, y, rng):
    """Returns (predict function on raw X, info) mimicking `lasso logit, selection(cv)` defaults."""
    n = len(y)
    mu, sd = standardise(X)
    Xs1 = np.column_stack([np.ones(n), (X - mu) / sd])
    lmax = float(np.max(np.abs(Xs1[:, 1:].T @ (y - y.mean())) / n))
    grid = lmax * np.logspace(0, np.log10(RATIO), N_LAMBDA)
    # full-data path with the stop(1e-5) rule -> truncates the grid
    betas, beta, devs = [], np.zeros(Xs1.shape[1]), []
    beta[0] = np.log(y.mean() / (1 - y.mean()))
    for g, lam in enumerate(grid):
        beta = lasso_logit_at(Xs1, y, lam, beta)
        betas.append(beta); devs.append(deviance(y, Xs1 @ beta))
        if g > 0 and abs(devs[-2] - devs[-1]) / devs[-2] < STOP:
            break
    grid = grid[:len(betas)]
    # 10-fold CV deviance over the (truncated) grid; simple random fold assignment
    fold = rng.permutation(np.arange(n) % FOLDS)
    cvdev = np.zeros(len(grid))
    for f in range(FOLDS):
        tr, te = fold != f, fold == f
        Xtr = X[tr]; mtr, str_ = standardise(Xtr)       # standardise inside the fold
        Xtr1 = np.column_stack([np.ones(tr.sum()), (Xtr - mtr) / str_])
        Xte1 = np.column_stack([np.ones(te.sum()), (X[te] - mtr) / str_])
        for g, b in enumerate(path(Xtr1, y[tr], grid)):
            cvdev[g] += deviance(y[te], Xte1 @ b)
    gstar = int(np.argmin(cvdev))
    b = betas[gstar]
    coef = b[1:] / sd
    b0 = b[0] - float(mu @ coef)
    info = {"grid_len": len(grid), "gstar": gstar, "at_stop_end": gstar == len(grid) - 1,
            "n_nonzero": int(np.sum(b[1:] != 0))}
    return (lambda Xnew: sig(b0 + Xnew @ coef)), info, (b0, coef)


def run_subsample(args):
    k, B = args
    part = PARTS / f"k{k:02d}.json"
    if part.exists():
        return json.loads(part.read_text())
    t0 = time.time()
    Xf, yf = load_full()
    idx = draw_752(yf, k)
    X, y = Xf[idx], yf[idx]
    n = len(y)
    pred0, info0, _ = fit_stata_lasso(X, y, np.random.default_rng([k, 0]))
    p0 = pred0(X)
    # within-subsample checkpoint every 50 bootstraps (device calls are capped at ~180 s);
    # each bootstrap's RNG depends only on (k, i), so resuming gives identical results
    PARTS.mkdir(parents=True, exist_ok=True)
    ck = PARTS / f"k{k:02d}_partial.json"
    abs_sum, infos, start = np.zeros(n), [], 1
    if ck.exists():
        c = json.loads(ck.read_text())
        abs_sum, infos, start, t0 = np.array(c["abs_sum"]), c["infos"], c["next_i"], t0 - c["elapsed"]
    for i in range(start, B + 1):
        rng = np.random.default_rng([k, i])
        bi = rng.integers(0, n, n)
        pb_fn, inf, _ = fit_stata_lasso(X[bi], y[bi], rng)
        abs_sum += np.abs(pb_fn(X) - p0); infos.append(inf)
        if i % 50 == 0 and i < B:
            ck.write_text(json.dumps({"next_i": i + 1, "abs_sum": abs_sum.tolist(), "infos": infos,
                                      "elapsed": time.time() - t0}))
    mape = abs_sum / B
    res = {"k": k, "B": B, "n": n, "events": int(y.sum()), "original_fit": info0,
           "average_MAPE": float(mape.mean()), "max_MAPE": float(mape.max()),
           "share_boot_at_stop_end": float(np.mean([d["at_stop_end"] for d in infos])),
           "share_boot_all_zero": float(np.mean([d["n_nonzero"] == 0 for d in infos])),
           "runtime_s": round(time.time() - t0, 1)}
    PARTS.mkdir(parents=True, exist_ok=True)
    part.write_text(json.dumps(res, indent=2))
    return res


def main():
    K = int(sys.argv[1]) if len(sys.argv) > 1 else 20
    B = int(sys.argv[2]) if len(sys.argv) > 2 else 500
    W = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    only = [int(x) for x in sys.argv[4].split(",")] if len(sys.argv) > 4 else None   # resumable chunks
    todo = [(k, B) for k in range(1, K + 1) if only is None or k in only]
    with Pool(W) as pool:
        parts = pool.map(run_subsample, todo, chunksize=1)
    if only is not None:                       # chunk mode: parts are checkpointed; summarise when all exist
        if not all((PARTS / f"k{k:02d}.json").exists() for k in range(1, K + 1)):
            print("chunk done:", [p["k"] for p in parts], [round(p["average_MAPE"], 4) for p in parts]); return
        parts = [json.loads((PARTS / f"k{k:02d}.json").read_text()) for k in range(1, K + 1)]
    m = np.array([p["average_MAPE"] for p in parts])
    lo, hi = np.percentile(m, [2.5, 97.5])
    res = {"gate": "G1b", "run_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "K": K, "B": B,
           "average_MAPE_by_subsample": m.tolist(), "median": float(np.median(m)),
           "p2.5": float(lo), "p97.5": float(hi), "target": 0.019,
           "target_source": "Riley & Collins 2023 N5 supplement Fig S2",
           "pass": bool(lo <= 0.019 <= hi), "parts": parts}
    OUT.write_text(json.dumps(res, indent=2))
    print(json.dumps({k: v for k, v in res.items() if k != "parts"}, indent=2))


if __name__ == "__main__":
    main()
