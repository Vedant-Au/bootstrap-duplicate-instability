"""Core building blocks for Candidate A (docs/02b_protocol_A.md).

Data loading, event-stratified resampling (S1-S4), the pipelines M0/M1/M1r/M2,
inner-CV tuning of the elastic-net Cox penalty, and 5-year risk prediction.
No metric is computed here: this module only produces predictions (protocol §13).
Status: written 5 Oct 2026 (session 9) for G0 timing. Verified at Gate G1 on 5 Oct 2026 (session 12):
Breslow 5-y risk (G1c) and the Coxnet path + VvH lambda-CV (G1d). See docs/10_G1_verification.md, protocol §19 A3.
6 Oct 2026 (session 15): max_iter / tol / n_iter exposed as arguments (A5 refits, A3 safeguard) and alpha_index
returned. Defaults reproduce the G1-verified behaviour exactly (checked against the pre-edit copy, see A7).
A8: optional n_jobs runs the inner-CV fold fits in parallel; contributions are summed in the serial order (checked identical).
7 Oct 2026 (session 16), A9: optional groups= gives the duplicate-aware inner CV of SA6 (StratifiedGroupKFold);
groups=None (the default) leaves the primary analysis byte-for-byte unchanged (checked, see A9).
9 Oct 2026 (session 21), A14: optional lambda_rule='1se' (SA3), keep_missing_grade + impute_grade_mode (SA7),
plain_resample (SA5). Defaults leave every earlier analysis unchanged (checked, see A14).
"""
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold, StratifiedGroupKFold
from sklearn.preprocessing import StandardScaler
from sksurv.linear_model import CoxPHSurvivalAnalysis, CoxnetSurvivalAnalysis
from sksurv.ensemble import RandomSurvivalForest
from sksurv.util import Surv

ROOT = Path(__file__).resolve().parents[1]
HORIZON = 5 * 365.25          # days (protocol §4.1)
CLIN_COLS = ["age", "size", "grade2", "grade3", "er"]   # M0: 5 parameters (protocol §6)


# ---------------------------------------------------------------- data
def load_data(endpoint="tdm", keep_missing_grade=False):
    """Analysis population (protocol §4.1): complete cases on age, size, grade, ER -> n = 196.
    SA7 (A14): keep_missing_grade=True also keeps the 2 patients with missing grade (n = 198); their grade dummies
    are NaN here and are imputed inside each resample by run_A (impute_grade_mode). Default: unchanged."""
    clin = pd.read_csv(ROOT / "data" / "GSE7390_clinical.csv", index_col=0)
    expr = pd.read_parquet(ROOT / "data" / "GSE7390_expr.parquet")      # probes x samples
    assert list(expr.columns) == list(clin.index), "sample order mismatch"
    keep = clin[["age", "size", "er"] + ([] if keep_missing_grade else ["grade"])].notna().all(axis=1)
    clin = clin.loc[keep]
    X_clin = pd.DataFrame({
        "age": clin["age"].astype(float),
        "size": clin["size"].astype(float),
        "grade2": (clin["grade"] == 2).astype(float).where(clin["grade"].notna()),
        "grade3": (clin["grade"] == 3).astype(float).where(clin["grade"].notna()),
        "er": clin["er"].astype(float),
    }, index=clin.index)
    X_gene = expr.loc[:, clin.index].T.astype(np.float64)               # samples x probes
    t = clin[f"t.{endpoint}"].to_numpy(float)
    e = clin[f"e.{endpoint}"].to_numpy(int).astype(bool)
    e5 = e & (t <= HORIZON)                                              # stratum: event within 5 y
    return X_clin, X_gene, t, e, e5


def impute_grade_mode(Xc, dev_idx):
    """SA7 (A14): fill missing grade (NaN grade2/grade3 rows) with the mode of grade among the development rows
    dev_idx (bootstrap copies counted). Ties go to the lowest grade (pandas mode convention), fixed in A14.
    Columns: age, size, grade2, grade3, er (CLIN_COLS). Returns a new array; Xc is not modified."""
    Xc = np.array(Xc, float, copy=True)
    miss = np.isnan(Xc[:, 2])
    if not miss.any():
        return Xc
    d = Xc[dev_idx][~miss[dev_idx]]
    grade = np.where(d[:, 3] == 1, 3, np.where(d[:, 2] == 1, 2, 1))
    counts = np.array([(grade == g).sum() for g in (1, 2, 3)])
    g = 1 + int(np.argmax(counts))                    # argmax returns the first maximum -> lowest grade on ties
    Xc[miss, 2] = float(g == 2); Xc[miss, 3] = float(g == 3)
    return Xc


def plain_resample(n, size, replace, rng):
    """SA5 (A14): unstratified draw of `size` indices from range(n)."""
    return np.sort(rng.choice(n, size, replace=replace))


# ---------------------------------------------------------------- resampling (protocol §8)
def stratified_resample(e5, size, replace, rng):
    """Draw indices within strata {event<=5y, not}, keeping stratum proportions."""
    n = len(e5)
    idx = []
    for s in (True, False):
        pool = np.flatnonzero(e5 == s)
        k = int(round(size * len(pool) / n)) if s else None
        idx.append((pool, k))
    k_ev = idx[0][1]
    k_non = size - k_ev
    out = np.concatenate([rng.choice(idx[0][0], k_ev, replace=replace),
                          rng.choice(idx[1][0], k_non, replace=replace)])
    return np.sort(out)

SCHEMES = {  # name: (size as a function of n, with replacement)
    "S1": (lambda n: n, True),
    "S2": (lambda n: int(round(0.632 * n)), True),
    "S3": (lambda n: int(round(0.632 * n)), False),
    "S4": (lambda n: int(round(0.5 * n)), False),
}


# ---------------------------------------------------------------- partial likelihood
def cox_loglik(t, e, eta):
    """Breslow log partial likelihood for linear predictor(s) eta (n,) or (n, k)."""
    eta = np.asarray(eta, float)
    if eta.ndim == 1:
        eta = eta[:, None]
    order = np.argsort(-t, kind="mergesort")          # descending time
    ts, es, et = t[order], e[order], eta[order]
    m = et.max(axis=0)
    cum = np.cumsum(np.exp(et - m), axis=0)           # risk-set sums in descending order
    # ties: risk set at time t includes everyone with time >= t -> use last index of tie group
    last = np.searchsorted(-ts, -ts, side="right") - 1
    log_risk = np.log(cum[last]) + m
    return ((et - log_risk) * es[:, None]).sum(axis=0)


# ---------------------------------------------------------------- 5-y risk helpers
def risk_at_horizon_from_fns(fns):
    return np.array([1.0 - fn(HORIZON) for fn in fns])


def variance_top_k(Xg, k):
    """Indices of the k highest-variance probes on the given (development) rows. Outcome-free."""
    v = Xg.var(axis=0)
    return np.argsort(-v)[:k]


# ---------------------------------------------------------------- pipelines (protocol §6)
def fit_predict_M0(Xc_dev, t_dev, e_dev, Xc_all, n_iter=100):
    sc = StandardScaler().fit(Xc_dev)
    m = CoxPHSurvivalAnalysis(ties="breslow", n_iter=n_iter).fit(sc.transform(Xc_dev), Surv.from_arrays(e_dev, t_dev))
    return risk_at_horizon_from_fns(m.predict_survival_function(sc.transform(Xc_all))), {}


def _coxnet(l1_ratio, n_clin, p, alphas=None, alpha_min_ratio=0.01, max_iter=100000, tol=None):
    pf = np.r_[np.zeros(n_clin), np.ones(p - n_clin)]
    kw = dict(l1_ratio=l1_ratio, penalty_factor=pf, fit_baseline_model=True, max_iter=max_iter)
    if tol is not None:                                      # None = scikit-survival default 1e-7 (A3)
        kw["tol"] = tol
    if alphas is not None:
        kw["alphas"] = alphas
    else:
        kw["alpha_min_ratio"] = alpha_min_ratio
    return CoxnetSurvivalAnalysis(**kw)


def _fold_contrib(X, t, e, tr, n_clin, l1_ratio, alphas, max_iter, tol):
    sct = StandardScaler().fit(X[tr])
    m = _coxnet(l1_ratio, n_clin, X.shape[1], alphas=alphas, max_iter=max_iter, tol=tol).fit(
        sct.transform(X[tr]), Surv.from_arrays(e[tr], t[tr]))
    coef = m.coef_                                   # p x n_alphas_fitted
    eta_all = sct.transform(X) @ coef
    return cox_loglik(t, e, eta_all) - cox_loglik(t[tr], e[tr], eta_all[tr])


def tune_coxnet_cv(X, t, e, n_clin, l1_ratio, repeats, folds, seed, max_iter=100000, tol=None, n_jobs=1, groups=None,
                   lambda_rule="min"):
    """lambda by repeated K-fold CV maximising the Verweij-van Houwelingen CV partial likelihood.
    Standardisation is refitted on each training fold. Returns the chosen alpha and the path."""
    sc = StandardScaler().fit(X)
    full = _coxnet(l1_ratio, n_clin, X.shape[1], max_iter=max_iter, tol=tol).fit(
        sc.transform(X), Surv.from_arrays(e, t))
    alphas = full.alphas_
    cvpl = np.zeros((repeats, len(alphas)))
    if groups is None:                               # primary analysis (unchanged): rows split as given, as Riley does (§8)
        jobs = [(r, tr) for r in range(repeats)
                for tr, _ in StratifiedKFold(folds, shuffle=True, random_state=seed + r).split(X, e)]
    else:                                            # SA6 (A9): all copies of a patient kept in one fold
        groups = np.asarray(groups)
        jobs = []
        for r in range(repeats):
            for tr, va in StratifiedGroupKFold(folds, shuffle=True, random_state=seed + r).split(X, e, groups):
                assert not np.intersect1d(groups[tr], groups[va]).size, "patient in both train and validation fold"
                jobs.append((r, tr))
    if n_jobs > 1:                                   # A8: fold fits in parallel; summed below in the serial order
        from joblib import Parallel, delayed
        contribs = Parallel(n_jobs=n_jobs, backend="loky")(
            delayed(_fold_contrib)(X, t, e, tr, n_clin, l1_ratio, alphas, max_iter, tol) for _, tr in jobs)
    else:
        contribs = [_fold_contrib(X, t, e, tr, n_clin, l1_ratio, alphas, max_iter, tol) for _, tr in jobs]
    for (r, _), contrib in zip(jobs, contribs):
        k = contrib.shape[0]
        cvpl[r, :k] += contrib
        if k < len(alphas):                              # path stopped early: unusable alphas
            cvpl[r, k:] = -np.inf
    mean_cvpl = cvpl.mean(axis=0)
    best = int(np.argmax(mean_cvpl))
    if lambda_rule == "1se":                         # SA3 (A14): largest alpha within 1 SE of the best
        se_r = []
        for r in range(repeats):
            C = np.full((folds, len(alphas)), np.nan)
            for f, ((rr, _), contrib) in enumerate([jc for jc in zip(jobs, contribs) if jc[0][0] == r]):
                C[f, :contrib.shape[0]] = contrib
            se_r.append(np.sqrt(folds) * np.std(C[:, best], ddof=1))   # SE of the fold sum at the best alpha
        se = float(np.sqrt(np.mean(np.square(se_r))))
        ok = np.flatnonzero(mean_cvpl[:best + 1] >= mean_cvpl[best] - se)
        best = int(ok[0])                            # alphas decrease with index: first index = largest alpha
    elif lambda_rule != "min":
        raise ValueError(lambda_rule)
    return alphas[best], full, sc


def fit_predict_coxnet(Xdev, t_dev, e_dev, Xall, n_clin, l1_ratio=0.5, repeats=3, folds=5, seed=0,
                       max_iter=100000, tol=None, n_jobs=1, groups=None, lambda_rule="min"):
    alpha, model, sc = tune_coxnet_cv(Xdev, t_dev, e_dev, n_clin, l1_ratio, repeats, folds, seed,
                                      max_iter=max_iter, tol=tol, n_jobs=n_jobs, groups=groups, lambda_rule=lambda_rule)
    fns = model.predict_survival_function(sc.transform(Xall), alpha=alpha)
    j = int(np.argmin(np.abs(model.alphas_ - alpha)))
    selected = np.flatnonzero(model.coef_[n_clin:, j] != 0)
    return risk_at_horizon_from_fns(fns), {"alpha": float(alpha), "alpha_index": j, "n_alphas": len(model.alphas_),
                                            "n_selected": int(len(selected)), "selected": selected}


def fit_predict_M2(Xdev, t_dev, e_dev, Xall, seed, n_estimators=500, min_samples_leaf=15, n_jobs=4):
    rsf = RandomSurvivalForest(n_estimators=n_estimators, max_features="sqrt",
                               min_samples_leaf=min_samples_leaf, n_jobs=n_jobs, random_state=seed)
    rsf.fit(Xdev, Surv.from_arrays(e_dev, t_dev))
    S = rsf.predict_survival_function(Xall, return_array=True)
    times = rsf.unique_times_
    j = np.searchsorted(times, HORIZON, side="right") - 1
    return 1.0 - S[:, j], {}


# ---------------------------------------------------------------- M2t: tuned RSF (protocol §6, §10 SA8; amendment A15)
# Added 12 Oct 2026 (session 24), after A15 was recorded and before any M2t fit. Nothing above this line was changed.
M2T_GRID = [(msl, mf) for msl in (5, 15, 30) for mf in ("sqrt", 0.1)]     # A15 item 1: 3 x 2 grid, this order


def _rsf_risk(rsf, X):
    """5-y risk from a fitted RSF, exactly as fit_predict_M2 computes it."""
    S = rsf.predict_survival_function(X, return_array=True)
    j = np.searchsorted(rsf.unique_times_, HORIZON, side="right") - 1
    return 1.0 - S[:, j]


def m2t_folds(e_dev, seed, folds=5, groups=None):
    """A15 item 1 / item 3: one 5-fold split on the event indicator (same as M1's first CV repeat);
    with groups (SA8g) all copies of a patient stay in one fold."""
    if groups is None:
        return list(StratifiedKFold(folds, shuffle=True, random_state=seed).split(np.zeros(len(e_dev)), e_dev))
    groups = np.asarray(groups)
    out = list(StratifiedGroupKFold(folds, shuffle=True, random_state=seed).split(np.zeros(len(e_dev)), e_dev, groups))
    for tr, va in out:
        assert not np.intersect1d(groups[tr], groups[va]).size, "patient in both train and validation fold"
    return out


def m2t_fold_score(t_va, e_va, risk_va, G):
    """Uno's C_tau (eq. 2.4, a_metrics.uno_c; tau = 5 y; ties score 0) with G from the development data.
    Returns nan when the fold has no usable pair (denominator 0)."""
    import a_metrics as AM
    i_ok = e_va & (t_va < HORIZON)
    if not any((t_va > ti).any() for ti in t_va[i_ok]):
        return np.nan
    return float(AM.uno_c(t_va, e_va, risk_va, HORIZON, G=G))


def fit_predict_M2t(Xdev, t_dev, e_dev, Xall, seed, n_estimators=500, n_jobs=1, folds=5, groups=None, grid=None):
    """A15 item 1. Inner CV over the grid by Uno's C_tau; every forest uses random_state = seed (M2's seed),
    so the final forest at (15, 'sqrt') is M2's forest."""
    import a_metrics as AM
    grid = list(grid or M2T_GRID)
    G = AM.km_censoring(t_dev, e_dev)                               # A4 item 2: G from the resample's development data
    splits = m2t_folds(e_dev, seed, folds, groups)
    scores = np.full((len(grid), len(splits)), np.nan)
    for f, (tr, va) in enumerate(splits):
        for g, (msl, mf) in enumerate(grid):
            rsf = RandomSurvivalForest(n_estimators=n_estimators, max_features=mf, min_samples_leaf=msl,
                                       n_jobs=n_jobs, random_state=seed).fit(Xdev[tr], Surv.from_arrays(e_dev[tr], t_dev[tr]))
            scores[g, f] = m2t_fold_score(t_dev[va], e_dev[va], _rsf_risk(rsf, Xdev[va]), G)
    used = np.isfinite(scores).all(axis=0)                           # a fold without usable pairs is dropped for all points
    assert used.any(), "no usable inner fold"
    mean = scores[:, used].mean(axis=1)
    best = np.flatnonzero(mean == mean.max())
    g = min(best, key=lambda k: (-grid[k][0], 0 if grid[k][1] == "sqrt" else 1))   # ties: larger leaf, then sqrt
    msl, mf = grid[g]
    rsf = RandomSurvivalForest(n_estimators=n_estimators, max_features=mf, min_samples_leaf=msl,
                               n_jobs=n_jobs, random_state=seed).fit(Xdev, Surv.from_arrays(e_dev, t_dev))
    return _rsf_risk(rsf, Xall), {"m2t_msl": int(msl), "m2t_mf": str(mf), "m2t_grid_index": int(g),
                                  "m2t_cv_scores": scores, "m2t_folds_used": int(used.sum())}
