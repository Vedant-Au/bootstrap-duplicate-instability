"""Metric helpers for Candidate A (protocol 02b §7, as amended by A4).
Written 5 Oct 2026 (session 13), after reading Austin 2020 (#17) and Uno 2011 (#18) in full.
  - uno_c: Uno's truncated concordance C_tau, eq. (2.4) of Uno et al. 2011 (strict risk ordering,
    tied risk scores score 0, IPCW weight G_hat(X_i)^-2, G_hat = Kaplan-Meier of the censoring times).
  - calib_rcs: Austin, Harrell & van Klaveren 2020 §3.1-3.2 RCS method: Cox model of the outcome on a
    3-knot restricted cubic spline of cll(P_hat) = log(-log(1 - P_hat)); smoothed observed risk at t0;
    ICI = mean |P_c - P_hat|, E50 = median, E90 = 90th percentile.
Verified by src/g1f_metric_checks.py (out/g1f_metric_checks.json).
"""
import numpy as np


# ---------------------------------------------------------------- Kaplan-Meier for censoring
def km_censoring(time, event):
    """Kaplan-Meier estimate of G(t) = pr(D > t), treating censorings as 'events'.
    Returns a right-continuous step function G(t)."""
    t = np.asarray(time, float); c = ~np.asarray(event, bool)
    ut = np.unique(t[c])
    at_risk = np.array([(t >= s).sum() for s in ut])
    d = np.array([((t == s) & c).sum() for s in ut])
    surv = np.cumprod(1 - d / at_risk)
    def G(x):
        idx = np.searchsorted(ut, np.asarray(x, float), side="right") - 1
        out = np.ones_like(np.asarray(x, float))
        out[idx >= 0] = surv[idx[idx >= 0]]
        return out
    return G


def uno_c(time, event, score, tau, G=None):
    """Uno et al. 2011 eq. (2.4). score: higher = higher risk. G: censoring survival function;
    default = KM of the censoring times in (time, event)."""
    t = np.asarray(time, float); e = np.asarray(event, bool); s = np.asarray(score, float)
    if G is None:
        G = km_censoring(t, e)
    i_ok = e & (t < tau)
    w = np.zeros_like(t); w[i_ok] = G(t[i_ok]) ** -2.0
    num = den = 0.0
    for i in np.flatnonzero(i_ok):
        comp = t > t[i]
        den += w[i] * comp.sum()
        num += w[i] * (comp & (s[i] > s)).sum()
    return num / den


# ---------------------------------------------------------------- small Cox fitter (Breslow ties)
def cox_fit(X, time, event, max_iter=50, tol=1e-10):
    X = np.atleast_2d(np.asarray(X, float)); t = np.asarray(time, float); e = np.asarray(event, bool)
    if X.shape[0] != len(t):
        X = X.T
    order = np.argsort(-t, kind="mergesort"); Xs, ts, es = X[order], t[order], e[order]
    last = np.searchsorted(-ts, -ts, side="right") - 1        # last index of each tie group
    b = np.zeros(X.shape[1])
    for _ in range(max_iter):
        eta = Xs @ b; m = eta.max(); w = np.exp(eta - m)
        S0 = np.cumsum(w)[last]; S1 = np.cumsum(w[:, None] * Xs, 0)[last]
        S2 = np.cumsum(w[:, None, None] * Xs[:, :, None] * Xs[:, None, :], 0)[last]
        g = (Xs[es] - S1[es] / S0[es, None]).sum(0)
        H = -(S2[es] / S0[es, None, None] - S1[es, :, None] * S1[es, None, :] / S0[es, None, None] ** 2).sum(0)
        step = np.linalg.solve(-H, g); b = b + step
        if np.max(np.abs(step)) < tol:
            break
    return b


def cox_fit_safe(X, time, event, max_iter=200, tol=1e-10):
    """Session 25 (D46): Newton-Raphson with step-halving on the Breslow log partial likelihood. Same estimator as
    cox_fit (identical MLE when cox_fit converges); cox_fit has no step control and diverges from b = 0 on some
    RCS designs. Raises RuntimeError if not converged (max |step| < tol) within max_iter iterations."""
    X = np.atleast_2d(np.asarray(X, float)); t = np.asarray(time, float); e = np.asarray(event, bool)
    if X.shape[0] != len(t):
        X = X.T
    order = np.argsort(-t, kind="mergesort"); Xs, ts, es = X[order], t[order], e[order]
    last = np.searchsorted(-ts, -ts, side="right") - 1

    def parts(b, deriv=True):
        eta = Xs @ b; m = eta.max(); w = np.exp(eta - m)
        S0 = np.cumsum(w)[last]
        ll = float((eta[es] - m - np.log(S0[es])).sum())
        if not deriv:
            return ll
        S1 = np.cumsum(w[:, None] * Xs, 0)[last]
        S2 = np.cumsum(w[:, None, None] * Xs[:, :, None] * Xs[:, None, :], 0)[last]
        g = (Xs[es] - S1[es] / S0[es, None]).sum(0)
        H = -(S2[es] / S0[es, None, None] - S1[es, :, None] * S1[es, None, :] / S0[es, None, None] ** 2).sum(0)
        return ll, g, H

    b = np.zeros(X.shape[1])
    ll, g, H = parts(b)
    for _ in range(max_iter):
        step = np.linalg.solve(-H, g); h = 1.0
        while True:
            with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
                ll_new = parts(b + h * step, deriv=False)
            if np.isfinite(ll_new) and ll_new >= ll - 1e-12:
                break
            h /= 2
            if h < 1e-10:
                raise RuntimeError("step-halving failed")
        b = b + h * step
        if np.max(np.abs(h * step)) < tol:
            return b
        ll, g, H = parts(b)
    raise RuntimeError("cox_fit_safe did not converge")


def breslow_H0(X, time, event, b, t0):
    X = np.atleast_2d(np.asarray(X, float)); t = np.asarray(time, float); e = np.asarray(event, bool)
    r = np.exp(X @ b)
    ev = np.unique(t[e & (t <= t0)])
    return float(sum(((t == s) & e).sum() / r[t >= s].sum() for s in ev))


def rcs_basis(x, knots):
    """Harrell's restricted cubic spline basis (Hmisc rcspline.eval, norm = 2): [x, nonlinear terms]."""
    x = np.asarray(x, float); k = np.asarray(knots, float); K = len(k)
    p = lambda u: np.maximum(u, 0.0) ** 3
    cols = [x]
    for j in range(K - 2):
        cols.append((p(x - k[j]) - p(x - k[K - 2]) * (k[K - 1] - k[j]) / (k[K - 1] - k[K - 2])
                     + p(x - k[K - 1]) * (k[K - 2] - k[j]) / (k[K - 1] - k[K - 2])) / (k[K - 1] - k[0]) ** 2)
    return np.column_stack(cols)


def calib_rcs(time, event, p_hat, t0, n_knots=3, grid=None, fitter=None):
    """Austin et al. 2020 RCS calibration at t0. Knots at the 10/50/90th percentiles of cll(p_hat)
    (Hmisc default for 3 knots). Returns dict with ICI, E50, E90, p_c (per subject) and the curve on grid."""
    p = np.clip(np.asarray(p_hat, float), 1e-10, 1 - 1e-10)
    cll = np.log(-np.log(1 - p))
    q = {3: [10, 50, 90]}[n_knots]
    knots = np.percentile(cll, q)
    B = rcs_basis(cll, knots)
    b = (fitter or cox_fit)(B, time, event)          # session 25: fitter=cox_fit_safe (D46); default unchanged
    H0 = breslow_H0(B, time, event, b, t0)
    p_c = 1 - np.exp(-H0 * np.exp(B @ b))
    d = np.abs(p_c - p)
    out = {"ICI": float(d.mean()), "E50": float(np.median(d)), "E90": float(np.percentile(d, 90)),
           "p_c": p_c, "coef": b, "knots": knots}
    if grid is not None:
        g = np.clip(np.asarray(grid, float), 1e-10, 1 - 1e-10)
        out["curve"] = 1 - np.exp(-H0 * np.exp(rcs_basis(np.log(-np.log(1 - g)), knots) @ b))
    return out
