"""Simulation arm: data-generating mechanism (protocol §12; amendment A16 D; implementation A17).

Written 13 Oct 2026 (session 26), after A16 and A17 were recorded and before any simulated data existed.\nA17 item 10 (DEC-17, same session, before any simulation fit): rho and lambda calibrated jointly (joint_calibration).\nA18 (3 Nov 2026, session 27): VAR_RATIO scales the gene signal (post hoc SIM-SIG scenario); default 1.0 = primary.
Nothing here fits a study model or computes a study metric: it calibrates the DGM on GSE7390 (data facts only)
and generates the development samples D_r and truth samples j.

  python3 -m src.sim_dgm calibrate     # -> out/SIM/dgm/params.npz, params.json, population.npz
  python3 -m src.sim_dgm dev           # -> out/SIM/data/D_r001..100.npz + manifest (needs calibrate)

Every generator draws, in this order (A17 item 6): clinical rows; z in 10,000-row chunks; E; V.
"""
import sys, json, hashlib, time
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar, minimize, brentq
from sklearn.covariance import LedoitWolf
from sklearn.preprocessing import StandardScaler
from sksurv.linear_model import CoxPHSurvivalAnalysis
from sksurv.util import Surv

sys.path.insert(0, str(Path(__file__).resolve().parent))
import a_core as A
import a_metrics as M

P_GENES, S_SIGNAL, N_POP, CHUNK, N_DEV = 1000, 20, 200_000, 10_000, 196
SEED_POP, SEED_SIGNAL, SEED_TEST = 20261013, 20261014, 20261015
SEED_DEV_BASE, SEED_TRUTH_BASE = 40_000_000, 50_000_000
R_MAX, J_TRUTH = 100, 500
VAR_RATIO = 1.0          # A18: Var(eta_gene) = VAR_RATIO * Var(eta_clin); 1.0 = A16 primary (set by src/sim_scenario.py)
TARGET_5Y = 35 / 196
YEAR = 365.25
H = A.HORIZON
DGM_DIR = A.ROOT / "out" / "SIM" / "dgm"
DATA_DIR = A.ROOT / "out" / "SIM" / "data"


# ---------------------------------------------------------------- calibration pieces (GSE7390 data facts)
def m0_coefficients(Xc, t, e):
    """A17 item 3: exact replica of a_core.fit_predict_M0's fit; coefficients on the original scale."""
    sc = StandardScaler().fit(Xc)
    m = CoxPHSurvivalAnalysis(ties="breslow", n_iter=100).fit(sc.transform(Xc), Surv.from_arrays(e, t))
    beta = m.coef_ / sc.scale_
    risk = A.risk_at_horizon_from_fns(m.predict_survival_function(sc.transform(Xc)))
    return beta, risk


def weibull_loglik(log_lam0, log_rho, ty, e, off):
    rho, lam0 = np.exp(log_rho), np.exp(log_lam0)
    return float(np.sum(e * (log_rho + log_lam0 + (rho - 1) * np.log(ty) + off)) - lam0 * np.sum(ty ** rho * np.exp(off)))


def weibull_rho(t, e, off):
    """A17 item 7: Weibull PH MLE with offset, time in years. Profile likelihood (lam0 closed form given rho);
    cross-check with Nelder-Mead on (log lam0, log rho). Returns rho, lam0 (per year), and the cross-check."""
    ty = t / YEAR; e = e.astype(float); d = e.sum()
    lam0_of = lambda rho: d / np.sum(ty ** rho * np.exp(off))
    prof = lambda rho: -weibull_loglik(np.log(lam0_of(rho)), np.log(rho), ty, e, off)
    r = minimize_scalar(prof, bounds=(0.05, 10.0), method="bounded", options={"xatol": 1e-10})
    rho = float(r.x)
    nm = minimize(lambda v: -weibull_loglik(v[0], v[1], ty, e, off), x0=[np.log(lam0_of(1.0)), 0.0],
                  method="Nelder-Mead", options={"xatol": 1e-10, "fatol": 1e-12, "maxiter": 20000})
    return rho, float(lam0_of(rho)), {"rho_nelder_mead": float(np.exp(nm.x[1])), "abs_diff": abs(float(np.exp(nm.x[1])) - rho),
                                     "loglik_profile": -float(r.fun), "loglik_nm": -float(nm.fun)}


def censoring_table(t, e):
    """A16 D.4 / A17 item 6: reverse-KM (A4's G-hat) as (ascending censoring times u_k, G(u_k))."""
    G = M.km_censoring(t, e)
    u = np.unique(t[~e])
    return u, G(u)


def draw_censoring(V, u, Gu):
    """C = first u_k with G(u_k) <= 1 - V; if none, the last censoring time (mass beyond it placed there)."""
    k = np.searchsorted(-Gu, -(1.0 - V), side="left")      # -Gu is non-decreasing
    return u[np.minimum(k, len(u) - 1)]


def gene_model(Xg_top, er):
    """A17 item 4: per-ER mean and Ledoit-Wolf covariance (defaults); Cholesky factors."""
    out = {}
    for g in (0, 1):
        X = Xg_top[er == g]
        lw = LedoitWolf().fit(X)
        out[g] = {"mu": X.mean(axis=0), "Sigma": lw.covariance_, "L": np.linalg.cholesky(lw.covariance_),
                  "shrinkage": float(lw.shrinkage_), "n": int(len(X))}
    return out


def signal_genes():
    rng = np.random.default_rng(SEED_SIGNAL)                 # A17 item 5: indices first, then signs
    genes = rng.choice(P_GENES, S_SIGNAL, replace=False)
    signs = rng.choice([-1, 1], S_SIGNAL)
    return genes, signs


# ---------------------------------------------------------------- the generator
def generate(rng, n, P, keep_genes=True, chunk_cb=None):
    """One iid sample of size n from the DGM. P = params dict (see load_params). Draw order: A17 item 6.
    keep_genes=False keeps only the 20 signal genes (population-size draws); chunk_cb(er_chunk, G_chunk) sees every chunk."""
    rows = rng.choice(P["Xc_cohort"].shape[0], n, replace=True)
    Xc = P["Xc_cohort"][rows]
    er = Xc[:, 4].astype(int)
    Gall = np.empty((n, P_GENES)) if keep_genes else None
    Gsig = np.empty((n, S_SIGNAL))
    for s in range(0, n, CHUNK):
        m = min(CHUNK, n - s)
        z = rng.standard_normal((m, P_GENES))
        Gc = np.empty((m, P_GENES))
        erc = er[s:s + m]
        for g in (0, 1):
            k = erc == g
            Gc[k] = P["mu"][g] + z[k] @ P["L"][g].T
        if keep_genes:
            Gall[s:s + m] = Gc
        Gsig[s:s + m] = Gc[:, P["genes"]]
        if chunk_cb is not None:
            chunk_cb(erc, Gc)
    E = rng.standard_exponential(n)
    V = rng.random(n)
    out = {"rows": rows, "Xc": Xc, "G": Gall, "Gsig": Gsig, "E": E, "V": V}
    if "lam" in P:                                            # after calibration: linear predictor and times
        eta_clin = Xc @ P["beta_clin"] - P["clin_mean"]
        eta_gene = (Gsig - P["gene_mean"]) @ P["beta_gene"]
        eta = eta_clin + eta_gene
        T = (E / (P["lam"] * np.exp(eta))) ** (1.0 / P["rho"])
        C = draw_censoring(V, P["cens_u"], P["cens_G"])
        out.update(eta_clin=eta_clin, eta_gene=eta_gene, eta=eta, T=T, C=C,
                   time=np.minimum(T, C), event=T <= C)
    return out


def true_risk5(eta, P):
    return 1.0 - np.exp(-P["lam"] * H ** P["rho"] * np.exp(eta))


# ---------------------------------------------------------------- joint calibration (A17 item 10)
TARGET_EVENTS = 51 / 196


def loglam_for(rho, eta):
    """lambda (per day, centred eta) giving mean true 5-y risk = 35/196 for this rho (A17 item 1)."""
    f = lambda ll: np.mean(1.0 - np.exp(-np.exp(ll) * H ** rho * np.exp(eta))) - TARGET_5Y
    return brentq(f, -80.0, 10.0, xtol=1e-14, rtol=1e-15, maxiter=500)


def mean_observed_event_prob(rho, loglam, eta, u, Gu, chunk=20_000):
    """mean_i sum_k P(C = u_k) * F(u_k | eta_i): exact expected share of observed events under reverse-KM censoring."""
    pmf = -np.diff(np.r_[1.0, Gu])                          # sums to 1 - G(last) (= 1 here; G(last) = 0)
    rest = Gu[-1]                                            # mass beyond the last censoring time, placed at it
    pmf = pmf.copy(); pmf[-1] += rest
    tot = 0.0
    for s in range(0, len(eta), chunk):
        F = 1.0 - np.exp(-np.exp(loglam) * np.outer(np.exp(eta[s:s + chunk]), u ** rho))
        tot += float((F @ pmf).sum())
    return tot / len(eta)


def joint_calibration(eta, u, Gu):
    g = lambda r: mean_observed_event_prob(r, loglam_for(r, eta), eta, u, Gu) - TARGET_EVENTS
    rho = brentq(g, 0.1, 3.0, xtol=1e-12, rtol=1e-14, maxiter=200)
    ll = loglam_for(rho, eta)
    return float(rho), float(ll), {"mean_true_risk5": float(np.mean(1 - np.exp(-np.exp(ll) * H ** rho * np.exp(eta)))),
                                   "mean_observed_event_prob": mean_observed_event_prob(rho, ll, eta, u, Gu)}


# ---------------------------------------------------------------- calibrate
def base_params():
    Xc, Xg, t, e, e5 = A.load_data("tdm")
    Xc = Xc.to_numpy(); Xg = Xg.to_numpy()
    top = A.variance_top_k(Xg, P_GENES)
    beta, risk_rep = m0_coefficients(Xc, t, e)
    risk_m0, _ = A.fit_predict_M0(Xc, t, e, Xc)
    gm = gene_model(Xg[:, top], Xc[:, 4].astype(int))
    genes, signs = signal_genes()
    u, Gu = censoring_table(t, e)
    P = {"Xc_cohort": Xc, "top_probes": top, "beta_clin": beta, "genes": genes, "signs": signs,
         "mu": {g: gm[g]["mu"] for g in (0, 1)}, "L": {g: gm[g]["L"] for g in (0, 1)},
         "Sigma": {g: gm[g]["Sigma"] for g in (0, 1)}, "cens_u": u, "cens_G": Gu}
    facts = {"m0_replica_max_abs_diff": float(np.max(np.abs(risk_rep - risk_m0))),
             "lw_shrinkage": {g: gm[g]["shrinkage"] for g in (0, 1)}, "n_er": {g: gm[g]["n"] for g in (0, 1)},
             "var_rank_1000_1001": [float(x) for x in np.sort(Xg.var(axis=0))[::-1][[999, 1000]]],
             "G_hat_5y": float(M.km_censoring(t, e)(np.array([H]))[0]), "last_censoring_y": float(u[-1] / YEAR),
             "G_hat_last": float(Gu[-1])}
    return P, (t, e, Xc @ beta), facts


def population_draw(P, seed=SEED_POP, chunk_cb=None):
    rng = np.random.default_rng(seed)
    return generate(rng, N_POP, P, keep_genes=False, chunk_cb=chunk_cb)


def calibrate():
    t0 = time.time()
    P, (t, e, off), facts = base_params()
    rho, lam0_y, wcheck = weibull_rho(t, e, off)
    pop = population_draw(P)
    eta_clin_raw = pop["Xc"] @ P["beta_clin"]
    clin_mean = float(eta_clin_raw.mean())
    eta_clin = eta_clin_raw - clin_mean
    gmean = pop["Gsig"].mean(axis=0); gsd = pop["Gsig"].std(axis=0)          # ddof 0, population draw
    S = ((pop["Gsig"] - gmean) / gsd) @ P["signs"]
    c = float(np.sqrt(VAR_RATIO * eta_clin.var() / S.var()))
    eta_gene = c * S
    beta_gene = c * P["signs"] / gsd
    eta = eta_clin + eta_gene
    rho_mle = rho                                             # A17 item 7: reported only
    rho, loglam, jc = joint_calibration(eta, P["cens_u"], P["cens_G"])   # A17 item 10
    lam = float(np.exp(loglam))
    P.update(rho=rho, lam=lam, clin_mean=clin_mean, gene_mean=gmean, gene_sd=gsd, beta_gene=beta_gene, c=c)
    # population summaries (A16 D.5): DGM checks, not results
    T = (pop["E"] / (lam * np.exp(eta))) ** (1.0 / rho)
    C = draw_censoring(pop["V"], P["cens_u"], P["cens_G"])
    tm, ev = np.minimum(T, C), T <= C
    from lifelines.utils import concordance_index                          # verification-only package
    summ = {"mean_true_risk5": float(np.mean(1 - np.exp(-lam * H ** rho * np.exp(eta)))),
            "latent_event_by_5y": float(np.mean(T <= H)),
            "observed_event_by_5y": float(np.mean(ev & (tm <= H))),
            "censored_before_5y": float(np.mean(~ev & (tm < H))),
            "overall_event_share": float(ev.mean()),
            "var_eta_clin": float(eta_clin.var()), "var_eta_gene": float(eta_gene.var()),
            "var_ratio_gene_clin": float(eta_gene.var() / eta_clin.var()),
            "corr_eta_clin_gene": float(np.corrcoef(eta_clin, eta_gene)[0, 1]),
            "harrell_C_true_eta_observed": float(concordance_index(tm, -eta, ev)),
            "median_T_y": float(np.median(T) / YEAR)}
    DGM_DIR.mkdir(parents=True, exist_ok=True)
    np.savez(DGM_DIR / "params.npz", Xc_cohort=P["Xc_cohort"], top_probes=P["top_probes"], beta_clin=P["beta_clin"],
             genes=P["genes"], signs=P["signs"], mu0=P["mu"][0], mu1=P["mu"][1], L0=P["L"][0], L1=P["L"][1],
             Sigma0=P["Sigma"][0], Sigma1=P["Sigma"][1], cens_u=P["cens_u"], cens_G=P["cens_G"], rho=rho, lam=lam,
             clin_mean=clin_mean, gene_mean=gmean, gene_sd=gsd, beta_gene=beta_gene, c=c)
    np.savez(DGM_DIR / "population.npz", rows=pop["rows"], eta_clin=eta_clin, Gsig=pop["Gsig"], eta_gene=eta_gene,
             seed=SEED_POP)
    js = {"utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "amendments": ["A16", "A17"] + (["A18"] if VAR_RATIO != 1.0 else []), "var_ratio_target": VAR_RATIO,
          "rho": rho, "rho_mle_reported_only": rho_mle, "joint_calibration": jc,
          "lam0_per_year_cohort_offset_mle": lam0_y, "weibull_crosscheck": wcheck,
          "lam_per_day_centred_eta": lam, "log_lam": loglam, "c": c, "clin_mean": clin_mean,
          "beta_clin": dict(zip(A.CLIN_COLS, P["beta_clin"].tolist())),
          "signal_genes": P["genes"].tolist(), "signal_signs": P["signs"].tolist(),
          "signal_probe_idx": P["top_probes"][P["genes"]].tolist(),
          "facts": facts, "population_summaries": summ, "secs": round(time.time() - t0, 1),
          "sha256": {f: hashlib.sha256((DGM_DIR / f).read_bytes()).hexdigest() for f in ("params.npz", "population.npz")}}
    (DGM_DIR / "params.json").write_text(json.dumps(js, indent=1))
    print(json.dumps(js, indent=1))


def load_params():
    z = np.load(DGM_DIR / "params.npz")
    P = {k: z[k] for k in z.files if k not in ("mu0", "mu1", "L0", "L1", "Sigma0", "Sigma1")}
    for k in ("rho", "lam", "clin_mean", "c"):
        P[k] = float(P[k])
    P["mu"] = {0: z["mu0"], 1: z["mu1"]}; P["L"] = {0: z["L0"], 1: z["L1"]}; P["Sigma"] = {0: z["Sigma0"], 1: z["Sigma1"]}
    return P


# ---------------------------------------------------------------- samples
def dev_sample(r, P):
    return generate(np.random.default_rng(SEED_DEV_BASE + r), N_DEV, P)


def truth_sample(j, P):
    return generate(np.random.default_rng(SEED_TRUTH_BASE + j), N_DEV, P)


def make_dev(R=R_MAX):
    P = load_params()
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    man = {}
    for r in range(1, R + 1):
        d = dev_sample(r, P)
        f = DATA_DIR / f"D_r{r:03d}.npz"
        np.savez(f, r=r, rows=d["rows"], Xc=d["Xc"], G=d["G"], eta=d["eta"], T=d["T"], C=d["C"],
                 time=d["time"], event=d["event"], seed=SEED_DEV_BASE + r)
        man[f.name] = hashlib.sha256(f.read_bytes()).hexdigest()
    (DATA_DIR / "manifest.sha256").write_text("".join(f"{h}  {n}\n" for n, h in man.items()))
    print(json.dumps({"written": len(man)}))


if __name__ == "__main__":
    {"calibrate": calibrate, "dev": make_dev}[sys.argv[1]]()
