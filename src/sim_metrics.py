"""Simulation arm: performance measures (protocol §12; A16 E, P, M.4 and the expectations E6-E8).
Written 13 Oct 2026 (session 26) while the truth fits were running and BEFORE any performance measure, true
instability value or estimated instability value had been computed or viewed. Hashed in docs/00_STATUS.md and in
the claude.ai project before it is first run. Reads stored predictions only; fits nothing.

  python3 -m src.sim_metrics [--R 50]      # -> out/SIM/metrics/sim_metrics_R<R>.json and .md

Conventions fixed here (before results):
 1. Thresholds and sides as GSE7390 (a_g2_metrics): T1 = 0.10; "above T" means risk >= T; CII_i = share of models
    on the other side of T from the reference p0_i.
 2. Truth for model m: the truth files j = 1, 2, ... in order, keeping the first J = 500 with status != "excluded"
    for m (A5 top-ups fill the gaps). Repetition r's patients are rows (r-1)*196 ... r*196-1 of the pooled predictions.
 3. Reference p0 (r, m) = core/r<r>/ref/b000. If a reference fit is excluded, repetition r is dropped from every
    quantity that uses model m, and the count is reported.
 4. Estimate for scheme s: the first B = 100 resamples (b ascending) with status != "excluded" for m. S1g exists for
    M1 only; wherever a scheme needs all three models (P.3, P.4), S1g uses S1's M0 and M2 (identical fits: no tuning).
 5. true MAPE_i = mean_j |p_j,i - p0_i|; true avg MAPE_r = mean_i. Its Monte Carlo error: batch means over j
    (10 batches of 50) of mean_i |p_j,i - p0_i|; reported per cell as the median over r of MCSE/true.
 6. P.1 relative bias = mean_r(D_r) / mean_r(T_r), D = est - true, T = true. MCSE by the delta method:
    Var ~ [Var(D)/mT^2 + mD^2 Var(T)/mT^4 - 2 mD Cov(D,T)/mT^3] / R (sample (co)variances, ddof 1).
    Bias = mean(D), MCSE = SD(D)/sqrt(R). EmpSE = SD(est), MCSE = EmpSE/sqrt(2(R-1)).
    RMSE = sqrt(mean D^2); MCSE(MSE) = sqrt(sum (D^2 - MSE)^2 / (R(R-1))); MCSE(RMSE) = MCSE(MSE)/(2 RMSE)
    (Morris, White & Crowther 2019, Table 6).
 7. P.2 per repetition: Spearman rho(est MAPE_i, true MAPE_i) over the 196 patients and per-patient RMSE
    sqrt(mean_i (est_i - true_i)^2); reported as median (and IQR) over r. A repetition where either vector is constant
    gives no rho; such repetitions are counted and left out of the median.
 8. P.3 ratio = avg MAPE(M1) / avg MAPE(M0): mean_r(est ratio - true ratio) with MCSE SD/sqrt(R), and the share of r
    with |est ratio / true ratio - 1| <= 0.25.
 9. P.4 ranking of (M0, M1, M2) by avg MAPE (ascending; ties broken by model order, not expected with continuous
    values): share of r where the scheme's ranking equals the true ranking.
10. P.5 "closer": d_r = |est_A - true| - |est_B - true| on avg MAPE; A closer if mean(d) < -2 MCSE, B if > +2 MCSE,
    MCSE = SD(d)/sqrt(R); else "not resolved". Pairs: M1: S1 vs S1g, S1 vs S3, S3 vs S1g; M0 and M2: S1 vs S3.
11. P.6: share of patients with CII_i >= 0.2 at T1, est minus true, in percentage points: mean over r with MCSE
    SD/sqrt(R); and median over r of Spearman rho(est CII_i, true CII_i) (constant vectors handled as in 7).
12. P.7 (descriptive): M1 number of selected genes: median over r of the median over b, per scheme; truth models'
    median over j; reference fits' median over r. Share of the 20 signal genes selected by each reference M1 fit
    (median and mean over r), and the median number of non-signal genes selected.
13. M.4 MCSE rule (evaluated at R = 50 only): extend to R = 100 if (a) MCSE(relative bias) > 0.05 in any primary cell
    (M0, M1, M2 x S1, S3; M1 x S1g), or (b) any M1 pair in item 10 is "not resolved".
14. Expectations (descriptive, A16): E6 holds if S1 M1 relative bias > 0.25 AND bias > 2 MCSE(bias) AND S1g is
    "closer" than S1 for M1; surprise if S1 is "closer" than S1g or S1 M1 relative bias <= 0. E7 (open): sign of
    S3 M1 relative bias, with whether |bias| > 2 MCSE. E8 holds if |S1 M0 relative bias| <= 0.25.
"""
import sys, json, time, hashlib, argparse
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parent))
import a_core as A
import sim_dgm as D

OUT = A.ROOT / "out" / "SIM"
T1 = 0.10
MODELS = ["M0", "M1", "M2"]
N = 196


def load_truth(J):
    files = sorted((OUT / "truth").glob("j*.npz"), key=lambda p: int(p.stem[1:]))
    preds = {m: [] for m in MODELS}; nsel = []; used = {m: [] for m in MODELS}
    for f in files:
        z = np.load(f)
        for m in MODELS:
            if len(preds[m]) < J and str(z[f"status_{m}"]) != "excluded":
                preds[m].append(z[f"pred_{m}"]); used[m].append(int(z["j"]))
                if m == "M1":
                    nsel.append(int(z["n_selected_M1"]))
    for m in MODELS:
        assert len(preds[m]) == J, (m, len(preds[m]))
    return {m: np.vstack(preds[m]) for m in MODELS}, nsel, used


def load_cell(r, s, m, B):
    d = OUT / "core" / f"r{r:03d}" / s
    files = sorted(d.glob("b*.npz"), key=lambda p: int(p.stem[1:]))
    preds, nsel, excl = [], [], 0
    for f in files:
        z = np.load(f)
        if f"status_{m}" not in z.files:
            continue
        if str(z[f"status_{m}"]) == "excluded":
            excl += 1; continue
        if len(preds) < B:
            preds.append(z[f"pred_{m}"])
            if m == "M1":
                nsel.append(int(z["n_selected_M1"]))
    assert len(preds) == B, (r, s, m, len(preds))
    return np.vstack(preds), nsel, excl


def load_ref(r):
    z = np.load(OUT / "core" / f"r{r:03d}" / "ref" / "b000.npz")
    ref = {m: (z[f"pred_{m}"] if str(z[f"status_{m}"]) != "excluded" else None) for m in MODELS}
    sel = z["sel_M1"] if "sel_M1" in z.files else None
    return ref, sel, int(z["n_selected_M1"]) if "n_selected_M1" in z.files else None


def batch_mcse(x, nb=10):
    x = np.asarray(x, float); k = len(x) // nb
    means = x[:k * nb].reshape(nb, k).mean(1)
    return float(means.std(ddof=1) / np.sqrt(nb))


def cii(M, p0):
    return ((M >= T1) != (p0 >= T1)).mean(0)


def rho(a, b):
    if np.ptp(a) == 0 or np.ptp(b) == 0:
        return np.nan
    return float(spearmanr(a, b).statistic)


def perf(est, true):
    est, true = np.asarray(est, float), np.asarray(true, float); R = len(est)
    Dd = est - true; mD, mT = Dd.mean(), true.mean()
    vD, vT = Dd.var(ddof=1), true.var(ddof=1); cDT = np.cov(Dd, true, ddof=1)[0, 1]
    var_rb = (vD / mT**2 + mD**2 * vT / mT**4 - 2 * mD * cDT / mT**3) / R
    mse = float(np.mean(Dd**2)); rmse = float(np.sqrt(mse))
    mcse_mse = float(np.sqrt(np.sum((Dd**2 - mse)**2) / (R * (R - 1))))
    emp = float(est.std(ddof=1))
    return {"R": R, "mean_est": float(est.mean()), "mean_true": float(mT), "bias": float(mD),
            "MCSE_bias": float(np.sqrt(vD / R)), "rel_bias": float(mD / mT), "MCSE_rel_bias": float(np.sqrt(max(var_rb, 0.0))),
            "EmpSE": emp, "MCSE_EmpSE": emp / np.sqrt(2 * (R - 1)), "RMSE": rmse,
            "MCSE_RMSE": mcse_mse / (2 * rmse) if rmse > 0 else None}


def closer(estA, estB, true):
    d = np.abs(np.asarray(estA) - true) - np.abs(np.asarray(estB) - true)
    m, se = float(d.mean()), float(d.std(ddof=1) / np.sqrt(len(d)))
    verdict = "A closer" if m < -2 * se else ("B closer" if m > 2 * se else "not resolved")
    return {"mean_d": m, "MCSE": se, "z": m / se if se > 0 else None, "verdict": verdict}


def q(x):
    x = np.asarray([v for v in x if v is not None and not np.isnan(v)], float)
    return {"median": float(np.median(x)), "q25": float(np.percentile(x, 25)), "q75": float(np.percentile(x, 75)), "n": int(len(x))} if len(x) else None


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--R", type=int, default=50); a = ap.parse_args()
    R = a.R; J = 500; B = 100
    t0 = time.time()
    TR, truth_nsel, truth_used = load_truth(J)
    P = D.load_params(); signal = set(int(g) for g in P["genes"])
    cells = {("S1", m) for m in MODELS} | {("S3", m) for m in MODELS} | {("S1g", "M1")}
    per = {c: {"est": [], "true": [], "rho": [], "prmse": [], "cii_pp": [], "cii_rho": [], "nsel": [], "excl": 0, "r": []}
           for c in cells}
    truth_mc, dropped, ref_rec = {m: [] for m in MODELS}, {m: [] for m in MODELS}, []
    avg = {}                                                       # (scheme, model, r) -> est avg MAPE; ("true", m, r)
    for r in range(1, R + 1):
        ref, sel, nsel_ref = load_ref(r)
        sl = slice((r - 1) * N, r * N)
        if sel is not None:
            ss = set(int(g) for g in sel)
            ref_rec.append({"r": r, "n_selected": nsel_ref, "signal_recovered": len(ss & signal) / 20, "non_signal": len(ss - signal)})
        tvals = {}
        for m in MODELS:
            p0 = ref[m]
            if p0 is None:
                dropped[m].append(r); continue
            Tm = TR[m][:, sl]
            absd = np.abs(Tm - p0)
            tm_i = absd.mean(0); tavg = float(tm_i.mean())
            truth_mc[m].append(batch_mcse(absd.mean(1)) / tavg if tavg > 0 else np.nan)
            tc = cii(Tm, p0)
            tvals[m] = (tm_i, tavg, tc)
            avg[("true", m, r)] = tavg
        for (s, m) in cells:
            if m not in tvals:
                continue
            Mx, nsel, excl = load_cell(r, s, m, B)
            p0 = ref[m]; tm_i, tavg, tc = tvals[m]
            em_i = np.abs(Mx - p0).mean(0); eavg = float(em_i.mean()); ec = cii(Mx, p0)
            c = per[(s, m)]
            c["est"].append(eavg); c["true"].append(tavg); c["r"].append(r); c["excl"] += excl
            c["rho"].append(rho(em_i, tm_i)); c["prmse"].append(float(np.sqrt(np.mean((em_i - tm_i) ** 2))))
            c["cii_pp"].append(100 * (float((ec >= 0.2).mean()) - float((tc >= 0.2).mean())))
            c["cii_rho"].append(rho(ec, tc))
            if m == "M1":
                c["nsel"].append(float(np.median(nsel)))
            avg[(s, m, r)] = eavg
    out = {"R": R, "J": J, "B": B, "T1": T1, "dropped_reps_ref_excluded": dropped, "truth_files_used_max_j": {m: max(truth_used[m]) for m in MODELS},
           "truth_rel_MCSE_median_over_r": {m: float(np.nanmedian(truth_mc[m])) for m in MODELS}, "cells": {}}
    for (s, m), c in sorted(per.items()):
        e = {"P1": perf(c["est"], c["true"]), "excluded_resamples": c["excl"],
             "P2_spearman": q(c["rho"]), "P2_spearman_undefined": int(np.sum(np.isnan(np.array(c["rho"], float)))),
             "P2_per_patient_RMSE": q(c["prmse"]),
             "P6_pp_bias_share_CII_ge_0.2": {"mean": float(np.mean(c["cii_pp"])), "MCSE": float(np.std(c["cii_pp"], ddof=1) / np.sqrt(len(c["cii_pp"])))},
             "P6_spearman_CII": q(c["cii_rho"]), "P6_spearman_undefined": int(np.sum(np.isnan(np.array(c["cii_rho"], float))))}
        if m == "M1":
            e["P7_median_n_selected"] = float(np.median(c["nsel"]))
        out["cells"][f"{s}|{m}"] = e
    # P.3 and P.4
    rs = [r for r in range(1, R + 1) if all(("true", m, r) in avg for m in MODELS)]
    p34 = {}
    for s in ("S1", "S3", "S1g"):
        get = lambda m, r: avg[("S1" if (s == "S1g" and m != "M1") else s, m, r)]
        er = np.array([get("M1", r) / get("M0", r) for r in rs]); tr = np.array([avg[("true", "M1", r)] / avg[("true", "M0", r)] for r in rs])
        d = er - tr
        rank_eq = [list(np.argsort([get(m, r) for m in MODELS], kind="stable")) ==
                   list(np.argsort([avg[("true", m, r)] for m in MODELS], kind="stable")) for r in rs]
        p34[s] = {"P3_mean_ratio_diff": float(d.mean()), "P3_MCSE": float(d.std(ddof=1) / np.sqrt(len(d))),
                  "P3_mean_est_ratio": float(er.mean()), "P3_mean_true_ratio": float(tr.mean()),
                  "P3_share_within_25pct": float(np.mean(np.abs(er / tr - 1) <= 0.25)),
                  "P4_share_ranking_equal": float(np.mean(rank_eq)), "R_used": len(rs)}
    out["P3_P4"] = p34
    # P.5
    def vec(s, m):
        return np.array([avg[(s, m, r)] for r in rs]), np.array([avg[("true", m, r)] for r in rs])
    p5 = {}
    for m, pairs in (("M1", [("S1", "S1g"), ("S1", "S3"), ("S3", "S1g")]), ("M0", [("S1", "S3")]), ("M2", [("S1", "S3")])):
        for A_, B_ in pairs:
            ea, tt = vec(A_, m); eb, _ = vec(B_, m)
            p5[f"{m}|{A_}_vs_{B_}"] = closer(ea, eb, tt)
    out["P5"] = p5
    # P.7
    out["P7"] = {"truth_M1_median_n_selected": float(np.median(truth_nsel)),
                 "ref_M1_median_n_selected": float(np.median([x["n_selected"] for x in ref_rec])),
                 "ref_signal_recovered_median": float(np.median([x["signal_recovered"] for x in ref_rec])),
                 "ref_signal_recovered_mean": float(np.mean([x["signal_recovered"] for x in ref_rec])),
                 "ref_non_signal_median": float(np.median([x["non_signal"] for x in ref_rec]))}
    # M.4 rule
    prim = [f"{s}|{m}" for s in ("S1", "S3") for m in MODELS] + ["S1g|M1"]
    ra = {k: out["cells"][k]["P1"]["MCSE_rel_bias"] for k in prim}
    rb = {k: v["verdict"] for k, v in p5.items() if k.startswith("M1|")}
    out["M4_rule"] = {"evaluated_at_R": R, "a_MCSE_rel_bias": ra, "a_fires": any(v > 0.05 for v in ra.values()),
                      "b_M1_verdicts": rb, "b_fires": any(v == "not resolved" for v in rb.values())}
    out["M4_rule"]["extend_to_R100"] = bool(R == 50 and (out["M4_rule"]["a_fires"] or out["M4_rule"]["b_fires"]))
    # expectations
    s1m1, s3m1, s1m0 = (out["cells"][k]["P1"] for k in ("S1|M1", "S3|M1", "S1|M0"))
    v = p5["M1|S1_vs_S1g"]["verdict"]
    out["expectations"] = {
        "E6": {"S1_M1_rel_bias": s1m1["rel_bias"], "bias_over_2MCSE": s1m1["bias"] > 2 * s1m1["MCSE_bias"],
               "S1_vs_S1g": v, "holds": bool(s1m1["rel_bias"] > 0.25 and s1m1["bias"] > 2 * s1m1["MCSE_bias"] and v == "B closer"),
               "surprise": bool(v == "A closer" or s1m1["rel_bias"] <= 0)},
        "E7": {"S3_M1_rel_bias": s3m1["rel_bias"], "sign": "over" if s3m1["bias"] > 0 else "under",
               "beyond_2MCSE": abs(s3m1["bias"]) > 2 * s3m1["MCSE_bias"]},
        "E8": {"S1_M0_rel_bias": s1m0["rel_bias"], "holds": abs(s1m0["rel_bias"]) <= 0.25}}
    out["_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()); out["_secs"] = round(time.time() - t0, 1)
    out["_script_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    od = OUT / "metrics"; od.mkdir(parents=True, exist_ok=True)
    (od / f"sim_metrics_R{R}.json").write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps({"written": str(od / f"sim_metrics_R{R}.json"), "secs": out["_secs"]}))


if __name__ == "__main__":
    main()
