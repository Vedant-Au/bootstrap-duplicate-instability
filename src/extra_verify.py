"""Independent check of src/a_extra_metrics.py (written 13 Oct 2026, session 25, before either script was run).
Does not import a_extra_metrics, a_g3_metrics or a_metrics. Reads the parquet files directly with pandas pivots,
recomputes every non-calibration number in out/A/EXTRA/extra_metrics.json with separate code, and checks
metric 10's per-model ICI/E50/E90 with an independent RCS basis and Breslow likelihood maximised by scipy BFGS
(lifelines was planned but stops at a lower likelihood on some designs, D46; replaced before this script was run) for the reference and resamples 1-20 of every cell, against
a_metrics.calib_rcs on the same predictions (the summary over b is then plain quantiles).
Usage: python3 -m src.extra_verify  -> out/A/EXTRA/extra_verification.json
"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / "out" / "A"
H = 5 * 365.25
CELLS = {"S1|M0": ("G2", "S1"), "S1|M2": ("G2", "S1"), "S1|M1": ("G2_tol9_M1", "S1"), "S1|M1r": ("G2_tol9_M1r", "S1"),
         "S3|M0": ("G2", "S3"), "S3|M2": ("G2", "S3"), "S3|M1": ("G2_tol9_M1", "S3"), "S3|M1r": ("G2_tol9_M1r", "S3"),
         **{f"S2|{m}": ("G3_S2", "S2") for m in ("M0", "M1", "M1r", "M2")},
         "SA6|M1": ("G3_SA6", "S1"), "SA6|M1r": ("G3_SA6", "S1"),
         "SA8_S1|M2t": ("SA8_M2t", "S1"), "SA8_S3|M2t": ("SA8_M2t", "S3")}
REFRUN = {"M0": "G2", "M2": "G2", "M1": "G2_tol9_M1", "M1r": "G2_tol9_M1r", "M2t": "SA8_M2t"}


def rcs(x, k):  # Harrell RCS, 3 knots, written out explicitly
    c = lambda u: np.clip(u, 0, None) ** 3
    return np.column_stack([x, (c(x - k[0]) - c(x - k[1]) * (k[2] - k[0]) / (k[2] - k[1]) + c(x - k[2]) * (k[1] - k[0]) / (k[2] - k[1])) / (k[2] - k[0]) ** 2])


def ici_indep(p, t, e):
    """Independent RCS calibration: own basis, own Breslow likelihood (no tied event times, asserted in main),
    maximised by scipy BFGS with an analytic gradient; H0(5 y) by an explicit Breslow sum."""
    from scipy.optimize import minimize
    p = np.clip(p, 1e-10, 1 - 1e-10); x = np.log(-np.log(1 - p)); X = rcs(x, np.percentile(x, [10, 50, 90]))
    o = np.argsort(t)[::-1]; Xo, eo = X[o], e[o]           # descending time: risk set of i = rows 0..i
    def nll(b):
        eta = Xo @ b; m = eta.max(); w = np.exp(eta - m); cs = np.cumsum(w); c1 = np.cumsum(w[:, None] * Xo, 0)
        f = -(eta[eo] - m - np.log(cs[eo])).sum(); g = -(Xo[eo] - c1[eo] / cs[eo, None]).sum(0)
        return f, g
    r = minimize(nll, np.zeros(2), jac=True, method="BFGS", options={"gtol": 1e-10, "maxiter": 5000})
    b = r.x; r_i = np.exp(X @ b)
    H0 = sum(1.0 / r_i[t >= ti].sum() for ti in t[e & (t <= H)])
    d = np.abs((1 - np.exp(-H0 * r_i)) - p)
    return d.mean(), np.median(d), np.percentile(d, 90)


def main():
    sys.path.insert(0, str(ROOT / "src")); import a_metrics as AM   # used ONLY as the object under test for M10
    res = json.loads((OUT / "EXTRA" / "extra_metrics.json").read_text())
    clin = pd.read_csv(ROOT / "data" / "GSE7390_clinical.csv", index_col=0)
    clin = clin[clin[["age", "size", "er", "grade"]].notna().all(axis=1)]
    t = clin["t.tdm"].to_numpy(float); e = clin["e.tdm"].to_numpy(int) == 1; e5 = e & (t <= H)
    assert int(e.sum()) == len(np.unique(t[e])), "tied event times"
    ev_t = t[e]; ties = int(len(ev_t) - len(np.unique(ev_t)))
    cache = {}
    def pv(run):
        if run not in cache:
            cache[run] = (pd.read_parquet(OUT / run / "predictions.parquet"), pd.read_parquet(OUT / run / "resamples.parquet"))
        return cache[run]
    diffs = {}; m10 = {}
    def chk(name, a, b):
        if a is None and b is None: return
        diffs[name] = max(diffs.get(name, 0.0), abs(float(a) - float(b)))
    for key, (run, sch) in CELLS.items():
        m = key.split("|")[1]; P, R = pv(run)
        okb = sorted(R[(R.scheme == sch) & (R.model == m) & (R.status != "excluded")].b)[:200]
        W = P[(P.scheme == sch) & (P.model == m) & P.b.isin(okb)].pivot(index="b", columns="sample", values="pred")
        IB = P[(P.scheme == sch) & (P.model == m) & P.b.isin(okb)].pivot(index="b", columns="sample", values="inbag")
        Pr, _ = pv(REFRUN[m]); ref = Pr[(Pr.scheme == "ref") & (Pr.model == m)].set_index("sample").pred
        W = W[clin.index]; IB = IB[clin.index]; ref = ref[clin.index].to_numpy()
        M = W.to_numpy(); I = IB.to_numpy(); c = res["cells"][key]
        dev = np.abs(M - ref[None, :])
        chk("avg_MAPE", c["avg_MAPE"], np.mean([dev[:, i].mean() for i in range(M.shape[1])]))
        q = W.quantile([0.05, 0.95]).to_numpy(); rg = q[1] - q[0]
        for lab, lo, hi in (("<10%", 0, .1), ("10-20%", .1, .2), ("20-30%", .2, .3), (">=30%", .3, 2)):
            sel = [i for i in range(len(ref)) if lo <= ref[i] < hi]
            if sel:
                chk("m3_median", c["m3_by_ref_group"][lab]["median"], np.median(rg[sel])); chk("m3_n", c["m3_by_ref_group"][lab]["n"], len(sel))
        mu = W.mean().to_numpy(); medn = W.median().to_numpy()
        chk("m5_mean_abs_d", c["m5_shift_mean"]["mean_abs_d"], np.abs(ref - mu).mean())
        chk("m5_mean_d_median", c["m5_shift_median"]["mean_d"], (ref - medn).mean())
        for T, tt in ((0.1, "T1"), (0.2, "T2")):
            hi_ref = ref >= T
            chk("m5_dec", c["m5_shift_mean"][f"share_decision_differs_{tt}"], np.mean(hi_ref != (mu >= T)))
            chk("m5_dec_med", c["m5_shift_median"][f"share_decision_differs_{tt}"], np.mean(hi_ref != (medn >= T)))
            flips = np.array([[(M[b, i] >= T) != hi_ref[i] for i in range(M.shape[1])] for b in range(M.shape[0])])
            ci = flips.sum(0) / M.shape[0]
            adj = np.array([abs(r - T) <= 0.025 for r in ref])
            chk("m6_share", c[f"m6_{tt}"]["share_boundary_adjacent"], adj.mean())
            if adj.any(): chk("m6_adj", c[f"m6_{tt}"]["CII_mean_adjacent"], ci[adj].mean())
            chk("m6_other", c[f"m6_{tt}"]["CII_mean_other"], ci[~adj].mean())
            chk("m8_ge1", c[f"m8_{tt}"]["share_flip_ge1"], np.mean(flips.sum(0) >= 1))
            chk("m8_ge5", c[f"m8_{tt}"]["share_flip_ge5pct"], np.mean(flips.sum(0) >= 10))
            chk("m9_max", c[f"m9_{tt}"]["max_over_b"], flips.mean(1).max())
            for gname, g in (("ER-", clin.er.to_numpy() == 0), ("ER+", clin.er.to_numpy() == 1), ("age<50", clin.age.to_numpy() < 50), ("age>=50", clin.age.to_numpy() >= 50)):
                chk("sub_cii", c["subgroups"][gname][f"CII_{tt}_mean"], ci[g].mean())
                if tt == "T1":
                    chk("sub_mape", c["subgroups"][gname]["avg_MAPE"], dev[:, g].mean()); chk("sub_n", c["subgroups"][gname]["n"], g.sum())
                    chk("sub_ev", c["subgroups"][gname]["events_5y"], e5[g].sum())
        ins, oob = [], []
        for i in range(M.shape[1]):
            a, b_ = dev[I[:, i] >= 1, i], dev[I[:, i] == 0, i]
            if len(a) and len(b_): ins.append(a.mean()); oob.append(b_.mean())
        chk("inbag", c["inbag_split"]["avg_MAPE_inbag"], np.mean(ins)); chk("oob", c["inbag_split"]["avg_MAPE_oob"], np.mean(oob))
        # metric 10: lifelines vs calib_rcs, reference + first 20 resamples
        worst = 0.0
        for k, p in [("ref", ref)] + [(b, M[j]) for j, b in enumerate(W.index[:20])]:
            li = ici_indep(p, t, e); am = AM.calib_rcs(t, e, p, H, fitter=AM.cox_fit_safe)
            worst = max(worst, *(abs(x - y) for x, y in zip(li, (am["ICI"], am["E50"], am["E90"]))))
            if k == "ref":
                chk("m10_ref_ICI", c["m10_reference"]["ICI"], li[0])
        m10[key] = worst
        print(key, "ok", flush=True)
    outj = {"max_abs_diff_by_quantity": diffs, "overall_max": max(diffs.values()),
            "m10_indep_vs_calib_rcs_max_abs_diff": m10, "m10_overall": max(m10.values()), "tied_event_times": ties}
    (OUT / "EXTRA" / "extra_verification.json").write_text(json.dumps(outj, indent=1))
    print(json.dumps(outj, indent=1))


if __name__ == "__main__":
    main()
