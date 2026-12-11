"""G3 metrics: S2 cells, SA6 vs primary S1, and the A10 tests (docs/02b_protocol_A.md §7, §8, §10; A7, A9, A10).
Reads stored predictions only (refits nothing). Per-cell metrics use exactly the G2 definitions in
src/a_g2_metrics.py (metrics 1, 4, 7, 12, 13; batch-means MCSE). The `--selfcheck` flag recomputes the G2 cells
with this code and requires them to equal out/A/G2/g2_metrics.json.
Arms (run name, scheme): S1, S3 from G2 (M0/M2) and G2_tol9_* (M1/M1r, A8); S2 from G3_S2; SA6 from G3_SA6
(M1, M1r; M0/M2 have no inner CV, so their SA6 cell is the primary S1 cell, A9 item 3).
Usage: python3 -m src.a_g3_metrics [--selfcheck] [--no-sa6]. Written 7 Oct 2026 (session 16), before any S2/SA6 metric.
"""
import sys, json, argparse, itertools
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
sys.path.insert(0, str(Path(__file__).resolve().parent))
import a_core as A
import a_metrics as AM
from a_g2_metrics import batch_mcse, jacc, T1, T2, MODELS, COL, INK, INK2, GRID, LABEL, _style

OUT = A.ROOT / "out" / "A"
SRC = {  # arm -> {model: (run, scheme)}
    "S1": {"M0": ("G2", "S1"), "M2": ("G2", "S1"), "M1": ("G2_tol9_M1", "S1"), "M1r": ("G2_tol9_M1r", "S1")},
    "S3": {"M0": ("G2", "S3"), "M2": ("G2", "S3"), "M1": ("G2_tol9_M1", "S3"), "M1r": ("G2_tol9_M1r", "S3")},
    "S2": {m: ("G3_S2", "S2") for m in MODELS},
    "SA6": {"M1": ("G3_SA6", "S1"), "M1r": ("G3_SA6", "S1")},
}
B = 200
_cache = {}


def load_run(run):
    if run not in _cache:
        d = OUT / run
        P = pd.read_parquet(d / "predictions.parquet"); R = pd.read_parquet(d / "resamples.parquet")
        S = pd.read_parquet(d / "selected_probes.parquet") if (d / "selected_probes.parquet").exists() else None
        _cache[run] = (P, R, S)
    return _cache[run]


def load_cell(run, scheme, m, samples):
    P, R, S = load_run(run)
    st = R[(R.scheme == scheme) & (R.model == m)].sort_values("b")
    good = st[st.status != "excluded"].b.to_numpy()[:B]
    assert len(good) == B, (run, scheme, m, len(good))
    sub = P[(P.scheme == scheme) & (P.model == m) & (P.b.isin(good))].sort_values(["b", "patient"])
    n = len(samples)
    M = sub.pred.to_numpy().reshape(B, n); I = sub.inbag.to_numpy().reshape(B, n)
    assert (sub["sample"].to_numpy().reshape(B, n) == samples).all()
    assert np.isfinite(M).all() and M.min() >= 0 and M.max() <= 1, "prediction outside [0, 1] (A9 item 6 check)"
    sel = None
    if S is not None and m in ("M1", "M1r"):
        Sx = S[(S.scheme == scheme) & (S.model == m)]
        sel = {b: Sx[Sx.b == b].probe_idx.to_numpy() for b in good}
    ref = P[(P.scheme == "ref") & (P.model == m)].sort_values("patient")
    return M, I, good, st[st.b.isin(good)], sel, ref.pred.to_numpy(), st


def cell_metrics(M, I, p, t, e, tau, G, st_all, rs=None, sel=None, good=None):
    """Exactly the G2 cell metrics (src/a_g2_metrics.py, lines for one scheme x model)."""
    absdev = np.abs(M - p); mape_i = absdev.mean(0); d_b = absdev.mean(1)
    c = {"B_used": B, "excluded": int((st_all.status == "excluded").sum()), "refit": int((st_all.status == "ok_refit").sum()),
         "avg_MAPE": float(mape_i.mean()), "max_MAPE": float(mape_i.max()), "median_MAPE": float(np.median(mape_i)),
         "MCSE_avg_MAPE": batch_mcse(d_b)}
    c["MCSE_over_estimate"] = c["MCSE_avg_MAPE"] / c["avg_MAPE"] if c["avg_MAPE"] > 0 else None
    lo, hi = np.percentile(M, [2.5, 97.5], axis=0)
    c["median_stability_interval_width"] = float(np.median(hi - lo))
    for T, tag in ((T1, "T1"), (T2, "T2")):
        cii = ((M >= T) != (p >= T)).mean(0)
        c[f"CII_{tag}_mean"] = float(cii.mean())
        c[f"share_CII_ge_0.2_{tag}"] = float((cii >= 0.2).mean())
        c[f"share_CII_gt_0_{tag}"] = float((cii > 0).mean())
    ca = np.array([AM.uno_c(t, e, M[k], tau, G) for k in range(B)])
    cb = []
    for k in range(B):
        oob = I[k] == 0
        try:
            cb.append(AM.uno_c(t[oob], e[oob], M[k][oob], tau, G))
        except ZeroDivisionError:
            cb.append(np.nan)
    cb = np.array(cb, float)
    c["unoC_original_median"] = float(np.median(ca)); c["unoC_original_p2.5_97.5"] = [float(x) for x in np.percentile(ca, [2.5, 97.5])]
    c["unoC_oob_median"] = float(np.nanmedian(cb)); c["unoC_oob_p2.5_97.5"] = [float(x) for x in np.nanpercentile(cb, [2.5, 97.5])]
    c["unoC_oob_nan"] = int(np.isnan(cb).sum())
    c["_mape_i"] = mape_i; c["_d_b"] = d_b
    if rs is not None and sel is not None:
        c["n_selected_median"] = float(rs.n_selected.median()); c["n_selected_p2.5_97.5"] = [float(x) for x in np.percentile(rs.n_selected, [2.5, 97.5])]
        c["n_selected_zero"] = int((rs.n_selected == 0).sum())
        c["alpha_index_at_grid_edge"] = int(((rs.alpha_index == 0) | (rs.alpha_index == rs.n_alphas - 1)).sum())
        rng = np.random.default_rng(20261006)
        pairs = set()
        while len(pairs) < 2000:
            i, j = sorted(rng.choice(B, 2, replace=False)); pairs.add((i, j))
        pairs = sorted(pairs)
        J = np.array([jacc(sel[good[i]], sel[good[j]]) for i, j in pairs])
        D = np.array([np.abs(M[i] - M[j]).mean() for i, j in pairs])
        c["jaccard_median"] = float(np.median(J)); c["jaccard_IQR"] = [float(x) for x in np.percentile(J, [25, 75])]
        c["pair_disagreement_median"] = float(np.median(D)); c["spearman_J_vs_D"] = float(spearmanr(J, D).correlation)
        c["_ns"] = rs.sort_values("b").n_selected.to_numpy()
    return c


def paired(a, b):
    """Paired difference of per-resample d_b (arm a minus arm b) with its batch-means MCSE."""
    d = a["_d_b"] - b["_d_b"]
    return {"diff": float(d.mean()), "mcse": batch_mcse(d), "rel_change": float(d.mean() / b["avg_MAPE"])}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--selfcheck", action="store_true", help="recompute G2 cells and compare with out/A/G2/g2_metrics.json")
    ap.add_argument("--no-sa6", action="store_true", help="S2 only (SA6 fits not yet complete)")
    a = ap.parse_args()
    Xc, _, t, e, _ = A.load_data("tdm")
    samples = np.array(Xc.index); tau = A.HORIZON; G = AM.km_censoring(t, e)
    arms = ["S1", "S3"] if a.selfcheck else (["S1", "S3", "S2"] + ([] if a.no_sa6 else ["SA6"]))
    cells, mats, pref, inbag = {}, {}, {}, {}
    for arm in arms:
        for m, (run, scheme) in SRC[arm].items():
            M, I, good, rs, sel, p, st_all = load_cell(run, scheme, m, samples)
            if m in pref:   # every arm is scored against the PRIMARY reference (loaded first, from S1's runs);
                # a run's own reference fit must agree with it (G3_SA6's was fitted in the cloud: cross-platform ~1e-16)
                assert np.abs(pref[m] - p).max() < 1e-12, f"reference differs for {m} in {run}"
            else:
                pref[m] = p
            inbag[arm, m] = I
            c = cell_metrics(M, I, p, t, e, tau, G, st_all, rs=rs if m in ("M1", "M1r") else None, sel=sel, good=good)
            cells[f"{arm}|{m}"] = c; mats[arm, m] = M
    # paired resamples: same b -> same in-bag pattern within an arm; SA6 and S1 share resamples exactly
    for arm in arms:
        ms = list(SRC[arm])
        for m in ms[1:]:
            assert np.array_equal(inbag[arm, ms[0]], inbag[arm, m]), (arm, m)
    if "SA6" in arms:
        assert np.array_equal(inbag["SA6", "M1"], inbag["S1", "M1"]), "SA6 resamples differ from S1"
    clean = lambda c: {k: v for k, v in c.items() if not k.startswith("_")}
    if a.selfcheck:
        g2 = json.loads((OUT / "G2" / "g2_metrics.json").read_text())["cells"]
        worst = 0.0; mism = []
        for k, c in cells.items():
            for kk, vv in clean(c).items():
                ref = g2[k][kk]
                diff = float(np.max(np.abs(np.subtract(vv, ref)))) if vv is not None else 0.0
                worst = max(worst, diff)
                if diff > 1e-12: mism.append((k, kk, vv, ref))
        print(json.dumps({"selfcheck_cells": len(cells), "max_abs_diff_vs_g2": worst, "mismatches": mism[:10]}, default=str))
        return
    out = {"amendments": ["A7", "A8", "A9", "A10"], "B": B, "cells": {k: clean(c) for k, c in cells.items()}}
    # MCSE rule (A7 item 8) for the new cells
    trig = []
    for arm in [x for x in arms if x in ("S2", "SA6")]:
        for m in SRC[arm]:
            r = cells[f"{arm}|{m}"]["MCSE_over_estimate"]
            if r is not None and r > 0.05: trig.append({"arm": arm, "rule": "MCSE>5%", "model": m, "ratio": r})
        for m1, m2 in itertools.combinations(list(SRC[arm]), 2):
            pr = paired(cells[f"{arm}|{m1}"], cells[f"{arm}|{m2}"])
            if abs(pr["diff"]) < 2 * pr["mcse"]: trig.append({"arm": arm, "rule": "ranking within 2 paired MCSE", "models": [m1, m2], **pr})
    out["mcse_rule_triggers"] = trig
    # S2: ranking, ratio, Q3 band (as G2)
    r = {arm: cells[f"{arm}|M1"]["avg_MAPE"] / cells[f"{arm}|M0"]["avg_MAPE"] for arm in ("S1", "S2", "S3")}
    out["S2"] = {"ranking_M0_M1_M2": sorted(["M0", "M1", "M2"], key=lambda m: cells[f"S2|{m}"]["avg_MAPE"]),
                 "ratio_M1_M0": r}
    # A10 test 2
    f = (np.log(r["S2"]) - np.log(r["S3"])) / (np.log(r["S1"]) - np.log(r["S3"]))
    out["A10_test2"] = {"f": float(f), "reading": "mostly a with-replacement effect" if f >= 0.5 else "mostly a sample-size effect",
                        "paired_S2_minus_S3": {m: paired(cells[f"S2|{m}"], cells[f"S3|{m}"]) for m in MODELS},
                        "paired_S1_minus_S2": {m: paired(cells[f"S1|{m}"], cells[f"S2|{m}"]) for m in MODELS},
                        "caveat": "S2 resamples hold ~92 distinct patients vs 124 in S3 (A10)"}
    # A10 test 1
    if "SA6" in arms:
        t1 = {}
        for m in ("M1", "M1r"):
            pr = paired(cells[f"SA6|{m}"], cells[f"S1|{m}"])
            a_ok = (pr["rel_change"] < -0.25) and (abs(pr["diff"]) > 2 * pr["mcse"])
            b_ok = cells[f"SA6|{m}"]["n_selected_median"] < cells[f"S1|{m}"]["n_selected_median"]
            t1[m] = {**pr, "a_met": bool(a_ok), "b_met": bool(b_ok),
                     "n_selected_median_SA6": cells[f"SA6|{m}"]["n_selected_median"], "n_selected_median_S1": cells[f"S1|{m}"]["n_selected_median"],
                     "null_fits_SA6": cells[f"SA6|{m}"]["n_selected_zero"], "null_fits_S1": cells[f"S1|{m}"]["n_selected_zero"],
                     "verdict": "supported" if (a_ok and b_ok) else ("mixed" if a_ok else "not supported")}
        out["A10_test1"] = t1
    od = OUT / "G3"; (od / "fig").mkdir(parents=True, exist_ok=True)
    (od / "g3_metrics.json").write_text(json.dumps(out, indent=1, default=lambda o: None))
    figures(cells, mats, pref, arms, od / "fig")
    summary(out, arms, od)
    print((od / "g3_summary.md").read_text())


def figures(cells, mats, pref, arms, fd):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 9, "text.color": INK, "axes.labelcolor": INK, "axes.titlesize": 9.5})
    # G3-F1: S2 instability plots (metric 2)
    hi = max(max(mats["S2", m].max() for m in MODELS), max(p.max() for p in pref.values())); lim = min(1.0, np.ceil(hi * 10) / 10)
    fig, axs = plt.subplots(1, 4, figsize=(13, 3.6), sharex=True, sharey=True)
    for ax, m in zip(axs, MODELS):
        M = mats["S2", m]; p = pref[m]
        ax.scatter(np.tile(p, M.shape[0]), M.ravel(), s=1.5, color=COL[m], alpha=0.06, lw=0, rasterized=True)
        o = np.argsort(p); lo, up = np.percentile(M, [2.5, 97.5], axis=0)
        ax.plot(p[o], lo[o], color=INK, lw=0.8); ax.plot(p[o], up[o], color=INK, lw=0.8)
        ax.plot([0, lim], [0, lim], color=INK2, lw=0.8, ls="--")
        for T in (T1, T2):
            ax.axhline(T, color=INK2, lw=0.5, ls=":"); ax.axvline(T, color=INK2, lw=0.5, ls=":")
        ax.set_xlim(0, lim); ax.set_ylim(0, lim); _style(ax)
        ax.set_title(f"{LABEL[m]}\nS2 bootstrap(m = 124) · avg MAPE {cells['S2|' + m]['avg_MAPE']:.3f}")
        ax.set_xlabel("5-y risk, reference model")
    axs[0].set_ylabel("5-y risk, resample models")
    fig.suptitle("G3 · metric 2 under S2 (B = 200; lines = per-patient 2.5th/97.5th percentiles)", fontsize=10)
    fig.tight_layout(); fig.savefig(fd / "G3_F1_S2_instability_plots.png", dpi=150); plt.close(fig)
    # G3-F2: average MAPE (± 2 MCSE) by arm and model; genes selected by arm
    fig, axs = plt.subplots(1, 2, figsize=(12, 3.9))
    order = [x for x in ("S1", "SA6", "S2", "S3") if x in arms]
    for j, m in enumerate(MODELS):
        for i, arm in enumerate(order):
            k = f"{arm}|{m}"
            if k not in cells: continue
            x = j * (len(order) + 1) + i
            axs[0].errorbar(x, cells[k]["avg_MAPE"], yerr=2 * cells[k]["MCSE_avg_MAPE"], fmt="o", color=COL[m], ms=6, capsize=3)
            axs[0].annotate(arm, (x, cells[k]["avg_MAPE"]), textcoords="offset points", xytext=(0, 7), ha="center", fontsize=7, color=INK2)
    axs[0].set_xticks([j * (len(order) + 1) + (len(order) - 1) / 2 for j in range(4)]); axs[0].set_xticklabels(MODELS)
    axs[0].set_ylim(bottom=0); axs[0].set_title("Average MAPE (± 2 MCSE) by arm"); _style(axs[0])
    data, pos, cols, ticks = [], [], [], []
    for j, m in enumerate(("M1", "M1r")):
        for i, arm in enumerate(order):
            k = f"{arm}|{m}"
            if k not in cells: continue
            x = j * (len(order) + 1) + i; pos.append(x); data.append(cells[k]["_ns"]); cols.append(COL[m]); ticks.append(f"{m}\n{arm}")
    bp = axs[1].boxplot(data, positions=pos, widths=0.7, patch_artist=True, showfliers=True, medianprops={"color": INK},
                        flierprops={"markersize": 2, "markeredgecolor": INK2})
    for patch, cl in zip(bp["boxes"], cols):
        patch.set_facecolor(cl); patch.set_alpha(0.8); patch.set_edgecolor("white")
    axs[1].set_xticks(pos); axs[1].set_xticklabels(ticks, fontsize=7); axs[1].set_title("Genes selected per resample model (metric 12)"); _style(axs[1])
    fig.suptitle("G3 · S1 (Riley) vs SA6 (duplicate-aware inner CV) vs S2 bootstrap(124) vs S3 subsample(124)", fontsize=10)
    fig.tight_layout(); fig.savefig(fd / "G3_F2_arms_MAPE_genes.png", dpi=150); plt.close(fig)


def summary(o, arms, od):
    L = ["# G3 summary (generated by src/a_g3_metrics.py from stored predictions)", ""]
    L.append("| Arm | Model | B | excl. | avg MAPE | MCSE | max MAPE | ≥0.2 @T1 | ≥0.2 @T2 | Uno Cτ orig | Uno Cτ OOB | genes (median) | null fits | Jaccard median | ρ(J, D) |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for k, c in o["cells"].items():
        s, m = k.split("|")
        g = lambda x, f="{:.3f}": (f.format(c[x]) if c.get(x) is not None else "—")
        L.append(f"| {s} | {m} | {c['B_used']} | {c['excluded']} | {g('avg_MAPE','{:.4f}')} | {g('MCSE_avg_MAPE','{:.4f}')} | {g('max_MAPE')} | {g('share_CII_ge_0.2_T1','{:.1%}')} | {g('share_CII_ge_0.2_T2','{:.1%}')} | {g('unoC_original_median')} | {g('unoC_oob_median')} | {g('n_selected_median','{:.0f}')} | {g('n_selected_zero','{:.0f}')} | {g('jaccard_median')} | {g('spearman_J_vs_D','{:.2f}')} |")
    L += ["", "## MCSE rule (A7 item 8), new cells", "", ("No trigger." if not o["mcse_rule_triggers"] else "```\n" + json.dumps(o["mcse_rule_triggers"], indent=1) + "\n```"), ""]
    L += ["## S2", "", "```", json.dumps(o["S2"], indent=1), "```", ""]
    L += ["## A10 test 2 (S2 between S3 and S1)", "", "```", json.dumps(o["A10_test2"], indent=1), "```", ""]
    if "A10_test1" in o:
        L += ["## A10 test 1 (SA6 vs primary S1)", "", "```", json.dumps(o["A10_test1"], indent=1), "```"]
    (od / "g3_summary.md").write_text("\n".join(L))


if __name__ == "__main__":
    main()
