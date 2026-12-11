"""Extra secondary metrics from stored predictions (docs/02b_protocol_A.md §7; A4 for metric 10). Refits nothing.
Written 13 Oct 2026 (session 25) BEFORE any of these metrics was computed. Every convention below is fixed here.

Cells (B = 200 each, the first 200 non-excluded resamples, as in G2/G3):
  primary  : S1, S2, S3 x M0, M1, M1r, M2 (sources as in src/a_g3_metrics.SRC; M1/M1r at tol 1e-9, A8)
  supplementary (descriptive only, not pre-specified for these metrics):
             SA6|M1, SA6|M1r (G3_SA6, S1 resamples, duplicate-aware inner CV)
             SA8|M2t under S1 and S3 (SA8_M2t; its own reference fit, A15)
  Every cell is scored against its model's PRIMARY full-data reference (k = 0), as in G2/G3; M2t against the
  M2t reference stored in SA8_M2t. A run's own reference must equal the primary one to 1e-12 (asserted).

Conventions (T1 = 0.10, T2 = 0.20; "above T" means risk >= T, as in G2):
  M3  5-95th percentile range: per patient P95 - P5 of p_i^b over b (numpy linear interpolation). Grouped by the
      model's reference risk p_i: [0, .10), [.10, .20), [.20, .30), [.30, 1]. Per group: n, mean, median, max.
  M5  point-estimate shift d_i = p_i - mean_b p_i^b (sign: reference minus resample mean); also with the median.
      Reported: mean d, mean |d|, median |d|, max |d|; share of patients whose decision at T differs between
      p_i and the resample mean (and the resample median), at T1 and T2.
  M6  boundary-adjacent: |p_i - T| <= 0.025 (reference risk; inclusive). Share of patients; metric 4 (mean CII,
      share CII >= 0.2) separately for boundary-adjacent and other patients. Empty group -> null.
  M8  ambiguity analogue: share of patients whose class at T flips in >= 1 resample (CII > 0) and in >= 5% of
      resamples (CII >= 0.05, i.e. >= 10 of 200).
  M9  discrepancy analogue: max over b of the share of patients classified differently from the reference.
      Also (extra) the median and 95th percentile over b.
  M10 calibration instability (A4): src/a_metrics.calib_rcs (3-knot RCS of cll(P), Cox on TDM full follow-up,
      t0 = 5 y) per resample model on the 196 original patients and for the reference (apparent). Per cell: median
      and 2.5/97.5th percentiles over b of ICI, E50, E90; the reference's ICI/E50/E90; failures (exception or
      non-finite output) counted and excluded from the summaries, never refitted. Overlay figure per arm: curves
      on a grid of 100 points spanning the 1st-99th percentiles of the reference P (Austin p. 2721).
      D46 (post-run fix, 13 Oct): the first run used a_metrics.cox_fit, plain Newton without step control, which
      diverged on up to 182/200 resample models. It now uses a_metrics.cox_fit_safe (same MLE, step-halving).
      Nothing else in this script changed.
  Subgroups (§7, descriptive): ER- (er = 0) vs ER+; age < 50 vs >= 50. Per subgroup: n, 5-y events, average
      MAPE (mean over the subgroup's patients of MAPE_i), its batch-means MCSE (10 batches, per-resample
      subgroup mean |dev|), mean CII and share CII >= 0.2 at T1 and T2.
  In-bag vs out-of-bag (§7 "secondary"): per patient, mean |p_i^b - p_i| over resamples with inbag >= 1 and over
      those with inbag = 0; averaged over patients that have both (count of patients lacking either is reported).
      Also (extra, descriptive) the pooled mean |dev| over (i, b) pairs by in-bag count 0, 1, 2, >= 3.
  Selfcheck: avg MAPE and CII_T1_mean recomputed here must equal out/A/G3/g3_metrics.json (primary + SA6 cells)
      and out/A/SA8/sa8_metrics.json (S1|M2t, S3|M2t), to 1e-12.
Usage: python3 -m src.a_extra_metrics   -> out/A/EXTRA/extra_metrics.json, extra_summary.md, fig/*.png
"""
import sys, json
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import a_core as A
import a_metrics as AM
from a_g2_metrics import batch_mcse, T1, T2, MODELS, COL, INK, INK2, GRID, LABEL, _style
from a_g3_metrics import SRC, load_cell, B

OUT = A.ROOT / "out" / "A"
OD = OUT / "EXTRA"
ARMS = {"S1": SRC["S1"], "S2": SRC["S2"], "S3": SRC["S3"], "SA6": SRC["SA6"],
        "SA8_S1": {"M2t": ("SA8_M2t", "S1")}, "SA8_S3": {"M2t": ("SA8_M2t", "S3")}}
PRIMARY = ("S1", "S2", "S3")
RGROUPS = [(0.0, 0.10, "<10%"), (0.10, 0.20, "10-20%"), (0.20, 0.30, "20-30%"), (0.30, 1.0 + 1e-12, ">=30%")]
BAND = 0.025


def f(x):
    return None if x is None or (isinstance(x, float) and not np.isfinite(x)) else float(x)


def cii(M, p, T):
    return ((M >= T) != (p >= T)).mean(0)


def extra_cell(M, I, p, t, e, e5, sub, grid):
    n = M.shape[1]; c = {}
    absdev = np.abs(M - p)
    c["avg_MAPE"] = float(absdev.mean()); c["CII_T1_mean"] = float(cii(M, p, T1).mean())
    # metric 3
    rng = np.percentile(M, 95, axis=0) - np.percentile(M, 5, axis=0)
    c["m3_range_all"] = {"mean": float(rng.mean()), "median": float(np.median(rng)), "max": float(rng.max())}
    c["m3_by_ref_group"] = {}
    for lo, hi, lab in RGROUPS:
        g = (p >= lo) & (p < hi)
        c["m3_by_ref_group"][lab] = ({"n": int(g.sum()), "mean": float(rng[g].mean()), "median": float(np.median(rng[g])),
                                      "max": float(rng[g].max())} if g.any() else {"n": 0, "mean": None, "median": None, "max": None})
    # metric 5
    mu = M.mean(0); md = np.median(M, axis=0)
    for tag, cen in (("mean", mu), ("median", md)):
        d = p - cen
        c[f"m5_shift_{tag}"] = {"mean_d": float(d.mean()), "mean_abs_d": float(np.abs(d).mean()),
                                "median_abs_d": float(np.median(np.abs(d))), "max_abs_d": float(np.abs(d).max())}
        for T, tt in ((T1, "T1"), (T2, "T2")):
            c[f"m5_shift_{tag}"][f"share_decision_differs_{tt}"] = float(((p >= T) != (cen >= T)).mean())
    for T, tt in ((T1, "T1"), (T2, "T2")):
        ci = cii(M, p, T)
        # metric 6
        adj = np.abs(p - T) <= BAND
        c[f"m6_{tt}"] = {"share_boundary_adjacent": float(adj.mean()), "n_adjacent": int(adj.sum())}
        for lab, g in (("adjacent", adj), ("other", ~adj)):
            c[f"m6_{tt}"][f"CII_mean_{lab}"] = f(ci[g].mean()) if g.any() else None
            c[f"m6_{tt}"][f"share_CII_ge_0.2_{lab}"] = f((ci[g] >= 0.2).mean()) if g.any() else None
        # metric 8
        c[f"m8_{tt}"] = {"share_flip_ge1": float((ci > 0).mean()), "share_flip_ge5pct": float((ci >= 0.05).mean())}
        # metric 9
        sb = ((M >= T) != (p >= T)).mean(1)
        c[f"m9_{tt}"] = {"max_over_b": float(sb.max()), "median_over_b": float(np.median(sb)),
                         "p95_over_b": float(np.percentile(sb, 95))}
    # metric 10
    ref = AM.calib_rcs(t, e, p, A.HORIZON, grid=grid, fitter=AM.cox_fit_safe)
    c["m10_reference"] = {k: float(ref[k]) for k in ("ICI", "E50", "E90")}
    vals, curves, fails = [], [], 0
    for k in range(M.shape[0]):
        try:
            r = AM.calib_rcs(t, e, M[k], A.HORIZON, grid=grid, fitter=AM.cox_fit_safe)
            v = [r["ICI"], r["E50"], r["E90"]]
            if not (np.all(np.isfinite(v)) and np.all(np.isfinite(r["curve"]))):
                raise FloatingPointError
            vals.append(v); curves.append(r["curve"])
        except Exception:
            fails += 1
    vals = np.array(vals)
    c["m10_failures"] = fails
    for j, nm in enumerate(("ICI", "E50", "E90")):
        c[f"m10_{nm}"] = {"median": float(np.median(vals[:, j])), "p2.5": float(np.percentile(vals[:, j], 2.5)),
                          "p97.5": float(np.percentile(vals[:, j], 97.5)), "mean": float(vals[:, j].mean())}
    c["_curves"] = np.array(curves); c["_ref_curve"] = ref["curve"]
    # subgroups
    c["subgroups"] = {}
    ci1, ci2 = cii(M, p, T1), cii(M, p, T2)
    for lab, g in sub.items():
        c["subgroups"][lab] = {"n": int(g.sum()), "events_5y": int(e5[g].sum()),
                               "avg_MAPE": float(absdev[:, g].mean()), "MCSE_avg_MAPE": batch_mcse(absdev[:, g].mean(1)),
                               "CII_T1_mean": float(ci1[g].mean()), "share_CII_ge_0.2_T1": float((ci1[g] >= 0.2).mean()),
                               "CII_T2_mean": float(ci2[g].mean()), "share_CII_ge_0.2_T2": float((ci2[g] >= 0.2).mean())}
    # in-bag vs out-of-bag
    inn, out_ = I >= 1, I == 0
    ni, no = inn.sum(0), out_.sum(0)
    both = (ni > 0) & (no > 0)
    mi = (absdev * inn).sum(0)[both] / ni[both]; mo = (absdev * out_).sum(0)[both] / no[both]
    c["inbag_split"] = {"avg_MAPE_inbag": float(mi.mean()), "avg_MAPE_oob": float(mo.mean()),
                        "ratio_in_over_oob": float(mi.mean() / mo.mean()), "n_patients_used": int(both.sum()),
                        "n_patients_lacking_in_or_oob": int((~both).sum()),
                        "mean_share_inbag": float(inn.mean())}
    c["inbag_split"]["pooled_by_count"] = {}
    for lab, g in (("0", I == 0), ("1", I == 1), ("2", I == 2), (">=3", I >= 3)):
        c["inbag_split"]["pooled_by_count"][lab] = {"pairs": int(g.sum()), "mean_abs_dev": f(absdev[g].mean()) if g.any() else None}
    return c


def figure(arm, cells, grid, pref, fd):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    ms = [m for m in cells]
    fig, axs = plt.subplots(1, len(ms), figsize=(3.3 * len(ms), 3.4), squeeze=False)
    for ax, m in zip(axs[0], ms):
        c = cells[m]; g = grid[m]; col = COL.get(m, "#7a5af5")
        for cu in c["_curves"]:
            ax.plot(g, cu, color=col, alpha=0.06, lw=0.8)
        ax.plot(g, c["_ref_curve"], color=INK, lw=1.6, label="reference model")
        ax.plot([0, g.max()], [0, g.max()], color=INK2, ls="--", lw=0.9, label="ideal")
        ax.plot(pref[m], np.full_like(pref[m], -0.015), "|", color=INK2, ms=4, alpha=0.5)
        ax.set_xlim(0, g.max() * 1.02); ax.set_ylim(-0.03, max(0.6, g.max() * 1.2))
        ax.set_title(f"{LABEL.get(m, 'M2t RSF, tuned')}\nmedian ICI {c['m10_ICI']['median']:.3f} (ref {c['m10_reference']['ICI']:.3f})", fontsize=8.5)
        ax.set_xlabel("predicted 5-y risk"); _style(ax)
    axs[0][0].set_ylabel("smoothed observed 5-y risk (RCS)"); axs[0][0].legend(fontsize=7, frameon=False, loc="upper left")
    fig.suptitle(f"Metric 10 · calibration instability, arm {arm} (B = {B} resample models; rug = reference risks)", fontsize=10)
    fig.tight_layout(); fig.savefig(fd / f"m10_calibration_{arm}.png", dpi=150); plt.close(fig)


def summary(res):
    L = ["# Extra metrics summary (generated by src/a_extra_metrics.py from stored predictions)", "",
         f"B = {B} per cell. Conventions in the script docstring. Supplementary arms (SA6, SA8_*) are descriptive only.", ""]
    L += ["## Metrics 8, 9 (T1 / T2) and 6", "", "| cell | flip ≥1 T1 | flip ≥5% T1 | flip ≥1 T2 | flip ≥5% T2 | M9 max T1 | M9 max T2 | adj share T1 | CII adj/other T1 | adj share T2 | CII adj/other T2 |",
          "|---|---|---|---|---|---|---|---|---|---|---|"]
    fm = lambda v: "–" if v is None else f"{v:.3f}"
    for k, c in res["cells"].items():
        L.append(f"| {k} | {c['m8_T1']['share_flip_ge1']:.3f} | {c['m8_T1']['share_flip_ge5pct']:.3f} | {c['m8_T2']['share_flip_ge1']:.3f} | "
                 f"{c['m8_T2']['share_flip_ge5pct']:.3f} | {c['m9_T1']['max_over_b']:.3f} | {c['m9_T2']['max_over_b']:.3f} | "
                 f"{c['m6_T1']['share_boundary_adjacent']:.3f} | {fm(c['m6_T1']['CII_mean_adjacent'])}/{fm(c['m6_T1']['CII_mean_other'])} | "
                 f"{c['m6_T2']['share_boundary_adjacent']:.3f} | {fm(c['m6_T2']['CII_mean_adjacent'])}/{fm(c['m6_T2']['CII_mean_other'])} |")
    L += ["", "## Metric 3 (median P95−P5 range by reference-risk group; n in brackets)", "", "| cell | " + " | ".join(g[2] for g in RGROUPS) + " | all |", "|---" * 6 + "|"]
    for k, c in res["cells"].items():
        L.append(f"| {k} | " + " | ".join(f"{fm(c['m3_by_ref_group'][g[2]]['median'])} ({c['m3_by_ref_group'][g[2]]['n']})" for g in RGROUPS)
                 + f" | {c['m3_range_all']['median']:.3f} |")
    L += ["", "## Metric 5 (shift = reference − resample mean)", "", "| cell | mean d | mean abs d | max abs d | decision differs T1 | T2 |", "|---|---|---|---|---|---|"]
    for k, c in res["cells"].items():
        s = c["m5_shift_mean"]
        L.append(f"| {k} | {s['mean_d']:+.4f} | {s['mean_abs_d']:.4f} | {s['max_abs_d']:.3f} | {s['share_decision_differs_T1']:.3f} | {s['share_decision_differs_T2']:.3f} |")
    L += ["", "## Metric 10 (RCS ICI / E50 / E90; median [2.5, 97.5] over b; reference apparent)", "", "| cell | ICI | E50 | E90 | ref ICI | ref E90 | failures |", "|---|---|---|---|---|---|---|"]
    for k, c in res["cells"].items():
        q = lambda nm: f"{c[f'm10_{nm}']['median']:.3f} [{c[f'm10_{nm}']['p2.5']:.3f}, {c[f'm10_{nm}']['p97.5']:.3f}]"
        L.append(f"| {k} | {q('ICI')} | {q('E50')} | {q('E90')} | {c['m10_reference']['ICI']:.3f} | {c['m10_reference']['E90']:.3f} | {c['m10_failures']} |")
    L += ["", "## Subgroups (avg MAPE ± MCSE; mean CII T1)", "", "| cell | ER− | ER+ | age <50 | age ≥50 |", "|---|---|---|---|---|"]
    for k, c in res["cells"].items():
        sg = c["subgroups"]
        L.append(f"| {k} | " + " | ".join(f"{sg[g]['avg_MAPE']:.4f} ± {sg[g]['MCSE_avg_MAPE']:.4f}; {sg[g]['CII_T1_mean']:.3f}" for g in ("ER-", "ER+", "age<50", "age>=50")) + " |")
    L += ["", "## In-bag vs out-of-bag (metric 1 split)", "", "| cell | in-bag | OOB | ratio | share in-bag | by count 0 / 1 / 2 / ≥3 |", "|---|---|---|---|---|---|"]
    for k, c in res["cells"].items():
        s = c["inbag_split"]; pc = s["pooled_by_count"]
        L.append(f"| {k} | {s['avg_MAPE_inbag']:.4f} | {s['avg_MAPE_oob']:.4f} | {s['ratio_in_over_oob']:.3f} | {s['mean_share_inbag']:.3f} | "
                 + " / ".join(fm(pc[g]["mean_abs_dev"]) for g in ("0", "1", "2", ">=3")) + " |")
    L += ["", f"Selfcheck: {res['selfcheck']}"]
    (OD / "extra_summary.md").write_text("\n".join(L) + "\n")


def main():
    OD.mkdir(exist_ok=True); fd = OD / "fig"; fd.mkdir(exist_ok=True)
    Xc, _, t, e, e5 = A.load_data("tdm")
    samples = np.array(Xc.index)
    er = Xc["er"].to_numpy() == 1; young = Xc["age"].to_numpy() < 50
    sub = {"ER-": ~er, "ER+": er, "age<50": young, "age>=50": ~young}
    res = {"B": B, "n": len(samples), "thresholds": [T1, T2], "band": BAND, "cells": {}}
    pref, grid, figcells = {}, {}, {}
    for arm, spec in ARMS.items():
        figcells[arm] = {}
        for m, (run, scheme) in spec.items():
            M, I, good, rs, sel, p, st_all = load_cell(run, scheme, m, samples)
            if m in pref:
                assert np.abs(pref[m] - p).max() < 1e-12, f"reference differs for {m} in {run}"
            else:
                pref[m] = p
                lo, hi = np.percentile(p, [1, 99]); grid[m] = np.linspace(lo, hi, 100)
            c = extra_cell(M, I, pref[m], t, e, e5, sub, grid[m])
            c["source"] = [run, scheme]; c["supplementary"] = arm not in PRIMARY
            res["cells"][f"{arm}|{m}"] = c; figcells[arm][m] = c
            print(arm, m, "done", flush=True)
        figure(arm, figcells[arm], grid, pref, fd)
    # selfcheck against stored G3 / SA8 metrics
    worst, checked = 0.0, 0
    g3 = json.loads((OUT / "G3" / "g3_metrics.json").read_text())["cells"]
    for k, c in res["cells"].items():
        if k in g3:
            for kk in ("avg_MAPE", "CII_T1_mean"):
                worst = max(worst, abs(c[kk] - g3[k][kk])); checked += 1
    s8 = json.loads((OUT / "SA8" / "sa8_metrics.json").read_text())["cells"]
    for sc in ("S1", "S3"):
        for kk in ("avg_MAPE", "CII_T1_mean"):
            worst = max(worst, abs(res["cells"][f"SA8_{sc}|M2t"][kk] - s8[f"{sc}|M2t"][kk])); checked += 1
    sa8_note = "SA8 cells S1|M2t, S3|M2t checked against out/A/SA8/sa8_metrics.json"
    res["selfcheck"] = {"n_values_checked": checked, "max_abs_diff": worst, "sa8": sa8_note}
    assert worst < 1e-12, res["selfcheck"]
    clean = {k: v for k, v in res.items() if k != "cells"}
    clean["cells"] = {k: {kk: vv for kk, vv in c.items() if not kk.startswith("_")} for k, c in res["cells"].items()}
    (OD / "extra_metrics.json").write_text(json.dumps(clean, indent=1))
    summary(clean)
    print((OD / "extra_summary.md").read_text())


if __name__ == "__main__":
    main()
