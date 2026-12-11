"""SA6b metrics: duplicate-aware inner CV under S2 (docs/02b_protocol_A.md §19 A11).
Reads stored predictions only. Re-uses the G3 code (src/a_g3_metrics.py) unchanged for every per-cell metric.
- Test 3 (A11): SA6b vs S2, paired by resample, for M1 (M1r secondary): (a) rel. change < -25% and |diff| > 2 paired MCSE;
  (b) median genes lower. Verdict supported / mixed / not supported.
- g = (ln r_SA6b - ln r_S3) / (ln r_S2 - ln r_S3), r = M1/M0 average MAPE; r_SA6b uses S2's M0 (A11). Cut 0.5.
- --selfcheck: recompute the G3 part-1 cells (S2, SA6) and the A10 numbers with this code path and compare to
  out/A/G3/g3_metrics.json (must be 0 difference).
Usage: python3 src/a_sa6b_metrics.py [--selfcheck | --b500]. Written 8 Oct 2026 (session 17), before any SA6b metric.
--b500 (added session 18, before any b > 200 metric): A7 item 8 extension. Recomputes the SA6b M1/M1r cells with
B = 500 (b = 1..500; the G3 code with its module-level B set to 500) and re-checks the MCSE rule for M1 vs M1r.
Test 3 and g stay on the 200 resamples paired with S2 and are not recomputed. Adds key "B500" to sa6b_metrics.json.
"""
import sys, json, argparse, itertools
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import a_core as A
import a_metrics as AM
import a_g3_metrics as G3
from a_g2_metrics import MODELS, COL, INK, INK2, LABEL, _style

OUT = A.ROOT / "out" / "A"
SRC = dict(G3.SRC)
SRC["SA6b"] = {"M1": ("G3_SA6b", "S2"), "M1r": ("G3_SA6b", "S2")}
clean = lambda c: {k: v for k, v in c.items() if not k.startswith("_")}


def build(arms):
    Xc, _, t, e, _ = A.load_data("tdm")
    samples = np.array(Xc.index); tau = A.HORIZON; G = AM.km_censoring(t, e)
    cells, mats, pref, inbag, refdiff = {}, {}, {}, {}, {}
    for arm in arms:
        for m, (run, scheme) in SRC[arm].items():
            M, I, good, rs, sel, p, st_all = G3.load_cell(run, scheme, m, samples)
            if m in pref:
                refdiff[f"{arm}|{m}"] = float(np.abs(pref[m] - p).max())
                assert refdiff[f"{arm}|{m}"] < 1e-12, f"reference differs for {m} in {run}"
            else:
                pref[m] = p
            inbag[arm, m] = I
            c = G3.cell_metrics(M, I, p, t, e, tau, G, st_all, rs=rs if m in ("M1", "M1r") else None, sel=sel, good=good)
            cells[f"{arm}|{m}"] = c; mats[arm, m] = M
    return cells, mats, pref, inbag, refdiff


def run_b500():
    Xc, _, t, e, _ = A.load_data("tdm")
    samples = np.array(Xc.index); tau = A.HORIZON; G = AM.km_censoring(t, e)
    G3.B = 500
    cells, inb, pref = {}, {}, {}
    for m, (run, scheme) in SRC["SA6b"].items():
        M, I, good, rs, sel, p, st_all = G3.load_cell(run, scheme, m, samples)
        assert list(good) == list(range(1, 501)), (m, good[:3], good[-3:])
        cells[m] = G3.cell_metrics(M, I, p, t, e, tau, G, st_all, rs=rs, sel=sel, good=good); inb[m] = I; pref[m] = p
    G3.B = 200
    assert np.array_equal(inb["M1"], inb["M1r"])
    pr = G3.paired(cells["M1"], cells["M1r"])
    trig = [{"rule": "MCSE>5%", "model": m, "ratio": cells[m]["MCSE_over_estimate"]} for m in cells if cells[m]["MCSE_over_estimate"] > 0.05]
    if abs(pr["diff"]) < 2 * pr["mcse"]: trig.append({"rule": "ranking within 2 paired MCSE", "models": ["M1", "M1r"], **pr})
    od = OUT / "G3"; mp = od / "sa6b_metrics.json"; out = json.loads(mp.read_text())
    out["B500"] = {"cells": {f"SA6b|{m}": clean(c) for m, c in cells.items()}, "paired_M1_minus_M1r": pr, "mcse_rule_triggers_after_extension": trig,
                   "note": "A7 item 8: B raised to 500 for SA6b M1/M1r; triggers after extension are reported, not acted on again"}
    mp.write_text(json.dumps(out, indent=1, default=lambda o: None))
    L = ["", "## B = 500 extension (A7 item 8; session 18)", "", "| Arm | Model | B | avg MAPE | MCSE | max MAPE | ≥0.2 @T1 | ≥0.2 @T2 | genes (median) | null fits |", "|---|---|---|---|---|---|---|---|---|---|"]
    for m, c in cells.items():
        L.append(f"| SA6b | {m} | {c['B_used']} | {c['avg_MAPE']:.4f} | {c['MCSE_avg_MAPE']:.4f} | {c['max_MAPE']:.3f} | {c['share_CII_ge_0.2_T1']:.1%} | {c['share_CII_ge_0.2_T2']:.1%} | {c['n_selected_median']:.0f} | {c['n_selected_zero']} |")
    L += ["", "Paired M1 − M1r: " + json.dumps(pr), "", "MCSE rule after extension: " + ("no trigger" if not trig else json.dumps(trig))]
    with open(od / "sa6b_summary.md", "a") as f: f.write("\n".join(L) + "\n")
    print("\n".join(L))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--selfcheck", action="store_true"); ap.add_argument("--b500", action="store_true"); a = ap.parse_args()
    if a.b500:
        run_b500(); return
    if a.selfcheck:
        cells, *_ = build(["S1", "S3", "S2", "SA6"])
        g3 = json.loads((OUT / "G3" / "g3_metrics.json").read_text())["cells"]
        worst, mism = 0.0, []
        for k in [k for k in cells if k.split("|")[0] in ("S2", "SA6")]:
            for kk, vv in clean(cells[k]).items():
                ref = g3[k][kk]
                diff = float(np.max(np.abs(np.subtract(vv, ref)))) if vv is not None else 0.0
                worst = max(worst, diff)
                if diff > 1e-12: mism.append((k, kk))
        print(json.dumps({"selfcheck_cells": sum(k.split('|')[0] in ('S2', 'SA6') for k in cells), "max_abs_diff_vs_g3": worst, "mismatches": mism[:10]}))
        return
    arms = ["S1", "S3", "S2", "SA6", "SA6b"]
    cells, mats, pref, inbag, refdiff = build(arms)
    for arm in arms:
        ms = list(SRC[arm])
        for m in ms[1:]:
            assert np.array_equal(inbag[arm, ms[0]], inbag[arm, m]), (arm, m)
    assert np.array_equal(inbag["SA6b", "M1"], inbag["S2", "M1"]), "SA6b resamples differ from S2"
    out = {"amendments": ["A7", "A8", "A9", "A10", "A11"], "B": G3.B, "reference_max_abs_diff_vs_primary": refdiff,
           "cells": {k: clean(c) for k, c in cells.items() if k.startswith("SA6b|")}}
    trig = []
    for m in SRC["SA6b"]:
        r = cells[f"SA6b|{m}"]["MCSE_over_estimate"]
        if r is not None and r > 0.05: trig.append({"arm": "SA6b", "rule": "MCSE>5%", "model": m, "ratio": r})
    pr = G3.paired(cells["SA6b|M1"], cells["SA6b|M1r"])
    if abs(pr["diff"]) < 2 * pr["mcse"]: trig.append({"arm": "SA6b", "rule": "ranking within 2 paired MCSE", "models": ["M1", "M1r"], **pr})
    out["mcse_rule_triggers"] = trig
    t3 = {}
    for m in ("M1", "M1r"):
        pr = G3.paired(cells[f"SA6b|{m}"], cells[f"S2|{m}"])
        a_ok = (pr["rel_change"] < -0.25) and (abs(pr["diff"]) > 2 * pr["mcse"])
        b_ok = cells[f"SA6b|{m}"]["n_selected_median"] < cells[f"S2|{m}"]["n_selected_median"]
        t3[m] = {**pr, "a_met": bool(a_ok), "b_met": bool(b_ok),
                 "n_selected_median_SA6b": cells[f"SA6b|{m}"]["n_selected_median"], "n_selected_median_S2": cells[f"S2|{m}"]["n_selected_median"],
                 "null_fits_SA6b": cells[f"SA6b|{m}"]["n_selected_zero"], "null_fits_S2": cells[f"S2|{m}"]["n_selected_zero"],
                 "verdict": "supported" if (a_ok and b_ok) else ("mixed" if a_ok else "not supported")}
    out["A11_test3"] = t3
    r = {"S1": cells["S1|M1"]["avg_MAPE"] / cells["S1|M0"]["avg_MAPE"], "S2": cells["S2|M1"]["avg_MAPE"] / cells["S2|M0"]["avg_MAPE"],
         "S3": cells["S3|M1"]["avg_MAPE"] / cells["S3|M0"]["avg_MAPE"], "SA6": cells["SA6|M1"]["avg_MAPE"] / cells["S1|M0"]["avg_MAPE"],
         "SA6b": cells["SA6b|M1"]["avg_MAPE"] / cells["S2|M0"]["avg_MAPE"]}
    g = (np.log(r["SA6b"]) - np.log(r["S3"])) / (np.log(r["S2"]) - np.log(r["S3"]))
    out["A11_g"] = {"ratio_M1_M0": r, "g": float(g),
                    "reading": "S2-S3 gap mostly leakage" if g < 0.5 else "S2-S3 gap mostly something else (e.g. fewer distinct patients)",
                    "paired_SA6b_minus_S3": {m: G3.paired(cells[f"SA6b|{m}"], cells[f"S3|{m}"]) for m in ("M1", "M1r")},
                    "caveat": "S2's M0 is raised by fewer distinct patients (A11); Test 3 is the primary reading"}
    od = OUT / "G3"; (od / "fig").mkdir(parents=True, exist_ok=True)
    (od / "sa6b_metrics.json").write_text(json.dumps(out, indent=1, default=lambda o: None))
    figure(cells, od / "fig")
    L = ["# SA6b summary (generated by src/a_sa6b_metrics.py from stored predictions)", "",
         "| Arm | Model | avg MAPE | MCSE | max MAPE | ≥0.2 @T1 | ≥0.2 @T2 | Uno Cτ OOB | genes (median) | null fits |", "|---|---|---|---|---|---|---|---|---|---|"]
    for k in ["S1|M1", "SA6|M1", "S2|M1", "SA6b|M1", "S3|M1", "S1|M1r", "SA6|M1r", "S2|M1r", "SA6b|M1r", "S3|M1r", "S2|M0", "S3|M0"]:
        c = cells[k]; s, m = k.split("|"); f = lambda x, fm="{:.3f}": (fm.format(c[x]) if c.get(x) is not None else "—")
        L.append(f"| {s} | {m} | {f('avg_MAPE','{:.4f}')} | {f('MCSE_avg_MAPE','{:.4f}')} | {f('max_MAPE')} | {f('share_CII_ge_0.2_T1','{:.1%}')} | {f('share_CII_ge_0.2_T2','{:.1%}')} | {f('unoC_oob_median')} | {f('n_selected_median','{:.0f}')} | {f('n_selected_zero','{:.0f}')} |")
    L += ["", "## MCSE rule", "", "No trigger." if not trig else json.dumps(trig, indent=1), "",
          "## A11 test 3 (SA6b vs S2)", "", "```", json.dumps(t3, indent=1), "```", "", "## A11 g", "", "```", json.dumps(out["A11_g"], indent=1), "```"]
    (od / "sa6b_summary.md").write_text("\n".join(L)); print("\n".join(L))


def figure(cells, fd):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 9, "text.color": INK, "axes.labelcolor": INK, "axes.titlesize": 9.5})
    order = ["S1", "SA6", "S2", "SA6b", "S3"]
    fig, axs = plt.subplots(1, 2, figsize=(12, 3.9))
    for j, m in enumerate(("M1", "M1r")):
        for i, arm in enumerate(order):
            c = cells[f"{arm}|{m}"]; x = j * (len(order) + 1) + i
            axs[0].errorbar(x, c["avg_MAPE"], yerr=2 * c["MCSE_avg_MAPE"], fmt="o", color=COL[m], ms=6, capsize=3)
            axs[0].annotate(arm, (x, c["avg_MAPE"]), textcoords="offset points", xytext=(0, 7), ha="center", fontsize=7, color=INK2)
    axs[0].set_xticks([j * (len(order) + 1) + 2 for j in range(2)]); axs[0].set_xticklabels(["M1", "M1r"])
    axs[0].set_ylim(bottom=0); axs[0].set_title("Average MAPE (± 2 MCSE)"); _style(axs[0])
    data, pos, cols, ticks = [], [], [], []
    for j, m in enumerate(("M1", "M1r")):
        for i, arm in enumerate(order):
            x = j * (len(order) + 1) + i; pos.append(x); data.append(cells[f"{arm}|{m}"]["_ns"]); cols.append(COL[m]); ticks.append(f"{m}\n{arm}")
    bp = axs[1].boxplot(data, positions=pos, widths=0.7, patch_artist=True, medianprops={"color": INK}, flierprops={"markersize": 2, "markeredgecolor": INK2})
    for patch, cl in zip(bp["boxes"], cols):
        patch.set_facecolor(cl); patch.set_alpha(0.8); patch.set_edgecolor("white")
    axs[1].set_xticks(pos); axs[1].set_xticklabels(ticks, fontsize=7); axs[1].set_title("Genes selected per resample model"); _style(axs[1])
    fig.suptitle("G3 · bootstrap arms with ordinary (S1, S2) vs duplicate-aware (SA6, SA6b) inner CV, and subsample S3", fontsize=10)
    fig.tight_layout(); fig.savefig(fd / "G3_F3_SA6b.png", dpi=150); plt.close(fig)


if __name__ == "__main__":
    main()
