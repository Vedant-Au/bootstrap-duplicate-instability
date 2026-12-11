"""A13 (post hoc; docs/02b_protocol_A.md §19): sensitivity of avg MAPE and CII>=0.2@T1 to the reference fit's seed.
Written 9 Oct 2026 (session 21) after A13 was recorded, before any metric against a k >= 1 reference.
Stored predictions only. Resample matrices come from a_g3_metrics.load_cell (B = 200, as G2/G3).
References: k = 0 (primary, from the parquet / G2_tol9 npz), k = 1..9 from D9_S1_k{k}/ref, k = 10..19 from D9_ref_k{k}/ref,
plus the seed-averaged reference (per-patient mean over the 20).
Robustness (A13 item 3): (a) Q2 crit. 2 S1 vs S3 M1/M0 ratio differs by > 25% relative to r_S1, as a_g2_metrics (D42 fix,
10 Oct; v1 used r_S3); crit. 1 ranking and crit. 3 (CII>=0.2@T1 share differs > 10 pp, any model) and the §16 composite reported;
(b) Test 1(a) SA6 vs S1 M1: rel change < -25% and |paired diff| > 2 paired MCSE (M1r secondary);
(c) Test 3(a) SA6b vs S2, same; (d) ratio S1 > S2 > S3. Robust = holds for all 20 refs and the averaged ref.
Usage: python3 src/a_a13_refseed.py  -> out/A/A13/a13_metrics.json
"""
import sys, json
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import a_core as A
import a_g3_metrics as G3
from a_g2_metrics import batch_mcse, T1

OUT = A.ROOT / "out" / "A"
SRC = dict(G3.SRC); SRC["SA6b"] = {"M1": ("G3_SA6b", "S2"), "M1r": ("G3_SA6b", "S2")}
K0 = {"M0": "G2", "M2": "G2", "M1": "G2_tol9_M1", "M1r": "G2_tol9_M1r"}
REFS = ["k%02d" % k for k in range(20)] + ["avg"]


def ref_npz(m, k):
    run = K0[m] if k == 0 else (f"D9_S1_k{k}" if k <= 9 else f"D9_ref_k{k}")
    with np.load(OUT / run / "ref" / "b000.npz", allow_pickle=True) as z:
        return z[f"pred_{m}"]


def main():
    Xc, _, t, e, _ = A.load_data("tdm"); samples = np.array(Xc.index)
    refs, checks = {}, {}
    for m in ["M0", "M1", "M1r", "M2"]:
        R = np.array([ref_npz(m, k) for k in range(20)])
        refs[m] = {**{REFS[k]: R[k] for k in range(20)}, "avg": R.mean(0)}
        checks[f"{m}_ref_seed_max_sd"] = float(R.std(0, ddof=1).max())
    mats, cells = {}, {}
    for arm in ["S1", "S2", "S3", "SA6", "SA6b"]:
        for m, (run, scheme) in SRC[arm].items():
            M, I, good, rs, sel, p0, st = G3.load_cell(run, scheme, m, samples)
            checks[f"{arm}|{m}_k00_vs_parquet_ref"] = float(np.abs(p0 - refs[m]["k00"]).max())
            assert checks[f"{arm}|{m}_k00_vs_parquet_ref"] < 1e-12, (arm, m, "npz k=0 reference differs from parquet reference")
            mats[arm, m] = M; c = {}
            for r in REFS:
                p = refs[m][r]; ad = np.abs(M - p); d_b = ad.mean(1)
                c[r] = {"avg_MAPE": float(ad.mean()), "MCSE": batch_mcse(d_b),
                        "share_CII_ge_0.2_T1": float((((M >= T1) != (p >= T1)).mean(0) >= 0.2).mean()), "_d_b": d_b}
            cells[f"{arm}|{m}"] = c
    ks = REFS[:20]
    summ = {}
    for key, c in cells.items():
        v = np.array([c[r]["avg_MAPE"] for r in ks]); w = np.array([c[r]["share_CII_ge_0.2_T1"] for r in ks])
        summ[key] = {"avg_MAPE_k0": float(v[0]), "avg_MAPE_median": float(np.median(v)), "avg_MAPE_min": float(v.min()), "avg_MAPE_max": float(v.max()),
                     "avg_MAPE_k0_rank_1_smallest": int((v < v[0]).sum()) + 1, "avg_MAPE_avgref": c["avg"]["avg_MAPE"], "MCSE_k0": c["k00"]["MCSE"],
                     "CII_k0": float(w[0]), "CII_median": float(np.median(w)), "CII_min": float(w.min()), "CII_max": float(w.max()),
                     "CII_avgref": c["avg"]["share_CII_ge_0.2_T1"]}
    conc = {"a_Q2_crit2": [], "a_Q2_crit1_ranking_differs": [], "a_Q2_crit3": [], "a_Q2_any": [], "b_Test1_M1": [], "b_Test1_M1r": [], "c_Test3_M1": [], "c_Test3_M1r": [], "d_order": []}
    detail = {}
    for r in REFS:
        A_ = lambda arm, m: cells[f"{arm}|{m}"][r]["avg_MAPE"]
        ratio = {s: A_(s, "M1") / A_(s, "M0") for s in ["S1", "S2", "S3"]}
        q2 = abs(ratio["S3"] - ratio["S1"]) / ratio["S1"] > 0.25   # D42: same base as a_g2_metrics (relative to r_S1)
        C_ = lambda arm, m: cells[f"{arm}|{m}"][r]["share_CII_ge_0.2_T1"]
        dpp = {m: 100 * (C_("S3", m) - C_("S1", m)) for m in ["M0", "M1", "M2"]}
        crit3 = any(abs(v) > 10 for v in dpp.values())
        rank = lambda s: [m for m, _ in sorted(((m, A_(s, m)) for m in ["M0", "M1", "M2"]), key=lambda x: x[1])]
        crit1 = rank("S1") != rank("S3")
        q2_any = bool(crit1 or q2 or crit3)                                # §16: any criterion -> the scheme changes the conclusion
        def test(a, b, m):  # arm a (dup-aware) vs arm b, paired
            d = cells[f"{a}|{m}"][r]["_d_b"] - cells[f"{b}|{m}"][r]["_d_b"]
            rel = d.mean() / cells[f"{b}|{m}"][r]["avg_MAPE"]; mc = batch_mcse(d)
            return bool(rel < -0.25 and abs(d.mean()) > 2 * mc), float(rel), float(d.mean() / mc)
        t1, t1r, t3, t3r = test("SA6", "S1", "M1"), test("SA6", "S1", "M1r"), test("SA6b", "S2", "M1"), test("SA6b", "S2", "M1r")
        order = ratio["S1"] > ratio["S2"] > ratio["S3"]
        for name, val in (("a_Q2_crit2", q2), ("a_Q2_crit1_ranking_differs", crit1), ("a_Q2_crit3", crit3), ("a_Q2_any", q2_any), ("b_Test1_M1", t1[0]), ("b_Test1_M1r", t1r[0]),
                          ("c_Test3_M1", t3[0]), ("c_Test3_M1r", t3r[0]), ("d_order", order)):
            conc[name].append(bool(val))
        detail[r] = {"Q2_crit2_rel_change": abs(ratio["S3"] - ratio["S1"]) / ratio["S1"], "Q2_crit3_pp": dpp, "ratio_S1": ratio["S1"], "ratio_S2": ratio["S2"], "ratio_S3": ratio["S3"], "rank_S1": rank("S1"), "rank_S3": rank("S3"),
                     "Test1_M1_rel": t1[1], "Test1_M1_z": t1[2], "Test1_M1r_rel": t1r[1], "Test3_M1_rel": t3[1], "Test3_M1_z": t3[2], "Test3_M1r_rel": t3r[1]}
    verdict = {k: {"holds_k0": v[0], "holds_avgref": v[-1], "n_refs_holding_of_20": int(sum(v[:20])),
                   "robust": bool(all(v))} for k, v in conc.items()}
    out = {"amendment": "A13 (post hoc)", "B": G3.B, "checks": checks, "cells": summ, "per_reference": detail, "verdict": verdict}
    od = OUT / "A13"; od.mkdir(parents=True, exist_ok=True)
    (od / "a13_metrics.json").write_text(json.dumps(out, indent=1))
    print(json.dumps({"verdict": verdict, "cells": summ}, indent=1))


if __name__ == "__main__":
    main()
