"""SA8 (protocol §10; amendment A15): tuned RSF M2t vs fixed M2. Reads stored predictions only.
Written 12 Oct 2026 (session 24), after A15 and before any SA8 metric was computed.
  - checks: SA8's refitted M2 equals G2's stored M2 (<= 1e-12, every b and the reference); idx and top-1,000 probes equal G2's;
    whenever M2t chose (15, 'sqrt') its predictions equal M2's (<= 1e-12; A15 item 1); SA8g's reference equals SA8's M2t reference;
  - cells: G2 cell metrics (a_g3_metrics.cell_metrics, unchanged) for M2t (own full-data reference) and M2, M0, M1 (primary
    S1/S3 cells, as in G3), S1 and S3;
  - E5 per scheme (A15 item 6): paired diff M2t - M2 with batch-means MCSE; holds if diff > 2 MCSE, surprise if < -2 MCSE,
    otherwise the A7 MCSE rule sends M2/M2t in that scheme to B = 500; > 25% relative change = material;
  - §16 with M2t in place of M2 (criteria 1 and 3 can move; criterion 2 involves only M0/M1 and cannot, stated);
    'RSF lowest avg MAPE' for M2t per scheme; MCSE rule (MCSE > 5%; M2t pairs within 2 paired MCSE);
  - descriptive: chosen grid points per cell, share choosing the reference's point, folds used; SD and 5-95th pct range of
    the reference predictions for M2 and M2t;
  - SA8g (if complete): Test 4 (A15 item 6), paired by b with SA8 S1;
  - seed arm (if complete, --seed): A12 estimator for M2t beside M2's stored shares (out/A/D9/d9_metrics.json).
Usage: python3 src/a_sa8_metrics.py [--seed]  -> out/A/SA8/sa8_metrics.json (status only if SA8 is incomplete)
"""
import sys, json, argparse, itertools
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import a_core as A
import a_metrics as AM
import a_g3_metrics as G3
import run_A as RA
from a_g2_metrics import batch_mcse

OUT = A.ROOT / "out" / "A"
clean = lambda c: {k: v for k, v in c.items() if not k.startswith("_")}
GRID = A.M2T_GRID
TOL = 1e-12


def complete(cfg, schemes=None):
    schemes = schemes or cfg["schemes"]
    n = {s: len(list((OUT / cfg["name"] / s).glob("b*.npz"))) for s in ["ref"] + schemes}
    return all(n[s] >= cfg["B"] for s in schemes) and n["ref"] == 1, n


def npz(p):
    with np.load(p, allow_pickle=True) as z:
        return {k: z[k] for k in z.files}


def file_checks(run, schemes, models):
    """Per file: M2 vs G2, idx/top vs G2, M2t = M2 when the choice is (15, 'sqrt')."""
    worst_m2, worst_same, n_same, bad = 0.0, 0.0, 0, []
    for s in ["ref"] + schemes:
        for b in ([0] if s == "ref" else range(1, 201)):
            z, g = npz(OUT / run / s / f"b{b:03d}.npz"), npz(OUT / "G2" / s / f"b{b:03d}.npz")
            if not (np.array_equal(z["idx"], g["idx"]) and np.array_equal(z["top_k_probes"], g["top_k_probes"])):
                bad.append((s, b))
            if "M2" in models:
                worst_m2 = max(worst_m2, float(np.abs(z["pred_M2"] - g["pred_M2"]).max()))
            if int(z["m2t_grid_index_M2t"]) == GRID.index((15, "sqrt")):
                n_same += 1
                worst_same = max(worst_same, float(np.abs(z["pred_M2t"] - g["pred_M2"]).max()))
    return {"idx_top_mismatch": bad, "M2_vs_G2_max_abs_diff": worst_m2, "files_choosing_15_sqrt": n_same,
            "M2t_vs_M2_when_15_sqrt_max_abs_diff": worst_same}


def tuning(st, ref_row):
    gi = st.m2t_grid_index.astype(int).to_numpy()
    cnt = {f"{GRID[k][0]}|{GRID[k][1]}": int((gi == k).sum()) for k in range(len(GRID))}
    return {"chosen_counts": cnt, "share_msl_5": float(np.isin(gi, [0, 1]).mean()),
            "share_ref_point": float((gi == int(ref_row.m2t_grid_index)).mean()),
            "ref_point": f"{GRID[int(ref_row.m2t_grid_index)][0]}|{GRID[int(ref_row.m2t_grid_index)][1]}",
            "folds_used_min": int(st.m2t_folds_used.min())}


def spread(p):
    return {"sd": float(np.std(p, ddof=1)), "p5": float(np.percentile(p, 5)), "p95": float(np.percentile(p, 95)),
            "range_5_95": float(np.percentile(p, 95) - np.percentile(p, 5))}


def e5(pr):
    if pr["diff"] > 2 * pr["mcse"]:
        v = "E5 holds (tuned less stable)"
    elif pr["diff"] < -2 * pr["mcse"]:
        v = "surprise: tuned more stable than fixed"
    else:
        v = "within 2 paired MCSE: A7 MCSE rule -> B = 500 for M2 and M2t"
    return {**pr, "verdict": v, "material_gt_25pct": bool(abs(pr["rel_change"]) > 0.25)}


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--seed", action="store_true"); a = ap.parse_args()
    cfg = RA.load_cfg(A.ROOT / "configs" / "SA8_M2t.yaml")
    ok, n = complete(cfg)
    od = OUT / "SA8"; od.mkdir(parents=True, exist_ok=True)
    if not ok:
        print(json.dumps({"status": "incomplete", "files": n})); return
    RA.consolidate(cfg)
    Xc, _, t, e, _ = A.load_data("tdm")
    samples = np.array(Xc.index); tau = A.HORIZON; G = AM.km_censoring(t, e)
    out = {"amendment": "A15", "config_sha256": cfg["_sha256"], "checks": file_checks("SA8_M2t", cfg["schemes"], cfg["models"])}
    G3._cache.clear()
    cells, inbag, refp = {}, {}, {}
    for s in ("S1", "S3"):
        for m in ("M2t", "M2"):
            M, I, good, rs, sel, p, st = G3.load_cell("SA8_M2t", s, m, samples)
            c = G3.cell_metrics(M, I, p, t, e, tau, G, st, None, None, good)
            if m == "M2t":
                P, R, _ = G3.load_run("SA8_M2t")
                c["tuning"] = tuning(rs, R[(R.scheme == "ref") & (R.model == "M2t")].iloc[0])
            cells[f"{s}|{m}"] = c; inbag[s, m] = I; refp[m] = p
        for m, (run, sc) in ((x, G3.SRC[s][x]) for x in ("M0", "M1")):
            M, I, good, rs, sel, p, st = G3.load_cell(run, sc, m, samples)
            cells[f"{s}|{m}"] = G3.cell_metrics(M, I, p, t, e, tau, G, st, None, None, good); inbag[s, m] = I
        for m in ("M2", "M0", "M1"):
            assert np.array_equal(inbag[s, "M2t"], inbag[s, m]), (s, m, "resamples not paired")
    # SA8's M2 cells must equal the G3 primary cells (same predictions)
    g3 = json.loads((OUT / "G3" / "g3_metrics.json").read_text())["cells"]
    out["checks"]["M2_cell_avg_MAPE_vs_G3"] = max(abs(cells[f"{s}|M2"]["avg_MAPE"] - g3[f"{s}|M2"]["avg_MAPE"]) for s in ("S1", "S3"))
    out["checks"]["M0_M1_cell_avg_MAPE_vs_G3"] = max(abs(cells[f"{s}|{m}"]["avg_MAPE"] - g3[f"{s}|{m}"]["avg_MAPE"])
                                                      for s in ("S1", "S3") for m in ("M0", "M1"))
    out["cells"] = {k: clean(c) for k, c in cells.items()}
    out["reference_spread"] = {m: spread(refp[m]) for m in ("M2", "M2t")}
    out["E5"] = {s: e5(G3.paired(cells[f"{s}|M2t"], cells[f"{s}|M2"])) for s in ("S1", "S3")}
    # MCSE rule (A7 item 8) for the M2t cells and M2t's pairs
    trig = []
    for s in ("S1", "S3"):
        r = cells[f"{s}|M2t"]["MCSE_over_estimate"]
        if r is not None and r > 0.05: trig.append({"scheme": s, "rule": "MCSE>5%", "model": "M2t", "ratio": r})
        for m in ("M2", "M0", "M1"):
            pr = G3.paired(cells[f"{s}|M2t"], cells[f"{s}|{m}"])
            if abs(pr["diff"]) < 2 * pr["mcse"]: trig.append({"scheme": s, "rule": "within 2 paired MCSE", "models": ["M2t", m], **pr})
    out["mcse_rule_triggers"] = trig
    # §16 with M2t in place of M2
    rank = {s: sorted(["M0", "M1", "M2t"], key=lambda m: cells[f"{s}|{m}"]["avg_MAPE"]) for s in ("S1", "S3")}
    rank_g2 = {s: sorted(["M0", "M1", "M2"], key=lambda m: cells[f"{s}|{m}"]["avg_MAPE"]) for s in ("S1", "S3")}
    r = {s: cells[f"{s}|M1"]["avg_MAPE"] / cells[f"{s}|M0"]["avg_MAPE"] for s in ("S1", "S3")}
    dpp = {m: 100 * (cells[f"S3|{m}"]["share_CII_ge_0.2_T1"] - cells[f"S1|{m}"]["share_CII_ge_0.2_T1"]) for m in ("M0", "M1", "M2t", "M2")}
    q = {"ranking_M0_M1_M2t": rank, "ranking_M0_M1_M2_G2": rank_g2,
         "1_ranking_differs_M2t": rank["S1"] != rank["S3"], "1_ranking_differs_G2": rank_g2["S1"] != rank_g2["S3"],
         "2_ratio_rel_change": abs(r["S3"] - r["S1"]) / r["S1"], "2_note": "criterion 2 uses M0 and M1 only; it cannot change in SA8",
         "3_pp_diff_share_CII_ge_0.2_T1": dpp, "3_M2t_triggered": abs(dpp["M2t"]) > 10, "3_M2_triggered_G2": abs(dpp["M2"]) > 10}
    q["2_triggered"] = q["2_ratio_rel_change"] > 0.25
    q["composite_M2t"] = bool(q["1_ranking_differs_M2t"] or q["2_triggered"] or any(abs(dpp[m]) > 10 for m in ("M0", "M1", "M2t")))
    q["composite_G2"] = bool(q["1_ranking_differs_G2"] or q["2_triggered"] or any(abs(dpp[m]) > 10 for m in ("M0", "M1", "M2")))
    out["Q2_with_M2t"] = q
    out["RSF_lowest"] = {s: {"M2t_lowest_of_M0_M1_M2t": rank[s][0] == "M2t", "M2_lowest_of_M0_M1_M2": rank_g2[s][0] == "M2"} for s in ("S1", "S3")}
    out["changes_G2_conclusion"] = {"Q2_composite_differs": q["composite_M2t"] != q["composite_G2"],
                                    "criterion1_differs": q["1_ranking_differs_M2t"] != q["1_ranking_differs_G2"],
                                    "criterion3_RSF_differs": q["3_M2t_triggered"] != q["3_M2_triggered_G2"],
                                    "RSF_lowest_fails_for_M2t": [s for s in ("S1", "S3") if not out["RSF_lowest"][s]["M2t_lowest_of_M0_M1_M2t"]]}
    # SA8g, Test 4
    cg = RA.load_cfg(A.ROOT / "configs" / "SA8g_M2t.yaml")
    okg, ng = complete(cg)
    if okg:
        RA.consolidate(cg)
        out["checks"]["SA8g"] = file_checks("SA8g_M2t", ["S1"], ["M2t"])
        M, I, good, rs, sel, p, st = G3.load_cell("SA8g_M2t", "S1", "M2t", samples)
        assert np.abs(p - refp["M2t"]).max() <= TOL, "SA8g reference differs from SA8's"
        assert np.array_equal(I, inbag["S1", "M2t"]), "SA8g resamples differ from SA8 S1"
        cgc = G3.cell_metrics(M, I, p, t, e, tau, G, st, None, None, good)
        P, R, _ = G3.load_run("SA8g_M2t")
        cgc["tuning"] = tuning(rs, R[(R.scheme == "ref") & (R.model == "M2t")].iloc[0])
        pr = G3.paired(cgc, cells["S1|M2t"])
        a_ok = (pr["rel_change"] < -0.25) and (abs(pr["diff"]) > 2 * pr["mcse"])
        s5_sa8, s5_g = cells["S1|M2t"]["tuning"]["share_msl_5"], cgc["tuning"]["share_msl_5"]
        b_ok = s5_g < s5_sa8
        testable = s5_sa8 >= 0.10
        verdict = ("not testable here (SA8 S1 chooses min_samples_leaf = 5 in < 10% of resamples)" if not testable else
                   "supported" if (a_ok and b_ok) else ("mixed" if a_ok else "not supported"))
        out["SA8g"] = {"cell": clean(cgc), "test4": {**pr, "a_met": bool(a_ok), "b_met": bool(b_ok), "share_msl5_SA8_S1": s5_sa8,
                                                    "share_msl5_SA8g": s5_g, "testable": bool(testable), "verdict": verdict}}
    else:
        out["SA8g"] = {"status": "incomplete", "files": ng}
    # seed arm (A15 item 4; A12 estimator)
    if a.seed:
        import a_d9_metrics as D9
        P = np.full((20, 10, 196), np.nan)
        for k in range(10):
            run = "SA8_M2t" if k == 0 else f"D9_M2t_S1_k{k}"
            for b in range(1, 21):
                z = npz(OUT / run / "S1" / f"b{b:03d}.npz")
                assert np.array_equal(z["idx"], npz(OUT / "SA8_M2t" / "S1" / f"b{b:03d}.npz")["idx"])
                P[b - 1, k] = z["pred_M2t"]
        s_seed, s_samp, share = D9.components(P)
        F = np.array([npz(OUT / ("SA8_M2t" if k == 0 else f"D9_M2t_ref_k{k}") / "ref" / "b000.npz")["pred_M2t"] for k in range(20)])
        d9 = json.loads((OUT / "D9" / "d9_metrics.json").read_text())
        out["seed"] = {"S1|M2t": {"seed_share": D9.summ(share), "share_gt_0.5": float(np.nanmean(share > 0.5)),
                                  "sd_seed": D9.summ(np.sqrt(s_seed)), "sd_sample": D9.summ(np.sqrt(s_samp)),
                                  "patients_share_undefined": int(np.isnan(share).sum())},
                       "S1|M2_from_d9": d9["seed"]["S1|M2"],
                       "full_data_M2t": {"sd_over_seeds": D9.summ(F.std(0, ddof=1)), "max_sd": float(F.std(0, ddof=1).max())},
                       "full_data_M2_from_d9": d9["full_data"]["M2"]}
        out["seed"]["M2t_share_larger_than_M2"] = out["seed"]["S1|M2t"]["seed_share"]["median"] > d9["seed"]["S1|M2"]["seed_share"]["median"]
    (od / "sa8_metrics.json").write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps({k: out[k] for k in ("checks", "E5", "changes_G2_conclusion", "mcse_rule_triggers")}, indent=1, default=float))


if __name__ == "__main__":
    main()
