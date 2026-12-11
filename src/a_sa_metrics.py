"""§10 sensitivity analyses SA1-SA5, SA7 (protocol §10; A14 for SA3/SA5/SA7). Reads stored predictions only.
Written 10 Oct 2026 (session 22), before any SA metric was computed.
Per SA (config configs/<name>.yaml, models M0 and M1, B = 200):
  - consolidates the npz files (run_A.consolidate) once every resample is present;
  - the G2 cell metrics for each scheme x model (a_g3_metrics.cell_metrics, unchanged), scored against the SA's own
    reference fit, with the SA's own endpoint / sample (Uno C uses the SA's own t, e);
  - Q2 (§16) S1 vs S3 exactly as a_g2_metrics: crit 1 ranking (here of M0 and M1 only), crit 2 |r_S3 - r_S1| / r_S1 > 0.25,
    crit 3 |pp difference in CII>=0.2@T1| > 10 for any model; composite = any;
  - E1 (M1 avg MAPE > M0 under S1) and r = M1/M0 per scheme;
  - MCSE rule flag (MCSE / estimate > 0.05).
Reading, fixed now (§10 gives none): an SA "changes a G2 conclusion" if its §16 composite verdict differs from G2's
(G2: the scheme changes the conclusion), or if E1 flips. Everything else is descriptive, side by side with G2
(primary cells from out/A/G3/g3_metrics.json, which hold the G2 S1/S3 cells with the tol 1e-9 M1).
Usage: python3 src/a_sa_metrics.py [--only SA1_dmfs,...] -> out/A/SA/sa_metrics.json (+ per-SA status if incomplete)
"""
import sys, json, argparse
from pathlib import Path
import numpy as np
import yaml
sys.path.insert(0, str(Path(__file__).resolve().parent))
import a_core as A
import a_metrics as AM
import a_g3_metrics as G3
import run_A as RA
from a_g2_metrics import T1

OUT = A.ROOT / "out" / "A"
SAS = ["SA1_dmfs", "SA2_excl2", "SA3_1se", "SA4_lasso", "SA5_unstrat", "SA7_grade"]
clean = lambda c: {k: v for k, v in c.items() if not k.startswith("_")}


def complete(cfg):
    n = {s: len(list((OUT / cfg["name"] / s).glob("b*.npz"))) for s in ["ref"] + cfg["schemes"]}
    return all(n[s] >= cfg["B"] for s in cfg["schemes"]) and n["ref"] == 1, n


def one(name):
    cfg = RA.load_cfg(A.ROOT / "configs" / f"{name}.yaml")
    ok, n = complete(cfg)
    if not ok:
        return {"status": "incomplete", "files": n}
    RA.consolidate(cfg)
    Xc, _, t, e, _ = A.load_data(cfg["endpoint"], keep_missing_grade=bool(cfg.get("impute_grade")))
    keep = ~Xc.index.isin(cfg.get("exclude_samples") or [])
    samples = np.array(Xc.index[keep]); t, e = t[keep], e[keep]
    G = AM.km_censoring(t, e); tau = A.HORIZON
    G3._cache.clear()
    cells = {}
    for s in cfg["schemes"]:
        for m in ["M0", "M1"]:
            M, I, good, rs, sel, p, st = G3.load_cell(name, s, m, samples)
            cells[f"{s}|{m}"] = clean(G3.cell_metrics(M, I, p, t, e, tau, G, st, rs if m == "M1" else None, sel, good))
    out = {"status": "done", "config_sha256": cfg["_sha256"], "n": int(len(samples)), "events": int(e.sum()), "cells": cells}
    out["ratio_M1_M0"] = {s: cells[f"{s}|M1"]["avg_MAPE"] / cells[f"{s}|M0"]["avg_MAPE"] for s in cfg["schemes"]}
    out["E1_S1_M1_gt_M0"] = bool(cells["S1|M1"]["avg_MAPE"] > cells["S1|M0"]["avg_MAPE"]) if "S1" in cfg["schemes"] else None
    out["mcse_rule"] = [k for k, c in cells.items() if c["MCSE_over_estimate"] is not None and c["MCSE_over_estimate"] > 0.05]
    if set(cfg["schemes"]) >= {"S1", "S3"}:
        rank = {s: sorted(["M0", "M1"], key=lambda m: cells[f"{s}|{m}"]["avg_MAPE"]) for s in ("S1", "S3")}
        r1, r3 = out["ratio_M1_M0"]["S1"], out["ratio_M1_M0"]["S3"]
        dpp = {m: 100 * (cells[f"S3|{m}"]["share_CII_ge_0.2_T1"] - cells[f"S1|{m}"]["share_CII_ge_0.2_T1"]) for m in ["M0", "M1"]}
        q = {"1_ranking_differs": rank["S1"] != rank["S3"], "2_ratio_rel_change": abs(r3 - r1) / r1, "2_triggered": abs(r3 - r1) / r1 > 0.25,
             "3_pp_diff_share_CII_ge_0.2_T1": dpp, "3_triggered": any(abs(v) > 10 for v in dpp.values())}
        q["scheme_changes_conclusion"] = bool(q["1_ranking_differs"] or q["2_triggered"] or q["3_triggered"])
        out["Q2"] = q
    return out


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--only", default=None); a = ap.parse_args()
    names = a.only.split(",") if a.only else SAS
    g3 = json.loads((OUT / "G3" / "g3_metrics.json").read_text())
    prim = {k: g3["cells"][k] for k in ["S1|M0", "S1|M1", "S3|M0", "S3|M1"]}
    res = {"primary_G2": {"cells": {k: {x: prim[k][x] for x in ("avg_MAPE", "MCSE_avg_MAPE", "share_CII_ge_0.2_T1", "n_selected_median") if x in prim[k]} for k in prim},
                          "ratio_M1_M0": {s: prim[f"{s}|M1"]["avg_MAPE"] / prim[f"{s}|M0"]["avg_MAPE"] for s in ("S1", "S3")}}, "sa": {}}
    for nm in names:
        r = one(nm); res["sa"][nm] = r
        if r["status"] == "done":
            r["changes_G2_conclusion"] = {"Q2_composite_differs": (not r["Q2"]["scheme_changes_conclusion"]) if "Q2" in r else None,
                                          "E1_flips": (r["E1_S1_M1_gt_M0"] is False)}
    od = OUT / "SA"; od.mkdir(parents=True, exist_ok=True)
    tag = "" if not a.only else "_" + "_".join(names)
    (od / f"sa_metrics{tag}.json").write_text(json.dumps(res, indent=1, default=float))
    print(json.dumps({k: (v["status"] if v["status"] != "done" else {"ratio": v["ratio_M1_M0"], "Q2": v.get("Q2", {}).get("scheme_changes_conclusion")}) for k, v in res["sa"].items()}, indent=1, default=float))


if __name__ == "__main__":
    main()
