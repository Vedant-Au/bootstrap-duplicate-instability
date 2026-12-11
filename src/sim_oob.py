"""A19 (12 Nov 2026, session 29): POST HOC out-of-bag and in-bag readings of the stored simulation predictions.
Written after A19 was added to the protocol and BEFORE any out-of-bag or in-bag quantity had been computed from
simulation output. Hashed in the claude.ai project before it is first run. Reads stored predictions only; fits nothing.

  python3 -m src.sim_oob --out out/SIM --R 100        # -> out/SIM/metrics/sim_oob_R100.json
  python3 -m src.sim_oob --out out/SIM_SIG --R 50     # -> out/SIM_SIG/metrics/sim_oob_R50.json

Conventions (A19 items 3-5):
 1. Same reference, truth and resample selection as sim_metrics (its conventions 2-4): first B = 100 resamples with
    status != "excluded" for the model, b ascending. This script's loader repeats that rule and also returns `inbag`.
 2. Out-of-bag for resample b: patients with inbag == 0. In-bag: inbag > 0. For S3 "out-of-bag" means not in the
    subsample. A patient with no out-of-bag (in-bag) resample among the B is left out of that repetition's
    out-of-bag (in-bag) quantities and counted.
 3. out-of-bag MAPE_i = mean over out-of-bag resamples of |p_b,i - p0_i|; average = mean over patients kept.
    out-of-bag CII_i = share of out-of-bag resample models on the other side of T1 from p0_i.
 4. O.1 perf() against the A16 truth; O.5 perf() against the single-fit spread (sim_posthoc target (a)).
 5. O.2 closer() pairs: M1: S1o vs S1, S1o vs S1g, S1go vs S1g, S3o vs S3; M0 and M2: S1o vs S1.
 6. O.3 ratio M1/M0 from out-of-bag averages; S1go uses S1o's M0 (S1g has no M0 fit; M0 has no tuning).
 7. O.4 Spearman rho over the patients kept, median over repetitions; CII >= 0.2 share bias in percentage points,
    estimate over the patients kept minus truth over all 196.
 8. O.6 pooled in-bag / pooled out-of-bag mean absolute change (pooled over patient-resample pairs), per repetition.
 9. Tie to the verified results: the all-patient relative bias recomputed here must equal sim_metrics_R<R>.json for
    every cell to 1e-12, else SystemExit.
"""
import sys, json, time, hashlib, argparse
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import a_core as A
import sim_metrics as SM

T1 = SM.T1; MODELS = SM.MODELS; N = SM.N


def load_cell_inbag(out, r, s, m, B):
    d = out / "core" / f"r{r:03d}" / s
    files = sorted(d.glob("b*.npz"), key=lambda p: int(p.stem[1:]))
    preds, bags = [], []
    for f in files:
        z = np.load(f)
        if f"status_{m}" not in z.files or str(z[f"status_{m}"]) == "excluded":
            continue
        if len(preds) < B:
            preds.append(z[f"pred_{m}"]); bags.append(z["inbag"])
    assert len(preds) == B, (r, s, m, len(preds))
    return np.vstack(preds), np.vstack(bags)


def masked(absd, flip, mask):
    """Per-patient mean of absd and of flip over the resamples where mask is True; patients with none -> nan."""
    n = mask.sum(0)
    keep = n > 0
    mape = np.full(absd.shape[1], np.nan); ci = np.full(absd.shape[1], np.nan)
    mape[keep] = (absd * mask).sum(0)[keep] / n[keep]
    ci[keep] = (flip & mask).sum(0)[keep] / n[keep]
    return mape, ci, n, keep


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--R", type=int, required=True); ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = (A.ROOT / a.out) if not Path(a.out).is_absolute() else Path(a.out)
    SM.OUT = out
    R, J, B = a.R, 500, 100
    t0 = time.time()
    TR, _, _ = SM.load_truth(J)
    cells = [("S1", m) for m in MODELS] + [("S3", m) for m in MODELS] + [("S1g", "M1")]
    keys = ("all", "oob", "ib")
    per = {c: {**{k: [] for k in keys}, "true": [], "spread": [], "rho_mape": [], "rho_cii": [], "cii_pp": [],
               "n_oob_mean": [], "n_oob_min": [], "dropped_oob": 0, "dropped_ib": 0, "ib_over_oob": []} for c in cells}
    for r in range(1, R + 1):
        ref, _, _ = SM.load_ref(r)
        sl = slice((r - 1) * N, r * N)
        for (s, m) in cells:
            p0 = ref[m]
            assert p0 is not None, (r, m)
            Tm = TR[m][:, sl]
            tabs = np.abs(Tm - p0); t_i = tabs.mean(0); tavg = float(t_i.mean()); tc = SM.cii(Tm, p0)
            spread = float(np.abs(Tm - Tm.mean(0)).mean())
            Mx, IB = load_cell_inbag(out, r, s, m, B)
            absd = np.abs(Mx - p0); flip = (Mx >= T1) != (p0 >= T1)
            oob = IB == 0; ib = IB > 0
            mo, co, no, ko = masked(absd, flip, oob)
            mi, ci_, ni, ki = masked(absd, flip, ib)
            c = per[(s, m)]
            c["all"].append(float(absd.mean(0).mean())); c["oob"].append(float(mo[ko].mean())); c["ib"].append(float(mi[ki].mean()))
            c["true"].append(tavg); c["spread"].append(spread)
            c["rho_mape"].append(SM.rho(mo[ko], t_i[ko])); c["rho_cii"].append(SM.rho(co[ko], tc[ko]))
            c["cii_pp"].append(100 * (float((co[ko] >= 0.2).mean()) - float((tc >= 0.2).mean())))
            c["n_oob_mean"].append(float(no.mean())); c["n_oob_min"].append(int(no.min()))
            c["dropped_oob"] += int((~ko).sum()); c["dropped_ib"] += int((~ki).sum())
            c["ib_over_oob"].append(float(absd[ib].mean() / absd[oob].mean()))
    stored = json.loads((out / "metrics" / f"sim_metrics_R{R}.json").read_text())
    res = {"R": R, "J": J, "B": B, "T1": T1, "label": "POST HOC (A19; not in A16 or A18)", "scenario_dir": a.out, "cells": {}}
    for (s, m) in cells:
        c = per[(s, m)]; true = np.array(c["true"])
        p_all = SM.perf(c["all"], true)
        d = abs(p_all["rel_bias"] - stored["cells"][f"{s}|{m}"]["P1"]["rel_bias"])
        if d > 1e-12:
            raise SystemExit(f"tie to sim_metrics failed for {s}|{m}: {d}")
        res["cells"][f"{s}|{m}"] = {
            "all_P1": p_all, "tie_to_sim_metrics_abs_diff": d,
            "O1_oob": SM.perf(c["oob"], true), "O1_inbag": SM.perf(c["ib"], true),
            "O5_oob_vs_spread": SM.perf(c["oob"], c["spread"]), "all_vs_spread": SM.perf(c["all"], c["spread"]),
            "O4_spearman_MAPE": SM.q(c["rho_mape"]), "O4_spearman_CII": SM.q(c["rho_cii"]),
            "O4_spearman_CII_undefined": int(np.sum(np.isnan(np.array(c["rho_cii"], float)))),
            "O4_pp_bias_share_CII_ge_0.2": {"mean": float(np.mean(c["cii_pp"])), "MCSE": float(np.std(c["cii_pp"], ddof=1) / np.sqrt(R))},
            "O6_n_oob_per_patient_mean": float(np.mean(c["n_oob_mean"])), "O6_n_oob_per_patient_min": int(np.min(c["n_oob_min"])),
            "O6_patients_dropped_oob": c["dropped_oob"], "O6_patients_dropped_inbag": c["dropped_ib"],
            "O6_inbag_over_oob": {"mean": float(np.mean(c["ib_over_oob"])), **SM.q(c["ib_over_oob"])}}
    v = lambda s, m, k: np.array(per[(s, m)][k])
    t = lambda m: np.array(per[("S1", m)]["true"])
    res["O2"] = {
        "M1|S1o_vs_S1": SM.closer(v("S1", "M1", "oob"), v("S1", "M1", "all"), t("M1")),
        "M1|S1o_vs_S1g": SM.closer(v("S1", "M1", "oob"), v("S1g", "M1", "all"), t("M1")),
        "M1|S1go_vs_S1g": SM.closer(v("S1g", "M1", "oob"), v("S1g", "M1", "all"), t("M1")),
        "M1|S3o_vs_S3": SM.closer(v("S3", "M1", "oob"), v("S3", "M1", "all"), t("M1")),
        "M0|S1o_vs_S1": SM.closer(v("S1", "M0", "oob"), v("S1", "M0", "all"), t("M0")),
        "M2|S1o_vs_S1": SM.closer(v("S1", "M2", "oob"), v("S1", "M2", "all"), t("M2"))}
    tr = t("M1") / t("M0"); o3 = {}
    for name, (s1, s0) in {"S1o": ("S1", "S1"), "S1go": ("S1g", "S1"), "S3o": ("S3", "S3")}.items():
        er = v(s1, "M1", "oob") / v(s0, "M0", "oob"); dd = er - tr
        o3[name] = {"mean_est_ratio": float(er.mean()), "mean_true_ratio": float(tr.mean()), "mean_ratio_diff": float(dd.mean()),
                    "MCSE": float(dd.std(ddof=1) / np.sqrt(R)), "share_within_25pct": float(np.mean(np.abs(er / tr - 1) <= 0.25))}
    res["O3"] = o3
    s1o = res["cells"]["S1|M1"]["O1_oob"]; vv = res["O2"]["M1|S1o_vs_S1g"]["verdict"]
    over = bool(s1o["rel_bias"] > 0.25 and s1o["bias"] > 2 * s1o["MCSE_bias"])
    res["reading_A19_item6"] = {"S1o_M1_rel_bias": s1o["rel_bias"], "MCSE": s1o["MCSE_rel_bias"],
                                "removes_overstatement": bool(s1o["rel_bias"] <= 0.25), "does_not_remove": over,
                                "S1o_vs_S1g": vv}
    res["E9"] = {"holds": bool(over and vv == "B closer"), "surprise": bool(s1o["rel_bias"] <= 0.25 or vv == "A closer")}
    res["_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()); res["_secs"] = round(time.time() - t0, 1)
    res["_script_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    od = out / "metrics"; od.mkdir(parents=True, exist_ok=True)
    (od / f"sim_oob_R{R}.json").write_text(json.dumps(res, indent=1, default=float))
    print(json.dumps({"written": str(od / f"sim_oob_R{R}.json"), "secs": res["_secs"]}))


if __name__ == "__main__":
    main()
