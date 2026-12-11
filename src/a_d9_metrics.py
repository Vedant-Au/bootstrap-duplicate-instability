"""§9 three-source decomposition (protocol §9; amendment A12; docs/14). Reads stored .npz predictions only.
Written 9 Oct 2026 (session 20), before any §9 metric was computed.
Seed component: per patient, balanced one-way random effects over R = 20 resamples x K = 10 seeds on 5-y risk:
  MSB = K * sum_r (mean_r - mean)^2 / (R - 1);  MSW = sum_r sum_k (y_rk - mean_r)^2 / (R (K - 1))
  s2_seed = MSW;  s2_sample = max(0, (MSB - MSW) / K);  seed share = s2_seed / (s2_seed + s2_sample)  (NaN if both 0)
Arms: S1 (primary; M0, M1, M1r, M2) and SA6 (sensitivity; M1, M1r). k = 0 = primary fits (G2 / G2_tol9 / G3_SA6).
Full data: per-patient SD of 5-y risk over 20 seeds (k = 0..19).
Model choice (stored B = 200 predictions): per patient mean_b |p(Mj) - p(Mk)|; Lee-style ambiguity on full-data references.
Usage: python3 src/a_d9_metrics.py [--allow-incomplete]  (incomplete: uses the k / b present, reports counts; never final)
"""
import sys, json, glob, argparse
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import a_core as A
OUT = A.ROOT / "out" / "A"
R, K, KF = 20, 10, 20
EPS = 1e-20   # total variance below this (SD < 1e-10) counts as zero: share undefined (D40, set before any metric)
K0 = {"S1": {"M0": "G2", "M2": "G2", "M1": "G2_tol9_M1", "M1r": "G2_tol9_M1r"},
      "SA6": {"M1": "G3_SA6", "M1r": "G3_SA6"}}
REF0 = {"M0": "G2", "M2": "G2", "M1": "G2_tol9_M1", "M1r": "G2_tol9_M1r"}


def npz(path):
    with np.load(path, allow_pickle=True) as z:
        return {k: z[k] for k in z.files}


def arm_array(arm, m, allow):
    """P[r, k, i] for r = b - 1 (b = 1..20), k = 0..9; returns array and mask of present cells."""
    P = np.full((R, K, 196), np.nan); idx0 = {}
    for k in range(K):
        run = K0[arm][m] if k == 0 else f"D9_{arm}_k{k}"
        for b in range(1, R + 1):
            f = OUT / run / "S1" / f"b{b:03d}.npz"
            if not f.exists():
                if allow: continue
                raise FileNotFoundError(f)
            z = npz(f)
            if b in idx0: assert np.array_equal(z["idx"], idx0[b]), (arm, m, k, b, "resample differs")
            else: idx0[b] = z["idx"]
            P[b - 1, k] = z[f"pred_{m}"]
    return P


def components(P):
    """Per patient (s2_seed, s2_sample, share) from a complete R x K x n array."""
    Rr, Kk, n = P.shape
    mr = P.mean(1); mg = mr.mean(0)
    msb = Kk * ((mr - mg) ** 2).sum(0) / (Rr - 1)
    msw = ((P - mr[:, None, :]) ** 2).sum((0, 1)) / (Rr * (Kk - 1))
    s_seed = msw; s_samp = np.maximum(0.0, (msb - msw) / Kk)
    tot = s_seed + s_samp
    share = np.where(tot > EPS, s_seed / np.where(tot > EPS, tot, 1), np.nan)   # EPS: floating-point zero (D40)
    return s_seed, s_samp, share


def summ(x):
    x = x[np.isfinite(x)]
    return {"n": int(len(x)), "median": float(np.median(x)), "q25": float(np.percentile(x, 25)), "q75": float(np.percentile(x, 75))} if len(x) else None


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--allow-incomplete", action="store_true"); a = ap.parse_args()
    out = {"amendment": "A12", "final": not a.allow_incomplete, "seed": {}, "full_data": {}, "model_choice": {}, "checks": {}}
    for arm, models in (("S1", ["M0", "M1", "M1r", "M2"]), ("SA6", ["M1", "M1r"])):
        for m in models:
            P = arm_array(arm, m, a.allow_incomplete)
            present = np.isfinite(P[:, :, 0])
            rows = present.all(1)                                  # resamples with all K seeds
            cell = {"resamples_complete": int(rows.sum()), "cells_present": int(present.sum())}
            if rows.sum() >= 2:
                s_seed, s_samp, share = components(P[rows])
                cell.update({"seed_share": summ(share), "share_gt_0.5": float(np.nanmean(share > 0.5)),
                             "sd_seed": summ(np.sqrt(s_seed)), "sd_sample": summ(np.sqrt(s_samp)),
                             "patients_share_undefined": int(np.isnan(share).sum())})
                if m == "M0":
                    cell["M0_max_abs_seed_diff"] = float(np.nanmax(np.abs(P[rows] - P[rows][:, :1, :])))
            out["seed"][f"{arm}|{m}"] = cell
    out["checks"]["M0_seed_share_zero"] = out["seed"]["S1|M0"].get("M0_max_abs_seed_diff", 1) < 1e-12
    # full-data seeds
    for m in ["M0", "M1", "M1r", "M2"]:
        F = []
        for k in range(KF):
            f = OUT / (REF0[m] if k == 0 else (f"D9_S1_k{k}" if k <= 9 else f"D9_ref_k{k}")) / "ref" / "b000.npz"
            if f.exists(): F.append(npz(f)[f"pred_{m}"])
            elif not a.allow_incomplete: raise FileNotFoundError(f)
        F = np.array(F)
        out["full_data"][m] = {"seeds_present": int(len(F)), "sd_over_seeds": summ(F.std(0, ddof=1)) if len(F) > 1 else None,
                               "max_sd": float(F.std(0, ddof=1).max()) if len(F) > 1 else None}
    # model choice on stored B = 200 (primary S1; SA6 for M1/M1r)
    def b200(run, m):
        return np.array([npz(OUT / run / "S1" / f"b{b:03d}.npz")[f"pred_{m}"] for b in range(1, 201)])
    P0, P2 = b200("G2", "M0"), b200("G2", "M2")
    P1, P1r = b200("G2_tol9_M1", "M1"), b200("G2_tol9_M1r", "M1r")
    S1, S1r = b200("G3_SA6", "M1"), b200("G3_SA6", "M1r")
    pair = lambda X, Y: summ(np.abs(X - Y).mean(0))
    out["model_choice"]["S1"] = {"M0-M1": pair(P0, P1), "M0-M2": pair(P0, P2), "M1-M2": pair(P1, P2), "M0-M1r": pair(P0, P1r), "M1r-M2": pair(P1r, P2)}
    out["model_choice"]["SA6"] = {"M0-M1": pair(P0, S1), "M1-M2": pair(S1, P2), "M0-M1r": pair(P0, S1r), "M1r-M2": pair(S1r, P2)}
    ref = {m: npz(OUT / REF0[m] / "ref" / "b000.npz")[f"pred_{m}"] for m in REF0}
    fam = np.array([ref["M0"], ref["M1"], ref["M2"]]); spread = fam.max(0) - fam.min(0)
    fam_r = np.array([ref["M0"], ref["M1r"], ref["M2"]]); spread_r = fam_r.max(0) - fam_r.min(0)
    out["model_choice"]["Lee_full_data"] = {"families": ["M0", "M1", "M2"], "share_spread_gt_0.10": float((spread > 0.10).mean()),
                                            "share_spread_gt_0.05": float((spread > 0.05).mean()),
                                            "secondary_with_M1r": {"share_gt_0.10": float((spread_r > 0.10).mean()), "share_gt_0.05": float((spread_r > 0.05).mean())}}
    od = OUT / "D9"; od.mkdir(parents=True, exist_ok=True)
    (od / ("d9_metrics.json" if out["final"] else "d9_metrics_partial.json")).write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
