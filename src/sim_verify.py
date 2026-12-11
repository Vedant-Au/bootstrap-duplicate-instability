"""Independent verifier for src/sim_metrics.py (A16 P). Written 13 Oct 2026 (session 26) before either script was run
on simulation output. Different code path: pandas long tables built straight from the .npz files, its own
truth/estimate selection, and its own formulas, written without copying sim_metrics' functions. It recomputes
P.1 (bias, relative bias and its MCSE, RMSE), P.3 ratio difference, P.4 ranking share and P.5 verdicts for every cell
and compares with sim_metrics_R<R>.json (tolerance 1e-12 absolute on every number; verdicts must match).

  python3 -m src.sim_verify [--R 50]
"""
import sys, json, argparse
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SIM = ROOT / "out" / "SIM"


def first_ok(paths, model, k):
    out = []
    for p in sorted(paths, key=lambda x: int(x.stem[1:])):
        z = np.load(p)
        key = "status_" + model
        if key in z.files and z[key].item() != "excluded":
            out.append(np.array(z["pred_" + model]))
        if len(out) == k:
            break
    if len(out) != k:
        raise SystemExit(f"not enough fits: {paths[0].parent} {model} {len(out)}")
    return np.stack(out)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--R", type=int, default=50); a = ap.parse_args()
    R, J, B, n = a.R, 500, 100, 196
    ref = json.loads((SIM / "metrics" / f"sim_metrics_R{R}.json").read_text())
    truth_paths = list((SIM / "truth").glob("j*.npz"))
    rows = []
    for m in ("M0", "M1", "M2"):
        TM = first_ok(truth_paths, m, J)
        for r in range(1, R + 1):
            z = np.load(SIM / "core" / f"r{r:03d}" / "ref" / "b000.npz")
            if z["status_" + m].item() == "excluded":
                continue
            p0 = np.array(z["pred_" + m])
            block = TM[:, (r - 1) * n: r * n]
            rows.append({"r": r, "model": m, "scheme": "true", "avg": np.mean(np.mean(np.abs(block - p0[None, :]), axis=0))})
            for s in (["S1", "S3", "S1g"] if m == "M1" else ["S1", "S3"]):
                E = first_ok(list((SIM / "core" / f"r{r:03d}" / s).glob("b*.npz")), m, B)
                rows.append({"r": r, "model": m, "scheme": s, "avg": np.mean(np.mean(np.abs(E - p0[None, :]), axis=0))})
    df = pd.DataFrame(rows)
    wide = df.pivot_table(index=["r", "model"], columns="scheme", values="avg").reset_index()
    checks, worst = [], 0.0

    def cmp(name, mine, theirs):
        nonlocal worst
        d = abs(float(mine) - float(theirs)); worst = max(worst, d)
        checks.append({"what": name, "verifier": float(mine), "sim_metrics": float(theirs), "abs_diff": d, "pass": d <= 1e-12})

    for key, cell in ref["cells"].items():
        s, m = key.split("|")
        w = wide[wide.model == m].dropna(subset=[s, "true"])
        est, tru = w[s].to_numpy(), w["true"].to_numpy()
        dd = est - tru; Rn = len(dd)
        rb = dd.sum() / tru.sum()
        # delta method written out from the gradient of g(mD, mT) = mD / mT
        grad = np.array([1 / tru.mean(), -dd.mean() / tru.mean() ** 2])
        S = np.cov(np.vstack([dd, tru]), ddof=1)
        se_rb = np.sqrt(grad @ S @ grad / Rn)
        P1 = cell["P1"]
        cmp(f"{key} bias", dd.mean(), P1["bias"]); cmp(f"{key} rel_bias", rb, P1["rel_bias"])
        cmp(f"{key} MCSE_rel_bias", se_rb, P1["MCSE_rel_bias"]); cmp(f"{key} RMSE", np.sqrt((dd ** 2).mean()), P1["RMSE"])
        cmp(f"{key} MCSE_bias", dd.std(ddof=1) / np.sqrt(Rn), P1["MCSE_bias"])
    W = {m: wide[wide.model == m].set_index("r") for m in ("M0", "M1", "M2")}
    rs = sorted(set(W["M0"].index) & set(W["M1"].index) & set(W["M2"].index))
    for s in ("S1", "S3", "S1g"):
        col = lambda m: W[m].loc[rs, s if (m == "M1" or s != "S1g") else "S1"].to_numpy()
        er = col("M1") / col("M0"); tr = W["M1"].loc[rs, "true"].to_numpy() / W["M0"].loc[rs, "true"].to_numpy()
        cmp(f"P3 {s} mean diff", np.mean(er - tr), ref["P3_P4"][s]["P3_mean_ratio_diff"])
        est_rank = np.argsort(np.column_stack([col("M0"), col("M1"), col("M2")]), axis=1, kind="stable")
        tru_rank = np.argsort(np.column_stack([W[m].loc[rs, "true"].to_numpy() for m in ("M0", "M1", "M2")]), axis=1, kind="stable")
        cmp(f"P4 {s} share", np.mean((est_rank == tru_rank).all(axis=1)), ref["P3_P4"][s]["P4_share_ranking_equal"])
    for key, v in ref["P5"].items():
        m, pair = key.split("|"); A_, B_ = pair.split("_vs_")
        w = W[m].loc[rs]
        d = (w[A_] - w["true"]).abs() - (w[B_] - w["true"]).abs()
        se = d.std(ddof=1) / np.sqrt(len(d))
        verdict = "A closer" if d.mean() < -2 * se else ("B closer" if d.mean() > 2 * se else "not resolved")
        cmp(f"P5 {key} mean_d", d.mean(), v["mean_d"])
        checks.append({"what": f"P5 {key} verdict", "verifier": verdict, "sim_metrics": v["verdict"], "pass": verdict == v["verdict"]})
    ok = all(c["pass"] for c in checks)
    out = {"R": R, "n_checks": len(checks), "worst_abs_diff": worst, "all_pass": ok, "checks": checks}
    (SIM / "metrics" / f"sim_verification_R{R}.json").write_text(json.dumps(out, indent=1))
    print(json.dumps({k: out[k] for k in ("R", "n_checks", "worst_abs_diff", "all_pass")}))


if __name__ == "__main__":
    main()
