"""Rule 3 error-layer checks for G2 (session 15). Independent code path: reads the .npz files directly
(not the parquet tables, not a_g2_metrics.py). Writes out/A/G2/g2_verification.json."""
import sys, json, glob
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import a_core as A, a_metrics as AM
from sksurv.metrics import concordance_index_ipcw
from sksurv.util import Surv
ROOT = A.ROOT / "out" / "A"
SRC = {"M0": "G2", "M2": "G2", "M1": "G2_tol9_M1", "M1r": "G2_tol9_M1r"}
def load(run, s, m):
    fs = sorted(glob.glob(str(ROOT / run / s / "b*.npz")))
    Z = []
    for f in fs:                                  # read fully and close (NpzFile keeps the file open)
        with np.load(f, allow_pickle=True) as z:
            Z.append({k: z[k] for k in z.files})
    return np.array([z[f"pred_{m}"] for z in Z]), Z
out = {}
# 1. average MAPE, max MAPE and CII@T1 recomputed from npz
ref = {m: load(SRC[m], "ref", m)[0][0] for m in SRC}
rec = {}
for s in ("S1", "S3"):
    for m in SRC:
        M, Z = load(SRC[m], s, m)
        d = np.abs(M - ref[m])
        rec[f"{s}|{m}"] = {"B": len(M), "avg_MAPE": float(d.mean()), "max_MAPE": float(d.mean(0).max()),
                           "CII_T1_mean": float(((M >= 0.10) != (ref[m] >= 0.10)).mean())}
met = json.loads((ROOT / "G2" / "g2_metrics.json").read_text())["cells"]
out["recompute_vs_metrics_script"] = {k: {kk: [v[kk], met[k][kk], abs(v[kk] - met[k][kk])] for kk in ("avg_MAPE", "max_MAPE", "CII_T1_mean")} | {"B": v["B"]} for k, v in rec.items()}
out["recompute_max_abs_discrepancy"] = max(abs(v[kk] - met[k][kk]) for k, v in rec.items() for kk in ("avg_MAPE", "max_MAPE", "CII_T1_mean"))
# 2. Uno C vs sksurv on reference predictions (G from full data in both)
Xc, _, t, e, _ = A.load_data("tdm"); y = Surv.from_arrays(e, t)
out["uno_c_vs_sksurv"] = {m: [AM.uno_c(t, e, ref[m], A.HORIZON), float(concordance_index_ipcw(y, y, ref[m], tau=A.HORIZON)[0]),
                              int(len(ref[m]) - len(np.unique(ref[m])))] for m in SRC}
# 3. null-gene M1/M1r fits should equal M0 on the same resample (clinical unpenalised, genes all zero)
nullchk = {}
for s in ("S3", "S1"):
    M0, Z0 = load("G2", s, "M0")
    for m in ("M1", "M1r"):
        Mm, Zm = load(SRC[m], s, m)
        nsel = np.array([int(z[f"n_selected_{m}"]) for z in Zm])
        same_idx = all(np.array_equal(a["idx"], b["idx"]) for a, b in zip(Z0, Zm))
        k = np.flatnonzero(nsel == 0)
        diffs = [float(np.abs(Mm[i] - M0[i]).max()) for i in k]
        nullchk[f"{s}|{m}"] = {"n_null": int(len(k)), "same_resample_idx_all": same_idx,
                               "max_abs_diff_vs_M0_on_null": max(diffs) if diffs else None,
                               "avg_MAPE_nonnull_only": float(np.abs(Mm[nsel > 0] - ref[m]).mean()) if (nsel > 0).any() else None,
                               "avg_MAPE_null_only": float(np.abs(Mm[nsel == 0] - ref[m]).mean()) if (nsel == 0).any() else None}
out["null_gene_models"] = nullchk
# 4. Jaccard among pairs where both sets are non-empty (sensitivity to the empty-set convention)
rng = np.random.default_rng(20261006); jj = {}
for s in ("S1", "S3"):
    for m in ("M1", "M1r"):
        _, Zm = load(SRC[m], s, m)
        sets = [set(z[f"sel_{m}"].tolist()) for z in Zm]
        ne = [x for x in sets if x]
        pairs = [(i, j) for i in range(len(ne)) for j in range(i + 1, len(ne))]
        sel = [pairs[i] for i in rng.choice(len(pairs), min(2000, len(pairs)), replace=False)]
        J = [len(ne[i] & ne[j]) / len(ne[i] | ne[j]) for i, j in sel]
        jj[f"{s}|{m}"] = {"n_nonempty": len(ne), "median_J_nonempty_pairs": float(np.median(J))}
out["jaccard_nonempty_only"] = jj
# 5. archival default-tol M1/M1r (A8 item 3): how much would solver tolerance have changed metric 1?
arch = {}
for s in ("S1", "S3"):
    for m in ("M1", "M1r"):
        Md, Zd = load("G2", s, m); M9, Z9 = load(SRC[m], s, m)
        refd = load("G2", "ref", m)[0][0]
        arch[f"{s}|{m}"] = {"avg_MAPE_default_tol": float(np.abs(Md - refd).mean()), "avg_MAPE_tol1e-9": float(np.abs(M9 - ref[m]).mean()),
                            "share_resamples_alpha_index_differs": float(np.mean([int(a[f"alpha_index_{m}"]) != int(b[f"alpha_index_{m}"]) for a, b in zip(Zd, Z9)])),
                            "median_max_abs_pred_diff": float(np.median(np.abs(Md - M9).max(1)))}
out["default_tol_archive"] = arch
(ROOT / "G2" / "g2_verification.json").write_text(json.dumps(out, indent=1))
print(json.dumps(out, indent=1))
