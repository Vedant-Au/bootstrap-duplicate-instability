"""A15 item 7: code checks before any SA8 fit. Written 12 Oct 2026 (session 24).
  1. defaults unchanged: run_A's _fit for M0 and M2 on G2 ref and S1/S3 b = 1-2 equals the stored G2 files (<= 1e-12),
     and the resample indices and top-1,000 probes are the stored ones;
  2. M2t with the grid forced to {(15, 'sqrt')} equals M2 (<= 1e-12);
  3. the inner Uno score equals scikit-survival's concordance_index_ipcw on an untied fold (<= 1e-12);
  4. max_features resolves to 31 ('sqrt') and 100 (0.1) with p = 1,005;
  5. the duplicate-aware split puts every patient in exactly one validation fold;
  6. the config grid is A15's grid in order.
  --timing: wall time of one full-grid M2t fit on S1 b = 1 and S3 b = 1. Prints seconds only (never the chosen point).
Writes out/A/SA8_M2t/test_a15.json (checks) or prints timings."""
import sys, json, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import a_core as A
import a_metrics as AM
import run_A as RA
from sksurv.ensemble import RandomSurvivalForest
from sksurv.metrics import concordance_index_ipcw
from sksurv.util import Surv

g2 = RA.load_cfg(A.ROOT / "configs" / "G2.yaml")
sa8 = RA.load_cfg(A.ROOT / "configs" / "SA8_M2t.yaml")
RA._init(g2)
Gd = RA.G
res = {}


def setup(scheme, b):
    idx = RA.resample_indices(scheme, b)
    top = A.variance_top_k(Gd["Xg"][idx], g2["top_k"])
    return idx, top, np.hstack([Gd["Xc"], Gd["Xg"][:, top]])


if "--timing" in sys.argv:
    nj = int(sys.argv[sys.argv.index("--n-jobs") + 1]) if "--n-jobs" in sys.argv else 1
    for scheme, b in (("S3", 1), ("S1", 1)):
        idx, top, Xr = setup(scheme, b)
        t0 = time.perf_counter()
        A.fit_predict_M2t(Xr[idx], Gd["t"][idx], Gd["e"][idx], Xr, seed=g2["seed_inner_base"] + b, n_jobs=nj)
        print(json.dumps({"scheme": scheme, "b": b, "n_jobs": nj, "secs": round(time.perf_counter() - t0, 1)}))
    sys.exit()

# 1. defaults unchanged
d1 = []
for scheme, b in (("ref", 0), ("S1", 1), ("S1", 2), ("S3", 1), ("S3", 2)):
    z = np.load(RA.fpath(g2, scheme, b), allow_pickle=True)
    idx, top, Xr = setup(scheme, b)
    assert np.array_equal(idx, z["idx"]) and np.array_equal(top, z["top_k_probes"]), (scheme, b)
    for m in ("M0", "M2"):
        pred, _ = RA._fit(m, idx, Xr, g2["seed_inner_base"] + b)
        d1.append(float(np.max(np.abs(pred - z[f"pred_{m}"]))))
res["1_defaults_max_abs_diff"] = max(d1)

# 2. forced grid = M2
d2 = []
for scheme, b in (("S1", 1), ("S3", 1)):
    z = np.load(RA.fpath(g2, scheme, b), allow_pickle=True)
    idx, top, Xr = setup(scheme, b)
    pred, info = A.fit_predict_M2t(Xr[idx], Gd["t"][idx], Gd["e"][idx], Xr, seed=g2["seed_inner_base"] + b,
                                   grid=[(15, "sqrt")])
    d2.append(float(np.max(np.abs(pred - z["pred_M2"]))))
res["2_forced_grid_vs_M2_max_abs_diff"] = max(d2)

# 3. Uno fold score vs sksurv (S3 b = 1, first fold, stored G2 M2 risks as scores)
idx, top, Xr = setup("S3", 1)
t, e = Gd["t"][idx], Gd["e"][idx]
tr, va = A.m2t_folds(e, g2["seed_inner_base"] + 1)[0]
score = np.load(RA.fpath(g2, "S3", 1), allow_pickle=True)["pred_M2"][idx][va]
assert len(np.unique(score)) == len(score), "tied scores in the test fold"
ours = A.m2t_fold_score(t[va], e[va], score, AM.km_censoring(t, e))
sk = concordance_index_ipcw(Surv.from_arrays(e, t), Surv.from_arrays(e[va], t[va]), score, tau=A.HORIZON)[0]
res["3_uno_vs_sksurv_abs_diff"] = abs(ours - sk)
res["3_fold_n"] = int(len(va))

# 4. max_features
mf = {}
for m in ("sqrt", 0.1):
    rsf = RandomSurvivalForest(n_estimators=2, max_features=m, min_samples_leaf=15, random_state=0).fit(
        Xr[idx], Surv.from_arrays(e, t))
    mf[str(m)] = int(rsf.estimators_[0].max_features_)
res["4_p"] = int(Xr.shape[1]); res["4_max_features"] = mf

# 5. duplicate-aware split on S1 b = 1
idx1, _, _ = setup("S1", 1)
sp = A.m2t_folds(Gd["e"][idx1], g2["seed_inner_base"] + 1, groups=idx1)
owner = {}
for f, (_, va) in enumerate(sp):
    for p in np.unique(idx1[va]):
        owner.setdefault(int(p), set()).add(f)
res["5_patients"] = len(owner); res["5_max_folds_per_patient"] = max(len(v) for v in owner.values())
res["5_ordinary_split_patients_in_2plus_val_folds"] = int(sum(
    len({f for f, (_, va) in enumerate(A.m2t_folds(Gd["e"][idx1], g2["seed_inner_base"] + 1)) if p in idx1[va]}) > 1
    for p in owner))

# 6. config grid
grid = [(int(a), (b if b == "sqrt" else float(b))) for a, b in sa8["m2t"]["grid"]]
res["6_grid_matches"] = grid == A.M2T_GRID

ok = (res["1_defaults_max_abs_diff"] <= 1e-12 and res["2_forced_grid_vs_M2_max_abs_diff"] <= 1e-12
      and res["3_uno_vs_sksurv_abs_diff"] <= 1e-12 and mf == {"sqrt": 31, "0.1": 100} and res["4_p"] == 1005
      and res["5_max_folds_per_patient"] == 1 and res["6_grid_matches"])
res["pass"] = bool(ok)
res["utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
out = A.ROOT / "out" / "A" / "SA8_M2t"; out.mkdir(parents=True, exist_ok=True)
(out / "test_a15.json").write_text(json.dumps(res, indent=1))
print(json.dumps(res, indent=1))
