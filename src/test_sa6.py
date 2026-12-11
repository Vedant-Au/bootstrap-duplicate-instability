# Session 16 record: ran in the cloud workspace (paths /home/claude/...); kept as the A9 code-check script. See A9 item 2 and D34.
"""A9 checks for the SA6 code change (session 16). Run from hml_dev."""
import sys, importlib.util, time, json
import numpy as np
sys.path.insert(0, "src")
import run_A as R, a_core as A
spec = importlib.util.spec_from_file_location("a_core_old", "/home/claude/hml/src/a_core.py")
OLD = importlib.util.module_from_spec(spec); spec.loader.exec_module(OLD)
out = {}
cfg = R.load_cfg("configs/G3_SA6.yaml"); R._init(cfg); G = R.G
for b in (1, 2):
    idx = R.resample_indices("S1", b)
    top = A.variance_top_k(G["Xg"][idx], 1000); Xr = np.hstack([G["Xc"], G["Xg"][:, top]])
    t, e = G["t"], G["e"]; kw = dict(n_clin=5, l1_ratio=0.5, repeats=3, folds=5, seed=10**6 + b, max_iter=10**6, tol=1e-9)
    p_old, i_old = OLD.fit_predict_coxnet(Xr[idx], t[idx], e[idx], Xr, **kw)
    p_new, i_new = A.fit_predict_coxnet(Xr[idx], t[idx], e[idx], Xr, **kw)              # groups=None
    p_grp, i_grp = A.fit_predict_coxnet(Xr[idx], t[idx], e[idx], Xr, groups=idx, **kw)  # SA6
    # fold structure under SA6
    from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold
    fs = [(len(va), int(e[idx][va].sum()), len(np.unique(idx[va]))) for tr, va in
          StratifiedGroupKFold(5, shuffle=True, random_state=10**6 + b).split(idx, e[idx], idx)]
    leak = [len(np.intersect1d(idx[tr], idx[va])) for tr, va in
            StratifiedKFold(5, shuffle=True, random_state=10**6 + b).split(idx, e[idx])]
    out[f"S1_b{b}_M1r"] = {"groups_None_vs_old_maxabs": float(np.abs(p_new - p_old).max()),
                           "same_alpha_index_None_vs_old": i_new["alpha_index"] == i_old["alpha_index"],
                           "primary_alpha_index": i_old["alpha_index"], "sa6_alpha_index": i_grp["alpha_index"],
                           "sa6_folds_(rows,events,patients)": fs,
                           "primary_folds_patients_in_both_train_and_val": leak}
# _cv_groups: reference and subsamples get None
R.G["cfg"]["dup_aware_cv"] = True
out["cv_groups_ref_is_None"] = R._cv_groups(R.resample_indices("ref", 0)) is None
out["cv_groups_S3_is_None"] = R._cv_groups(R.resample_indices("S3", 1)) is None
out["cv_groups_S1_is_idx"] = R._cv_groups(R.resample_indices("S1", 1)) is not None
print(json.dumps(out, indent=1, default=int))
