# Session 16 record: ran in the cloud workspace (paths /home/claude/...); kept as the A9 code-check script. See A9 item 2 and D34.
"""Session 16: where does sksurv's 'overflow encountered in exp' (baseline survival) come from? S1 b=1, 2, M1r, primary CV."""
import sys, warnings, json
import numpy as np
sys.path.insert(0, "src")
import run_A as R, a_core as A
cfg = R.load_cfg("configs/G3_SA6.yaml"); R._init(cfg); G = R.G
res = {}
for b in (1, 2):
    idx = R.resample_indices("S1", b)
    top = A.variance_top_k(G["Xg"][idx], 1000); Xr = np.hstack([G["Xc"], G["Xg"][:, top]])
    t, e = G["t"], G["e"]
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        alpha, model, sc = A.tune_coxnet_cv(Xr[idx], t[idx], e[idx], 5, 0.5, 3, 5, 10**6 + b, max_iter=10**6, tol=1e-9)
    j = int(np.argmin(np.abs(model.alphas_ - alpha)))
    bad = []
    for k, bm in enumerate(model._baseline_models):
        S = bm.baseline_survival_.y
        if not (np.all(np.isfinite(S)) and S.min() >= 0 and S.max() <= 1 + 1e-12):
            bad.append(k)
    res[b] = {"warnings": sorted({str(x.message) for x in w}), "n_alphas": len(model.alphas_), "selected_index": j,
              "alpha_indices_with_invalid_baseline": bad, "selected_is_valid": j not in bad}
print(json.dumps(res, indent=1))
