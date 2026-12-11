"""Gate G0 (docs/02b_protocol_A.md §11): time ONE S1 resample of each core pipeline.
No metric is computed and no prediction is summarised or printed (protocol G0).
Usage:  python3 src/g0_timing.py [M0 M1r M2 M1]
"""
import sys, time, json, resource, platform, os
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import a_core as A

which = sys.argv[1:] or ["M0", "M1r", "M2", "M1"]
Xc, Xg, t, e, e5 = A.load_data("tdm")
n = len(t)
b = 1
rng = np.random.default_rng(20261004 + b)
idx = A.stratified_resample(e5, n, True, rng)           # S1: bootstrap(n), event-stratified
inner_seed = 10**6 + b
Xc_np, Xg_np = Xc.to_numpy(), Xg.to_numpy()
out_path = A.ROOT / "out" / "g0_timings.json"
res = json.loads(out_path.read_text()) if out_path.exists() else {}
res["_meta"] = {"machine": platform.machine(), "cpus": os.cpu_count(), "python": platform.python_version(),
                "n": int(n), "resample": "S1 b=1", "events_in_resample_5y": int(e5[idx].sum())}

for m in which:
    t0 = time.perf_counter()
    if m == "M0":
        _, info = A.fit_predict_M0(Xc_np[idx], t[idx], e[idx], Xc_np)
    elif m in ("M1", "M1r"):
        if m == "M1":
            Xall = np.hstack([Xc_np, Xg_np])
        else:
            top = A.variance_top_k(Xg_np[idx], 1000)
            Xall = np.hstack([Xc_np, Xg_np[:, top]])
        _, info = A.fit_predict_coxnet(Xall[idx], t[idx], e[idx], Xall, n_clin=Xc_np.shape[1],
                                       l1_ratio=0.5, repeats=3, folds=5, seed=inner_seed)
        info = {"n_selected_is_recorded_not_reported": True}
    elif m == "M2":
        top = A.variance_top_k(Xg_np[idx], 1000)
        Xall = np.hstack([Xc_np, Xg_np[:, top]])
        _, info = A.fit_predict_M2(Xall[idx], t[idx], e[idx], Xall, seed=inner_seed, n_jobs=4)
    secs = time.perf_counter() - t0
    peak_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
    res[m] = {"seconds": round(secs, 1), "peak_rss_mb_process_so_far": round(peak_mb)}
    out_path.write_text(json.dumps(res, indent=2))
    print(m, "seconds", round(secs, 1), "peak RSS MB", round(peak_mb), flush=True)
