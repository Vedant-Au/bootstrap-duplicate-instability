"""Simulation driver (protocol §12; A16 M/E; A17). Fits and STORES predictions only; no performance measure here.
Written 13 Oct 2026 (session 26), after A16/A17 and the DGM checks, before any simulation fit.

Tasks (one .npz each, written atomically; resumable chunks because device calls are capped at ~170 s):
  truth j  : M0, M1, M2 fitted on truth sample j (n = 196, regenerated from its seed), predicting the pooled
             19,600 patients of D_1..D_100 (A16 E "Implementation"). Inner seed 2*10^6 + j.
  ref r    : M0, M1, M2 fitted on all of D_r (the reference M^(0,r)), predicting D_r. Inner seed 10^6 + 1000 r.
  S1/S3 r b: event-stratified resample of D_r, rng = default_rng(SeedSequence([r, b])); predicts D_r.
  S1g r b  : the same S1 resample; M1 only, inner folds grouped by patient (A9 item 2 / SA6 rule).
A5 applies: a fit that warns about convergence or gives non-finite predictions is refitted once with doubled
iterations; still failing = excluded and topped up with b = B+1, ... (j = J+1, ... for truth) for that model only.

  python3 -m src.sim_run --task truth [--workers 3] [--budget 158]
  python3 -m src.sim_run --task core --r-range 1:50 [--workers 3]
  python3 -m src.sim_run --task status
  python3 -m src.sim_run --task core --r-range 1:40 --skip-stragglers   # execution only: leave >cap tasks to the cloud
  python3 -m src.sim_run --task timing        # A16: r = 1, b = 1..5, all schemes; timings only, predictions discarded
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import sys, time, json, argparse, hashlib, warnings, platform, io
from pathlib import Path
import multiprocessing as mp
import numpy as np
import yaml
from sklearn.exceptions import ConvergenceWarning

sys.path.insert(0, str(Path(__file__).resolve().parent))
import a_core as A
import sim_dgm as D

CFG_PATH = A.ROOT / "configs" / "SIM_core.yaml"
OUT = A.ROOT / "out" / "SIM"
W = {}                                                     # per-worker cache


def load_cfg(path=CFG_PATH):
    raw = Path(path).read_bytes()
    c = yaml.safe_load(raw); c["_sha256"] = hashlib.sha256(raw).hexdigest()
    return c


# ---------------------------------------------------------------- fitters (thin wrappers on a_core, as run_A._fit)
def fit_one(m, c, Xc_dev, X1_dev, t_dev, e_dev, Xc_pred, X1_pred, inner, groups=None, scale=1):
    """Same calls and settings as run_A._fit for M0, M1 (here X1 = clinical + 1,000 genes) and M2."""
    cx = c["coxnet"]
    if m == "M0":
        return A.fit_predict_M0(Xc_dev, t_dev, e_dev, Xc_pred, n_iter=c["m0"]["n_iter"] * scale)
    if m == "M1":
        return A.fit_predict_coxnet(X1_dev, t_dev, e_dev, X1_pred, n_clin=Xc_dev.shape[1], l1_ratio=c["l1_ratio"],
                                    repeats=c["cv_repeats"], folds=c["cv_folds"], seed=inner,
                                    max_iter=cx["max_iter"] * scale, tol=cx["tol"], n_jobs=cx.get("n_jobs", 1), groups=groups,
                                    lambda_rule="min")
    if m == "M2":
        r = c["rsf"]
        return A.fit_predict_M2(X1_dev, t_dev, e_dev, X1_pred, seed=inner, n_estimators=r["n_estimators"],
                                min_samples_leaf=r["min_samples_leaf"], n_jobs=r["n_jobs"])
    raise ValueError(m)


def fit_with_retry(m, c, args, inner, groups=None):
    """A5, exactly as run_A.fit_with_retry."""
    notes = []
    for attempt, scale in ((1, 1), (2, 2)):
        t0 = time.perf_counter()
        try:
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always")
                pred, info = fit_one(m, c, *args, inner, groups=groups, scale=scale)
            conv = [str(x.message)[:120] for x in w
                    if issubclass(x.category, ConvergenceWarning) or "converge" in str(x.message).lower()]
            ok = (not conv) and bool(np.all(np.isfinite(pred)))
            notes += conv if conv else ([] if ok else ["non-finite predictions"])
        except Exception as ex:
            pred, info, ok = np.full(len(args[4]), np.nan), {}, False
            notes.append(f"{type(ex).__name__}: {str(ex)[:120]}")
        secs = time.perf_counter() - t0
        if ok:
            return pred, info, ("ok" if attempt == 1 else "ok_refit"), notes, secs
    return np.full(len(args[4]), np.nan), {}, "excluded", notes, secs


# ---------------------------------------------------------------- data
def load_dev(r):
    z = np.load(D.DATA_DIR / f"D_r{r:03d}.npz")
    Xc, G = z["Xc"], z["G"]
    t, e = z["time"], z["event"].astype(bool)
    return {"Xc": Xc, "X1": np.hstack([Xc, G]), "t": t, "e": e, "e5": e & (t <= A.HORIZON)}


def resample_indices(r, scheme, b, e5):
    n = len(e5)
    if scheme == "ref":
        return np.arange(n)
    size, repl = A.SCHEMES["S1" if scheme == "S1g" else scheme]
    rng = np.random.default_rng(np.random.SeedSequence([r, b]))
    return A.stratified_resample(e5, size(n), repl, rng)


def s1g_groups(idx):
    """A16 M.1: inner folds grouped by patient (all copies in one fold), as run_A._cv_groups with dup_aware_cv."""
    return idx if len(np.unique(idx)) < len(idx) else None


def _init(c):
    W["cfg"] = c
    W["P"] = None


def _pool():
    if "Xc_pool" not in W:
        ds = [load_dev(r) for r in range(1, D.R_MAX + 1)]
        W["Xc_pool"] = np.vstack([d["Xc"] for d in ds]); W["X1_pool"] = np.vstack([d["X1"] for d in ds])
    return W["Xc_pool"], W["X1_pool"]


def _save(path, rec):
    path.parent.mkdir(parents=True, exist_ok=True)
    buf = io.BytesIO(); np.savez(buf, **rec)
    tmp = path.with_suffix(".tmp"); tmp.write_bytes(buf.getvalue()); os.replace(tmp, path)


def _machine():
    return f"{platform.node()}|{platform.machine()}|py{platform.python_version()}"


def _store_fit(rec, m, pred, info, status, notes, secs):
    rec[f"pred_{m}"] = pred; rec[f"status_{m}"] = status; rec[f"notes_{m}"] = json.dumps(notes); rec[f"secs_{m}"] = secs
    if m == "M1" and info:
        rec[f"sel_{m}"] = np.asarray(info["selected"], np.int32)
        for k in ("alpha", "alpha_index", "n_alphas", "n_selected"):
            rec[f"{k}_{m}"] = info[k]


# ---------------------------------------------------------------- tasks
def tpath(task):
    if task[0] == "truth":
        return OUT / "truth" / f"j{task[1]:03d}.npz"
    _, r, scheme, b, _ = task
    return OUT / "core" / f"r{r:03d}" / scheme / f"b{b:03d}.npz"


def _marker(task):
    """Execution only (session 26): a task started but never finished leaves this marker; --skip-stragglers then leaves
    it for a machine without the ~170 s device-call cap (results are unaffected: same task, same seeds)."""
    if task[0] == "truth":
        return OUT / "_started" / f"truth_j{task[1]:03d}"
    return OUT / "_started" / f"r{task[1]:03d}_{task[2]}_b{task[3]:03d}"


def run_task(arg):
    task, deadline, store = arg
    c = W["cfg"]
    kind = task[0] if task[0] == "truth" else task[2]
    est = c["est_seconds"].get(kind, 60)
    if deadline is not None and time.time() + est > deadline:
        return ("skipped", task)
    if store:                                              # straggler marker (execution only, as run_A A8)
        mk = _marker(task); mk.parent.mkdir(parents=True, exist_ok=True); mk.touch()
    t_start = time.perf_counter()
    if task[0] == "truth":
        _, j, models = task
        if W["P"] is None:
            W["P"] = D.load_params()
        s = D.truth_sample(j, W["P"])
        Xc, X1 = s["Xc"], np.hstack([s["Xc"], s["G"]])
        t, e = s["time"], s["event"].astype(bool)
        Xc_p, X1_p = _pool()
        inner = c["seed_truth_inner_base"] + j
        rec = {"j": j, "inner_seed": inner, "models": np.array(models), "config_sha256": c["_sha256"], "machine": _machine(),
               "data_sha256": hashlib.sha256(b"".join(np.ascontiguousarray(a).tobytes() for a in (Xc, s["G"], t, e))).hexdigest(),
               "n_events": int(e.sum()), "n_events_5y": int((e & (t <= A.HORIZON)).sum())}
        for m in models:
            _store_fit(rec, m, *fit_with_retry(m, c, (Xc, X1, t, e, Xc_p, X1_p), inner))
    else:
        _, r, scheme, b, models = task
        d = load_dev(r)
        idx = resample_indices(r, scheme, b, d["e5"])
        inner = c["seed_inner_base"] + 1000 * r + b
        groups = s1g_groups(idx) if scheme == "S1g" else None
        if scheme == "S1g":
            assert groups is not None and models == ["M1"]
        rec = {"r": r, "scheme": scheme, "b": b, "idx": idx, "inbag": np.bincount(idx, minlength=len(d["t"])),
               "inner_seed": inner, "models": np.array(models), "config_sha256": c["_sha256"], "machine": _machine()}
        args = (d["Xc"][idx], d["X1"][idx], d["t"][idx], d["e"][idx], d["Xc"], d["X1"])
        for m in models:
            _store_fit(rec, m, *fit_with_retry(m, c, args, inner, groups=groups))
    rec["secs_total"] = time.perf_counter() - t_start
    if store:
        _save(tpath(task), rec)
    st = {m: str(rec[f"status_{m}"]) for m in task[-1]}
    return ("done", task, st, round(rec["secs_total"], 1), {m: round(float(rec[f"secs_{m}"]), 1) for m in task[-1]})


def _status_of(p, models):
    z = np.load(p, allow_pickle=False)
    return {m: str(z[f"status_{m}"]) for m in models if f"status_{m}" in z.files}


def _topup(paths_by_b, B, models):
    """A5 top-up, as run_A.todo_list: once 1..B exist, a model with k exclusions gets k further indices."""
    if not all(paths_by_b(b).exists() for b in range(1, B + 1)):
        return []
    good = {m: 0 for m in models}; b = 1
    while paths_by_b(b).exists():
        for m, st in _status_of(paths_by_b(b), models).items():
            good[m] += st != "excluded"
        b += 1
    short = [m for m in models if good[m] < B]
    extra = max([B - good[m] for m in short], default=0)
    return [(b + k, [m for m in short if good[m] + k < B]) for k in range(extra)]


def todo_truth(c):
    J, models = c["J"], c["models"]
    p = lambda j: tpath(("truth", j, models))
    tasks = [("truth", j, models) for j in range(1, J + 1) if not p(j).exists()]
    tasks += [("truth", j, ms) for j, ms in _topup(p, J, models)]
    return tasks


def todo_core(c, r_lo, r_hi):
    B, models = c["B"], c["models"]
    tasks = []
    schemes = c["schemes"] + (["S1g"] if c.get("s1g") else [])
    for r in range(r_lo, r_hi + 1):
        if not tpath(("rep", r, "ref", 0, models)).exists():
            tasks.append(("rep", r, "ref", 0, models))
        for b in range(1, B + 1):
            for s in schemes:
                ms = ["M1"] if s == "S1g" else models
                if not tpath(("rep", r, s, b, ms)).exists():
                    tasks.append(("rep", r, s, b, ms))
        for s in schemes:
            ms = ["M1"] if s == "S1g" else models
            p = lambda b, s=s, ms=ms: tpath(("rep", r, s, b, ms))
            tasks += [("rep", r, s, bb, mm) for bb, mm in _topup(p, B, ms)]
    return tasks


def chunk(c, tasks, budget, workers, label, store=True):
    t0 = time.time(); deadline = t0 + budget
    if not tasks:
        print(json.dumps({"chunk": label, "nothing_to_do": True})); return []
    done, skipped, lost = [], 0, False
    if workers == 1:                                       # in-process (execution only): allows joblib inside the fit
        _init(c)
        for tk in tasks:
            res = run_task((tk, deadline, store))
            if res[0] == "done":
                done.append(res[1:])
            else:
                skipped += 1
        tasks = []
    ctx = mp.get_context("fork")
    pool = ctx.Pool(max(workers, 1), initializer=_init, initargs=(c,))
    it = pool.imap_unordered(run_task, [(tk, deadline, store) for tk in tasks], chunksize=1)
    while tasks:
        try:
            res = it.next(timeout=max(1.0, deadline + 14 - time.time()))
        except StopIteration:
            break
        except mp.TimeoutError:
            lost = True; break
        if res[0] == "done":
            done.append(res[1:])
        else:
            skipped += 1
    pool.terminate(); pool.join()
    log = {"utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "label": label, "config_sha256": c["_sha256"],
           "workers": workers, "budget_s": budget, "wall_s": round(time.time() - t0, 1), "done": len(done),
           "skipped": skipped, "hard_stop": lost, "stored": store,
           "not_ok": [[list(d[0][:4]) if d[0][0] != "truth" else ["truth", d[0][1]], d[1]] for d in done
                      if any(v != "ok" for v in d[1].values())]}
    if store:
        OUT.mkdir(parents=True, exist_ok=True)
        with open(OUT / "run_log.jsonl", "a") as fh:
            fh.write(json.dumps(log) + "\n")
    print(json.dumps(log))
    return done


def timing(c, workers):
    """A16: one timing run (r = 1, b = 1..5, all schemes, plus the reference). Predictions are not stored or summarised."""
    tasks = [("rep", 1, "ref", 0, c["models"])]
    for b in range(1, 6):
        tasks += [("rep", 1, "S1", b, c["models"]), ("rep", 1, "S3", b, c["models"]), ("rep", 1, "S1g", b, ["M1"])]
    c = dict(c); c["est_seconds"] = {k: 0 for k in c["est_seconds"]}
    done = chunk(c, tasks, 165, workers, "timing", store=False)
    rows = [{"scheme": d[0][2], "b": d[0][3], "secs": d[3]} for d in done]
    (OUT / "timing.json").write_text(json.dumps({"utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                                                 "workers": workers, "tasks": rows, "n_done": len(done), "of": len(tasks)}, indent=1))
    print(json.dumps(rows))


def status(c, r_hi):
    rep = {"truth_files": len(list((OUT / "truth").glob("j*.npz"))), "truth_todo": len(todo_truth(c))}
    rep["core_todo_r1_to_%d" % r_hi] = len(todo_core(c, 1, r_hi))
    print(json.dumps(rep))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--task", required=True, choices=["truth", "core", "status", "timing"])
    ap.add_argument("--budget", type=float, default=158.0)
    ap.add_argument("--workers", type=int, default=None)
    ap.add_argument("--r-range", default=None)
    ap.add_argument("--est-scale", type=float, default=1.0)
    ap.add_argument("--skip-stragglers", action="store_true", help="execution only: skip tasks started earlier but never finished")
    ap.add_argument("--only-stragglers", action="store_true", help="execution only: run just those tasks")
    ap.add_argument("--n-jobs", type=int, default=None, help="execution only, with --workers 1: parallel folds/trees")
    ap.add_argument("--max-tasks", type=int, default=None, help="execution only: at most this many tasks this chunk")
    a = ap.parse_args()
    c = load_cfg()
    w = a.workers or c["workers"]
    c["est_seconds"] = {k: v * a.est_scale for k, v in c["est_seconds"].items()}
    if a.n_jobs:                                           # execution only: fold fits / trees in parallel, same results
        assert w == 1, "--n-jobs needs --workers 1 (in-process)"
        c["coxnet"]["n_jobs"] = a.n_jobs; c["rsf"]["n_jobs"] = a.n_jobs
    if a.task == "truth":
        chunk(c, todo_truth(c), a.budget, w, "truth")
    elif a.task == "core":
        lo, hi = (int(x) for x in (a.r_range or f"1:{c['R_core']}").split(":"))
        tasks = todo_core(c, lo, hi)
        if a.skip_stragglers:                                  # execution only
            tasks = [tk for tk in tasks if not (_marker(tk).exists() and not tpath(tk).exists())]
        if a.only_stragglers:                                  # execution only (machine without a time cap)
            tasks = [tk for tk in tasks if _marker(tk).exists() and not tpath(tk).exists()]
        if a.max_tasks:
            tasks = tasks[:a.max_tasks]
        chunk(c, tasks, a.budget, w, f"core r{lo}-{hi}" + (" stragglers" if a.only_stragglers else ""))
    elif a.task == "timing":
        timing(c, w)
    else:
        status(c, c["R_core"])


if __name__ == "__main__":
    main()
