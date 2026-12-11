"""Candidate A runner (docs/02b_protocol_A.md §13; amendments A1, A3, A5, A7).
Fits every pipeline on every resample and STORES predictions. No metric is computed here (§13):
metrics come from src/a_g2_metrics.py, which reads the stored files.

Device calls are capped at ~180 s and background jobs die when a call ends (STATUS, session 11), so the
runner works in resumable chunks: each call runs for --budget seconds, one file per resample, written
atomically, so an interrupted chunk loses at most the resamples in flight.

Usage (from the project root):
  python3 -m src.run_A --config configs/G2.yaml            # one chunk (default budget 158 s)
  python3 -m src.run_A --config configs/G2.yaml --status
  python3 -m src.run_A --config configs/G2.yaml --safeguard  # A3: M1r refit at tol 1e-9, 5 resamples/scheme
  python3 -m src.run_A --config configs/G2.yaml --consolidate  # -> parquet tables
Written 6 Oct 2026 (session 15). 7 Oct 2026 (session 16): config key dup_aware_cv for SA6 (A9).
9 Oct 2026 (session 21), A14: config keys lambda_rule (SA3), stratify (SA5), impute_grade (SA7); absent = unchanged.
12 Oct 2026 (session 24), A15: model M2t (tuned RSF; config block m2t) and its tuning record; dup_aware_cv also
applies to M2t (SA8g). Existing models' code paths unchanged (src/test_a15.py).
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):   # one BLAS thread per worker (A7)
    os.environ.setdefault(_v, "1")
import sys, time, json, argparse, hashlib, warnings, platform, io
from pathlib import Path
import multiprocessing as mp
import numpy as np
import yaml
from sklearn.exceptions import ConvergenceWarning

sys.path.insert(0, str(Path(__file__).resolve().parent))
import a_core as A

EST = {"ref": 60.0, "S1": 58.0, "S2": 38.0, "S3": 38.0, "S4": 30.0}   # worst-case seconds per resample (skip rule)
G = {}                                                                     # per-worker data cache


def load_cfg(path):
    raw = Path(path).read_bytes()
    cfg = yaml.safe_load(raw)
    cfg["_sha256"] = hashlib.sha256(raw).hexdigest()
    cfg["_path"] = str(path)
    return cfg


def out_dir(cfg):
    return A.ROOT / "out" / "A" / cfg["name"]


def fpath(cfg, scheme, b):
    return out_dir(cfg) / scheme / f"b{b:03d}.npz"


# ---------------------------------------------------------------- worker side
def _init(cfg):
    Xc, Xg, t, e, e5 = A.load_data(cfg["endpoint"], keep_missing_grade=bool(cfg.get("impute_grade")))   # SA7 (A14)
    keep = ~Xc.index.isin(cfg.get("exclude_samples") or [])
    G.update(cfg=cfg, samples=np.array(Xc.index[keep]), probes=np.array(Xg.columns),
             Xc=Xc.to_numpy()[keep], Xg=Xg.to_numpy()[keep], t=t[keep], e=e[keep], e5=e5[keep])
    G["Xc_raw"] = G["Xc"]                                                  # SA7: unimputed copy (NaN grade rows)
    G["X1"] = np.hstack([G["Xc"], G["Xg"]])                               # M1 inputs: clinical + all probes


def resample_indices(scheme, b):
    n = len(G["t"])
    if scheme == "ref":
        return np.arange(n)
    size, repl = A.SCHEMES[scheme]
    rng = np.random.default_rng(G["cfg"]["seed_resample_base"] + b)
    if G["cfg"].get("stratify", True) is False:                         # SA5 (A14): unstratified
        return A.plain_resample(n, size(n), repl, rng)
    return A.stratified_resample(G["e5"], size(n), repl, rng)


def _fit(m, idx, Xr, inner, scale=1, tol="cfg"):
    c = G["cfg"]; t, e = G["t"], G["e"]
    cx = c["coxnet"]
    tol = cx["tol"] if tol == "cfg" else tol
    if m == "M0":
        return A.fit_predict_M0(G["Xc"][idx], t[idx], e[idx], G["Xc"], n_iter=c["m0"]["n_iter"] * scale)
    if m in ("M1", "M1r"):
        X = G["X1"] if m == "M1" else Xr
        return A.fit_predict_coxnet(X[idx], t[idx], e[idx], X, n_clin=G["Xc"].shape[1], l1_ratio=c["l1_ratio"],
                                    repeats=c["cv_repeats"], folds=c["cv_folds"], seed=inner,
                                    max_iter=cx["max_iter"] * scale, tol=tol, n_jobs=cx.get("n_jobs", 1),
                                    groups=_cv_groups(idx), lambda_rule=c.get("lambda_rule", "min"))
    if m == "M2":
        r = c["rsf"]
        return A.fit_predict_M2(Xr[idx], t[idx], e[idx], Xr, seed=inner, n_estimators=r["n_estimators"],
                                min_samples_leaf=r["min_samples_leaf"], n_jobs=r["n_jobs"])
    if m == "M2t":                                                      # A15
        q = c["m2t"]
        grid = [(int(a), (b if b == "sqrt" else float(b))) for a, b in q["grid"]]
        return A.fit_predict_M2t(Xr[idx], t[idx], e[idx], Xr, seed=inner, n_estimators=q["n_estimators"],
                                 n_jobs=q.get("n_jobs", 1), folds=q["cv_folds"], groups=_cv_groups(idx), grid=grid)
    raise ValueError(m)


def _cv_groups(idx):
    """SA6 (A9): with dup_aware_cv, the inner-CV folds group rows by original patient, so all bootstrap copies
    of a patient land in one fold. Only applies when the development data contain duplicates (S1, S2);
    for the reference fit and subsamples it returns None, so those fits are the primary ones exactly."""
    if not G["cfg"].get("dup_aware_cv") or len(np.unique(idx)) == len(idx):
        return None
    return idx


def fit_with_retry(m, idx, Xr, inner):
    """A5: a fit that warns about convergence or gives non-finite predictions is refitted once with doubled
    iterations; if it still fails it is marked excluded (topped up later with the next b)."""
    notes = []
    for attempt, scale in ((1, 1), (2, 2)):
        t0 = time.perf_counter()
        try:
            with warnings.catch_warnings(record=True) as w:
                warnings.simplefilter("always")
                pred, info = _fit(m, idx, Xr, inner, scale=scale)
            conv = [str(x.message)[:120] for x in w
                    if issubclass(x.category, ConvergenceWarning) or "converge" in str(x.message).lower()]
            ok = (not conv) and bool(np.all(np.isfinite(pred)))
            notes += conv if conv else ([] if ok else ["non-finite predictions"])
        except Exception as ex:                                          # numerical failure counts as non-convergence
            pred, info, ok = np.full(len(G["t"]), np.nan), {}, False
            notes.append(f"{type(ex).__name__}: {str(ex)[:120]}")
        secs = time.perf_counter() - t0
        if ok:
            return pred, info, ("ok" if attempt == 1 else "ok_refit"), notes, secs
    return np.full(len(G["t"]), np.nan), {}, "excluded", notes, secs


def run_task(arg):
    (scheme, b, models), deadline = arg
    est = (G["cfg"].get("est_seconds") or EST).get(scheme, EST[scheme])
    if deadline is not None and time.time() + est > deadline:
        return ("skipped", scheme, b)
    c = G["cfg"]
    mark = out_dir(c) / "_started" / f"{scheme}_b{b:03d}"           # straggler marker (execution only, A8)
    mark.parent.mkdir(parents=True, exist_ok=True); mark.touch()
    t_start = time.perf_counter()
    idx = resample_indices(scheme, b)
    inner = c["seed_inner_base"] + b
    if c.get("impute_grade"):                                           # SA7 (A14): grade by mode of the dev rows
        G["Xc"] = A.impute_grade_mode(G["Xc_raw"], idx); G["X1"] = np.hstack([G["Xc"], G["Xg"]])
    top = A.variance_top_k(G["Xg"][idx], c["top_k"])
    Xr = np.hstack([G["Xc"], G["Xg"][:, top]])                         # M1r / M2 inputs
    rec = {"scheme": scheme, "b": b, "idx": idx, "inbag": np.bincount(idx, minlength=len(G["t"])),
           "top_k_probes": top.astype(np.int32), "models": np.array(models), "samples": G["samples"],
           "config_sha256": c["_sha256"], "inner_seed": inner,
           "machine": f"{platform.node()}|{platform.machine()}|py{platform.python_version()}"}
    for m in models:
        pred, info, status, notes, secs = fit_with_retry(m, idx, Xr, inner)
        rec[f"pred_{m}"] = pred
        rec[f"status_{m}"] = status
        rec[f"notes_{m}"] = json.dumps(notes)
        rec[f"secs_{m}"] = secs
        if m in ("M1", "M1r") and info:
            sel = info["selected"]
            probes = sel if m == "M1" else top[sel]                        # indices into the 22,283 probe list
            rec[f"sel_{m}"] = np.asarray(probes, np.int32)
            for k in ("alpha", "alpha_index", "n_alphas", "n_selected"):
                rec[f"{k}_{m}"] = info[k]
        if m == "M2t" and info:                                         # A15: tuning record
            for k, v in info.items():
                rec[f"{k}_{m}"] = v
    rec["secs_total"] = time.perf_counter() - t_start
    p = fpath(c, scheme, b)
    p.parent.mkdir(parents=True, exist_ok=True)
    buf = io.BytesIO(); np.savez(buf, **rec)
    tmp = p.with_suffix(".tmp"); tmp.write_bytes(buf.getvalue()); os.replace(tmp, p)   # atomic
    return ("done", scheme, b, {m: rec[f"status_{m}"] for m in models}, round(rec["secs_total"], 1))


# ---------------------------------------------------------------- driver side
def read_status(p, models):
    z = np.load(p, allow_pickle=False)
    return {m: str(z[f"status_{m}"]) for m in models if f"status_{m}" in z.files}


def todo_list(cfg):
    """Reference fit, then b = 1..B interleaved across schemes. A5 top-up: once b = 1..B exist for a
    scheme, each model with k exclusions gets k further resamples b = B+1, B+2, ... (that model only)."""
    tasks = []
    if not fpath(cfg, "ref", 0).exists():
        tasks.append(("ref", 0, cfg["models"]))
    B = cfg["B"]
    for b in range(1, B + 1):
        for s in cfg["schemes"]:
            if not fpath(cfg, s, b).exists():
                tasks.append((s, b, cfg["models"]))
    for s in cfg["schemes"]:
        if not all(fpath(cfg, s, b).exists() for b in range(1, B + 1)):
            continue
        good = {m: 0 for m in cfg["models"]}
        b = 1
        while fpath(cfg, s, b).exists():
            for m, st in read_status(fpath(cfg, s, b), cfg["models"]).items():
                good[m] += st != "excluded"
            b += 1
        short = [m for m in cfg["models"] if good[m] < B]
        extra = max([B - good[m] for m in short], default=0)
        for j in range(extra):                                         # new b values, only models still short
            ms = [m for m in short if good[m] + j < B]
            tasks.append((s, b + j, ms))
    return tasks


def status(cfg):
    rep = {}
    for s in ["ref"] + cfg["schemes"]:
        files = sorted((out_dir(cfg) / s).glob("b*.npz"))
        cnt = {}
        for f in files:
            for m, st in read_status(f, cfg["models"]).items():
                cnt.setdefault(m, {}).setdefault(st, 0)
                cnt[m][st] += 1
        rep[s] = {"files": len(files), "status": cnt}
    rep["remaining_tasks"] = len(todo_list(cfg))
    return rep


def chunk(cfg, budget, workers):
    t0 = time.time(); deadline = t0 + budget
    todo = todo_list(cfg)
    if cfg.get("_b_range"):                                # execution only: split resamples across machines (A8)
        lo, hi = cfg["_b_range"]
        todo = [tk for tk in todo if lo <= tk[1] <= hi]
    if cfg.get("_only_schemes"):                           # execution only (A8)
        todo = [tk for tk in todo if tk[0] in cfg["_only_schemes"]]
    if cfg.get("_skip_stragglers"):                        # started before but never finished: leave for a machine without a time cap
        todo = [tk for tk in todo if not (out_dir(cfg) / "_started" / f"{tk[0]}_b{tk[1]:03d}").exists()]
    if not todo:
        print(json.dumps({"chunk": "nothing to do"})); return
    done, skipped, lost = [], 0, False
    if workers == 1:                                       # in-process mode (stragglers; allows joblib inside)
        _init(cfg)
        for tk in todo:
            r = run_task((tk, deadline))
            if r[0] == "done":
                done.append(r[1:])
            else:
                skipped += 1
        todo_after = todo_list(cfg)
        _log_chunk(cfg, t0, workers, budget, done, skipped, False, len(todo_after))
        return
    ctx = mp.get_context("fork")
    pool = ctx.Pool(workers, initializer=_init, initargs=(cfg,))
    it = pool.imap_unordered(run_task, [(tk, deadline) for tk in todo], chunksize=1)
    while True:
        try:
            r = it.next(timeout=max(1.0, deadline + 14 - time.time()))
        except StopIteration:
            break
        except mp.TimeoutError:
            lost = True; break                                         # hard stop: in-flight resamples are dropped
        if r[0] == "done":
            done.append(r[1:])
        else:
            skipped += 1
    pool.terminate(); pool.join()
    _log_chunk(cfg, t0, workers, budget, done, skipped, lost, len(todo_list(cfg)))


def _log_chunk(cfg, t0, workers, budget, done, skipped, lost, remaining):
    log = {"utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "config_sha256": cfg["_sha256"],
           "workers": workers, "coxnet_n_jobs": cfg["coxnet"].get("n_jobs", 1), "budget_s": budget, "wall_s": round(time.time() - t0, 1),
           "done": len(done), "skipped": skipped, "hard_stop": lost,
           "not_ok": [d for d in done if any(v != "ok" for v in d[2].values())],
           "remaining_after": remaining}
    out_dir(cfg).mkdir(parents=True, exist_ok=True)
    with open(out_dir(cfg) / "run_log.jsonl", "a") as fh:
        fh.write(json.dumps(log) + "\n")
    print(json.dumps(log))


def safeguard(cfg, n_per_scheme=5, tol=1e-9, workers=3, budget=158.0):
    """A3: refit M1r for b = 1..5 per scheme at tol 1e-9; compare 5-y risks with the stored default-tol fit.
    Resumable: one part file per resample in a3_parts/; summary written once all parts exist."""
    parts = out_dir(cfg) / "a3_parts"; parts.mkdir(parents=True, exist_ok=True)
    tasks = [(s, b) for s in cfg["schemes"] for b in range(1, n_per_scheme + 1)]
    todo = [(s, b, tol) for s, b in tasks if not (parts / f"{s}_b{b:03d}.json").exists()]
    if todo:
        deadline = time.time() + budget
        ctx = mp.get_context("fork")
        pool = ctx.Pool(workers, initializer=_init, initargs=(cfg,))
        it = pool.imap_unordered(_safeguard_one, todo, chunksize=1)
        while True:
            try:
                r = it.next(timeout=max(1.0, deadline - time.time()))
            except (StopIteration, mp.TimeoutError):
                break
            (parts / f"{r['scheme']}_b{r['b']:03d}.json").write_text(json.dumps(r))
        pool.terminate(); pool.join()
    have = [parts / f"{s}_b{b:03d}.json" for s, b in tasks]
    if not all(h.exists() for h in have):
        print(json.dumps({"a3_parts_done": sum(h.exists() for h in have), "of": len(have)})); return
    res = [json.loads(h.read_text()) for h in have]
    worst = max(r["max_abs_diff"] for r in res)
    out = {"amendment": "A3", "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "tol": tol,
           "resamples": res, "max_abs_diff_overall": worst, "threshold": 1e-3, "pass": bool(worst <= 1e-3)}
    (out_dir(cfg) / "a3_safeguard.json").write_text(json.dumps(out, indent=2))
    print(json.dumps({k: v for k, v in out.items() if k != "resamples"}))


def _safeguard_one(arg):
    s, b, tol = arg
    z = np.load(fpath(G["cfg"], s, b))
    idx = resample_indices(s, b)
    assert np.array_equal(idx, z["idx"]), "resample mismatch"
    top = z["top_k_probes"]
    Xr = np.hstack([G["Xc"], G["Xg"][:, top]])
    t0 = time.perf_counter()
    pred, info = _fit("M1r", idx, Xr, G["cfg"]["seed_inner_base"] + b, tol=tol)
    d = np.abs(pred - z["pred_M1r"])
    return {"scheme": s, "b": b, "max_abs_diff": float(d.max()), "mean_abs_diff": float(d.mean()),
            "same_alpha_index": bool(info["alpha_index"] == int(z["alpha_index_M1r"])),
            "secs": round(time.perf_counter() - t0, 1)}


def consolidate(cfg):
    import pandas as pd
    rows, meta, sel = [], [], []
    for s in ["ref"] + cfg["schemes"]:
        for f in sorted((out_dir(cfg) / s).glob("b*.npz")):
            z = np.load(f, allow_pickle=True)                   # own files; 'samples' is an object array of GSM IDs
            b = int(z["b"]); samples = z["samples"].astype(str); inbag = z["inbag"]
            for m in [str(x) for x in z["models"]]:
                st = str(z[f"status_{m}"])
                meta.append({"scheme": s, "b": b, "model": m, "status": st, "secs": float(z[f"secs_{m}"]),
                             "notes": str(z[f"notes_{m}"]),
                             **{k: (float(z[f"{k}_{m}"]) if f"{k}_{m}" in z.files else np.nan)
                                for k in ("alpha", "alpha_index", "n_alphas", "n_selected")},
                             **({k: (str(z[f"{k}_{m}"]) if k == "m2t_mf" else float(z[f"{k}_{m}"]))
                                 for k in ("m2t_msl", "m2t_mf", "m2t_grid_index", "m2t_folds_used")}
                                if f"m2t_msl_{m}" in z.files else {})})
                rows.append(pd.DataFrame({"scheme": s, "b": b, "model": m, "patient": np.arange(len(samples)),
                                          "sample": samples, "inbag": inbag, "pred": z[f"pred_{m}"],
                                          "status": st}))
                if f"sel_{m}" in z.files:
                    sel.append(pd.DataFrame({"scheme": s, "b": b, "model": m, "probe_idx": z[f"sel_{m}"]}))
    od = out_dir(cfg)
    pd.concat(rows).to_parquet(od / "predictions.parquet", index=False)
    pd.DataFrame(meta).to_parquet(od / "resamples.parquet", index=False)
    (pd.concat(sel) if sel else pd.DataFrame(columns=["scheme", "b", "model", "probe_idx"])).to_parquet(
        od / "selected_probes.parquet", index=False)                    # A15: M2t-only configs select no probes
    print(json.dumps({"predictions_rows": int(sum(len(r) for r in rows)), "resample_model_rows": len(meta),
                      "selected_rows": int(sum(len(x) for x in sel))}))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--budget", type=float, default=158.0)
    ap.add_argument("--workers", type=int, default=None)
    ap.add_argument("--n-jobs", type=int, default=None, help="Coxnet fold fits in parallel (only with --workers 1); results identical")
    ap.add_argument("--est-scale", type=float, default=1.0, help="multiply skip estimates (execution only)")
    ap.add_argument("--b-range", default=None, help="lo:hi, only resamples in this range (execution only)")
    ap.add_argument("--only-schemes", default=None, help="e.g. S3 or ref,S1 (execution only)")
    ap.add_argument("--skip-stragglers", action="store_true", help="skip tasks started in an earlier chunk but never finished")
    ap.add_argument("--status", action="store_true")
    ap.add_argument("--safeguard", action="store_true")
    ap.add_argument("--consolidate", action="store_true")
    a = ap.parse_args()
    cfg = load_cfg(a.config)
    w = a.workers or cfg["workers"]
    if a.n_jobs:
        assert w == 1, "--n-jobs needs --workers 1 (pool workers are daemonic; joblib would fall back to serial)"
        cfg["coxnet"]["n_jobs"] = a.n_jobs                 # execution only: sha256 of the config file is unchanged
        if "m2t" in cfg:
            cfg["m2t"]["n_jobs"] = a.n_jobs                # A15, execution only (forest threads)
    if a.b_range:
        cfg["_b_range"] = tuple(int(x) for x in a.b_range.split(":"))
    if a.only_schemes:
        cfg["_only_schemes"] = a.only_schemes.split(",")
    cfg["_skip_stragglers"] = a.skip_stragglers
    if a.est_scale != 1.0 and cfg.get("est_seconds"):
        cfg["est_seconds"] = {k: v * a.est_scale for k, v in cfg["est_seconds"].items()}
    if a.status:
        print(json.dumps(status(cfg), indent=1))
    elif a.safeguard:
        safeguard(cfg, workers=w, budget=a.budget)
    elif a.consolidate:
        consolidate(cfg)
    else:
        chunk(cfg, a.budget, w)


if __name__ == "__main__":
    main()
