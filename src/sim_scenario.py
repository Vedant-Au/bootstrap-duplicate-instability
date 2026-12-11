"""A18 (3 Nov 2026, session 27): run the unchanged simulation entry points for another scenario.
POST HOC (SIM-SIG, stronger gene signal). Written after A18 was dated in the project and before any SIM-SIG data or fit.
Only module-level paths, the config path and sim_dgm.VAR_RATIO are set here; no study function is changed.

  python3 -m src.sim_scenario --out out/SIM_SIG --cfg configs/SIM_SIG.yaml --var-ratio K <cmd> [args...]
  cmd: calibrate | dev | run (sim_run args) | metrics | verify | posthoc (--R ...) | pilot (A18 item 4)
"""
import sys, json, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import a_core as A
import sim_dgm as D
import sim_run as SR

PILOT_SEED_BASE, PILOT_INNER_BASE, PILOT_Q = 70_000_000, 3_000_000, 10     # A18 item 4


def configure(out, cfg, k):
    out = (A.ROOT / out) if not Path(out).is_absolute() else Path(out)
    cfg = (A.ROOT / cfg) if not Path(cfg).is_absolute() else Path(cfg)
    D.VAR_RATIO = float(k); D.DGM_DIR = out / "dgm"; D.DATA_DIR = out / "data"
    SR.OUT = out; SR.CFG_PATH = cfg; SR.load_cfg.__defaults__ = (cfg,)
    return out, cfg


def _pilot_q(q):
    c = SR.load_cfg(); P = D.load_params(); signal = set(int(g) for g in P["genes"])
    s = D.generate(np.random.default_rng(PILOT_SEED_BASE + q), D.N_DEV, P)
    Xc, X1 = s["Xc"], np.hstack([s["Xc"], s["G"]]); t, e = s["time"], s["event"].astype(bool)
    pred, info, st, notes, secs = SR.fit_with_retry("M1", c, (Xc, X1, t, e, Xc, X1), PILOT_INNER_BASE + q)
    sel = set(int(g) for g in info.get("selected", []))
    return {"q": q, "status": st, "n_events": int(e.sum()), "n_events_5y": int((e & (t <= A.HORIZON)).sum()),
            "n_selected": len(sel), "signal_selected": len(sel & signal), "secs": round(secs, 1)}


def pilot(out, cfg, budget=150.0, workers=4):
    """A18 item 4: calibrate for this k, draw 10 pilot samples, fit M1 on each full sample, count signal genes selected.
    Nothing else (no prediction summary, MAPE or CII) is computed. Resumable (execution only): one file per q."""
    import multiprocessing as mp
    t0 = time.time()
    if not (D.DGM_DIR / "params.npz").exists():
        D.calibrate()
    pd_ = out / "pilot"; pd_.mkdir(parents=True, exist_ok=True)
    todo = [q for q in range(1, PILOT_Q + 1) if not (pd_ / f"q{q:02d}.json").exists()]
    if todo:
        pool = mp.get_context("fork").Pool(workers)
        it = pool.imap_unordered(_pilot_q, todo)
        try:
            for _ in todo:
                r = it.next(timeout=max(1.0, t0 + budget - time.time()))
                (pd_ / f"q{r['q']:02d}.json").write_text(json.dumps(r))
        except mp.TimeoutError:
            pass
        pool.terminate(); pool.join()
    rows = [json.loads((pd_ / f"q{q:02d}.json").read_text()) for q in range(1, PILOT_Q + 1) if (pd_ / f"q{q:02d}.json").exists()]
    if len(rows) < PILOT_Q:
        print(json.dumps({"pilot_done": len(rows), "of": PILOT_Q})); return
    res = {"utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "var_ratio": D.VAR_RATIO, "rows": rows,
           "median_signal_selected": float(np.median([r["signal_selected"] for r in rows])),
           "median_n_selected": float(np.median([r["n_selected"] for r in rows])),
           "dgm": json.loads((D.DGM_DIR / "params.json").read_text())["population_summaries"]}
    (out / "pilot_result.json").write_text(json.dumps(res, indent=1))
    print(json.dumps({k: v for k, v in res.items() if k != "rows"}))


def main():
    a = sys.argv[1:]
    def take(flag):
        i = a.index(flag); v = a[i + 1]; del a[i:i + 2]; return v
    out, cfg = configure(take("--out"), take("--cfg"), take("--var-ratio"))
    cmd, rest = a[0], a[1:]
    if cmd == "calibrate":
        D.calibrate()
    elif cmd == "dev":
        D.make_dev()
    elif cmd == "pilot":
        pilot(out, cfg)
    elif cmd in ("run", "metrics", "verify", "posthoc"):
        import sim_metrics as SM, sim_verify as SV, sim_posthoc as SP
        SM.OUT = out; SV.SIM = out
        sys.argv = [cmd] + rest
        {"run": SR.main, "metrics": SM.main, "verify": SV.main, "posthoc": SP.main}[cmd]()
    else:
        raise SystemExit(f"unknown cmd {cmd}")


if __name__ == "__main__":
    main()
