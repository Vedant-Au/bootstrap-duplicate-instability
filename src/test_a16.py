"""A16 code checks (protocol §19 A16 "Code checks before any simulation fit"; pass rules A17 item 9).
Written 13 Oct 2026 (session 26) before any simulation fit; A17 item 10 checks added the same session. Run: python3 -m src.test_a16 [dgm|dev|all]
Part 'dgm' needs out/SIM/dgm (sim_dgm calibrate); part 'dev' needs out/SIM/data (sim_dgm dev).
The driver checks (run_A identity, S1g folds) are added when the driver exists; until then they are reported PENDING.
Writes out/SIM/test_a16_<part>.json. Nothing here fits a study model on simulated data.
"""
import sys, json, hashlib, time
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import a_core as A
import a_metrics as M
import sim_dgm as D

RES = {}


def check(name, ok, **info):
    RES[name] = {"pass": bool(ok), **info}
    print(("PASS " if ok else "FAIL ") + name, json.dumps(info, default=float)[:300])


def part_dgm():
    P = D.load_params()
    js = json.loads((D.DGM_DIR / "params.json").read_text())
    for f, h in js["sha256"].items():
        check(f"sha256 {f}", hashlib.sha256((D.DGM_DIR / f).read_bytes()).hexdigest() == h)
    # M0 replica (A17 item 3), recomputed here
    Xc, Xg, t, e, e5 = A.load_data("tdm"); Xcn = Xc.to_numpy()
    beta, risk_rep = D.m0_coefficients(Xcn, t, e)
    risk_m0, _ = A.fit_predict_M0(Xcn, t, e, Xcn)
    check("M0 replica = fit_predict_M0 (<=1e-12)", np.max(np.abs(risk_rep - risk_m0)) <= 1e-12,
          max_abs=float(np.max(np.abs(risk_rep - risk_m0))))
    check("beta_clin stored = recomputed", np.array_equal(beta, P["beta_clin"]))
    # Weibull rho cross-check (A17 item 7), recomputed
    rho, _, wc = D.weibull_rho(t, e, Xcn @ beta)
    check("Weibull MLE rho profile vs Nelder-Mead (<=1e-5); reported only (A17 item 10)",
          wc["abs_diff"] <= 1e-5 and rho == js["rho_mle_reported_only"], rho=rho, **wc)
    st0 = np.load(D.DGM_DIR / "population.npz"); eta0 = st0["eta_clin"] + st0["eta_gene"]
    ll = D.loglam_for(P["rho"], eta0)
    jc_ok = abs(np.exp(ll) - P["lam"]) <= 1e-12 * P["lam"]
    pe = D.mean_observed_event_prob(P["rho"], ll, eta0, P["cens_u"], P["cens_G"])
    pr0 = float(np.mean(1 - np.exp(-P["lam"] * D.H ** P["rho"] * np.exp(eta0))))
    check("joint calibration reproduces: mean 5-y risk = 35/196 and observed-event prob = 51/196 (<=1e-9)",
          jc_ok and abs(pr0 - D.TARGET_5Y) <= 1e-9 and abs(pe - D.TARGET_EVENTS) <= 1e-9,
          rho=P["rho"], mean_risk5=pr0, mean_obs_event_prob=pe)
    # reverse-KM table = A4's G-hat
    G = M.km_censoring(t, e)
    check("censoring table = km_censoring", np.array_equal(P["cens_G"], G(P["cens_u"])), G5=float(G(np.array([D.H]))[0]))
    # signal genes reproducible
    g, s = D.signal_genes()
    check("signal genes/signs reproducible", np.array_equal(g, P["genes"]) and np.array_equal(s, P["signs"]))

    # population regeneration + moments (A17 item 9 a, d)
    acc = {k: {"n": 0, "s1": np.zeros(D.P_GENES), "s2": np.zeros((D.P_GENES, D.P_GENES))} for k in (0, 1)}
    def cb(erc, Gc):
        for k in (0, 1):
            X = Gc[erc == k]
            acc[k]["n"] += len(X); acc[k]["s1"] += X.sum(0); acc[k]["s2"] += X.T @ X
    pop = D.population_draw(P, chunk_cb=cb)
    st = np.load(D.DGM_DIR / "population.npz")
    same = (np.array_equal(pop["rows"], st["rows"]) and np.array_equal(pop["Gsig"], st["Gsig"])
            and np.array_equal(pop["eta_clin"], st["eta_clin"]))
    eg_diff = float(np.max(np.abs(pop["eta_gene"] - st["eta_gene"])))
    check("population regenerated bit-identical (rows, Gsig, eta_clin)", same)
    check("eta_gene via raw coefficients = stored c*S (<=1e-12)", eg_diff <= 1e-12, max_abs=eg_diff)
    vr = float(st["eta_gene"].var() / st["eta_clin"].var())
    check("Var(eta_gene)/Var(eta_clin) = 1 (<=1e-12)", abs(vr - 1) <= 1e-12, ratio=vr)
    for k in (0, 1):
        n = acc[k]["n"]; mu_hat = acc[k]["s1"] / n
        S_hat = (acc[k]["s2"] - n * np.outer(mu_hat, mu_hat)) / (n - 1)
        mu, Sig = P["mu"][k], P["Sigma"][k]
        err_mu = float(np.linalg.norm(mu_hat - mu)); exp_mu = float(np.sqrt(np.trace(Sig) / n))
        err_S = float(np.linalg.norm(S_hat - Sig)); exp_S = float(np.sqrt((np.sum(Sig ** 2) + np.trace(Sig) ** 2) / n))
        check(f"ER={k} moments within 2x Gaussian expectation", err_mu <= 2 * exp_mu and err_S <= 2 * exp_S, n=n,
              mean_err=err_mu, mean_err_expected=exp_mu, mean_rel_err=err_mu / float(np.linalg.norm(mu)),
              cov_frob_err=err_S, cov_frob_expected=exp_S, cov_rel_frob_err=err_S / float(np.linalg.norm(Sig)))
    er_share = float(pop["Xc"][:, 4].mean())
    check("population ER+ share ~ 132/196 (3 MCSE)", abs(er_share - 132 / 196) <= 3 * np.sqrt(132 / 196 * 64 / 196 / D.N_POP),
          share=er_share)

    # fresh draw (A17 item 9 b): latent 5-y event share and the samplers
    f = D.generate(np.random.default_rng(D.SEED_TEST), D.N_POP, P, keep_genes=False)
    p5 = float(np.mean(f["T"] <= D.H)); mcse = float(np.sqrt(D.TARGET_5Y * (1 - D.TARGET_5Y) / D.N_POP))
    check("fresh draw latent 5-y event share = 35/196 within 3 MCSE", abs(p5 - D.TARGET_5Y) <= 3 * mcse,
          share=p5, target=D.TARGET_5Y, z=(p5 - D.TARGET_5Y) / mcse)
    pr = D.true_risk5(f["eta"], P)                         # event-time sampler vs its own risks (no eta noise)
    m2 = float(np.sqrt(np.mean(pr * (1 - pr)) / D.N_POP))
    check("event-time sampler: share(T<=5y) = mean true risk within 3 MCSE", abs(p5 - pr.mean()) <= 3 * m2,
          z=(p5 - float(pr.mean())) / m2)
    gC = float(np.mean(f["C"] > D.H)); G5 = float(G(np.array([D.H]))[0]); m3 = float(np.sqrt(G5 * (1 - G5) / D.N_POP))
    check("censoring sampler: share(C>5y) = G-hat(5y) within 3 MCSE", abs(gC - G5) <= 3 * m3, share=gC, G5=G5,
          z=(gC - G5) / m3)
    check("censoring times are observed censoring times", bool(np.isin(f["C"], P["cens_u"]).all()))
    ev, tm = f["event"], f["time"]
    pe = float(ev.mean()); m4 = float(np.sqrt(D.TARGET_EVENTS * (1 - D.TARGET_EVENTS) / D.N_POP))
    check("fresh draw overall observed event share = 51/196 within 3 MCSE (A17 item 10)",
          abs(pe - D.TARGET_EVENTS) <= 3 * m4, share=pe, z=(pe - D.TARGET_EVENTS) / m4)
    RES["fresh_draw_reported"] = {"observed_event_by_5y": float(np.mean(ev & (tm <= D.H))),
                                  "censored_before_5y": float(np.mean(~ev & (tm < D.H))),
                                  "overall_event_share": float(ev.mean()),
                                  "GSE7390": {"event_by_5y": 35 / 196, "censored_before_5y": 9 / 196, "overall": 51 / 196}}
    print("reported", json.dumps(RES["fresh_draw_reported"]))

    # seeds unique (A16 code checks)
    outer = [D.SEED_POP, D.SEED_SIGNAL, D.SEED_TEST] + [D.SEED_DEV_BASE + r for r in range(1, D.R_MAX + 1)] + \
            [D.SEED_TRUTH_BASE + j for j in range(1, D.J_TRUTH + 1)]
    inner = [10**6 + 1000 * r + b for r in range(1, D.R_MAX + 1) for b in range(0, 101)] + \
            [2 * 10**6 + j for j in range(1, D.J_TRUTH + 1)]
    ss = {tuple(np.random.SeedSequence([r, b]).generate_state(4)) for r in range(1, D.R_MAX + 1) for b in range(0, 101)}
    check("seeds unique across (r,b), j and DGM", len(set(outer)) == len(outer) and len(set(inner)) == len(inner)
          and len(ss) == D.R_MAX * 101, n_outer=len(outer), n_inner=len(inner), n_seedseq=len(ss))
    RES["driver_checks"] = "see test_a16_driver.json and test_a16_driver_s1g.json"


def part_dev():
    P = D.load_params()
    man = dict(l.split("  ")[::-1] for l in (D.DATA_DIR / "manifest.sha256").read_text().strip().splitlines())
    ok = all(hashlib.sha256((D.DATA_DIR / n).read_bytes()).hexdigest() == h for n, h in man.items())
    check("dev manifest hashes", ok and len(man) == D.R_MAX, n=len(man))
    for r in (1, 57, 100):
        z = np.load(D.DATA_DIR / f"D_r{r:03d}.npz"); d = D.dev_sample(r, P)
        check(f"D_r{r:03d} regenerated bit-identical", all(np.array_equal(z[k], d[k]) for k in
                                                         ("rows", "Xc", "G", "eta", "T", "C", "time", "event")))
    ev = [int(np.load(D.DATA_DIR / f"D_r{r:03d}.npz")["event"].sum()) for r in range(1, D.R_MAX + 1)]
    e5 = []
    for r in range(1, D.R_MAX + 1):
        z = np.load(D.DATA_DIR / f"D_r{r:03d}.npz"); e5.append(int((z["event"] & (z["time"] <= D.H)).sum()))
    RES["dev_reported"] = {"events_total_min_med_max": [min(ev), float(np.median(ev)), max(ev)],
                           "events_5y_min_med_max": [min(e5), float(np.median(e5)), max(e5)]}
    check("every D_r has >= 10 five-year events (needed for stratified resampling)", min(e5) >= 10, **RES["dev_reported"])


def _identity_setup():
    import run_A as RA
    import sim_run as SR
    cfg = RA.load_cfg(A.ROOT / "configs" / "SIM_identity_check.yaml")
    sc = SR.load_cfg()
    same = all(cfg[k] == sc[k] for k in ("l1_ratio", "cv_repeats", "cv_folds")) and \
        cfg["coxnet"]["max_iter"] == sc["coxnet"]["max_iter"] and cfg["coxnet"]["tol"] == sc["coxnet"]["tol"] and \
        cfg["m0"]["n_iter"] == sc["m0"]["n_iter"] and all(cfg["rsf"][k] == sc["rsf"][k] for k in ("n_estimators", "min_samples_leaf", "n_jobs"))
    RA._init(cfg)
    G = RA.G
    idx = RA.resample_indices("S1", 1)
    inner = cfg["seed_inner_base"] + 1
    top = A.variance_top_k(G["Xg"][idx], cfg["top_k"])
    Xr = np.hstack([G["Xc"], G["Xg"][:, top]])
    return RA, SR, cfg, sc, G, idx, inner, Xr, same


def part_driver():
    """A16: the driver's M0/M1/M2 calls reproduce run_A on a GSE7390 resample (same rows, settings, seeds; M1 with
    cv_repeats 1) to <= 1e-12. M2 uses run_A's M1r/M2 inputs (clinical + top 1,000), as the simulation's X1 does."""
    RA, SR, cfg, sc, G, idx, inner, Xr, same = _identity_setup()
    check("SIM_core settings = SIM_identity_check settings (l1, CV, coxnet, m0, rsf)", same)
    t, e, Xc = G["t"], G["e"], G["Xc"]
    for m, X in (("M0", Xr), ("M2", Xr), ("M1", G["X1"])):
        t0 = time.time()
        pa, ia = RA._fit(m, idx, Xr, inner)
        pb, ib = SR.fit_one(m, sc, Xc[idx], X[idx], t[idx], e[idx], Xc, X, inner)
        d = float(np.max(np.abs(pa - pb)))
        extra = {} if m != "M1" else {"alpha_equal": ia["alpha"] == ib["alpha"], "n_selected": ib["n_selected"],
                                      "sel_equal": bool(np.array_equal(ia["selected"], ib["selected"]))}
        check(f"driver {m} = run_A {m} on GSE7390 S1 b=1 (<=1e-12)", d <= 1e-12 and extra.get("sel_equal", True),
              max_abs=d, secs=round(time.time() - t0, 1), **extra)


def part_driver_s1g():
    """S1g: the driver's grouped M1 = run_A's dup_aware_cv M1 on the same GSE7390 resample (<=1e-12); folds checks on D_1."""
    RA, SR, cfg, sc, G, idx, inner, Xr, same = _identity_setup()
    RA.G["cfg"]["dup_aware_cv"] = True
    t, e, Xc = G["t"], G["e"], G["Xc"]
    t0 = time.time()
    pa, ia = RA._fit("M1", idx, Xr, inner)
    pb, ib = SR.fit_one("M1", sc, Xc[idx], G["X1"][idx], t[idx], e[idx], Xc, G["X1"], inner, groups=SR.s1g_groups(idx))
    d = float(np.max(np.abs(pa - pb)))
    check("driver S1g M1 = run_A dup_aware_cv M1 on GSE7390 S1 b=1 (<=1e-12)", d <= 1e-12, max_abs=d,
          n_selected=ib["n_selected"], secs=round(time.time() - t0, 1))
    # folds on simulated data (no fit)
    from sklearn.model_selection import StratifiedGroupKFold
    dd = SR.load_dev(1)
    ok_all, n_checked = True, 0
    for r, b in ((1, 1), (1, 2), (1, 100)):
        i1 = SR.resample_indices(r, "S1", b, dd["e5"]); ig = SR.resample_indices(r, "S1g", b, dd["e5"])
        i3 = SR.resample_indices(r, "S3", b, dd["e5"])
        g = SR.s1g_groups(ig)
        ok = np.array_equal(i1, ig) and g is not None and SR.s1g_groups(i3) is None and len(np.unique(i3)) == len(i3)
        inner_s = sc["seed_inner_base"] + 1000 * r + b
        for tr, va in StratifiedGroupKFold(sc["cv_folds"], shuffle=True, random_state=inner_s).split(
                dd["X1"][ig], dd["e"][ig], g):
            ok &= not np.intersect1d(g[tr], g[va]).size
        ok_all &= bool(ok); n_checked += 1
    check("S1g = S1 rows; grouped folds put no patient in two folds; S3 has no duplicates", ok_all, n_checked=n_checked)
    # seeds: distinct resamples across r and b
    ids = {SR.resample_indices(r, "S1", b, dd["e5"]).tobytes() for r in (1, 2) for b in range(1, 51)}
    check("S1 resamples distinct across (r, b) (100 checked)", len(ids) == 100)
    Xc_p, X1_p = SR._pool()
    d1, d100 = SR.load_dev(1), SR.load_dev(100)
    check("truth prediction pool = D_1..D_100 stacked in order", Xc_p.shape == (19600, 5) and X1_p.shape == (19600, 1005)
          and np.array_equal(X1_p[:196], d1["X1"]) and np.array_equal(X1_p[-196:], d100["X1"]))


if __name__ == "__main__":
    part = sys.argv[1] if len(sys.argv) > 1 else "dgm"
    t0 = time.time()
    {"dgm": part_dgm, "dev": part_dev, "driver": part_driver, "driver_s1g": part_driver_s1g}[part]()
    RES["_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()); RES["_secs"] = round(time.time() - t0, 1)
    fails = [k for k, v in RES.items() if isinstance(v, dict) and v.get("pass") is False]
    RES["_all_pass"] = not fails
    (A.ROOT / "out" / "SIM").mkdir(parents=True, exist_ok=True)
    (A.ROOT / "out" / "SIM" / f"test_a16_{part}.json").write_text(json.dumps(RES, indent=1, default=float))
    print("ALL PASS" if not fails else f"FAILED: {fails}")
