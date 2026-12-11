"""G2 metrics (docs/02b_protocol_A.md §7, §8, §16; A4, A7). Reads the stored predictions from src/run_A.py
(out/A/G2/*.parquet); refits nothing. Writes out/A/G2/g2_metrics.json, g2_summary.md and fig/*.png.
Metrics computed (G2 list, §11): 1 (average MAPE + MCSE), 2 (instability plots), 4 (classification
instability at T1 = 10%, T2 = 20%), 7 (Uno C_tau on original data and out-of-bag), 12/13 (gene-set Jaccard
vs prediction agreement). Also: MCSE rule (A7 item 8), E1, E2, Q3 bands (§3), Q2 criteria (§16).
Conventions fixed here (before results were viewed): a patient is "above T" if risk >= T; Jaccard of two
empty sets = 1; Q2 criterion 2 compares |r_S3 - r_S1| / r_S1 with 0.25; pair sampling seed 20261006.
Usage: python3 -m src.a_g2_metrics [--config configs/G2.yaml]. Written 6 Oct 2026 (session 15).
"""
import sys, json, argparse, itertools
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
sys.path.insert(0, str(Path(__file__).resolve().parent))
import a_core as A
import a_metrics as AM
import yaml

T1, T2 = 0.10, 0.20
MODELS = ["M0", "M1", "M1r", "M2"]
COL = {"M0": "#2a78d6", "M1": "#eb6834", "M1r": "#1baf7a", "M2": "#eda100"}   # dataviz categorical slots 1-4
INK, INK2, GRID = "#1f1f1e", "#5c5b55", "#e6e5df"
LABEL = {"M0": "M0 clinical Cox", "M1": "M1 EN-Cox, all probes", "M1r": "M1r EN-Cox, top 1,000", "M2": "M2 RSF, top 1,000"}


def batch_mcse(x, nb=10):
    x = np.asarray(x, float); k = len(x) // nb
    means = x[:k * nb].reshape(nb, k).mean(1)
    return float(means.std(ddof=1) / np.sqrt(nb))


def jacc(a, b):
    a, b = set(a), set(b)
    return 1.0 if not a and not b else len(a & b) / len(a | b)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--config", default="configs/G2.yaml")
    ap.add_argument("--sources", default="M0=G2,M2=G2,M1=G2_tol9_M1,M1r=G2_tol9_M1r",
                    help="model=run-name; A8: Coxnet models from the tol 1e-9 refits")
    a = ap.parse_args()
    cfg = yaml.safe_load(Path(a.config).read_text()); B = cfg["B"]
    od = A.ROOT / "out" / "A" / cfg["name"]; fd = od / "fig"; fd.mkdir(exist_ok=True)
    src = dict(kv.split("=") for kv in a.sources.split(","))
    P, R, S = [], [], []
    for m, run in src.items():
        d = A.ROOT / "out" / "A" / run
        P.append(pd.read_parquet(d / "predictions.parquet").query("model == @m"))
        R.append(pd.read_parquet(d / "resamples.parquet").query("model == @m"))
        sp = d / "selected_probes.parquet"
        if sp.exists():
            S.append(pd.read_parquet(sp).query("model == @m"))
    P, R = pd.concat(P, ignore_index=True), pd.concat(R, ignore_index=True)
    S = pd.concat(S, ignore_index=True) if S else pd.DataFrame(columns=["scheme", "b", "model", "probe_idx"])
    # A8 item 5: the same resample must have the same in-bag pattern in every source
    ib = P.pivot_table(index=["scheme", "b", "patient"], columns="model", values="inbag", aggfunc="first")
    assert ib.notna().all().all(), "a resample is missing for some model"
    assert (ib.nunique(axis=1) == 1).all(), "in-bag pattern differs between sources"
    print(f"sources {src}; in-bag patterns identical across models for {ib.index.droplevel(2).nunique()} resamples")
    Xc, _, t, e, _ = A.load_data(cfg["endpoint"])
    samples = np.array(Xc.index); n = len(samples)
    tau = A.HORIZON
    G = AM.km_censoring(t, e)                                       # A4: G_hat from the full original data
    ref = {m: P[(P.scheme == "ref") & (P.model == m)].sort_values("patient") for m in MODELS}
    for m in MODELS:
        assert (ref[m]["sample"].to_numpy() == samples).all()
    pref = {m: ref[m]["pred"].to_numpy() for m in MODELS}
    out = {"sources": src, "B_target": B, "n": n, "tau_days": tau, "thresholds": [T1, T2], "cells": {}, "reference": {}}
    for m in MODELS:
        out["reference"][m] = {"uno_c_apparent": AM.uno_c(t, e, pref[m], tau, G),
                               "min_risk": float(pref[m].min()), "max_risk": float(pref[m].max()),
                               "share_above_T1": float((pref[m] >= T1).mean()), "share_above_T2": float((pref[m] >= T2).mean())}
    mats, inb, bs = {}, {}, {}
    for s in cfg["schemes"]:
        for m in MODELS:
            st = R[(R.scheme == s) & (R.model == m)].sort_values("b")
            good = st[st.status != "excluded"].b.to_numpy()[:B]
            assert len(good) == B, (s, m, len(good))
            sub = P[(P.scheme == s) & (P.model == m) & (P.b.isin(good))].sort_values(["b", "patient"])
            M = sub.pred.to_numpy().reshape(B, n); I = sub.inbag.to_numpy().reshape(B, n)
            assert (sub["sample"].to_numpy().reshape(B, n) == samples).all()
            mats[s, m], inb[s, m], bs[s, m] = M, I, good
            p = pref[m]
            absdev = np.abs(M - p)                                   # B x n
            mape_i = absdev.mean(0); d_b = absdev.mean(1)
            c = {"B_used": B, "excluded": int((st.status == "excluded").sum()), "refit": int((st.status == "ok_refit").sum()),
                 "avg_MAPE": float(mape_i.mean()), "max_MAPE": float(mape_i.max()), "median_MAPE": float(np.median(mape_i)),
                 "MCSE_avg_MAPE": batch_mcse(d_b)}
            c["MCSE_over_estimate"] = c["MCSE_avg_MAPE"] / c["avg_MAPE"] if c["avg_MAPE"] > 0 else None
            lo, hi = np.percentile(M, [2.5, 97.5], axis=0)
            c["median_stability_interval_width"] = float(np.median(hi - lo))
            for T, tag in ((T1, "T1"), (T2, "T2")):
                cii = ((M >= T) != (p >= T)).mean(0)
                c[f"CII_{tag}_mean"] = float(cii.mean())
                c[f"share_CII_ge_0.2_{tag}"] = float((cii >= 0.2).mean())
                c[f"share_CII_gt_0_{tag}"] = float((cii > 0).mean())
            # metric 7: Uno C_tau per resample model, (a) all 196 original patients, (b) out-of-bag only
            ca = np.array([AM.uno_c(t, e, M[k], tau, G) for k in range(B)])
            cb = []
            for k in range(B):
                oob = I[k] == 0
                try:
                    cb.append(AM.uno_c(t[oob], e[oob], M[k][oob], tau, G))
                except ZeroDivisionError:
                    cb.append(np.nan)
            cb = np.array(cb, float)
            c["unoC_original_median"] = float(np.median(ca)); c["unoC_original_p2.5_97.5"] = [float(x) for x in np.percentile(ca, [2.5, 97.5])]
            c["unoC_oob_median"] = float(np.nanmedian(cb)); c["unoC_oob_p2.5_97.5"] = [float(x) for x in np.nanpercentile(cb, [2.5, 97.5])]
            c["unoC_oob_nan"] = int(np.isnan(cb).sum())
            c["_mape_i"] = mape_i; c["_d_b"] = d_b; c["_ca"] = ca; c["_cb"] = cb
            if m in ("M1", "M1r"):
                rs = st[st.b.isin(good)]
                c["n_selected_median"] = float(rs.n_selected.median()); c["n_selected_p2.5_97.5"] = [float(x) for x in np.percentile(rs.n_selected, [2.5, 97.5])]
                c["n_selected_zero"] = int((rs.n_selected == 0).sum())
                c["alpha_index_at_grid_edge"] = int(((rs.alpha_index == 0) | (rs.alpha_index == rs.n_alphas - 1)).sum())
                sel = {b: S[(S.scheme == s) & (S.model == m) & (S.b == b)].probe_idx.to_numpy() for b in good}
                rng = np.random.default_rng(20261006)
                pairs = set()
                while len(pairs) < 2000:
                    i, j = sorted(rng.choice(B, 2, replace=False)); pairs.add((i, j))
                pairs = sorted(pairs)
                J = np.array([jacc(sel[good[i]], sel[good[j]]) for i, j in pairs])
                D = np.array([np.abs(M[i] - M[j]).mean() for i, j in pairs])
                rho = spearmanr(J, D).correlation
                c["jaccard_median"] = float(np.median(J)); c["jaccard_IQR"] = [float(x) for x in np.percentile(J, [25, 75])]
                c["pair_disagreement_median"] = float(np.median(D)); c["spearman_J_vs_D"] = float(rho)
                c["_J"] = J; c["_D"] = D
            out["cells"][f"{s}|{m}"] = c
    # MCSE rule (A7 item 8)
    trig = []
    for s in cfg["schemes"]:
        for m in MODELS:
            c = out["cells"][f"{s}|{m}"]
            if c["MCSE_over_estimate"] is not None and c["MCSE_over_estimate"] > 0.05:
                trig.append({"scheme": s, "rule": "MCSE>5%", "models": [m], "ratio": c["MCSE_over_estimate"]})
        for m1, m2 in itertools.combinations(MODELS, 2):
            d = out["cells"][f"{s}|{m1}"]["_d_b"] - out["cells"][f"{s}|{m2}"]["_d_b"]
            diff = d.mean(); se = batch_mcse(d)
            if abs(diff) < 2 * se:
                trig.append({"scheme": s, "rule": "ranking within 2 paired MCSE", "models": [m1, m2], "diff": float(diff), "mcse": se})
    out["mcse_rule_triggers"] = trig
    # E1, E2, Q3 bands per scheme
    out["expectations"] = {}
    for s in cfg["schemes"]:
        m0 = out["cells"][f"{s}|M0"]["avg_MAPE"]; m1 = out["cells"][f"{s}|M1"]["avg_MAPE"]
        jm = out["cells"][f"{s}|M1"]["jaccard_median"]; ratio = m1 / m0
        e2 = jm < 0.2
        band = ("predictions stable despite gene churn" if (e2 and ratio <= 1.5) else
                "churn carries through" if ratio >= 2 else "intermediate")
        out["expectations"][s] = {"E1_M1_gt_M0": bool(m1 > m0), "ratio_M1_M0": ratio, "E2_median_jaccard_lt_0.2": bool(e2),
                                  "E2_surprise_jaccard_ge_0.5": bool(jm >= 0.5), "Q3_band": band}
    # Q2 criteria (§16) S1 vs S3
    if set(cfg["schemes"]) >= {"S1", "S3"}:
        rank = {s: sorted(["M0", "M1", "M2"], key=lambda m: out["cells"][f"{s}|{m}"]["avg_MAPE"]) for s in ("S1", "S3")}
        r1 = out["expectations"]["S1"]["ratio_M1_M0"]; r3 = out["expectations"]["S3"]["ratio_M1_M0"]
        dpp = {m: 100 * (out["cells"][f"S3|{m}"]["share_CII_ge_0.2_T1"] - out["cells"][f"S1|{m}"]["share_CII_ge_0.2_T1"]) for m in MODELS}
        crit = {"1_ranking_differs": rank["S1"] != rank["S3"], "ranking_S1": rank["S1"], "ranking_S3": rank["S3"],
                "2_ratio_rel_change": abs(r3 - r1) / r1, "2_triggered": abs(r3 - r1) / r1 > 0.25,
                "3_pp_diff_share_CII_ge_0.2_T1": dpp, "3_triggered": any(abs(v) > 10 for v in dpp.values())}
        crit["scheme_changes_conclusion"] = bool(crit["1_ranking_differs"] or crit["2_triggered"] or crit["3_triggered"])
        out["Q2"] = crit
    figures(out, mats, pref, cfg, fd, t, e)
    clean = json.loads(json.dumps({k: v for k, v in out.items()}, default=lambda o: None))
    for k in clean["cells"]:
        clean["cells"][k] = {kk: vv for kk, vv in clean["cells"][k].items() if not kk.startswith("_")}
    (od / "g2_metrics.json").write_text(json.dumps(clean, indent=1))
    summary(clean, od, cfg)
    print((od / "g2_summary.md").read_text())


def _style(ax):
    ax.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=8)


def figures(out, mats, pref, cfg, fd, t, e):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 9, "text.color": INK, "axes.labelcolor": INK, "axes.titlesize": 9.5})
    sch = cfg["schemes"]; name = {"S1": "S1 bootstrap(n = 196)", "S3": "S3 subsample(m = 124)"}
    # F1 metric 2: instability plots
    hi = max(max(mats[k].max() for k in mats), max(p.max() for p in pref.values()))
    lim = min(1.0, np.ceil(hi * 10) / 10)
    fig, axs = plt.subplots(len(sch), 4, figsize=(13, 3.4 * len(sch)), sharex=True, sharey=True)
    for r, s in enumerate(sch):
        for c, m in enumerate(MODELS):
            ax = axs[r, c]; M = mats[s, m]; p = pref[m]
            ax.scatter(np.tile(p, M.shape[0]), M.ravel(), s=1.5, color=COL[m], alpha=0.06, lw=0, rasterized=True)
            o = np.argsort(p); lo, up = np.percentile(M, [2.5, 97.5], axis=0)
            ax.plot(p[o], lo[o], color=INK, lw=0.8); ax.plot(p[o], up[o], color=INK, lw=0.8)
            ax.plot([0, lim], [0, lim], color=INK2, lw=0.8, ls="--")
            for T in (T1, T2):
                ax.axhline(T, color=INK2, lw=0.5, ls=":"); ax.axvline(T, color=INK2, lw=0.5, ls=":")
            ax.set_xlim(0, lim); ax.set_ylim(0, lim); _style(ax)
            cc = out["cells"][f"{s}|{m}"]
            ax.set_title(f"{LABEL[m]}\n{name[s]} · avg MAPE {cc['avg_MAPE']:.3f}", color=INK)
            if c == 0: ax.set_ylabel("5-y risk, resample models")
            if r == len(sch) - 1: ax.set_xlabel("5-y risk, reference model")
    fig.suptitle("Metric 2 · prediction instability plots (B = 200; lines = per-patient 2.5th/97.5th percentiles; dotted = T1, T2)", fontsize=10)
    fig.tight_layout(); fig.savefig(fd / "F1_instability_plots.png", dpi=150); plt.close(fig)
    # F2 metric 1: MAPE_i vs reference risk
    fig, axs = plt.subplots(1, len(sch), figsize=(11, 3.8), sharey=True)
    for ax, s in zip(axs, sch):
        for m in MODELS:
            cc = out["cells"][f"{s}|{m}"]
            ax.scatter(pref[m], cc["_mape_i"], s=10, color=COL[m], alpha=0.75, lw=0.3, edgecolor="white", label=f"{m} (avg {cc['avg_MAPE']:.3f})")
        ax.set_title(name[s]); ax.set_xlabel("5-y risk, reference model"); _style(ax); ax.legend(frameon=False, fontsize=7.5)
    axs[0].set_ylabel("Patient MAPE")
    fig.suptitle("Metric 1 · per-patient mean absolute prediction error vs reference risk", fontsize=10)
    fig.tight_layout(); fig.savefig(fd / "F2_MAPE_vs_risk.png", dpi=150); plt.close(fig)
    # F3 metric 4: classification instability index
    fig, axs = plt.subplots(len(sch), 2, figsize=(11, 3.6 * len(sch)), sharey=True)
    for r, s in enumerate(sch):
        for c, T in enumerate((T1, T2)):
            ax = axs[r, c]
            for m in MODELS:
                cii = ((mats[s, m] >= T) != (pref[m] >= T)).mean(0)
                ax.scatter(pref[m], cii, s=10, color=COL[m], alpha=0.75, lw=0.3, edgecolor="white",
                           label=f"{m} (≥0.2: {(cii >= 0.2).mean():.0%})")
            ax.axvline(T, color=INK2, lw=0.6, ls=":"); ax.axhline(0.2, color=INK2, lw=0.5, ls="--")
            ax.set_title(f"{name[s]} · T = {T:.0%}"); _style(ax); ax.legend(frameon=False, fontsize=7.5)
            if c == 0: ax.set_ylabel("Classification instability index")
            if r == len(sch) - 1: ax.set_xlabel("5-y risk, reference model")
    fig.suptitle("Metric 4 · share of resample models classifying the patient on the other side of T", fontsize=10)
    fig.tight_layout(); fig.savefig(fd / "F3_classification_instability.png", dpi=150); plt.close(fig)
    # F4 metric 7 beside metric 1
    fig, axs = plt.subplots(1, 3, figsize=(13, 3.8))
    pos = []; data_a = []; data_b = []; cols = []; ticks = []
    for i, s in enumerate(sch):
        for j, m in enumerate(MODELS):
            x = i * 5 + j; pos.append(x); cc = out["cells"][f"{s}|{m}"]
            data_a.append(cc["_ca"]); data_b.append(cc["_cb"][~np.isnan(cc["_cb"])]); cols.append(COL[m]); ticks.append(f"{m}\n{s}")
    for ax, dat, ttl in ((axs[0], data_a, "Uno Cτ on original data (apparent)"), (axs[1], data_b, "Uno Cτ on out-of-bag patients")):
        bp = ax.boxplot(dat, positions=pos, widths=0.7, patch_artist=True, showfliers=False, medianprops={"color": INK})
        for patch, cl in zip(bp["boxes"], cols):
            patch.set_facecolor(cl); patch.set_alpha(0.8); patch.set_edgecolor("white")
        ax.axhline(0.5, color=INK2, lw=0.6, ls=":"); ax.set_xticks(pos); ax.set_xticklabels(ticks, fontsize=7); ax.set_title(ttl); _style(ax)
    for x, (s, m) in zip(pos, [(s, m) for s in sch for m in MODELS]):
        cc = out["cells"][f"{s}|{m}"]
        axs[2].errorbar(x, cc["avg_MAPE"], yerr=2 * cc["MCSE_avg_MAPE"], fmt="o", color=COL[m], ms=7, capsize=3)
    axs[2].set_xticks(pos); axs[2].set_xticklabels(ticks, fontsize=7); axs[2].set_ylim(bottom=0)
    axs[2].set_title("Average MAPE (± 2 MCSE)"); _style(axs[2])
    fig.suptitle("Metric 7 beside metric 1 · discrimination is not reliability", fontsize=10)
    fig.tight_layout(); fig.savefig(fd / "F4_C_vs_MAPE.png", dpi=150); plt.close(fig)
    # F5 metric 13
    fig, axs = plt.subplots(1, len(sch), figsize=(11, 3.8), sharey=True, sharex=True)
    for ax, s in zip(axs, sch):
        for m in ("M1", "M1r"):
            cc = out["cells"][f"{s}|{m}"]
            ax.scatter(cc["_J"], cc["_D"], s=6, color=COL[m], alpha=0.35, lw=0,
                       label=f"{m} (median J {cc['jaccard_median']:.2f}; ρ {cc['spearman_J_vs_D']:.2f})")
        ax.set_title(name[s]); ax.set_xlabel("Jaccard of selected gene sets (pair b, b′)"); _style(ax); ax.legend(frameon=False, fontsize=7.5)
    axs[0].set_ylabel("Mean |p̂ᵢᵇ − p̂ᵢᵇ′| over patients")
    fig.suptitle("Metric 13 · gene-set churn vs prediction agreement (2,000 random resample pairs)", fontsize=10)
    fig.tight_layout(); fig.savefig(fd / "F5_gene_churn_vs_agreement.png", dpi=150); plt.close(fig)


def summary(o, od, cfg):
    L = ["# G2 summary (generated by src/a_g2_metrics.py from stored predictions)", ""]
    L.append("| Scheme | Model | B | excl. | avg MAPE | MCSE | max MAPE | CII T1 mean | ≥0.2 @T1 | CII T2 mean | ≥0.2 @T2 | Uno Cτ orig (median) | Uno Cτ OOB (median) | genes (median) | Jaccard median | ρ(J, D) |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for k, c in o["cells"].items():
        s, m = k.split("|")
        g = lambda x, f="{:.3f}": (f.format(c[x]) if c.get(x) is not None else "—")
        L.append(f"| {s} | {m} | {c['B_used']} | {c['excluded']} | {g('avg_MAPE','{:.4f}')} | {g('MCSE_avg_MAPE','{:.4f}')} | {g('max_MAPE')} | {g('CII_T1_mean')} | {g('share_CII_ge_0.2_T1','{:.1%}')} | {g('CII_T2_mean')} | {g('share_CII_ge_0.2_T2','{:.1%}')} | {g('unoC_original_median')} | {g('unoC_oob_median')} | {g('n_selected_median','{:.0f}')} | {g('jaccard_median')} | {g('spearman_J_vs_D','{:.2f}')} |")
    L += ["", "Reference (full-data) models: " + "; ".join(f"{m}: apparent Uno Cτ {v['uno_c_apparent']:.3f}, risk {v['min_risk']:.3f}–{v['max_risk']:.3f}" for m, v in o["reference"].items()), ""]
    L += ["## MCSE rule (A7 item 8)", "", ("No trigger: B = 200 stands for every cell." if not o["mcse_rule_triggers"] else json.dumps(o["mcse_rule_triggers"], indent=1)), ""]
    L += ["## Expectations (§3)", "", "```", json.dumps(o["expectations"], indent=1), "```", ""]
    if "Q2" in o:
        L += ["## Q2 criteria (§16)", "", "```", json.dumps(o["Q2"], indent=1), "```"]
    (od / "g2_summary.md").write_text("\n".join(L))


if __name__ == "__main__":
    main()
