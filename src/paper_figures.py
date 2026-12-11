"""Session 28 (5 Nov 2026): figures for the paper, drawn from stored predictions / metric JSONs only (no refits).
Run from the project root: python3 src/paper_figures.py  -> out/PAPER/fig{1..4}.png and out/PAPER/figures_check.json
Every plotted summary that also appears in the text is recomputed here and written to figures_check.json, so the
figure, the text and the source JSONs can be compared (Rule 3)."""
import json, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]; A = ROOT/"out"/"A"; OUTD = ROOT/"out"/"PAPER"; OUTD.mkdir(parents=True, exist_ok=True)
B = 200
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlesize": 9.5, "savefig.dpi": 300})
COL = {"S1": "#C0392B", "SA6": "#2471A3", "S2": "#E67E22", "SA6b": "#5DADE2", "S3": "#1E8449"}
chk = {}

def cell(run, scheme, model):
    P = pd.read_parquet(A/run/"predictions.parquet"); R = pd.read_parquet(A/run/"resamples.parquet")
    st = R[(R.scheme == scheme) & (R.model == model)].sort_values("b")
    good = st[st.status != "excluded"].b.to_numpy()[:B]; assert len(good) == B
    sub = P[(P.scheme == scheme) & (P.model == model) & P.b.isin(good)].sort_values(["b", "patient"])
    n = sub.patient.nunique(); M = sub.pred.to_numpy().reshape(B, n); I = sub.inbag.to_numpy().reshape(B, n)
    ref = P[(P.scheme == "ref") & (P.model == model)].sort_values("patient").pred.to_numpy()
    genes = None
    sp = A/run/"selected_probes.parquet"
    if sp.exists() and model in ("M1", "M1r"):
        S = pd.read_parquet(sp); S = S[(S.scheme == scheme) & (S.model == model)]
        cnt = S.groupby("b").size(); genes = np.array([int(cnt.get(b, 0)) for b in good])
    return M, I, ref, genes

CELLS = {("S1", "M0"): ("G2", "S1", "M0"), ("S1", "M1"): ("G2_tol9_M1", "S1", "M1"), ("SA6", "M1"): ("G3_SA6", "S1", "M1"),
         ("S3", "M0"): ("G2", "S3", "M0"), ("S3", "M1"): ("G2_tol9_M1", "S3", "M1"), ("S2", "M1"): ("G3_S2", "S2", "M1"),
         ("SA6b", "M1"): ("G3_SA6b", "S2", "M1")}
D = {k: cell(*v) for k, v in CELLS.items()}
for k, (M, I, ref, g) in D.items():
    chk[f"{k[0]}|{k[1]}"] = {"avg_MAPE": float(np.abs(M - ref).mean()),
                            "CII_ge_0.2_T1": float((((M >= 0.1) != (ref >= 0.1)).mean(0) >= 0.2).mean()),
                            "genes_median": (float(np.median(g)) if g is not None else None)}

# ---- Figure 1: instability plots, M0 and M1 x S1, S1 + duplicate-aware CV, S3
# Lines: 2.5th and 97.5th percentiles of all resample predictions pooled within 20 equal-count bins of reference risk.
fig, ax = plt.subplots(2, 3, figsize=(7.2, 5.0), sharex=True, sharey=True)
panels = [[("S1", "M0"), ("S1", "M0"), ("S3", "M0")], [("S1", "M1"), ("SA6", "M1"), ("S3", "M1")]]
cols = ["S1 bootstrap", "S1 + duplicate-aware CV", "S3 subsample"]; rows = ["M0 clinical Cox", "M1 elastic-net Cox"]
for r in range(2):
    for c in range(3):
        a = ax[r, c]; key = panels[r][c]; M, I, ref, g = D[key]; colr = COL["SA6" if c == 1 else key[0]]
        a.scatter(np.repeat(ref[None, :], B, 0).ravel(), M.ravel(), s=0.6, alpha=0.06, color=colr, rasterized=True)
        edges = np.quantile(ref, np.linspace(0, 1, 21)); mid, lo, hi = [], [], []
        for k in range(20):
            sel = (ref >= edges[k]) & (ref <= edges[k + 1]); v = M[:, sel].ravel()
            mid.append(ref[sel].mean()); lo.append(np.percentile(v, 2.5)); hi.append(np.percentile(v, 97.5))
        a.plot(mid, lo, lw=1, color="k"); a.plot(mid, hi, lw=1, color="k")
        a.plot([0, 1], [0, 1], ls="--", lw=0.7, color="0.4"); a.axhline(0.1, ls=":", lw=0.6, color="0.3"); a.axvline(0.1, ls=":", lw=0.6, color="0.3")
        a.set_xlim(0, 0.6); a.set_ylim(0, 1)
        lab = f"average MAPE {np.abs(M - ref).mean():.3f}" + ("\n(no inner CV: as S1)" if (r == 0 and c == 1) else "")
        a.text(0.04, 0.96, lab, transform=a.transAxes, va="top", fontsize=7.5, bbox=dict(fc="white", ec="none", alpha=0.85, pad=1.5))
        if r == 0: a.set_title(cols[c])
        if r == 1: a.set_xlabel("5-year risk, reference model")
        if c == 0: a.set_ylabel(rows[r] + "\n5-year risk, resample models")
fig.tight_layout(); fig.savefig(OUTD/"fig1_instability_plots.png"); plt.close(fig)

# ---- Figure 2: arms for M1 (average MAPE +/- 2 MCSE from the published JSONs; genes per resample from stored fits)
g3 = json.load(open(A/"G3"/"g3_metrics.json")); s6b = json.load(open(A/"G3"/"sa6b_metrics.json"))
def find(d, arm, model):
    for key in (f"{arm}|{model}", f"{arm}_{model}"):
        for cont in (d, d.get("cells", {})):
            if key in cont: return cont[key]
    raise KeyError((arm, model))
arms = ["S1", "SA6", "S2", "SA6b", "S3"]
val, mc = [], []
for arm in arms:
    src = s6b if arm == "SA6b" else g3
    c = find(src, arm, "M1"); v = c.get("avg_MAPE", c.get("avg_mape")); m = c["MCSE_avg_MAPE"]
    val.append(v); mc.append(m)
chk["fig2_avg_MAPE_from_json"] = dict(zip(arms, val)); chk["fig2_MCSE_from_json"] = dict(zip(arms, mc))
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8), gridspec_kw={"width_ratios": [1, 1.3]})
for i, arm in enumerate(arms):
    ax[0].errorbar(i, val[i], yerr=2*mc[i], fmt="o", color=COL[arm], capsize=3)
ax[0].set_xticks(range(5)); ax[0].set_xticklabels(arms)
ax[0].set_ylabel("Average MAPE (± 2 MCSE)"); ax[0].set_ylim(0, 0.17); ax[0].set_title("A  Instability of M1")
bp = ax[1].boxplot([D[(a, "M1")][3] for a in arms], patch_artist=True, widths=0.55, flierprops={"markersize": 2}, medianprops={"color": "k"})
for p, a in zip(bp["boxes"], arms): p.set_facecolor(COL[a]); p.set_alpha(0.75)
ax[1].axhline(6, ls="--", lw=0.8, color="0.3", label="full-data reference (6 genes)"); ax[1].legend(frameon=False, fontsize=7.5, loc="upper right")
ax[1].set_xticks(range(1, 6)); ax[1].set_xticklabels(arms); ax[1].set_ylabel("Genes selected per resample model"); ax[1].set_title("B  Model size")
fig.tight_layout(); fig.savefig(OUTD/"fig2_leak_arms.png"); plt.close(fig)

# ---- Figure 3: in-bag vs out-of-bag deviation by number of copies (pooled (i, b) pairs, as docs/16 section 2)
fig, ax = plt.subplots(figsize=(4.2, 2.9))
for key, lab, colr, mk in [(("S1", "M1"), "M1, S1", COL["S1"], "o"), (("SA6", "M1"), "M1, SA6 (duplicate-aware)", COL["SA6"], "s"),
                           (("S1", "M0"), "M0, S1", "0.45", "^")]:
    M, I, ref, g = D[key]; dev = np.abs(M - ref); cc = np.minimum(I, 3)
    ys = [float(dev[cc == k].mean()) for k in range(4)]; chk[f"fig3_{key[0]}|{key[1]}_by_copies"] = ys
    ax.plot(range(4), ys, marker=mk, color=colr, label=lab)
ax.set_xticks(range(4)); ax.set_xticklabels(["0 (out of bag)", "1", "2", "≥ 3"]); ax.set_xlabel("Copies of the patient in the bootstrap sample")
ax.set_ylabel("Mean |resample − reference| risk"); ax.set_ylim(0, 0.22); ax.legend(frameon=False, fontsize=7.5)
fig.tight_layout(); fig.savefig(OUTD/"fig3_inbag_copies.png"); plt.close(fig)

# ---- Figure 4: simulation relative bias (+/- 2 MCSE), both scenarios
sims = {"Primary (R = 100)": ROOT/"out"/"SIM"/"metrics"/"sim_metrics_R100.json",
        "Stronger signal, post hoc (R = 50)": ROOT/"out"/"SIM_SIG"/"metrics"/"sim_metrics_R50.json"}
order = ["S1|M0", "S3|M0", "S1|M1", "S1g|M1", "S3|M1", "S1|M2", "S3|M2"]
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9), sharey=True)
for a, (name, p) in zip(ax, sims.items()):
    d = json.load(open(p))["cells"]; rb = [d[c]["P1"]["rel_bias"] for c in order]; m = [d[c]["P1"]["MCSE_rel_bias"] for c in order]
    chk[f"fig4_{name}"] = dict(zip(order, rb))
    for i, c in enumerate(order):
        a.errorbar(i, rb[i], yerr=2*m[i], fmt="o", color=COL[{"S1g": "SA6"}.get(c.split("|")[0], c.split("|")[0])], capsize=2.5)
    a.axhline(0, color="k", lw=0.7); a.axhspan(-0.25, 0.25, color="0.92", zorder=0)
    a.set_xticks(range(7)); a.set_xticklabels([c.replace("|", "\n") for c in order], fontsize=7.5); a.set_title(name)
ax[0].set_ylabel("Relative bias of average MAPE\n(estimate ÷ truth − 1, ± 2 MCSE)")
fig.tight_layout(); fig.savefig(OUTD/"fig4_simulation_bias.png"); plt.close(fig)

json.dump(chk, open(OUTD/"figures_check.json", "w"), indent=1); print(json.dumps(chk, indent=0)[:3000])
