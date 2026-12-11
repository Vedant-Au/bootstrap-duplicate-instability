"""Independent verifier for src/sim_oob.py (A19). Written 12 Nov 2026 (session 29) before either script was run on
simulation output. Different code path: no import of sim_metrics or sim_oob; files read directly; out-of-bag and
in-bag values collected per patient in explicit Python loops; own formulas for relative bias, its delta-method MCSE,
the "closer" verdict and the ratio. Compares with sim_oob_R<R>.json (tolerance 1e-12 absolute; verdicts must match).

  python3 -m src.sim_oob_verify --out out/SIM --R 100
"""
import sys, json, argparse, math
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
T1, n, J, B = 0.10, 196, 500, 100


def ok_files(paths, model, k):
    got = []
    for p in sorted(paths, key=lambda x: int(x.stem[1:])):
        z = np.load(p)
        if "status_" + model in z.files and z["status_" + model].item() != "excluded":
            got.append(z)
        if len(got) == k:
            return got
    raise SystemExit(f"not enough fits {paths[0].parent} {model}")


def relbias(est, tru):
    R = len(est); d = [e - t for e, t in zip(est, tru)]
    md, mt = sum(d) / R, sum(tru) / R
    vd = sum((x - md) ** 2 for x in d) / (R - 1); vt = sum((x - mt) ** 2 for x in tru) / (R - 1)
    cdt = sum((x - md) * (y - mt) for x, y in zip(d, tru)) / (R - 1)
    var = (vd / mt ** 2 + md ** 2 * vt / mt ** 4 - 2 * md * cdt / mt ** 3) / R
    return md, md / mt, math.sqrt(max(var, 0.0))


def closer(ea, eb, tru):
    d = [abs(a - t) - abs(b - t) for a, b, t in zip(ea, eb, tru)]; R = len(d)
    m = sum(d) / R; se = math.sqrt(sum((x - m) ** 2 for x in d) / (R - 1)) / math.sqrt(R)
    return m, ("A closer" if m < -2 * se else ("B closer" if m > 2 * se else "not resolved"))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--R", type=int, required=True); ap.add_argument("--out", required=True)
    a = ap.parse_args(); SIM = ROOT / a.out; R = a.R
    ref_json = json.loads((SIM / "metrics" / f"sim_oob_R{R}.json").read_text())
    truth = {m: np.stack([z["pred_" + m] for z in ok_files(list((SIM / "truth").glob("j*.npz")), m, J)]) for m in ("M0", "M1", "M2")}
    cells = [("S1", "M0"), ("S1", "M1"), ("S1", "M2"), ("S3", "M0"), ("S3", "M1"), ("S3", "M2"), ("S1g", "M1")]
    est = {c: {"oob": [], "ib": []} for c in cells}; allv = {c: [] for c in cells}; tru = {m: [] for m in ("M0", "M1", "M2")}
    for r in range(1, R + 1):
        zr = np.load(SIM / "core" / f"r{r:03d}" / "ref" / "b000.npz")
        ref = {m: [float(x) for x in zr["pred_" + m]] for m in ("M0", "M1", "M2")}
        for m in ("M0", "M1", "M2"):
            T = truth[m][:, (r - 1) * n: r * n]
            tru[m].append(float(np.mean([np.mean(np.abs(T[:, i] - ref[m][i])) for i in range(n)])))
        for s in ("S1", "S3", "S1g"):
            loaded = []                                           # every b file of this scheme, read once
            for p in sorted((SIM / "core" / f"r{r:03d}" / s).glob("b*.npz"), key=lambda x: int(x.stem[1:])):
                z = np.load(p); rec = {"bag": [int(x) for x in z["inbag"]]}
                for m in ("M0", "M1", "M2"):
                    if "status_" + m in z.files and z["status_" + m].item() != "excluded":
                        rec[m] = [float(x) for x in z["pred_" + m]]
                loaded.append(rec)
            for m in ("M0", "M1", "M2"):
                if (s, m) not in est:
                    continue
                use = [rec for rec in loaded if m in rec][:B]
                if len(use) != B:
                    raise SystemExit(f"not enough fits r{r} {s} {m}")
                p0 = ref[m]; oob_vals = [[] for _ in range(n)]; ib_vals = [[] for _ in range(n)]
                for rec in use:
                    pr, bag = rec[m], rec["bag"]
                    for i in range(n):
                        (oob_vals if bag[i] == 0 else ib_vals)[i].append(abs(pr[i] - p0[i]))
                est[(s, m)]["oob"].append(float(np.mean([np.mean(x) for x in oob_vals if x])))
                est[(s, m)]["ib"].append(float(np.mean([np.mean(x) for x in ib_vals if x])))
                allv[(s, m)].append(float(np.mean([np.mean(oob_vals[i] + ib_vals[i]) for i in range(n)])))
    worst, nchk, bad = 0.0, 0, []
    def chk(name, mine, theirs):
        nonlocal worst, nchk
        nchk += 1; d = abs(mine - theirs); worst = max(worst, d)
        if d > 1e-12: bad.append((name, mine, theirs))
    for (s, m) in cells:
        cj = ref_json["cells"][f"{s}|{m}"]
        for k, jk in (("oob", "O1_oob"), ("ib", "O1_inbag")):
            b_, rb, se = relbias(est[(s, m)][k], tru[m])
            chk(f"{s}|{m} {k} bias", b_, cj[jk]["bias"]); chk(f"{s}|{m} {k} rel_bias", rb, cj[jk]["rel_bias"]); chk(f"{s}|{m} {k} MCSE", se, cj[jk]["MCSE_rel_bias"])
        b_, rb, se = relbias(allv[(s, m)], tru[m]); chk(f"{s}|{m} all rel_bias", rb, cj["all_P1"]["rel_bias"])
    pairs = {"M1|S1o_vs_S1": (est[("S1", "M1")]["oob"], allv[("S1", "M1")], "M1"), "M1|S1o_vs_S1g": (est[("S1", "M1")]["oob"], allv[("S1g", "M1")], "M1"),
             "M1|S1go_vs_S1g": (est[("S1g", "M1")]["oob"], allv[("S1g", "M1")], "M1"), "M1|S3o_vs_S3": (est[("S3", "M1")]["oob"], allv[("S3", "M1")], "M1"),
             "M0|S1o_vs_S1": (est[("S1", "M0")]["oob"], allv[("S1", "M0")], "M0"), "M2|S1o_vs_S1": (est[("S1", "M2")]["oob"], allv[("S1", "M2")], "M2")}
    for k, (ea, eb, m) in pairs.items():
        md, verdict = closer(ea, eb, tru[m]); chk(k + " mean_d", md, ref_json["O2"][k]["mean_d"])
        nchk += 1
        if verdict != ref_json["O2"][k]["verdict"]: bad.append((k, verdict, ref_json["O2"][k]["verdict"]))
    for name, (s1, s0) in {"S1o": ("S1", "S1"), "S1go": ("S1g", "S1"), "S3o": ("S3", "S3")}.items():
        er = [x / y for x, y in zip(est[(s1, "M1")]["oob"], est[(s0, "M0")]["oob"])]; trr = [x / y for x, y in zip(tru["M1"], tru["M0"])]
        chk(name + " ratio", sum(er) / R, ref_json["O3"][name]["mean_est_ratio"])
        chk(name + " within25", sum(abs(e / t - 1) <= 0.25 for e, t in zip(er, trr)) / R, ref_json["O3"][name]["share_within_25pct"])
    res = {"R": R, "checks": nchk, "worst_abs_diff": worst, "failures": bad, "pass": not bad}
    (SIM / "metrics" / f"sim_oob_verification_R{R}.json").write_text(json.dumps(res, indent=1, default=str))
    print(json.dumps(res, default=str))


if __name__ == "__main__":
    main()
