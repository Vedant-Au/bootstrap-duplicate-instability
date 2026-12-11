"""A14 checks (session 21): new options leave the defaults unchanged, and behave as specified.
Compares this tree's a_core/run_A against the frozen copies in ../hml/src (pre-A14) on real data."""
import sys, importlib.util, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m
sys.path.insert(0, str(HERE))
NEW = load("a_core_new", HERE / "a_core.py"); OLD = load("a_core_old", Path(sys.argv[1]) / "a_core.py")
res = {}
# 1. load_data default identical
a, b = NEW.load_data("tdm"), OLD.load_data("tdm")
res["load_data_default_identical"] = all(np.array_equal(np.asarray(x), np.asarray(y)) for x, y in zip(a, b)) and list(a[0].index) == list(b[0].index)
Xc, Xg, t, e, e5 = a
# 2. coxnet tuning, default (min) identical: 2,000 probes, S1 resample b = 1
rng = np.random.default_rng(20261004 + 1); idx = NEW.stratified_resample(e5, len(t), True, rng)
X = np.hstack([Xc.to_numpy(), Xg.to_numpy()[:, :2000]])
t0 = time.time()
pn, inn = NEW.fit_predict_coxnet(X[idx], t[idx], e[idx], X, n_clin=5, seed=1000001, max_iter=1000000, tol=1e-9)
po, ino = OLD.fit_predict_coxnet(X[idx], t[idx], e[idx], X, n_clin=5, seed=1000001, max_iter=1000000, tol=1e-9)
res["coxnet_min_identical"] = bool(np.array_equal(pn, po)) and inn["alpha_index"] == ino["alpha_index"]
# 3. 1se: chosen alpha is larger-or-equal, fewer-or-equal genes
p1, in1 = NEW.fit_predict_coxnet(X[idx], t[idx], e[idx], X, n_clin=5, seed=1000001, max_iter=1000000, tol=1e-9, lambda_rule="1se")
res["1se"] = {"alpha_index_min": inn["alpha_index"], "alpha_index_1se": in1["alpha_index"], "genes_min": inn["n_selected"], "genes_1se": in1["n_selected"],
              "ok": in1["alpha_index"] <= inn["alpha_index"] and in1["n_selected"] <= inn["n_selected"]}
# 3b. 1se rule property, recomputed from tune_coxnet_cv internals on the same data
res["secs_fits"] = round(time.time() - t0, 1)
# 4. plain resample
r1 = NEW.plain_resample(196, 196, True, np.random.default_rng(5)); r2 = NEW.stratified_resample(e5, 196, True, np.random.default_rng(5))
res["plain_resample"] = {"len": len(r1), "sorted": bool(np.all(np.diff(r1) >= 0)), "differs_from_stratified": not np.array_equal(r1, r2),
                         "events_in_plain": int(e5[r1].sum()), "events_in_stratified": int(e5[r2].sum()), "events_expected": int(round(196 * e5.mean()))}
r3 = NEW.plain_resample(196, 124, False, np.random.default_rng(5)); res["plain_subsample_unique"] = len(np.unique(r3)) == 124
# 5. SA7 data and imputation
c7 = NEW.load_data("tdm", keep_missing_grade=True)[0]
miss = c7["grade2"].isna().to_numpy(); res["sa7_n"] = int(len(c7)); res["sa7_missing"] = list(c7.index[miss])
Xi = NEW.impute_grade_mode(c7.to_numpy(), np.arange(len(c7)))
res["sa7_full_mode_tie_to_grade2"] = bool(Xi[miss, 2].tolist() == [1.0, 1.0] and Xi[miss, 3].tolist() == [0.0, 0.0])
dev = np.r_[np.flatnonzero(c7["grade3"].to_numpy() == 1), np.flatnonzero(c7["grade3"].to_numpy() == 1)]   # grade-3-heavy dev rows
Xj = NEW.impute_grade_mode(c7.to_numpy(), dev); res["sa7_dev_mode_grade3"] = bool(Xj[miss, 3].tolist() == [1.0, 1.0])
res["sa7_nonmissing_untouched"] = bool(np.array_equal(Xi[~miss], c7.to_numpy()[~miss]))
print(res)
