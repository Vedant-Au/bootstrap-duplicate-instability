"""Numbers quoted in 13 part 3 that are not in d9_metrics/d9_checks (session 21). Reads stored files only."""
import sys, json
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import a_d9_metrics as D
P = D.arm_array("S1", "M0", False)
mr = P.mean(1); msw = ((P - mr[:, None, :]) ** 2).sum((0, 1)) / (20 * 9)
out = {"M0_max_MSW": float(msw.max())}
g = []
for k in range(1, 10):
    for b in range(1, 21):
        with np.load(D.OUT / f"D9_SA6_k{k}" / "S1" / f"b{b:03d}.npz", allow_pickle=True) as z: g.append(int(z["n_selected_M1"]))
g = np.array(g); out["SA6_M1_share_fits_le2_genes"] = float((g <= 2).mean())
m = json.loads((D.OUT / "D9" / "d9_metrics.json").read_text())
out["ref_seed_sd_M1_over_SA6_mape_0.0485"] = m["full_data"]["M1"]["sd_over_seeds"]["median"] / 0.0485
(D.OUT / "D9" / "d9_textchecks.json").write_text(json.dumps(out, indent=1)); print(out)
