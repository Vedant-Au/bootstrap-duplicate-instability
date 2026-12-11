#!/usr/bin/env bash
# Steps of the analysis in the order they were run. Run from the repository root.
#   DRY_RUN=1 bash run_all.sh     print the commands only
#   BUDGET=3600 WORKERS=4 bash run_all.sh
# The fitting steps (run_cfg, sim) take many core-hours and are resumable: rerunning continues where a run stopped.
# The metric and verification steps read stored predictions only.
set -euo pipefail
BUDGET="${BUDGET:-3600}"; WORKERS="${WORKERS:-}"
run () { echo "+ $*"; if [ -z "${DRY_RUN:-}" ]; then "$@"; fi; }
run_cfg () {            # fit every resample of one configuration, in chunks, until none remain
  if [ -n "${DRY_RUN:-}" ]; then echo "+ python3 -m src.run_A --config $1 (repeated until remaining_tasks = 0)"; return; fi
  until python3 -m src.run_A --config "$1" --status | grep -q '"remaining_tasks": 0'; do
    python3 -m src.run_A --config "$1" --budget "$BUDGET" ${WORKERS:+--workers "$WORKERS"}
  done
}
sim_until () {          # $1 = status key that must reach 0, rest = command to repeat
  local key="$1"; shift
  if [ -n "${DRY_RUN:-}" ]; then echo "+ $* (repeated until $key = 0)"; return; fi
  until "${STATUS[@]}" | grep -q "\"$key\": 0"; do "$@" --budget "$BUDGET" ${WORKERS:+--workers "$WORKERS"}; done
}

# 0. Environment ------------------------------------------------------------------------------------------------
run bash setup_env.sh

# 1. Data (see data/README.md) ----------------------------------------------------------------------------------
run python3 src/parse_series_matrix.py data_raw/GSE7390_series_matrix.txt.gz GSE7390
run python3 src/qc_gse7390.py

# 2. Code checks before any result (protocol section 11) --------------------------------------------------------
run python3 src/g0_timing.py
run python3 src/g1a_gusto.py
run python3 src/g1b_gusto.py
run python3 src/g1c_breslow.py
run python3 src/g1d_lambda_cv.py
run python3 src/g1e_tol_sim.py 3
run python3 src/g1e_tol_sim.py 4
run python3 src/g1f_metric_checks.py

# 3. Primary analysis: S1 and S3 (protocol sections 6-8; amendments A7, A8) -------------------------------------
run_cfg configs/G2.yaml
run python3 -m src.run_A --config configs/G2.yaml --safeguard
run_cfg configs/G2_tol9_M1.yaml
run_cfg configs/G2_tol9_M1r.yaml
run python3 -m src.a_g2_metrics
run python3 -m src.g2_verify

# 4. Duplicate-leak tests: S2, SA6, SA6b (A9-A11) ---------------------------------------------------------------
run_cfg configs/G3_S2.yaml
run_cfg configs/G3_SA6.yaml
run python3 -m src.a_g3_metrics
run python3 -m src.g3_verify --sa6
run_cfg configs/G3_SA6b.yaml
run_cfg configs/G3_SA6b_B500.yaml
run python3 src/a_sa6b_metrics.py
run python3 src/a_sa6b_metrics.py --b500
run python3 src/sa6b_verify.py
run python3 src/sa6b_verify.py --b500

# 5. Sources of variation (A12) and sensitivity to the reference fit's seed (A13, post hoc) ---------------------
for c in configs/D9_*.yaml; do run_cfg "$c"; done
run python3 src/a_d9_metrics.py
run python3 src/d9_verify.py
run python3 src/a_d9_mcse.py
run python3 src/d9_checks.py
run python3 src/a_a13_refseed.py
run python3 src/a13_verify.py

# 6. Sensitivity analyses SA1-SA5, SA7 (A14) and SA8 (A15) ------------------------------------------------------
run python3 src/test_a14.py
for c in SA1_dmfs SA2_excl2 SA3_1se SA4_lasso SA5_unstrat SA7_grade; do run_cfg "configs/$c.yaml"; done
run python3 src/a_sa_metrics.py
run python3 src/sa_verify.py SA1_dmfs SA2_excl2 SA3_1se SA4_lasso SA5_unstrat SA7_grade
run python3 src/test_a15.py
run_cfg configs/SA8_M2t.yaml
run_cfg configs/SA8g_M2t.yaml
run python3 src/a_sa8_metrics.py
run python3 src/sa8_verify.py

# 7. Secondary measures (protocol section 7; A4) ----------------------------------------------------------------
run python3 -m src.a_extra_metrics
run python3 -m src.extra_verify

# 8. Simulation, primary scenario (A16, A17) --------------------------------------------------------------------
run python3 -m src.sim_dgm calibrate
run python3 -m src.sim_dgm dev
run python3 -m src.test_a16 all
STATUS=(python3 -m src.sim_run --task status)
sim_until truth_todo python3 -m src.sim_run --task truth
sim_until core_todo_r1_to_50 python3 -m src.sim_run --task core --r-range 1:50
run python3 -m src.sim_metrics --R 50        # the extension rule (A16 M.4) is evaluated here; it fired
run python3 -m src.sim_verify --R 50
# Extension to R = 100. The status command covers r = 1..50 only: repeat the next command until
# sim_integrity_check.py reports no missing file.
run python3 -m src.sim_run --task core --r-range 51:100 --budget "$BUDGET"
run python3 src/sim_integrity_check.py
run python3 -m src.sim_metrics --R 100
run python3 -m src.sim_verify --R 100
run python3 -m src.sim_posthoc --R 100

# 9. Simulation, post hoc stronger-signal scenario (A18) --------------------------------------------------------
# The variance ratio 16 was chosen by the pilot rule of A18 item 4 (command "pilot"; out/SIM_SIG/pilot_result.json).
SIG=(python3 -m src.sim_scenario --out out/SIM_SIG --cfg configs/SIM_SIG.yaml --var-ratio 16)
run "${SIG[@]}" calibrate
run "${SIG[@]}" dev
STATUS=("${SIG[@]}" run --task status)
sim_until truth_todo "${SIG[@]}" run --task truth
sim_until core_todo_r1_to_50 "${SIG[@]}" run --task core --r-range 1:50
run python3 src/sim_integrity_check_sig.py
run "${SIG[@]}" metrics --R 50
run "${SIG[@]}" verify --R 50
run "${SIG[@]}" posthoc --R 50

# 10. Post hoc out-of-bag reading of both scenarios (A19) -------------------------------------------------------
run python3 -m src.sim_oob --out out/SIM --R 100
run python3 -m src.sim_oob_verify --out out/SIM --R 100
run python3 -m src.sim_oob --out out/SIM_SIG --R 50
run python3 -m src.sim_oob_verify --out out/SIM_SIG --R 50

# 11. Paper outputs ---------------------------------------------------------------------------------------------
run python3 src/paper_table1.py
run python3 src/paper_figures.py
