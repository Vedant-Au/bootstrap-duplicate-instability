# Where each table and figure comes from

Every measure is computed from stored predictions by the script named here and written to the file named here. Each metric script has an independent verification script whose record sits beside the result.

## Main text

| Item | Script | Output | Verification |
|---|---|---|---|
| Table 1. Analysis cohort | `src/paper_table1.py` | `out/PAPER/table1.json` | counts checked against protocol §20 |
| Table 2. Instability by model and scheme (S1, S3) | `src/a_g2_metrics.py` | `out/A/G2/g2_metrics.json` | `src/g2_verify.py` → `g2_verification.json` |
| Table 3. Ordinary and duplicate-aware inner folds (S1, SA6, S2, SA6b, S3) | `src/a_g3_metrics.py`, `src/a_sa6b_metrics.py` | `out/A/G3/g3_metrics.json`, `sa6b_metrics.json` | `src/g3_verify.py`, `src/sa6b_verify.py` |
| Section 3.3. Tuned forest (SA8, SA8g) | `src/a_sa8_metrics.py` | `out/A/SA8/sa8_metrics.json` | `src/sa8_verify.py` |
| Section 3.3. In-bag and out-of-bag patients, copy counts (Figure 3) | `src/a_extra_metrics.py` | `out/A/EXTRA/extra_metrics.json` | `src/extra_verify.py` |
| Section 3.4. Sensitivity to the reference fit's seed (A13, post hoc) | `src/a_a13_refseed.py` | `out/A/A13/a13_metrics.json` | `src/a13_verify.py` |
| Table 4. Sensitivity analyses SA1–SA5, SA7 | `src/a_sa_metrics.py` | `out/A/SA/sa_metrics_*.json` | `src/sa_verify.py` |
| Section 3.4. Sources of variation | `src/a_d9_metrics.py`, `src/a_d9_mcse.py` | `out/A/D9/d9_metrics.json`, `d9_mcse.json` | `src/d9_verify.py` |
| Table 5. Simulation, primary scenario: relative bias | `src/sim_metrics.py` | `out/SIM/metrics/sim_metrics_R100.json` | `src/sim_verify.py` → `sim_verification_R100.json` |
| Table 6. Model comparison and patient-level agreement, both scenarios | `src/sim_metrics.py` (via `src/sim_scenario.py` for the stronger-signal scenario) | `out/SIM/metrics/sim_metrics_R100.json`, `out/SIM_SIG/metrics/sim_metrics_R50.json` | `src/sim_verify.py` |
| Sections 3.5–3.6. Single-fit spread as an alternative target (post hoc) | `src/sim_posthoc.py` | `out/SIM/metrics/sim_posthoc_R100.json`, `out/SIM_SIG/metrics/sim_posthoc_R50.json` | not independently recomputed |
| Section 3.7. Out-of-bag reading (A19, post hoc) | `src/sim_oob.py` | `out/SIM/metrics/sim_oob_R100.json`, `out/SIM_SIG/metrics/sim_oob_R50.json` | `src/sim_oob_verify.py` (average-level measures, comparisons and ratios) |
| Figures 1–4 | `src/paper_figures.py` | `out/PAPER/fig1_instability_plots.png`, `fig2_leak_arms.png`, `fig3_inbag_copies.png`, `fig4_simulation_bias.png` | recomputed values in `out/PAPER/figures_check.json` |

## Supporting Information

| Item | Script | Output |
|---|---|---|
| S3. Code checks (GUSTO-I reproduction, Breslow risk, λ cross-validation, solver tolerance, metric helpers) | `src/g1a_gusto.py` … `src/g1f_metric_checks.py`, `src/test_*.py` | `out/g1a_gusto.json` … `out/g1f_metric_checks.json`, `out/SIM/test_a16_*.json` |
| S4–S5. Full results by scheme; duplicate-leak tests | as Tables 2 and 3 | as Tables 2 and 3 |
| S6. Reference-seed sensitivity | `src/a_a13_refseed.py`, `src/a13_detail.py` | `out/A/A13/` |
| S7. Sensitivity analyses | `src/a_sa_metrics.py`, `src/a_sa8_metrics.py` | `out/A/SA/`, `out/A/SA8/` |
| S8. Secondary measures (calibration instability, subgroups, in-bag split) | `src/a_extra_metrics.py` | `out/A/EXTRA/` |
| S9. Sources of variation | `src/a_d9_metrics.py` | `out/A/D9/` |
| S10. Simulation (mechanism, full performance, execution checks, out-of-bag reading) | `src/sim_dgm.py`, `src/sim_metrics.py`, `src/sim_posthoc.py`, `src/sim_oob.py`, `src/sim_integrity_check*.py` | `out/SIM/`, `out/SIM_SIG/` |
