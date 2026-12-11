# Bootstrap duplicates in inner cross-validation and the estimated instability of tuned prognostic models

Code, configuration, protocol and result summaries for the manuscript

> *Bootstrap duplicates in inner cross-validation inflate the estimated instability of tuned prognostic models: a gene-expression case study and simulation* (2026, in preparation).

**One-page summary** (click the page to open the PDF):

<a href="project_summary.pdf"><img src="project_summary.png" width="640" alt="One-page summary of the study: question, design and main findings"></a>

The study applies the bootstrap stability check of Riley and Collins (2023, *Biometrical Journal* 65:2200302) to clinical, elastic-net and random-forest survival models in a gene-expression cohort (GSE7390), and examines what happens when copies of a patient in a bootstrap sample fall on both sides of the inner cross-validation used for tuning. A simulation calibrated to the cohort compares the procedures with a known truth.

## Contents

| Path | What it holds |
|---|---|
| `src/` | All analysis code: model pipelines (`a_core.py`), the resampling runner (`run_A.py`), metric scripts, independent verification scripts, the simulation (`sim_*.py`) and the scripts for the paper's Table 1 and figures |
| `configs/` | One YAML file per analysis arm, with seeds and settings. `*.sha256` manifests list configuration hashes |
| `docs/02b_protocol_A.md` | The analysis protocol, frozen on 4 October 2026, with all dated amendments (A1–A19) in §19 |
| `docs/protocol_snapshots/` | The protocol as it stood before amendments A16, A17, A18 and A19 |
| `docs/TABLES_AND_FIGURES.md` | Which script and which output file each table and figure of the paper comes from |
| `docs/HASH_KEYS.md` | The dated notes ("keys") that recorded the protocol's and the key scripts' SHA-256 before each analysis was run, checked against the files here (`python3 docs/check_hash_keys.py`) |
| `docs/SHA256SUMS.txt` | SHA-256 of every file in `src/`, `configs/` and `docs/` at release |
| `out/` | Result summaries (JSON), verification records and figures, at the paths the scripts write them to |
| `data/README.md` | How to obtain the data |
| `run_all.sh` | The steps in the order they were run |
| `project_summary.pdf`, `project_summary.png` | One-page summary of the study and its findings (PDF, and the image shown above) |

## Not included

- **Data.** GSE7390 is public (Gene Expression Omnibus). The GUSTO-I data used for one code check come from the supplementary material of Riley and Collins (2023). See `data/README.md`.
- **Stored predictions.** Every fit stores its predictions for all patients (one `.npz` file per resample, about 2.6 GB in total), and every measure is computed from those files by a separate script. They are too large for this repository and will be deposited with a DOI at submission. The files under `out/` are the summaries computed from them.

## Software

Python 3.10 on Linux (3.10.12 on aarch64 and 3.10.20 on x86_64). Pinned versions are in `requirements.txt`: NumPy 2.2.6, pandas 2.3.3, SciPy 1.15.3, scikit-learn 1.7.2, scikit-survival 0.25.0, PyYAML 6.0.3; lifelines 0.30.0 is used only by verification scripts.

```bash
bash setup_env.sh        # installs the pinned versions; scikit-survival is built from source on aarch64
```

## Running the analysis

`run_all.sh` lists every step in order. `DRY_RUN=1 bash run_all.sh` prints the commands without running them.

1. **Data** (`parse_series_matrix.py`, `qc_gse7390.py`).
2. **Code checks before any result** (`g0_timing.py`, `g1a`–`g1f`, `test_*.py`), including the reproduction of Riley and Collins' published GUSTO-I result.
3. **Fits.** `run_A.py` fits every pipeline in every resample of one configuration and stores the predictions. It runs in resumable chunks (`--budget` seconds per call) and reports `remaining_tasks` with `--status`.
4. **Measures and verification.** Each `a_*_metrics.py` script reads stored predictions only. Each has an independent `*_verify.py` that recomputes the measures by a separate code path.
5. **Simulation.** `sim_dgm.py` (data-generating mechanism), `sim_run.py` (truth and core fits), `sim_metrics.py`, `sim_verify.py`, `sim_posthoc.py`; `sim_scenario.py` runs the same entry points for the post hoc stronger-signal scenario; `sim_oob.py` and `sim_oob_verify.py` give the post hoc out-of-bag reading.
6. **Paper outputs.** `paper_table1.py`, `paper_figures.py`.

The fitting steps are long: the primary simulation alone is of the order of 100 core-hours and the stronger-signal scenario about 75. `run_all.sh` records the order and the commands; the fitting steps have not been re-executed from start to finish through that script.

## Pre-specification

The protocol (`docs/02b_protocol_A.md`) was frozen before any GSE7390 result. Each later change is a dated amendment that states whether it was made before or after the results it concerns. Three analyses are post hoc and are labelled as such wherever they are reported: A13 (sensitivity to the seed of the reference fit), A18 (stronger-signal simulation scenario) and A19 (out-of-bag reading of the simulation). The protocol and its snapshots are reproduced unedited, so that their hashes can be checked. `docs/HASH_KEYS.md` lists the hashes recorded before each analysis and where a released file differs from its recorded version.

## Reproducibility notes

- Seeds are fixed in the configuration files; resample `b` uses the same seed in every scheme, so schemes can be paired by resample.
- Cox-type fits agreed between the two machines used to within 10⁻¹³. Forest fits are not bit-identical across platforms, so forest comparisons and simulation repetitions were each kept within one machine.
- Filtering, standardisation and tuning are inside the pipeline and are repeated in every resample.

## Licence

Code: MIT (see `LICENSE`). The protocol and result summaries may be reused with attribution.
