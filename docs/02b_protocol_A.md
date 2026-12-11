# Protocol v2 — Candidate A: individual-level prediction instability in transcriptomic survival models

**Version 2.0, written 4 October 2026 (session 8), before any GSE7390 instability result exists.**
Vedant Audichya (with Claude). Status: **pre-specified, not externally registered.**

- **Supersedes** `02_research_protocol.md` (protocol v1, Design 3, killed 28 Aug) for everything about Candidate A.
- **Inputs:** DEC-1 to DEC-6 (`07_decisions.md`), the stand and plan (`08_next_steps.md`), the Phase 1 verdict (`09_phase1_search.md`), and the §8 (plus methods) of the design-relevant cards re-read this session: 01, 02, 03, 04, 05, 06, 07, K2, N1–N3 and N5–N14. Other cards (K1, K3–K5, N4, 08a/b, 35, 36, x_) are cited from earlier sessions' reading, as summarised in `08` §2. Card references are given as [card ID].
- **Freeze rule.** The SHA-256 of this file is recorded in `00_STATUS.md` at the end of session 8. Any later change goes in §19 (Amendments) with a date and a reason, and is flagged as made **before** or **after** results were seen. Nothing above §19 is edited silently.
- **Choices marked ◇** are Claude's proposals. Vedant can change them before Gate G2 (§11) without it counting as a deviation.

---

## 1. Background in four lines

1. Gene lists from omics prognostic models are unstable [03, K4/K5, N3]. Performance estimates depend on the resampling scheme [N4, K1].
2. Individual-level prediction instability has a quantitative framework (bootstrap re-development; MAPE; instability plots; classification instability) [01, N5, N14]. It has been applied to low-dimensional clinical models, including Cox models without selection [N1], and to germline PRS (D23).
3. The Phase 1 recorded search (`09`, 4 Oct 2026) found **no** application of resampling-based individual-level instability to a **transcriptomic survival** model with **data-driven selection**, and no study of whether the **resampling scheme** changes the individual-level answer. Riley's 2025 guidance specifies bootstrap(n) only [N14 §5b].
4. Published hints point both ways: correlated genes may keep predictions stable while gene lists churn [01 p. 19; N2 p. 1227], or the churn may carry through to predictions [N3 p. 681].

## 2. Questions

- **Q1 (substantive).** For a patient in GSE7390, how much would her predicted 5-year distant-metastasis risk, and her classification at fixed risk thresholds, change if the model had been developed on a different sample of the same size? How does this differ between a clinical-only Cox model, a penalised Cox model with 22,283 probes, and a random survival forest?
- **Q2 (methodological).** Does the answer to Q1 (magnitudes, and the ranking of model families) depend on the resampling scheme used to estimate it?
- **Q3 (mechanism).** Is instability in the selected gene set carried through to instability in individual predictions?
- **Q4 (sources).** How much of each patient's spread is due to the **sample**, to **arbitrary randomness** (seed, CV folds) and to the **choice of model family**?

## 3. Pre-stated expectations

These are written down so the results can be read against them. They are **not** hypothesis tests. No p-values are computed across resampling replicates [07, Table 4].

| # | Expectation | Basis | What would surprise us |
|---|---|---|---|
| E1 | M1 (penalised Cox, all probes) has a higher average MAPE than M0 (clinical) | Many more candidate predictors, few events [01; 02; 05] | M1 average MAPE ≤ M0 |
| E2 | Under M1, gene sets churn a lot: median pairwise Jaccard < 0.2 | [03; N3] | Median Jaccard ≥ 0.5 |
| E3 | Open, no direction: whether prediction agreement tracks gene-set agreement (Q3) | Conflicting hints (§1.4) | — |
| E4 | Open, no direction: whether bootstrap(n) gives larger or smaller individual instability than subsample(0.632n) | Duplicates inflate complexity [N2, N6, N7] vs small-sample bootstrap may understate instability [02 p. 7] | — |
| E5 | RSF tuned by inner CV is less stable than RSF with fixed settings | [N5 Fig S3] | Tuned ≤ fixed |

**Interpretation bands for Q3** (◇, descriptive only, fixed now so they can't be chosen after the fact):
- "Predictions stable despite gene churn" if E2 holds **and** M1's average MAPE is ≤ 1.5 × M0's.
- "Churn carries through" if M1's average MAPE is ≥ 2 × M0's.
- In between: "intermediate". Report it as such.

## 4. Data

### 4.1 Analysis cohort: GSE7390 (TRANSBIG)
- 198 node-negative, systemically untreated patients, age < 61, T1–T2, diagnosed 1980–1998, from 5 centres [04 §3]. Affymetrix U133A, **22,283 probes**, already log-scaled, no missing expression values (QC, `out/qc_GSE7390.md`).
- **Primary endpoint: time to distant metastasis (TDM)**, `t.tdm` (days) / `e.tdm` (DEC-2). 51 events. **35 within 5 years**, 9 censored before 5 years.
- **Prediction horizon:** 5 years = 1,826.25 days.
- **Analysis population:** complete cases on the clinical model covariates. Two patients have missing grade (GSM178004, GSM178011; both TDM-censored, ER+). **n = 196, 51 TDM events, 35 within 5 y** (recomputed 4 Oct, §20). The same 196 patients are used for every model, so comparisons are like-for-like.
- **Flagged records (DEC-3):** GSM178000 and GSM178052 are kept, and excluded in one sensitivity analysis (§10).

### 4.2 Verification dataset: GUSTO-I
`gusto_frank.dta` from the Riley & Collins 2023 supplement [N5]. Used **only** to verify our code (Gate G1, §11). Nothing derived from it is redistributed. If it's used in any output, credit the Duke Clinical Research Institute, as the authors' code asks.

## 5. Estimand and notation

- p̂ᵢ = 5-year TDM risk for patient i from the model developed on the full analysis cohort (the **reference** prediction).
- p̂ᵢᵇ = the same patient's 5-year risk from the model developed on resample b (b = 1…B), **always predicted for all 196 original patients** [01 Box 1; N14 S2 step 4].
- **Estimand:** for each patient i, model family M and resampling scheme S, the distribution {p̂ᵢᵇ} and its summaries (§7). It describes how far the prediction would move if the model were re-developed on a different sample from the same population. **It measures disagreement with the reference model, not error against the truth** [01 p. 9]. The simulation arm (§12) is what links it to truth.
- Absolute risk:
  - Cox-type models: 1 − Ŝ₀(5 y)^exp(LPᵢ), with the Breslow baseline re-estimated in every resample.
  - RSF: 1 − Ŝᵢ(5 y) from the ensemble survival function.

## 6. Pipelines (model families)

**Everything listed in a row is re-fitted inside every resample:** filtering, standardisation, tuning and fitting [01 Box 1 step 3; 05 §8]. All pipelines are scikit-learn `Pipeline` objects (RULES conventions).

| ID | Model | Inputs | Tuning (inside each resample) | Role |
|---|---|---|---|---|
| **M0** | Unpenalised Cox | Clinical: age (linear), size (linear), grade (2 dummies), ER. **5 parameters** | None | Clinical-only comparator |
| **M1** | Elastic-net Cox, α = 0.5 ◇, **clinical unpenalised** (Boulesteix Strategy 3 [07]; `penalty_factor` = 0 for clinical columns) | Clinical + **all 22,283 probes**, standardised | λ by **repeated (3×) 5-fold CV**, event-stratified folds, maximising cross-validated partial likelihood (Verweij–van Houwelingen form). **λ_min primary** [06] | Main omics model |
| **M1r** | As M1 | Clinical + top 1,000 probes by variance (computed on the resample's development data; outcome-free) | As M1 | Input-matched comparator for M2/M3 (DEC-4 item 3) |
| **M2** | Random survival forest, fixed settings: 500 trees, `max_features` = √p, `min_samples_leaf` = 15 ◇ | Same as M1r | None | Main ML model |
| M2t | RSF, tuned | Same as M1r | Inner 5-fold CV over `min_samples_leaf` ∈ {5, 15, 30} × `max_features` ∈ {√p, 0.1p}, by Uno's C at 5 y | Secondary (E5) |
| M3 | DeepSurv-style Cox MLP | Same as M1r | Per the DEC-4 spec | **Gated** (DEC-4 item 7; §11 G4) |

**Notes on the choices:**
- **NPI is not used** in M0. In our file, NPI = 0.2 × size + grade + 1 exactly, for all 196 patients with grade (checked 4 Oct, §20), so it's collinear with size and grade. This corrects `05_reading_list.md` §2 insight 4 (defect D27).
- No centre stratification. The model is meant to predict for a new patient, whose centre isn't a model input. Centre-level analysis was demoted (Candidate C).
- Age and size are kept linear. With 51 events and 5 parameters there is no room for splines, and this matches Riley's GUSTO-I models.
- α = 0.5 (◇) because probes are highly correlated. The lasso (α = 1) is a sensitivity analysis (§10).
- The RSF `min_samples_leaf` = 15 is meant to match the randomForestSRC survival default nodesize. **Unverified (recall); check the randomForestSRC documentation at G0.**
- The λ-CV implementation must be checked against `glmnet`'s `cv.glmnet(family = "cox")` on a toy case at G1 (R permitting) or against a hand computation.

## 7. Metrics

**Credit:** metrics 1–5 are Riley's [01; N14] and Pate's [N1]. We apply them; we don't propose them. Metrics 8–9 adapt Marx [N12] and Lee [N13].

| # | Metric | Definition (per model × scheme) | Source | Level |
|---|---|---|---|---|
| 1 | **Average MAPE** | Mean over patients of MAPEᵢ = (1/B) Σ_b ∣p̂ᵢᵇ − p̂ᵢ∣. The denominator is **B, not B + 1**, matching Riley's Stata code (N5 zip, Section 4_1.do line 117) | [01; N5] | **Primary** |
| 2 | Prediction instability plot + stability interval | Scatter of p̂ᵢᵇ against p̂ᵢ, with per-patient 2.5th–97.5th percentiles. These are **stability intervals, not CIs** [01 p. 18] | [01] | Primary (figure) |
| 3 | 5–95th percentile range by reference-risk group | Groups of p̂ᵢ: < 10%, 10–20%, 20–30%, ≥ 30% ◇ | [N1] | Secondary |
| 4 | **Classification instability index** | Share of the B models that put patient i on the other side of threshold T from p̂ᵢ. **This is the same quantity as Riley 2025's "threshold-straddle share"**, up to a 1/(B + 1) difference in denominator (D25). We report it once and cite both | [01; N14 §5b] | **Primary** at T₁, secondary at T₂ |
| 5 | **Point-estimate shift** | dᵢ = p̂ᵢ − mean_b p̂ᵢᵇ (and with the median). Share of patients whose decision at T differs between p̂ᵢ and the bootstrap mean | [N14 Fig 3, S1] | Secondary |
| 6 | Boundary-adjacent share | Share of patients with ∣p̂ᵢ − T∣ ≤ 0.025. Metric 4 is reported separately for boundary-adjacent and other patients, so flip counts aren't driven by the boundary alone | [N13 §8] | Secondary |
| 7 | Discrimination distribution | Uno's C at τ = 5 y for each resample's model, (a) applied to the original data [01] and (b) on out-of-bag patients only | [01] | Secondary (with metric 1 it gives the "discrimination ≠ reliability" figure) |
| 8 | Ambiguity analogue | Share of patients whose classification at T flips in ≥ 1 resample, and in ≥ 5% of resamples. (≥ 1 alone saturates as B grows, so both are given) | [N12] | Secondary |
| 9 | Discrepancy analogue | max over b of the share of patients classified differently from the reference model | [N12] | Secondary |
| 10 | Calibration instability | Each resample's model applied to the original data; 5-y calibration curves overlaid. **Method (KM- or IPCW-based, or Austin's ICI) to be fixed after reading Austin 2020 (#17) before G2.** Placeholder, not yet specified | [01; #17] | Secondary |
| 11 | Decision-curve instability | Net benefit at 5 y across resamples, threshold range 5–40% ◇ | [01] | Exploratory |
| 12 | Tuning and selection | Distribution of selected λ and of the number of genes selected; pairwise Jaccard of selected gene sets | [05; 06; N3] | Secondary (Q3) |
| 13 | Gene churn vs prediction agreement (Q3) | 2,000 random pairs (b, b′) per scheme: Jaccard Jbb′ of the selected genes vs mean_i ∣p̂ᵢᵇ − p̂ᵢᵇ′∣. Report both distributions and their Spearman correlation | new combination of [N3] and [01] | **Primary for Q3** |

**Thresholds (◇).** T₁ = **10%** and T₂ = **20%** 5-year TDM risk.
- They're chosen to sit below and near the cohort's 5-year event proportion (35/189 analysable = 18.5%), so that both rarely-flipping and often-flipping regimes are seen.
- **They are not clinical guideline thresholds.** We haven't read any guideline that sets a 5-y distant-metastasis cut-off, so we don't claim clinical meaning for them (§17).
- Fixed absolute thresholds are used instead of percentiles, following N13 §8.

**Subgroups (pre-specified, descriptive only):**
- ER status in the analysis population (n = 196): ER− n = 64 with 18 five-year events; ER+ n = 132 with 17 (recomputed 4 Oct, §20).
- Age < 50 (130; 25 events) vs ≥ 50 (66; 10 events).
- Report average MAPE and metric 4 by subgroup. This is Riley's fairness point [N14 §8(c); N5 Fig S5]. With 10–25 events per subgroup it is **descriptive only**.

**In-sample vs out-of-bag (secondary).** Metric 1 is also split by whether patient i was in resample b. Under bootstrap(n) a patient is in about 63% of resamples, so the split shows whether membership drives the spread [N2 §4].

## 8. Resampling schemes (DEC-1)

| ID | Scheme | Size | With replacement | Role |
|---|---|---|---|---|
| **S1** | Bootstrap(n) | n = 196 | Yes | Riley's reference scheme [01; N14 S2] |
| S2 | Bootstrap(m) | m = round(0.632n) = 124 | Yes | Separates the duplicate effect from the size effect [N6] |
| **S3** | Subsample(m) | m = 124 | No | Recommended for p ≫ n [N2; N3; N6] |
| S4 | Subsample(0.5n) | 98 | No | Optional [N9 p. 379]. Run only if the compute budget allows (§14) |

- **Event-stratified:** every scheme samples separately within two strata, *TDM event within 5 y* (35) and *no TDM event within 5 y* (161, including the 9 censored before 5 y), keeping the stratum proportions. Events per resample = round(size × 35/196): 35 for S1, 22 for S2/S3, 18 for S4. This is a **deviation from Riley's unstratified `bsample`** (§18), made because 35 events is few [N5 §6–7; N6 §8].
- **B = 200 per cell to start** (Riley's minimum [01; N14]).
- **Monte Carlo error rule:** the MCSE of average MAPE is computed by batch means (10 batches of B/10). Increase that cell to B = 500 if (a) MCSE > 5% of the estimate, or (b) any model ranking within a scheme is within 2 MCSE.
- **What S2–S4 estimate is not the same thing as S1.** A subsample of 124 builds smaller models. Q2 asks whether the *conclusions* (magnitudes and ranking) change between schemes, and the simulation arm (§12) asks which scheme comes closest to the true instability of an n = 196 model. **We don't rescale subsampling results** (no √(m/n)-type correction). No such correction for individual-level instability has been read or verified.
- **Seeds:** resample b uses seed 20261004 + b. The CV folds and forest inside resample b use seed 10⁶ + b. Everything is logged.
- **Bootstrap duplicates and inner CV:** in S1 and S2, the inner CV for λ is run on the bootstrap sample **as Riley does** (duplicates can land in both training and validation folds). That's the mechanism N2/N7 describe, and leaving it in is the point of comparing with S3. A **duplicate-aware variant** (all copies of a patient kept in one fold) is a secondary sensitivity for M1 under S1 (§10).

## 9. Three-source decomposition (Q4)

The three sources follow D'Amour [N11], Marx [N12], Riley [01] and Klau's sampling-vs-method split [N3].

1. **Sample:** spread across resamples b (as in §7).
2. **Seed** (arbitrary randomness):
   - Take R = 20 resamples from S1 and refit each with K = 10 seeds. The seed changes the CV fold assignment (M1, M1r) and the forest randomness and folds (M2, M2t).
   - Also refit the full data with 20 seeds (D'Amour's setting).
   - Per patient, a one-way random-effects decomposition of the 5-y risk gives the between-resample and within-resample (seed) variance components. Report the median and IQR over patients of the seed share.
   - **Built-in check:** M0 has no seed component, so its seed share must be exactly 0.
3. **Model choice:**
   - On the same resample, per-patient disagreement between families: mean_b ∣p̂ᵢᵇ(M1) − p̂ᵢᵇ(M2)∣, and likewise M0–M1 and M0–M2.
   - Lee-style ambiguity on the full data: share of patients whose 5-y risk differs by more than δ between any two families, with **δ = 0.10 primary and 0.05 secondary** ◇. Lee used δ = 0.2 on 12-month survival in a cohort where half the patients died within 2 years [N13], which is too coarse for risks around 18%.

Model choice is a fixed factor with three levels, not a random sample of models, so the three shares are reported side by side as **descriptive**, not as one additive variance decomposition.

## 10. Sensitivity analyses (pre-specified)

To save compute, these run for M0 and M1 under S1 and S3 only, unless stated otherwise.

| # | Change | Why |
|---|---|---|
| SA1 | Endpoint DMFS (`t.dmfs`/`e.dmfs`) | DEC-2 |
| SA2 | Exclude GSM178000 and GSM178052 | DEC-3 |
| SA3 | λ_1se instead of λ_min | [06] |
| SA4 | Lasso (α = 1) for M1 | ◇ choice of α |
| SA5 | Unstratified bootstrap(n), S1 only | Exact Riley scheme |
| SA6 | Duplicate-aware inner CV, S1 only | §8; the N2/N7 mechanism |
| SA7 | Grade-missing patients kept, grade imputed by mode inside each resample | Complete-case choice (§4.1) |
| SA8 | M2t vs M2 | E5 |

## 11. Order of work and gates

| Gate | What must be true before moving on | Output |
|---|---|---|
| **G0: environment and timing** | Install and pin scikit-learn, scikit-survival, scipy, pandas and pyarrow on the Mac (`requirements.txt` with exact versions). Time **one** resample of each of M0, M1, M1r, M2 on GSE7390 **without computing or viewing any metric**. Record timings in STATUS | Timings; compute plan per §14 |
| **G1: code verification on GUSTO-I** (Rule 3) | **G1a (tight):** unpenalised logistic regression with 7 predictors on the **full** GUSTO-I data (n = 40,830; 2,851 deaths), B = 500 bootstrap(n): average MAPE should match **0.0027** [01 p. 10; Section 4_1.do]. Here only Monte Carlo error (and Stata's vs our bootstrap RNG) separates us from Riley, because the data are identical. **Passes if ours lies in 0.0025–0.0029** (the published value is given to 2 significant figures) and max MAPE is ≈ 0.02 [01 p. 10]. **G1b (distributional):** LASSO-logistic with 7 predictors on n = 752 (53 deaths, 699 survivors), B = 500. Riley's 752 were drawn with Stata's RNG (`set seed 123456789`, `runiform`; Section 4_3.do), **which we can't reproduce in Python** (D26). So we draw 20 subsamples the same way, and G1b passes if 0.019 [N5 Fig S2] lies inside the 2.5–97.5 percentile range of our 20 average MAPEs. **Also check:** our Breslow-based 5-y risk from a Cox fit matches `lifelines` (or R `survival`) to 4 decimals on GSE7390 M0 (full data only) | Verification record. **No GSE7390 instability run until G1 passes** |
| **G2: first result** | M0, M1, M1r, M2 × S1, S3, B = 200 | Step 4 of `08`. Figures for metrics 1, 2, 4, 7 and 13 |
| G3: full core | Add S2 (and S4 if budget allows), the §9 decomposition and §10 sensitivities | — |
| G4: neural-net arm | DEC-4 item 7 conditions | M3, or "planned but not run" |

**Secondary analysis (DEC-6):** the Michiels per-patient flip rate (500 balanced random splits, top-50 Pearson genes, nearest centroid, binary 5-y outcome; parameters in [03]). Run after G2, never before.

## 12. Simulation arm with known truth (outline only)

Required because no resampling scheme can be judged correct from one dataset alone [N7 p. 468; N9 §8]. **A full ADEMP amendment (§19) must be written before it runs.** It's gated after G2.
- **Aim:** which scheme (S1–S4) best estimates the true individual-level instability of an n = 196 model in a p ≫ n survival setting.
- **Data-generating mechanism (draft):**
  - Gene inputs from a multivariate normal with a shrinkage (Ledoit–Wolf) covariance estimated on GSE7390's top 1,000 variance probes. **p = 1,000, not 22,283**, because the covariance can't be estimated at full p. That's a stated limitation.
  - Clinical covariates resampled from the data.
  - A true Cox model: clinical effects from the full-data M0, plus s = 20 genes. Weibull baseline and censoring calibrated so the 5-year event share and censoring before 5 y are close to GSE7390's.
- **Estimand:** the true per-patient spread for fixed target patients, across 500 independent development samples of n = 196 (Pate's population design [N1]).
- **Methods:** S1–S4 applied to one development sample, repeated 100 times.
- **Performance:** bias, and the RMSE of each scheme's average MAPE and per-patient MAPE against the truth. Also whether each scheme recovers the true M0/M1 ranking.
- Alternative population: pooled MetaGxBreast [N1 §8; #34]. Access is unchecked.

## 13. Software and reproducibility
- Python 3.10.12 on Vedant's Mac (the device VM), with pinned `requirements.txt`. The core modelling uses scikit-survival (`CoxPHSurvivalAnalysis`, `CoxnetSurvivalAnalysis`, `RandomSurvivalForest`) and scikit-learn.
- **One command per run:** `python -m src.run_A --config configs/<name>.yaml`. Each config records the pipeline, scheme, B, seeds and endpoint.
- **Stored per resample:** the 196 predictions, an in/out-of-bag flag, the selected λ, the selected gene IDs, OOB Uno's C, and runtime. Saved in `out/A/<config>/` as parquet. The size is small (196 × 200 values per cell).
- No metric is computed inside the fitting loop. Metrics come from a separate script that reads the stored predictions, so they can be recomputed without refitting.

## 14. Compute budget

- **Machine:** the Mac's Linux VM has **4 cores and about 3 GB of RAM** (checked 4 Oct). RAM, not cores, may limit parallel workers. 22,283 × 196 float64 ≈ 35 MB per copy.
- **Budget:** G2 must finish within **24 h wall-clock**, as one or several runs.
- **Fallback ladder,** applied in this order only if G0 timings say G2 won't fit. Each step is decided from **timings alone**, before any metric is computed, and recorded in STATUS:
  1. Repeated CV 3× → 1×.
  2. M1 inputs: all probes → top 5,000 probes by variance (outcome-free, inside the resample). M1 is then described as such in every output.
  3. RSF trees 500 → 300.
  4. Drop S4.
- B is not cut below 200.

## 15. Reporting
- TRIPOD+AI items apply where relevant [35]. Instability results go alongside discrimination and calibration, not instead of them [02 p. 8].
- **Planned figures:**
  - F1: instability plots, model × scheme grid.
  - F2: MAPE against reference risk.
  - F3: classification instability by reference-risk group at T₁ and T₂ (Pate Fig 6 style).
  - F4: C-index distribution beside average MAPE.
  - F5: gene-set Jaccard against prediction agreement.
  - F6: the three-source shares.
  - F7: scheme comparison summary.
- **Every number in every output comes from a stored run** (RULES conventions).

## 16. What "the scheme changes the conclusion" means (Q2), fixed now ◇
Any of these:
1. The ranking of M0, M1 and M2 by average MAPE differs between S1 and S3.
2. The ratio of M1's to M0's average MAPE differs by more than 25% between S1 and S3.
3. The share of patients with classification-instability index ≥ 0.2 at T₁ differs by more than 10 percentage points between S1 and S3, for any model.

If none applies, we report that the scheme **did not change** the conclusion in this dataset. That is a result too.

## 17. What we cannot claim (written before results)
1. **"First" or "nobody has".** Only "we have not found", with the recorded search in `09` as the evidence (limitations included: `citedin` is PMC-only, Scholar counts aren't reproducible, and the omics filter is tiab-only).
2. That instability = error. MAPE measures disagreement with the reference model, not with the truth [01 p. 9], until the simulation arm says otherwise.
3. That any resampling scheme is "correct" or "unbiased" from GSE7390 alone.
4. That stability intervals are confidence intervals [01 p. 18].
5. Clinical meaning for T₁/T₂ or clinical harm. There's no external validation and no guideline threshold has been read.
6. Generalisation beyond node-negative, systemically untreated, under-61, U133A microarray breast cancer. Nothing about RNA-seq, other cancers, or treated patients.
7. Biological meaning for any selected gene.
8. That the metrics are ours. They are Riley's and Pate's; the contribution is the setting, the scheme comparison, and the decomposition.
9. Statistical significance across resamples [07, Table 4].
10. That TRIPOD+AI/PROBAST+AI "lack an instability item", beyond their main checklists [35; 36]. The supplements are unread.
11. Anything about neural networks unless G4 passes.
12. Absence of multiplicity: a finite number of models and resamples can't certify that [N12].
13. That results transfer to larger cohorts. They describe n ≈ 200 with 35 five-year events.
14. That subgroup differences (ER, age) are real. They are descriptive, with 10–25 events per subgroup.

## 18. Deviations from Riley & Collins' procedure (stated up front)

| Riley & Collins 2023 / Riley 2025 | Ours | Why |
|---|---|---|
| Unstratified `bsample` | Event-stratified (SA5 reruns it unstratified) | 35 events |
| Binary outcome, logistic models | Time-to-event, 5-y absolute risk from Cox/RSF | Survival is the clinically relevant outcome [N14 says the bootstrap applies "in principle"] |
| B = 500 (Stata code) | B = 200, raised to 500 by the MCSE rule | Compute |
| Bootstrap(n) only | Four schemes | Q2 |
| Single CV for λ (Stata `lasso` default, recalled, not verified) | Repeated 3× 5-fold CV | [06] |
| All predictors penalised | Clinical unpenalised | [07] |

## 19. Amendments

### A1 — 5 Oct 2026 (session 9). Made **before** any GSE7390 result was computed. G0 outcome and implementation details
1. **Machine (DEC-7).** All runs use Vedant's MacBook Air, in the Cowork Linux VM (aarch64, 4 cores, 3.9 GB RAM, Python 3.10.12), with the pinned stack in `requirements.txt` (scikit-survival 0.25.0, scikit-learn 1.7.2). A friend's Mac Pro was considered and isn't needed.
2. **G0 timings** (one S1 resample, b = 1, `src/g0_timing.py`, `out/g0_timings.json`): M0 < 0.1 s, M1 17.3 s, M1r 4.8 s, M2 0.6 s, peak memory 597 MB. Projected G2 (400 resamples × 22.7 s) is about 2.5 h in one process. **No step of the §14 fallback ladder is triggered.** M1 keeps all 22,283 probes, 3× repeated 5-fold CV, and 500 trees.
3. **Implementation details** that the protocol left open, fixed now:
   - Coxnet path of 100 λ values, `alpha_min_ratio` = 0.01 (the glmnet default when n < p), `max_iter` = 100,000.
   - The λ grid comes from the fit on the whole resample and is reused in every inner fold. Standardisation is refitted on each inner training fold.
   - Breslow ties throughout.
   - RSF 5-y risk = 1 − Ŝ at the last unique time ≤ 1,826.25 d.
4. **Execution:**
   - Up to 3 worker processes in parallel, with RSF `n_jobs` = 1 inside a worker (memory: 3 × ~0.6 GB).
   - Predictions are written to disk after **every** resample, so an interrupted run resumes where it stopped. The Air must stay awake with the Claude app open while a run is in progress.

### A2 — 5 Oct 2026 (session 10). Made **before** any GSE7390 result was computed. ◇ choices confirmed; nothing changed
1. **Vedant confirmed** α = 0.5, RSF `min_samples_leaf` = 15, δ = 0.10 (0.05 secondary), the Q2 criteria (§16) and the Q3 interpretation bands as written. These are no longer proposals.
2. **Thresholds T₁ = 10%, T₂ = 20% kept.** Vedant raised adding a **5% "familiar clinical reference" line** based on CTS5 (Dowsett et al., JCO 2018; doi 10.1200/JCO.2017.76.4258: <5% low, 5–10% intermediate, >10% high) and left the decision to Claude. **Not adopted**, because:
   - CTS5 predicts distant recurrence in **years 5–10**, in ER-positive patients who completed 5 years of endocrine therapy. Our endpoint is TDM in **years 0–5** from diagnosis, in node-negative, systemically **untreated** patients under 61, a third of them ER− (§4, §7).
   - Any line on a figure reads as an anchor, whatever the caption says. A reviewer would call it a borrowed cut-off on the wrong endpoint and population.
   - Low-threshold behaviour is already covered without implying a clinical anchor: metric 11 (decision-curve instability) spans thresholds 5–40%.
   - CTS5 may be cited **once in the Discussion** as an example of how clinical tools bin risk, with the endpoint and population differences stated.
3. With A2, no ◇ choice remains open. Any later change is a deviation and is reported as one.

### A3 — 5 Oct 2026 (session 12). Made **before** any GSE7390 result was computed. Gate G1 outcome; Coxnet solver tolerance
1. **G1 passed** (`docs/10_G1_verification.md`):
   - G1a: average MAPE 0.002651, max 0.0210.
   - G1b: 0.019 inside our 20-subsample range 0.01856–0.02097.
   - Breslow 5-y risk matches a hand-coded implementation (2.8e-13) and lifelines (4.9e-6).
   - The λ-CV hand computation passes. R isn't available, so this replaces the cv.glmnet comparison in §6.
2. **Stata `lasso` defaults** (§18 and §20 "recalled, not verified") are now checked against the Stata manual, for the GUSTO-I code only. Three details the manual doesn't settle are labelled as assumptions in `10`.
3. **Penalty factors.** scikit-survival rescales them to sum to n_features (as glmnet does). Any α we report is on that scale, and says so.
4. **Coxnet `tol` stays at the scikit-survival default (1e-7)** (D30).
   - At the CV-selected λ, solver noise moves 5-y risk by about 3e-5 on average (max about 3e-4) in GSE7390-shaped simulations.
   - Tightening it costs about 4×.
   - **Safeguard at G2:** for M1r, refit 5 resamples per scheme at tol 1e-9 and report the max per-patient 5-y risk difference. If it exceeds 1e-3, stop, and use tol 1e-9 for all Coxnet fits.

### A4 — 5 Oct 2026 (session 13). Made **before** any GSE7390 result was computed. Metric 10 and the C estimator specified (Austin 2020, Uno 2011 read in full)
1. **Metric 10 (calibration instability) replaces the placeholder.** Source: Austin, Harrell & van Klaveren 2020, RCS method (card `17_…`).
   - For the original model and for each resample's model b, take the 5-y predictions P̂ᵇ for the 196 original patients.
   - Fit a Cox model of TDM (full follow-up, Breslow ties) on a 3-knot restricted cubic spline of cll(P̂ᵇ) = log(−log(1 − P̂ᵇ)). Knots go at the 10/50/90th percentiles of cll(P̂ᵇ), the Hmisc default.
   - The smoothed observed 5-y risk is P̂ᶜᵇ = 1 − exp(−Ĥ₀(5 y)·exp(η̂)).
   - Report per b: **ICIᵇ = mean |P̂ᶜᵇ − P̂ᵇ|, E50ᵇ, E90ᵇ**. Report their distribution over b alongside the original model's (apparent) ICI.
   - Plot: curves for 200 resamples overlaid on a grid spanning the 1st–99th percentiles of the original model's P̂ (Austin p. 2721), with the diagonal and the density of P̂.
   - **Interpretation rules:**
     - Descriptive, and comparative across models and schemes only. There is no acceptable-ICI cut-off (Austin p. 2735).
     - Read against the smoother's own noise. With a correctly specified model at N = 196 (no censoring), the mean ICI is 0.008 and the 95th percentile 0.020 (`out/g1f_metric_checks.json`). That's optimistic for GSE7390, which has 35 five-year events.
     - It's apparent calibration in the original data, as in Riley's calibration-instability plot [01]. Not a validation.
   - **Hazard regression (`polspline::hare`) isn't used:** it has no Python port, and Austin found RCS comparable and slightly better under correct specification.
   - Implementation: `src/a_metrics.calib_rcs`. It reproduces Austin's Table 1 (RCS, N = 1,000, omitted quadratic) to 3 dp with 1,000 replicates: 0.026, 0.0525, 0.071, 0.063, 0.042 vs 0.026, 0.052, 0.071, 0.063, 0.042.
2. **Metric 7 and M2t tuning: the C estimator is Uno's Ĉτ, eq. 2.4** (card `18_…`).
   - Truncated concordance with τ = 1,826.25 d. Score = predicted 5-y risk. Tied scores count 0, as in eq. 2.4. Ĝ = Kaplan–Meier of the censoring times.
   - **Ĝ is estimated on the full original data (n = 196)** for both (a) original-data and (b) out-of-bag evaluation.
   - For M2t's inner CV, Ĝ is estimated on that resample's development data.
   - In text and figures it is called the "truncated concordance Cτ (Uno)", **not** a 5-year AUC.
   - Implementation: `src/a_metrics.uno_c`. Identical to scikit-survival's `concordance_index_ipcw` on untied scores (≤ 7e-16). It differs only in tie handling, where sksurv scores ties 0.5.
   - Data fact (not a result): Ĝ(5 y) = 0.947 (9 censored before 5 y), so IPCW weights are ≤ 1.12.
3. **New optional sensitivity SA9:** recompute metric 7 with a hospital-stratified Ĝ (Uno p. 8), against covariate-dependent censoring across TRANSBIG centres. Run only if metric 7 enters a conclusion.
4. With A4, metric 10 and the C estimator are no longer placeholders. The §17/§20 "unverified" note for the calibration method is closed.

### A5 — 5 Oct 2026 (session 13). Made **before** any GSE7390 result was computed. Non-convergence handling (written while drafting the OSF registration)
- A resample whose fit fails to converge (solver warning or non-finite predictions) is logged and refitted once with doubled iterations (`max_iter`).
- If it still fails, it is excluded, and the count per model × scheme cell is reported. The cell's B is topped up with the next seeds so that B stays at its target.
- Exclusions above 5% of a cell are flagged in the results as a limitation of that cell.

### A6 — 5 Oct 2026 (session 14). Made **before** any GSE7390 result was computed. No external registration (DEC-12)
- The protocol isn't registered on OSF or anywhere else (Vedant's decision; reverses DEC-8).
- **Reporting wording:** "The analysis was pre-specified in a dated protocol, frozen with a SHA-256 hash before any instability result was computed. Later changes are listed as dated amendments, each marked as made before or after results. The protocol was not externally registered."
- **Added to §17 (cannot claim):** that the study was preregistered or registered.

### A7 — 6 Oct 2026 (session 15). Made **before** any G2 fit was run. Runner implementation; MCSE rule made operational
1. **Runner:** `python3 -m src.run_A --config configs/G2.yaml` (§13). The config is YAML (pyyaml 6.0.3, added to `requirements.txt`); its SHA-256 is stored in every output file.
2. **Storage:** one `.npz` per resample (`out/A/G2/<scheme>/b###.npz`, written atomically), consolidated to parquet (`predictions`, `resamples`, `selected_probes`). Stored per resample and model: the 196 predictions, the in-bag count per patient, λ (α) and its grid index, the selected probe IDs, status, warnings, runtime.
   - **OOB Uno's C is not computed in the runner** (§13 lists it among stored items). It's computed by the metrics script from the stored predictions and in-bag counts. Same quantity; it keeps "no metric inside the fitting loop".
3. **Seeds:** resample b uses `default_rng(20261004 + b)` in every scheme, so S1 and S3 draws for the same b share a seed (different size and replacement). The reference (full-data) fit is b = 0, inner seed 10⁶.
4. **Execution:** 3 worker processes, one BLAS thread each, RSF `n_jobs` = 1 (A1). Runs go in ≤ 158 s chunks, because device calls are capped at about 180 s and detached background jobs die when a call ends (re-confirmed 6 Oct).
5. **Shared inputs:** the top-1,000-variance probes are computed once per resample, on its development rows, and used by both M1r and M2 (§6: M2 inputs "same as M1r").
6. **A5 made operational:** failure = a `ConvergenceWarning` (or any warning mentioning convergence), an exception, or non-finite predictions. The refit doubles `max_iter` (Coxnet) or `n_iter` (M0). RSF has no iteration limit, so its refit is identical and a failing RSF is excluded. Top-up resamples use b = 201, 202, … for the short model only.
7. **`src/a_core.py`:** `max_iter`, `tol` and `n_iter` are now arguments, and `alpha_index` is returned. With defaults the outputs are identical to the G1-verified code (M0 and M1r on S1 b = 1: max difference 0.0, same α and same selected set; checked 6 Oct against the pre-edit copy).
8. **MCSE rule (§8) made operational,** fixed before any metric is computed:
   - Average MAPE = mean over b of dᵦ = (1/196) Σᵢ |p̂ᵢᵇ − p̂ᵢ|. Batch means use 10 consecutive batches of B/10 resamples in b order; MCSE = SD(batch means)/√10.
   - "Ranking within 2 MCSE" means: for a pair of models in one scheme, |difference in average MAPE| < 2 × the batch-means MCSE of the **paired** per-resample difference dᵦ(Mj) − dᵦ(Mk). (All models share each resample, so the paired MCSE is the right one.)
   - If either trigger fires, the affected models in that scheme go to B = 500 (b = 201…500) before G2 is reported as final.

### A8 — 6 Oct 2026 (session 15). Made **after** the G2 fits but **before any G2 metric** was computed. A3 safeguard triggered: all Coxnet fits redone at tol 1e-9
1. **The safeguard fired** (`out/A/G2/a3_safeguard.json`). M1r refitted at tol 1e-9 on b = 1–5 of S1 and S3: max per-patient 5-y risk difference **0.0025** (S1 b = 1) against the 1e-3 limit. The other nine were 0.00012–0.0014, means 1.6e-5 to 2.5e-4, and λ was unchanged in all ten. Following A3: stop, and use tol 1e-9 for **all** Coxnet fits (M1 and M1r, including the inner-CV fold fits and the reference fit).
2. **Why the rule was right** (one check on M1, S1 b = 1). At the default tol, M1 chose λ index 26 (89 genes); at 1e-9 and at 1e-11 it chose index 25 (85 genes). Default vs 1e-11: max risk difference **0.058**. 1e-9 vs 1e-11: max 1.5e-4, mean 2.1e-5. **So 1e-9 is converged for our purpose, and the default tol isn't.** At the default tol, solver error can move the CV-selected λ, because the CV curve is nearly flat near its optimum. That's what the session-12 simulations missed (D31).
3. **What is redone and what is kept:**
   - M1 and M1r are refitted for the reference and all 400 resamples, with configs `G2_tol9_M1.yaml` and `G2_tol9_M1r.yaml`. Same resamples, seeds and settings; only `tol` differs.
   - M0 and M2 don't use the Coxnet solver, so their G2 fits stand.
   - The default-tol M1/M1r fits are kept as an archive. They aren't used for any primary result. They may be reported once, descriptively, as evidence that solver tolerance is a source of arbitrary variation (a §9-type "seed" source). That's labelled as an observation made after the fact, not a pre-specified analysis.
4. **Execution:** 4 worker processes for the refit (A1 said "up to 3" for memory; the measured peak is about 0.6 GB per worker against 3.9 GB). Execution only: every resample has its own seeds, so the worker count can't change a result. Skip estimates are set per config.
5. The metrics script reads M0 and M2 from `out/A/G2/` and M1 and M1r from `out/A/G2_tol9_M1*/`. Before any metric, it checks that the resample indices match file by file.
6. **Iteration cap raised to `max_iter` = 1,000,000** (A5 retry: 2,000,000). At tol 1e-9 the first attempts hit 100,000 and 200,000 iterations on some resamples. Excluding those (as A5 would) would have biased the sample towards easy resamples, so the cap went up instead. A converged fit doesn't depend on the cap: S1 b = 1 is bit-identical at 1e5 and 1e6. The three fits made under the old cap were moved to `out/A/_superseded/`.
7. **Execution split across two machines (execution only).** Some single M1 fits at 1e-9 took more than a device call allows (about 150–180 s), and the Air throttled under sustained load. Part of the M1 refit (most S1 resamples with b ≥ 45, S3 b = 130–148 and a few slow S3 resamples) ran unattended in the Claude cloud workspace (x86_64, Python 3.13, same pinned library versions). Each file records its machine.
   - **Cross-platform check before use:** 4 resamples refitted on both machines gave max |Δ risk| ≤ 1.4e-14, with the same λ index and the same selected genes. Any resamples fitted on both are compared again at merge.
   - Optional runner flags (`--workers`, `--n-jobs`, `--b-range`, `--only-schemes`, `--skip-stragglers`, `--est-scale`) change only scheduling. Parallel fold fits (`--n-jobs`) were checked bit-identical to the serial code.

### A9 — 7 Oct 2026 (session 16). Made **before** any S2 metric and before any SA6 run (one disclosed exception, item 4). The S2 config was written before any S2 fit; this amendment was recorded while the S2 fits were running. S2 execution; SA6 implemented; M1r added to SA6
*First recorded in the claude.ai project (`claude/session16_handover.md`, 2026-10-07T09:03Z), because the Air was offline. Copied here on reconnection.*
1. **S2.**
   - Config `configs/G3_S2.yaml` (SHA-256 `cfc0d717c8936987c83526f16f7929b773275eebac78b36afe21166b27ecdef9`): bootstrap(124), event-stratified (22 events), all four models, Coxnet as A8 (tol 1e-9, max_iter 1e6), B = 200.
   - The reference fit in G3_S2 equals the G2/G2_tol9 reference fits exactly (max |Δ| = 0.0 for M0, M1, M1r, M2; same selected genes).
   - Cross-platform check, S2 b = 1 (Air vs cloud): max |Δ| ≤ 1.7e-15, same λ index and same genes.
   - **S2 complete:** 200 resamples (Air b = 1–32, cloud b = 33–200), every model status ok (no A5 refits or exclusions), all predictions finite and in [0, 1]. The cloud files were verified by SHA-256 after transfer.
   - **Common random numbers.** For the same b, S2's event-stratum draws are exactly the first 22 of S1's 35 draws (true for all 200 b). 95.1% of S2's unique patients are also in S1's same-b resample, against 63.4% for different b. Each scheme's own distribution is unaffected. **S1–S2 (and S1–S3) contrasts are paired by b**, so any statement about their uncertainty has to use the paired resamples, never treat the schemes as independent.
2. **SA6 implementation (§8, §10).**
   - Inner-CV folds group rows by original patient: `StratifiedGroupKFold(5, shuffle=True, random_state=10⁶ + b + r)`, stratified on the event indicator as in the primary inner CV.
   - It applies only when the development rows contain duplicates (S1, S2). The reference fit has none, so it runs the primary code path and is the primary reference.
   - The code asserts that no patient is in both a training and a validation fold.
   - The default path (`groups=None`) reproduces the old code exactly (max |Δ| = 0.0, same λ index; S1 b = 1, 2, M1r).
   - Config `configs/G3_SA6.yaml` (SHA-256 `c25dc5636939934d4118ea55cf8725d727e97304e133c7ba867c4f8864d886b9`).
   - Code: `src/a_core.py` (`groups=` argument; SHA-256 `9560c267…`) and `src/run_A.py` (config key `dup_aware_cv`; SHA-256 `130c2a5c…`).
3. **Scope of SA6.**
   - M1 (pre-specified). **M1r added** (input-matched comparator, about 10 s per fit). It was added before any SA6 run, and the config was written before the item 4 check.
   - M0 and M2 have no inner CV, so under SA6 they are the primary fits and aren't refitted.
   - S1 only. B = 200. Same resamples and seeds as G2.
4. **Disclosure (D34).** The item 2 code check fitted M1r under SA6 on S1 b = 1 and 2 and printed the selected λ index before this amendment was recorded. Nothing in items 1–3 was changed afterwards. Those two fits are part of a code check, not results; the SA6 run refits them from scratch.
5. **Design fact (no model output):** in the primary S1 inner CV (b = 1, 2), 15–22 of the 25–27 distinct patients in each validation fold also have a copy in the training folds.
6. **Observation and new merge check.**
   - sksurv warns "overflow encountered in exp" while building baseline survival functions at the small-λ end of the Coxnet path. On S1 b = 1 (M1r), path indices 93–99 of 100 had invalid baselines; the selected index was 21, which is valid.
   - Merge check added: every stored prediction must lie in [0, 1]. Primary fits are unaffected unless a selected index sits at the path's end.
7. **Execution (execution only).**
   - Work was split between the Air and the Claude cloud workspace (A8 item 7).
   - **The cloud workspace is recycled when the session goes idle,** which killed its background runs once (S2 stopped at b = 134; the finished files are intact). So unattended cloud runs need an active session. This corrects the STATUS line saying long jobs "can run in the cloud workspace instead" unattended (D35).

### A10 — 7 Oct 2026 (session 16). Made **before any S2 or SA6 metric** was computed. How S2 and SA6 are read against the duplicate-leakage hypothesis
*Written after the G2 results (which raised the hypothesis), so it isn't part of the original pre-specification. It fixes the reading before the G3 numbers exist. The D34 glimpse (SA6 λ index on 2 resamples of M1r) is disclosed.*
- **Hypothesis H (from G2, N2/N7):** under bootstrap development samples, copies of a patient land in both the inner-CV training and validation folds. That makes larger models look better in CV, so λ_min is smaller (more genes), which inflates M1's individual-level instability under S1.
- **Test 1, SA6 vs primary S1 (the direct test; same resamples, only the fold rule differs).** H is **supported** if both hold for M1:
  - (a) SA6's average MAPE is lower than the primary S1 value by more than 25% of it (the §16 criterion-2 threshold), with the paired difference larger than 2 paired MCSE;
  - (b) the median number of selected genes is lower under SA6.
  - **Not supported** if the relative change is ≤ 25%. If (a) holds without (b), the result is reported as "mixed".
  - M1r is read the same way, as secondary.
- **Test 2, S2 vs S1 and S3 (same 124 rows as S3, drawn with replacement like S1).** Report where S2's M1/M0 average-MAPE ratio sits between S3's and S1's on the log scale: f = (log r_S2 − log r_S3) / (log r_S1 − log r_S3), with r_S1 = 3.80 and r_S3 = 1.24 from G2.
  - f ≥ 0.5: the S1–S3 gap is mostly a with-replacement effect.
  - f < 0.5: it's mostly a sample-size effect.
  - **Caveat, fixed now:** an S2 sample of 124 rows contains only about 92 distinct patients (vs 124 in S3). So S2 vs S3 confounds duplicates with fewer distinct patients, and Test 2 can't by itself separate inner-CV leakage from information loss. Test 1 is the one that isolates the inner-CV mechanism.
- **Also reported, descriptive:**
  - the S2 cells with the same metrics as G2 (1, 2, 4, 7, 12, 13; MCSE rule);
  - the ranking of M0, M1, M2 under S2;
  - the share of null-gene fits (n_selected = 0) in every Coxnet cell.
- **Paired resamples.** S1, S2 and S3 share seeds by b (A9 item 1), and SA6 uses S1's resamples exactly. So every between-arm MCSE is computed on the per-resample paired differences d_b(arm 1) − d_b(arm 2).
- **Cannot claim:**
  - that H is "proven" from one cohort;
  - that SA6 is the "correct" analysis. It's a sensitivity analysis; the primary analysis stays Riley's (§8);
  - anything about S2 alone being the right scheme (§17 item 3 stands).

### A11 — 8 Oct 2026 (session 17). Made **before any SA6b fit** (SA6 extended to S2). How SA6b is read
*Written after G3 part 1 (S2 and SA6 metrics known; disclosed), before any fit with the duplicate-aware fold rule on S2's resamples.*
- **Why.**
  - §10 limited SA6 to S1.
  - G3 part 1 left one question open. S2 (bootstrap, 124 rows) still selects far more genes than S3 (subsample, 124 rows): median 52 vs 2.
  - A10 test 2 could not say whether that excess is inner-CV leakage or fewer distinct patients (about 92 vs 124).
  - SA6b applies SA6's fold rule to S2's resamples. It was listed as the next step in `13_G3_results.md` §4.
- **Specification.**
  - Config `configs/G3_SA6b.yaml`: schemes [S2], models [M1, M1r], `dup_aware_cv: true`. Every other setting equals `configs/G3_S2.yaml`, so the seeds and resamples are the same.
  - Scored against the primary reference fit.
  - M0 and M2 have no inner CV, so their SA6b cells are the S2 cells.
- **Test 3, SA6b vs S2 (paired by resample).** Leakage is **also present under S2** if both hold for M1:
  - (a) SA6b's average MAPE is lower than S2's by more than 25%, with the paired difference larger than 2 paired MCSE;
  - (b) the median number of selected genes is lower.
  - **Not supported** if the relative change is ≤ 25%. (a) without (b) is "mixed". M1r is read the same way, as secondary.
- **Descriptive, with the cut fixed now.** g = (ln r_SA6b − ln r_S3) / (ln r_S2 − ln r_S3), where r is M1/M0 average MAPE, r_S2 = 2.058, r_S3 = 1.242, and r_SA6b uses S2's M0.
  - g < 0.5: the S2–S3 gap was mostly leakage.
  - g ≥ 0.5: it was mostly something else, such as fewer distinct patients.
  - Caveat fixed now: S2's M0 is itself raised by the fewer distinct patients (0.054 vs 0.0325 under S3), so the ratio mixes both effects. Test 3 is the primary reading.
- **Cannot claim:** as A10. In addition, SA6b doesn't make S2 a recommended scheme (§17 item 3).
- **Execution:** as A9 (cloud and Air may split by b range; SHA-256 on every transfer).

### A12 — 8 Oct 2026 (session 19). Made **before any §9 fit**. How the §9 decomposition is run; SA6 seed arm added
*Written after G3 parts 1–2 (SA6/SA6b results known; disclosed). Full rationale in `docs/14_G3_decomposition_design.md`.*
1. **Primary §9 seed component, exactly as §9:**
   - S1, b = 1–20, K = 10 seeds, models M0, M1, M1r, M2.
   - Seed k sets the inner-seed base to 10⁶ + k·10⁵. So the inner seed for resample b is 10⁶ + k·10⁵ + b, and the CV repeats use + r (r = 0–2). These don't collide for k ≤ 19 and b ≤ 20.
   - k = 0 is the primary G2/G2_tol9 fit, reused.
   - Configs `configs/D9_S1_k{1..9}.yaml`. Same as G2 (M0/M2) and G2_tol9 (M1/M1r) apart from `name`, `seed_inner_base`, `B: 20`, and all four models in one config. Coxnet tol 1e-9 for all.
2. **Added sensitivity (not in §9): the same seed design under SA6** (duplicate-aware inner CV), M1 and M1r.
   - k = 0 reuses G3_SA6. Configs `configs/D9_SA6_k{1..9}.yaml`.
   - M0 and M2 have no inner CV, so the primary results serve.
3. **Full-data seeds, as §9:** k = 0–19, models M0, M1, M1r, M2. k = 0 is the primary reference. Configs `configs/D9_ref_k{1..19}.yaml`, run with `--only-schemes ref`.
4. **Model choice,** computed from stored predictions only:
   - per patient, mean_b |p̂(Mj) − p̂(Mk)| for M0–M1, M0–M2 and M1–M2 under S1 (primary), and with M1/M1r from SA6 (sensitivity);
   - Lee-style ambiguity on the full-data references, δ = 0.10 primary and 0.05.
5. **Estimator (fixed now):**
   - balanced one-way random effects per patient on 5-y risk, ANOVA estimators;
   - σ²_seed = MSW and σ²_sample = max(0, (MSB − MSW)/K);
   - seed share = σ²_seed / (σ²_seed + σ²_sample).
   - **Report:** median, IQR and the share of patients with seed share > 0.5; for the full data, the per-patient seed SD over 20 seeds (median, IQR).
   - **Check:** M0 refits must equal k = 0 to < 1e-12.
6. **Reading:** descriptive (§3, §9). One reading is fixed now: if M1's median seed share is larger under S1 than under SA6, part of the S1 seed variability is leak variability.
7. **Deviation:** §9 mentions M2t, which isn't implemented yet. Deferred to the SA8 run.
8. **Cannot claim:** as §17 and A10/A11. Also, the components aren't additive (§9).

### A13 — 9 Oct 2026 (session 21). **Post hoc** (made after the §9 results, which motivated it). Sensitivity of the instability metrics to the reference fit's seed
*Written after `13` part 3 showed that the full-data M1 keeps 6–51 genes across 20 seeds (median 21), and that the primary reference (k = 0) is the sparsest of them. Every MAPE and CII in G2/G3 is measured against k = 0. Not pre-specified: it's labelled post hoc wherever it's reported. Written before any metric against a k ≥ 1 reference was computed.*
1. **What is recomputed (stored predictions only; no new fits):**
   - **Cells:** S1, S2, S3 for M0, M1, M1r, M2; SA6 and SA6b for M1, M1r. B = 200, the same resamples as G2/G3.
   - **Metrics:** average MAPE (metric 1, with batch-means MCSE) and the share of patients with CII ≥ 0.2 at T₁ (metric 4). Each is computed against each of the 20 full-data references (k = 0–19; `G2`/`G2_tol9_*` for k = 0, `D9_S1_k{k}`/`D9_ref_k{k}` otherwise).
   - **Also,** against the **seed-averaged reference:** the per-patient mean over the 20 references.
   - M0's reference doesn't depend on the seed (checked < 1e-12), so its cells are unchanged by construction.
2. **Report:** for each cell, the k = 0 value, the median and range over the 20 references, and k = 0's rank. Plus the value against the seed-averaged reference.
3. **Robustness reading, fixed now.** Each published conclusion is called **robust to the reference seed** if it holds against **all 20** references *and* the seed-averaged one. Otherwise it's **reference-sensitive**, and the number of references for which it fails is reported. The conclusions:
   - **(a) Q2 (§16 criterion 2):** M1/M0 avg-MAPE ratio differs by more than 25% between S1 and S3. Criterion 1 (the ranking of M0, M1, M2 differs between S1 and S3) is reported alongside.
   - **(b) A10 Test 1 (a):** SA6's M1 avg MAPE is lower than S1's by more than 25%, with the paired difference larger than 2 paired MCSE. M1r is secondary.
   - **(c) A11 Test 3 (a):** the same for SA6b vs S2.
   - **(d) The G2 headline ordering:** S1 M1/M0 ratio > S2 ratio > S3 ratio.
   - Gene-count parts ((b) of Tests 1 and 3) don't depend on the reference and aren't re-read.
4. **Execution:** `src/a_a13_refseed.py` → `out/A/A13/a13_metrics.json`, reusing `a_g3_metrics.load_cell`. Independent recompute: `src/a13_verify.py`, reading the parquet files and npz references directly with its own MAPE code.
5. **Cannot claim:**
   - that the seed-averaged reference is "the" true reference;
   - that seed sensitivity found here generalises.
   - Being post hoc, A13 can qualify the earlier conclusions but not replace them.

### A14 — 9 Oct 2026 (session 21). Made **before any SA3, SA5 or SA7 fit**. Implementation details of SA3, SA5 and SA7
*§10 names these analyses but doesn't fix the details below. This is an execution clarification, not a new question. Dated first in the claude.ai project (`claude/session21_A14_SA_implementation_key.md`, ~20:00 UTC), while the Mac was unreachable, and copied here on reconnection. Common to all: M0 and M1, S1 and S3 (SA5: S1 only), B = 200, A8 settings (tol 1e-9), the same seed bases as G2.*
1. **SA3, λ_1se.**
   - For each CV repeat r, take the 5 fold contributions c_{r,f}(α) to the Verweij–van Houwelingen CV partial likelihood, and compute se_r = √5 · sd_f(c_{r,f}(α_best)) with ddof = 1. That's the SE of the fold sum, the glmnet `cvsd` analogue on our scale.
   - SE = √(mean_r se_r²). Not divided by √3, because the repeats share the data.
   - Chosen α = the largest α (lowest path index) with mean CV-PL(α) ≥ max − SE.
   - Config `lambda_rule: 1se`; the default `min` is unchanged.
2. **SA5, unstratified bootstrap(n), S1 only.** Resample b = `np.sort(rng.choice(n, n, replace=True))`, rng = default_rng(20261004 + b). Config `stratify: false`.
3. **SA7, grade-missing patients kept.**
   - n = 198: GSM178004 and GSM178011 have missing grade.
   - In each resample, missing grade = the mode of grade among the development rows (bootstrap copies counted), applied to every predicted row.
   - **Ties go to the lowest grade.** The full data ties at 83/83 for grade 2 vs 3, so the reference fit imputes grade 2.
   - Resamples are drawn from 198 rows, so they're not paired with G2. S3 size = 125.
   - Config `impute_grade: true`.
4. **Code:** `a_core.py` (`lambda_rule`, `keep_missing_grade`, `impute_grade_mode`, `plain_resample`) and `run_A.py` (config keys). The pre-A14 copies are kept in `src/_preA14/`.
   - `src/test_a14.py`: with defaults, `load_data` is identical; Coxnet λ_min predictions on 2,000 probes are identical to the pre-A14 code; run_A M0 on S1/S3 b = 1–2 gives identical predictions and indices.
   - 1se moves to a larger penalty (path index 26 → 13; genes 71 → 16 on the test fit).
   - SA5 and SA7 behave as specified.
5. **Configs:** `configs/SA3_1se.yaml`, `SA5_unstrat.yaml`, `SA7_grade.yaml`. SA1 (`SA1_dmfs.yaml`), SA2 (`SA2_excl2.yaml`) and SA4 (`SA4_lasso.yaml`) need no new code; they started earlier in session 21.

### A15 — 12 Oct 2026 (session 24). Made **before any M2t code was written and before any M2t fit**. SA8 (M2t vs M2): implementation, added arms, and how it is read
*§6 and §10 name M2t and SA8 but leave the tuning mechanics, the reading of E5 and the scope open. This fixes them. Written after G2, G3 and SA1–SA5/SA7 (all known; disclosed). Item 3 (duplicate-aware arm) is motivated by the G3 result and is not in §10, so it is labelled an added sensitivity wherever it is reported. Item 4 discharges the M2t deferral recorded in A12 item 7.*
1. **M2t pipeline (per resample; everything inside the resample, §6).**
   - **Inputs:** exactly M1r/M2's: the 5 clinical columns plus the top 1,000 probes by variance on the resample's development rows (A7 item 5), so p = 1,005. The variance filter is computed once per resample, not again inside each inner fold. It is outcome-free, and this keeps M2t's inputs identical to M2's, so the M2t–M2 contrast is tuning only.
   - **Grid (§6):** `min_samples_leaf` ∈ {5, 15, 30} × `max_features` ∈ {"sqrt", 0.1}. With p = 1,005 that is int(√p) = 31 and int(0.1p) = 100 features per split (scikit-learn's rules; asserted in the unit check). Every grid forest has 500 trees, as M2.
   - **Inner CV:** one 5-fold split (§6 says "inner 5-fold CV"; no repeats, unlike M1's 3×), `StratifiedKFold(5, shuffle=True, random_state=10⁶ + b)` on the event indicator. That is the same fold assignment as M1/M1r's first CV repeat on the same rows. Under S1, rows are split as given, so bootstrap copies can sit in both training and validation folds, **as in the primary M1 analysis (§8)**.
   - **Criterion (A4 item 2):** for each grid point and fold, fit on the training folds and predict 5-y risk for the validation fold. Score it with Uno's Ĉτ (eq. 2.4, `a_metrics.uno_c`, τ = 1,826.25 d, tied scores count 0), with Ĝ = Kaplan–Meier of the censoring times on the resample's whole development data (copies counted). A grid point's score is the mean over folds. A fold with no usable pair (denominator 0) is dropped for every grid point and recorded.
   - **Choice:** the highest mean score. Exact ties go to the larger `min_samples_leaf`, then to "sqrt" (the more regularised setting).
   - **Final fit:** 500 trees with the chosen settings on all development rows, predicting all 196 patients. **Every forest (inner and final) uses `random_state` = 10⁶ + b**, M2's seed. So when the choice is (15, "sqrt"), M2t's final forest is M2's forest, and its predictions must equal M2's to ≤ 1e-12 (multithreaded tree averaging can change the last bits). That is a built-in check on every such resample.
   - **Stored per resample:** the predictions, the chosen grid point, and the 6 × 5 matrix of fold scores (§13).
2. **SA8 primary arm.** S1 and S3, B = 200, plus the full-data reference fit (b = 0), with G2's resamples and seeds. Config `configs/SA8_M2t.yaml` = G2 apart from `name`, `models: [M2, M2t]` and an `m2t` block for the grid. M2 is refitted in the same files as a reproducibility check: it must equal G2's stored M2 to ≤ 1e-12, and the stored `idx` and `top_k_probes` must equal G2's for every b. **M2t is scored against its own full-data M2t reference**, not M2's.
3. **Added sensitivity SA8g (not in §10): duplicate-aware M2t tuning, S1 only.** The same folds rule as SA6 (A9 item 2): `StratifiedGroupKFold(5, shuffle=True, random_state=10⁶ + b)` grouping rows by patient, asserting no patient is in both a training and a validation fold. Config `configs/SA8g_M2t.yaml` (`schemes: [S1]`, `models: [M2t]`, `dup_aware_cv: true`). The reference has no duplicates, so it is the SA8 reference exactly (as for SA6). **Why:** G3 showed that copies in both CV folds push λ towards bigger Cox models. The same mechanism could push a tuned forest towards smaller leaves.
4. **§9 seed arm for M2t (A12 item 7).** S1 b = 1–20 with K = 10 seeds, and the full data with 20 seeds, exactly as A12 items 1, 3 and 5: seed k sets `seed_inner_base` = 10⁶ + k·10⁵, which moves the folds and every forest. k = 0 is the SA8 fit. Configs `configs/D9_M2t_S1_k{1..9}.yaml` (`B: 20`) and `D9_M2t_ref_k{1..19}.yaml` (`--only-schemes ref`). Same estimator and report as A12 item 5, set beside M2's shares.
5. **Metrics.** For every M2t cell, the G2 cell metrics with the existing code (`a_g3_metrics.cell_metrics`, unchanged): average MAPE with batch-means MCSE, CII ≥ 0.2 at T₁, OOB Uno Cτ. Also, descriptive and fixed now:
   - the distribution of chosen grid points per cell, and the share of resamples choosing the full-data reference's grid point (the tuning analogue of metric 12);
   - the SD and the 5th–95th percentile range of the 196 reference predictions for M2 and M2t, because G2 showed that compressed RSF predictions lower MAPE by themselves.
6. **Reading, fixed now.**
   - **E5 (per scheme, S1 and S3).** Δ = avg MAPE(M2t) − avg MAPE(M2), paired by b, with the batch-means MCSE of the paired per-resample differences (A7 item 8).
     - **E5 holds** if Δ > 2 paired MCSE.
     - **Surprise (tuned ≤ fixed, §3)** if Δ < −2 paired MCSE.
     - If |Δ| ≤ 2 paired MCSE, the A7 MCSE rule applies: M2 and M2t in that scheme go to B = 500 (b = 201–500). If it is still within 2 MCSE at B = 500, report "no difference resolved": E5 is then **not supported** (tuned is not shown to be less stable).
     - Δ / avg MAPE(M2) is reported. A change of more than 25% is called material (the line used in A10/A11).
   - **Does SA8 change a G2 conclusion?** The session 22 SA rule, with M2t in place of M2: the §16 composite, and each criterion on its own. **Criterion 2 involves only M0 and M1, so the composite cannot change by construction; that is stated, not presented as a finding.** So the readings that can change are:
     - criterion 1, the ranking of M0, M1, M2t by average MAPE, S1 vs S3;
     - criterion 3 for M2t;
     - the G2 statement "RSF has the lowest average MAPE in every scheme", which **fails for the tuned forest** if M2t is not the lowest of M0, M1, M2t in S1 or S3.
   - The A7 MCSE rule also applies to M2t's other pairs in a scheme (M2t–M0, M2t–M1) when the ranking depends on them.
   - **SA8g, Test 4 (as A10 Test 1, paired by b with SA8 S1).** Leakage is **also present in RSF tuning** if both hold:
     - (a) SA8g's M2t average MAPE is lower than SA8's S1 value by more than 25%, with the paired difference larger than 2 paired MCSE;
     - (b) the share of resamples choosing `min_samples_leaf` = 5 is lower under SA8g.
     - **Not supported** if the relative change is ≤ 25%. (a) without (b) is "mixed". If (b) cannot move because SA8's S1 resamples choose `min_samples_leaf` = 5 in fewer than 10% of cases, Test 4 is reported as "not testable here" (the mechanism has no setting to act on).
   - The seed arm is descriptive (A12 item 6). The reading fixed in A12 carries over: if M2t's median seed share is larger under S1 than M2's, tuning adds arbitrary variability; that is reported, not tested.
7. **Code checks before any SA8 fit** (`src/test_a15.py`):
   - defaults unchanged: run_A on G2 S1/S3 b = 1–2 gives predictions equal to the stored G2 files for M0 and M2 (≤ 1e-12) (M1/M1r unaffected by construction; the Coxnet code isn't touched);
   - M2t with the grid forced to {(15, "sqrt")} equals M2 (≤ 1e-12);
   - the inner Uno score equals scikit-survival's `concordance_index_ipcw` on a fold without tied scores (≤ 1e-12), with the same Ĝ;
   - max_features resolves to 31 and 100;
   - the duplicate-aware split puts no patient in two folds.
   Timing of one S1 and one S3 resample is taken before the runs, **without printing or storing the chosen grid point**, for planning only.
8. **Execution and fallback (decided from timings alone, before any metric).** Order: SA8 S3 and reference → SA8 S1 → SA8g → seed arm. If compute runs short, the seed arm is dropped first, then SA8g, and they are reported as "planned, not run". B is not cut below 200, and the grid and tree counts are not cut. Air and cloud may split by b range, with SHA-256 on every transfer (A9).
9. **Cannot claim:**
   - that one tuned forest is "better" or "the right" RSF: the grid has 6 points, one criterion (Uno Ĉτ) and one inner split;
   - that E5's result generalises beyond this grid, cohort and n;
   - anything from SA8g about which tuning procedure is correct (as A10);
   - the §17 items, unchanged.

### A16 — 13 Oct 2026 (session 25). Made **before any simulation code was written and before any simulated data were generated**. Simulation arm (§12): full ADEMP specification
*§12 is an outline and says a full ADEMP amendment must come first. This is it. Written after every GSE7390 analysis (G2, G3, A13, SA1–SA8 and the session 25 extra metrics) was known, which is disclosed; E6 below is motivated by those results and is labelled so. Size: Vedant delegated the choice (DEC-16). §12's draft (S1–S4, 100 repetitions, B = 200, 3× CV) would need about 900 core-hours on the stored timings, which isn't feasible on the Air plus a cloud box that resets when idle. So the core is reduced, and extensions are fixed in advance with a run order.*

**A — Aims.**
1. **Primary:** for each model family, which resampling procedure applied to a single development sample of n = 196 best estimates the **true** individual-level instability of that model: S1 (bootstrap n, Riley), S3 (subsample 124), or **S1g** (S1 with duplicate-aware inner folds, the SA6 rule; M1 only).
2. Whether each procedure recovers the true M1/M0 ratio of average MAPE and the true ranking of M0, M1, M2.
3. Whether the duplicate-leak pattern seen in GSE7390 (S1 vs S1g) appears when the truth is known.

**D — Data-generating mechanism (one primary scenario).**
1. **Genes (p = 1,000).** The 1,000 probes with the largest variance in the full GSE7390 expression matrix (outcome-free), on their original scale. Genes are drawn from a multivariate normal **conditional on ER**: mean vector and Ledoit–Wolf shrinkage covariance (`sklearn.covariance.LedoitWolf`, default settings) estimated separately in the ER− (n = 64) and ER+ (n = 132) patients of the analysis cohort. This keeps the strongest clinical–transcriptomic dependence (ER), the only one modelled. Statement, not a result: p = 1,000, not 22,283, because the covariance can't be estimated at full p (§12).
2. **Clinical covariates.** A row (age, size, grade, ER) is drawn with replacement from the 196 complete cases; the genes are then drawn given that row's ER.
3. **True model.** Cox proportional hazards with linear predictor η = η_clin + η_gene.
   - η_clin uses the full-data M0 coefficients (age, size, grade2, grade3, ER; §6), refitted by `a_core.fit_predict_M0` on the analysis cohort.
   - η_gene uses s = 20 genes chosen uniformly at random from the 1,000 (`default_rng(20261014)`), with random signs (same generator), and equal magnitude per **standardised** gene: β_g = c · sign_g / SD_g, where SD_g is the gene's SD in the population draw (item 5).
   - c is set so that **Var(η_gene) = Var(η_clin)** in the population draw: the genes carry as much prognostic information as the clinical model. One fixed signal level (◇); see "cannot claim".
4. **Event and censoring times.**
   - Event time: Weibull baseline, S₀(t) = exp(−λ t^ρ). **ρ** is the shape from a Weibull PH model of TDM (full follow-up) fitted to GSE7390 with the full-data M0 linear predictor as an offset (data calibration, not a study result). **λ** is then solved so that the population share with an event within 5 years equals **35/196 (17.9%)** under the full true η.
   - Censoring time: drawn independently from the reverse Kaplan–Meier (censoring) distribution of GSE7390's TDM follow-up (the Ĝ of A4). Mass beyond the last observed censoring time is placed at that time (administrative end, 24.9 y). This reproduces GSE7390's censoring pattern (Ĝ(5 y) = 0.947) without a parametric model.
   - Observed time = min(event, censoring); event indicator as usual.
5. **Population draw for calibration:** 200,000 patients from `default_rng(20261013)`. It fixes SD_g, c and λ. It is stored, and its summaries (5-y event share, censoring before 5 y, overall event share, Var(η_clin), Var(η_gene), the C of the true η) are reported as DGM checks, not results.
6. **Development samples:** D_r, r = 1…100, each n = 196 iid from the DGM, `default_rng(40000000 + r)`, all generated up front. They are **not** event-stratified as drawn (a real cohort isn't); the resampling inside each D_r is stratified as in §8. R = 50 is the core (item M.4); r = 51–100 is the pre-generated extension.
7. **Truth samples:** J = 500 further iid samples of n = 196, `default_rng(50000000 + j)`.

**E — Estimands (per repetition r, model M, patient i in D_r).**
- Each D_r has its own **reference model** M^(0,r), fitted on all of D_r. It plays exactly the part of the GSE7390 full-data fit.
- **True instability:** true MAPEᵢ = (1/J) Σⱼ |p̂ᵢ^(j) − p̂ᵢ^(0,r)|, where p̂ᵢ^(j) is the 5-y risk for patient i from the model developed (same pipeline) on truth sample j. That's §5's estimand ("how far the prediction would move if the model were re-developed on a different sample from the same population"), now computed with real new samples (Pate's population design [N1]). True average MAPE_r = meanᵢ true MAPEᵢ. True CIIᵢ at T₁ = share of j on the other side of 10% from p̂ᵢ^(0,r).
- **Implementation:** each truth model predicts, once, for the pooled 19,600 patients of D_1…D_100, so the truth for any r is a column subset. The truth's own Monte Carlo error (batch means over j, 10 batches) is reported with every true value.

**M — Methods (applied within each D_r, exactly as to GSE7390 except where listed).**
1. **Schemes:** S1 (bootstrap 196) and S3 (subsample 124), event-stratified within D_r's own strata (§8). S1g = the same S1 resamples, with M1's inner folds grouped by patient (`StratifiedGroupKFold`, A9 item 2). **B = 100 per scheme.**
2. **Models:**
   - M0 as §6.
   - M1: elastic-net Cox, α = 0.5, clinical unpenalised, inputs = clinical + all 1,000 simulated genes, standardised inside the pipeline. **λ by one 5-fold CV** (not 3×), λ_min, `tol` 1e-9, `max_iter` 10⁶ (A8). M1 and M1r coincide in the simulation (p = 1,000).
   - M2: RSF as §6 (500 trees, leaf 15, √p).
   - Code: the existing `a_core` fitters, called through a new driver. No change to `a_core`'s defaults.
3. **Seeds:** resample b of repetition r uses `default_rng(SeedSequence([r, b]))`; its inner CV and forest use `10⁶ + 1000·r + b`; the reference uses b = 0. Truth model j uses inner seed `2·10⁶ + j`.
4. **Repetitions and the MCSE rule.** R = 50 first. Then extend to **R = 100** (r = 51–100) if either holds:
   - (a) the MCSE of the relative bias of average MAPE (P.1) exceeds 5 percentage points in any primary cell: M0, M1, M2 × S1, S3; M1 × S1g;
   - (b) for M1, any pairwise "closer" comparison (P.5) has |mean difference| within 2 MCSE.
   At R = 100 the results are reported as they stand. Unresolved comparisons are reported as "not resolved", with no further extension.
5. **Second stage, only if the core finishes at its final R and compute allows** (decided from timings, before any second-stage result), in this order:
   - **(i) null-gene scenario:** s = 0 (η = η_clin, λ re-solved), same D/E/M/P, M0/M1/M2 × S1/S3/S1g, R = 50, no extension. This tells us what each scheme does when the genes carry nothing.
   - **(ii) M2t and the SA8g rule:** M2t (A15 grid and criterion) under S1, S3 and S1g-rule tuning, primary scenario, R = 50.
   Not run = reported as "planned, not run".

**P — Performance measures (per scheme × model; over repetitions; MCSEs as in Morris, White & Crowther 2019).**
1. **Primary:** relative bias of average MAPE = mean_r(est_r − true_r) / mean_r(true_r), where est_r is the scheme's average MAPE in D_r (scored against M^(0,r)). Also bias, empirical SE and RMSE, each with its MCSE.
2. Per patient: median over r of Spearman ρ(est MAPEᵢ, true MAPEᵢ) across the 196 patients; median over r of the per-patient RMSE.
3. M1/M0 ratio: mean_r of (estimated ratio − true ratio), and the share of r where the estimated ratio is within ±25% of the true one (the §16 line).
4. Ranking: share of r where the scheme's ranking of M0, M1, M2 by average MAPE equals the true ranking in that D_r.
5. **"Closer" comparison between two schemes A and B for one model:** paired by r, d_r = |est_r^A − true_r| − |est_r^B − true_r|. A is **closer** if mean(d) < −2·MCSE (MCSE = SD(d)/√R); B if > +2·MCSE; otherwise "not resolved".
6. Classification: bias in the share of patients with CII ≥ 0.2 at T₁ (percentage points), and median over r of Spearman ρ(est CIIᵢ, true CIIᵢ).
7. Descriptive: M1's selected-gene count per scheme vs in the truth models, and the share of the 20 true genes recovered by the reference fits.

**Pre-stated expectations (§3 style; not tests).**
- **E6 (motivated by G3/SA6, disclosed):** under S1, M1's average MAPE **overestimates** the truth (relative bias > +25%, with the bias > 2 MCSE), and S1g is **closer** than S1 for M1 (P.5). Surprise: S1 is closer than S1g, or S1's relative bias is ≤ 0.
- **E7 (open, no direction):** whether S3 under- or overestimates the truth for M1 (smaller models built on 124 patients vs no duplicates).
- **E8:** for M0 (no tuning), S1's relative bias is within ±25% (Riley's setting). Surprise: |relative bias| > 25%.

**How the simulation is read against the GSE7390 analysis.** Descriptively only: if E6 holds, the simulation supports reading GSE7390's S1 M1 instability as inflated by the inner-CV leak. If S1g or S3 is closer for M1, that is reported as the procedure that recovered the truth **in this DGM**. Nothing here changes the primary analysis (Riley's S1), which stays primary as reported.

**Code checks before any simulation fit** (`src/test_a16.py`):
- the DGM: sample moments of 200,000 draws vs the ER-specific means and covariances (relative Frobenius error reported); the 5-y event share equals 35/196 within 3 binomial MCSE; censoring before 5 y reported;
- the driver's M0/M1/M2 calls reproduce `run_A` on a GSE7390 resample when given the same rows, settings and seeds (M1 with `cv_repeats` = 1 vs a `run_A` config with `cv_repeats: 1`, ≤ 1e-12);
- S1g folds put no patient in two folds;
- seeds are unique across (r, b) and j.
One timing run (one repetition's first 5 resamples, all schemes) is allowed for planning. Its predictions are not stored or summarised.

**Execution.** Truth first (on the Air), then the core repetitions split between the Air and the cloud by r, with SHA-256 on every transfer (A9). D44 applies: RSF is reproducible within a platform only, so each repetition (its reference, its resamples and its truth columns) is scored as fitted; no cross-platform pairing within a repetition. Estimated cost from stored timings: about 2.5 core-hours (truth) plus about 1 core-hour per repetition, so about 50 core-hours for R = 50.

**Cannot claim (added to §17 for the simulation):**
1. That a scheme is "correct" in general: one DGM, one signal level (Var η_gene = Var η_clin, s = 20), p = 1,000 Gaussian genes, dependence through ER only.
2. That results transfer to the GSE7390 fits exactly: the simulation uses 1×5 inner CV and B = 100 (GSE7390: 3×5 and B = 200), and M1 has 1,000 inputs, not 22,283.
3. Anything about S2 or S4 (not run in the simulation).
4. Anything about M2t or the null scenario unless the second stage runs.
5. Statistical significance: P.5 is a Monte Carlo resolution rule, not a hypothesis test.

### A17 — 13 Oct 2026 (session 26). Made **before any simulated data were generated and before any simulation fit**. Implementation clarifications of A16 D (the DGM)
*A16 D leaves some mechanics open. Items 1–9 were fixed while writing `src/sim_dgm.py`, before it was run; none changes an A16 aim, estimand, method or performance measure. Item 10 (added the same evening, after the DGM checks and before any simulation fit) does change A16 D.4: see its reason.*

1. **What the 5-y event share is calibrated on.** λ is solved so that the population **mean true 5-y risk**, meanᵢ[1 − exp(−λ·H^ρ·e^{ηᵢ})] with H = 1,826.25 d, equals 35/196 on the 200,000-patient population draw (A16 D.4: "the population share with an event within 5 years … under the full true η"). That's the latent event time, before censoring. The *observed* share (event and observed time ≤ 5 y) is lower because of censoring and is reported as a DGM check, not targeted. Solving on the risks rather than on drawn event times makes λ deterministic given the population draw.
2. **Centring.** η_clin and the gene score are centred at their population-draw means, so λ is the baseline for the centred η. This is a reparametrisation (λ absorbs the constant); it changes no event-time distribution.
3. **η_clin coefficients.** `fit_predict_M0` returns risks only, so the coefficients are obtained by repeating its fit exactly (StandardScaler on the 196 rows, `CoxPHSurvivalAnalysis(ties="breslow", n_iter=100)`) and back-transforming (β = coef / scale). Check: the replicated fit's 5-y risks equal `fit_predict_M0`'s (≤ 1e-12).
4. **Genes.** The top 1,000 probes = `a_core.variance_top_k` on the full 196 × 22,283 matrix (population variance, ddof 0; ranks 1,000/1,001 are 2.63740 vs 2.63731, so no tie; first written here as 2.65093 vs 2.65083, which are the ddof-1 values, corrected after the calibration run printed the ddof-0 ones, D47). Gene index j = rank in that list. Per ER group: mean = group sample mean; covariance = `LedoitWolf()` (defaults) on the group's rows; draws g = μ_ER + L_ER z, L = Cholesky factor, z ~ N(0, I).
5. **Signal genes and signs.** `rng = default_rng(20261014)`; genes = `rng.choice(1000, 20, replace=False)`, then signs = `rng.choice([-1, 1], 20)`, in that order.
6. **Draw order inside every generator** (population, D_r, truth j, test draws): clinical rows `rng.choice(196, n, replace=True)`; then z, `rng.standard_normal((n, 1000))`, drawn in chunks of 10,000 rows in row order (one chunk for n = 196); then E = `rng.standard_exponential(n)`; then V = `rng.random(n)`. Event time T = (E / (λ e^η))^{1/ρ}. Censoring time C = the first observed censoring time u_k (ascending) with Ĝ(u_k) ≤ 1 − V, Ĝ = `a_metrics.km_censoring` on GSE7390 TDM; if none, the last censoring time (A16 D.4). Observed time = min(T, C); event = T ≤ C. The population draw uses the same order but its E and V are not used for calibration (item 1).
7. **Weibull ρ.** MLE of the Weibull PH model of TDM (full follow-up; time in years, ρ is unit-free) with the full-data M0 linear predictor as offset, by profile likelihood (λ₀ closed form given ρ; ρ by bounded 1-D maximisation). Cross-check: an unconstrained 2-D optimiser (Nelder–Mead on log λ₀, log ρ) agrees to ≤ 1e-5 in ρ.
8. **Storage.** The population draw is stored as its seed plus the derived quantities (clinical row indices, η_clin, the 20 signal genes' values, η_gene, gene SDs, c, λ, ρ), not the 200,000 × 1,000 matrix (1.6 GB), which is regenerable from the seed. D_1…D_100 are stored as float64 `.npz` with a SHA-256 manifest. Truth samples are regenerated from their seeds on the Air when the truth is run, and the SHA-256 of each generated array is recorded then.
9. **Pass rules for the A16 DGM checks** (A16 says "reported"; these are added so the check can fail): (a) per ER group, the relative Frobenius error of the sample covariance and the relative error of the sample mean are each ≤ 2 × their expected value under Gaussian sampling at that group size (expectation computed from the target Σ: E‖Σ̂ − Σ‖²_F ≈ (‖Σ‖²_F + (tr Σ)²)/N); (b) the 5-y event share in a fresh 200,000 draw (`default_rng(20261015)`) is within 3 binomial MCSE of 35/196; (c) Var(η_gene)/Var(η_clin) = 1 to 1e-12 on the population draw; (d) a regenerated population draw is bit-identical to the stored derived quantities.
10. **Baseline shape: joint calibration (replaces A16 D.4's "ρ from the Weibull MLE"; Vedant's decision in chat, 13 Oct 2026 ~22:15 UTC, DEC-17).** Why: with ρ = 0.843 from the MLE and λ re-solved for the 5-y share, the first dev samples (generated, never fitted) had median 35 five-year events, as intended, but median 65 events overall vs GSE7390's 51. A single Weibull can't follow GSE7390's front-loaded hazard, and the excess late events would give the simulated Cox fits more information than GSE7390-like fits. Now **ρ and λ are solved jointly** on the population draw so that (i) the mean true 5-y risk = 35/196 (item 1) and (ii) the mean probability of an **observed** event under the reverse-KM censoring distribution, meanᵢ Σₖ P(C = u_k)·[1 − exp(−λ u_k^ρ e^{ηᵢ})], = 51/196. Both are exact expectations given the population draw's η (no E or V noise). λ(ρ) solves (i) for each ρ; ρ solves (ii) by Brent's method on [0.1, 3]. The Weibull MLE ρ (0.843) is still computed and reported as a data fact. Added check (A17 item 9 b'): the fresh-draw overall observed event share is within 3 binomial MCSE of 51/196. The ρ = 0.843 dev samples and parameters are kept, unused, in `out/SIM/_superseded_rho_mle/`.

### A18 — 3 Nov 2026 (session 27, 23:20 UTC). Made **after the primary simulation results (R = 100) were known and before any code, data or fit for the new scenario**. POST HOC stronger-signal scenario (SIM-SIG); headline estimand
*Everything in this amendment is post hoc and is labelled so wherever it is reported. Nothing here changes A16's primary results, rules or readings. Vedant delegated the choice ("your judgement", 3 Nov; DEC-18).*

1. **Why.** A16 P.7 showed the primary scenario is near-null for M1: the reference and truth M1 fits select a median of 0 genes and recover 1.2% of the 20 signal genes, while S1 resample fits select a median of 64.5 (`17` §6.4). So the primary result (S1 overestimates M1's instability about 2×; S1g/S3 recover the M1/M0 ratio) was shown where the truth model is essentially clinical. **Question:** does it hold when M1 actually selects real genes?
2. **Relation to A16 M.5.** The second stage (i) null-gene and (ii) M2t stays specified and conditional on compute. (i) is **deprioritised**, not cancelled: the primary already behaves almost as a null scenario for M1 (item 1), so (i) would add least. That's a priority call, disclosed here, made before any second-stage result.
3. **DGM.** Identical to A16 D and A17 except the signal scale: c is set so that **Var(η_gene) = k · Var(η_clin)** in the population draw, and ρ and λ are re-solved jointly as A17 item 10 (targets 35/196 and 51/196). Same signal genes, signs, population seed, and dev/truth seeds (40,000,000 + r; 50,000,000 + j). So D_r and truth j share their clinical rows, z, E and V with the primary scenario; only η, and with it the event times, differ (common random numbers).
4. **Choosing k (rule fixed now; no instability quantity is computed from the pilot).** Candidates k ∈ {2, 4, 8, 16}, in ascending order. For each k: calibrate; draw 10 pilot samples (n = 196, `default_rng(70,000,000 + q)`, q = 1…10; never used again); fit M1 on each full pilot sample with the A16 settings (inner seed 3·10⁶ + q). **k = the smallest candidate for which the median over q of the number of the 20 signal genes selected is ≥ 5.** If none qualifies, k = 16. Only the selected-gene sets and the DGM checks (item 6) are looked at. The pilot outputs are stored (`out/SIM_SIG/pilot/`).
5. **Methods, estimands, performance.** As A16 M, E and P: S1, S3, S1g × M0, M1, M2; B = 100; truth from J = 500; the same seeds rule (M.3); the same scripts (`sim_metrics`, `sim_verify`, `sim_posthoc`, hashes as in `claude/session26_sim_scripts_key.md`). **R = 50, no extension** (as A16 M.5 i). D_1…D_100 are generated (the truth fits predict for the pooled 19,600 patients, as in A16 E); only r = 1…50 are fitted.
6. **Code and checks before any scenario fit.**
   - `src/sim_dgm.py` gets one module-level constant `VAR_RATIO = 1.0`, used as c = √(VAR_RATIO · Var(η_clin) / Var(S)). **Identity check:** calibrate with VAR_RATIO = 1 into a scratch directory; every array in `params.npz` must equal the stored primary one exactly.
   - New `src/sim_scenario.py` sets the scenario's paths (`out/SIM_SIG/…`, `configs/SIM_SIG.yaml` = `SIM_core.yaml` with only the name, `R_core: 50` and a comment changed) and VAR_RATIO, then calls the existing entry points unchanged. **Check:** run through the wrapper with the primary paths, one stored primary task (r001 ref) refits to max |diff| 0 on the same platform.
   - DGM checks for the chosen k, with A17 item 9's pass rules: 5-y share 35/196 and overall share 51/196 within 3 binomial MCSE; Var ratio = k; Harrell's C of the true η reported.
7. **Reading (descriptive, post hoc).** The same measures as `17` §6. SIM-SIG "supports persistence" if S1 M1's relative bias is > +0.25 with bias > 2 MCSE **and** S1g is closer than S1 for M1 (E6's rule applied unchanged). "Weakens" if S1 M1's relative bias is ≤ +0.25 or S1 is closer. Anything else is reported as it stands.
8. **Headline estimand.** A16's two-fit truth stays the headline for both scenarios. The single-fit spread and the error against the DGM's true risk (`sim_posthoc.py`) are reported as post hoc secondary readings. Reason: changing the estimand after seeing results would weaken the pre-specification; the √2 relation is explained alongside (`17` §6.6).
9. **Cannot claim (added).** That SIM-SIG was pre-specified (it wasn't); that its k is "realistic" (it's chosen by a detectability rule); anything beyond one stronger signal level.
10. **Compute and execution.** About 4 core-hours (truth) plus about 1.4 per repetition, so about 75 core-hours, on the Air and the cloud. As A16: no repetition mixes platforms; SHA-256 on every transfer.

### A19 — 12 Nov 2026 (session 29, 20:21 UTC). Made **after all simulation results (primary R = 100; SIM-SIG R = 50) were known and before any out-of-bag or in-bag quantity was computed from the simulation output**. POST HOC out-of-bag reading of the stored simulation predictions
*Everything in this amendment is post hoc and is labelled so wherever it is reported. Nothing here changes A16's or A18's results, rules or readings. No new fit is run. Vedant asked for it ("Yes", 12 Nov; DEC-21).*

1. **Why.** Carriero et al. (arXiv 2610.33744, 24 Oct 2026; card N20, read 12 Nov) compare resampling procedures with independent sampling for low-dimensional models and recommend procedures that predict on held-out data, in particular the out-of-bag bootstrap. A reader will ask whether out-of-bag predictions alone would have avoided the overstatement we report for S1, without changing the tuning folds. **Question:** in our two simulation scenarios, how do instability estimates computed only from out-of-bag predictions compare with the truth, with the all-patient estimates, and with grouped folds (S1g)?
2. **What is already known when this is written (disclosed).** (a) Every A16/A18 result in `17` §6–§7. (b) The GSE7390 in-bag/out-of-bag split (`16`, session 25): under S1, M1's mean absolute change was 0.173 for in-bag and 0.107 for out-of-bag patients, against 0.049 (SA6) and 0.043 (S3) out-of-bag. That real-data result suggests the answer. (c) **Not known:** any in-bag or out-of-bag quantity in either simulation scenario. The stored `inbag` arrays have never been read by any script (`grep inbag src/sim_*.py` returns only the line that writes them).
3. **Data.** The stored predictions only: the same reference fits, the same truth fits (first J = 500 non-excluded, A16 item 2) and, for each repetition, scheme and model, the same first B = 100 non-excluded resamples as `sim_metrics` (its convention 4). Primary scenario r = 1…100; SIM-SIG r = 1…50.
4. **Estimators.** For resample b let O_b be the patients of D_r with `inbag` = 0 (for S3: the 72 patients not in the subsample). For patient i with at least one such resample:
   - **out-of-bag MAPE_i** = mean over the resamples b with i ∈ O_b of |p̂_b,i − p0_i|; **average out-of-bag MAPE** = its mean over patients. Patients with no out-of-bag resample among the B are left out of that repetition's out-of-bag quantities and counted.
   - **out-of-bag CII_i** = share of those resample models on the other side of T1 = 0.10 from p0_i.
   - **in-bag** versions, defined the same way on the resamples that contain i (descriptive).
   Variants: S1o, S3o for M0, M1, M2; S1go for M1. The reference p0 and the truth are unchanged (A16 conventions 3 and 5), so the out-of-bag estimators are judged against the same target as everything else.
5. **Measures.**
   - **O.1** Relative bias of the average out-of-bag MAPE against the A16 truth, with the delta-method MCSE (`sim_metrics.perf`), per cell. The in-bag version alongside.
   - **O.2** "Closer" by A16's P.5 rule (paired mean of |est_A − truth| − |est_B − truth| beyond ±2 MCSE). Pairs: M1: S1o vs S1, **S1o vs S1g**, S1go vs S1g, S3o vs S3; M0: S1o vs S1; M2: S1o vs S1.
   - **O.3** M1/M0 ratio from out-of-bag averages (S1o: both models out-of-bag; S1go: M1 from S1go, M0 from S1o; S3o): mean estimated ratio, mean true ratio, share of repetitions within ±25% of the truth (P.3).
   - **O.4** Patient level: median over repetitions of Spearman ρ between out-of-bag and true CII_i, and between out-of-bag and true MAPE_i; bias in the share of patients with CII ≥ 0.2, in percentage points (P.2, P.6), over the patients with an out-of-bag value.
   - **O.5** Relative bias of the average out-of-bag MAPE against the single-fit spread (`sim_posthoc` target (a)), as a secondary reading.
   - **O.6** Descriptive: mean and minimum number of out-of-bag resamples per patient; the ratio of pooled in-bag to pooled out-of-bag mean absolute change per cell (the simulation counterpart of the `16` leak signature).
6. **Reading rule (fixed now).** For M1 in the primary scenario: out-of-bag prediction **"removes the overstatement"** if S1o's relative bias is ≤ +0.25; **"does not remove it"** if it is > +0.25 with bias > 2 MCSE. Against grouped folds: the O.2 verdict for S1o vs S1g. The same reading is reported for SIM-SIG. Everything else is reported as it stands.
7. **Expectation E9 (descriptive).** From item 2(b): S1o still overstates M1's instability by more than 25% in the primary scenario, and S1g is closer than S1o. **Surprise** if S1o's relative bias is ≤ +0.25 or S1o is closer than S1g.
8. **Limits (stated before results).** With B = 100, a patient has about 37 out-of-bag predictions (Carriero et al. continue sampling to 200 per individual), so out-of-bag CII is coarse and noisier than the all-resample CII. The analysis is post hoc and suggested by a real-data result we had already seen. It says nothing about Carriero et al.'s own settings.
9. **Code.** `src/sim_oob.py` (uses `sim_metrics.perf`, `closer`, `rho`, `q`, `cii` unchanged, with its own loader that also returns `inbag`) and `src/sim_oob_verify.py` (independent code path: explicit per-patient loops and its own formulas; tolerance 1e-12, verdicts must match). Built-in tie to the verified results: the all-patient relative bias recomputed by `sim_oob.py` must equal the stored `sim_metrics` value for every cell to 1e-12, or the script stops. Both scripts are hashed in the claude.ai project before either is run on simulation output.
10. **Cannot claim (added).** That out-of-bag estimation was pre-specified (it wasn't); that the result transfers to the binary-outcome, low-dimensional settings of Carriero et al.

## 20. Facts recomputed for this protocol (4 Oct 2026, script run on the Mac)
Read from `data/GSE7390_clinical.csv` by a short pandas script, 4 Oct ~17:35 BST:
- n = 198. Grade missing for 2 (GSM178004, GSM178011; both `e.tdm` = 0, ER+). NPI missing for the same 2.
- Complete cases on age, size, grade, ER: **196**, with **51** TDM events and **35** within 5 y.
- 5-y TDM events = 35, censored before 5 y = 9 (full 198), matching QC and DEC-2.
- NPI = 0.2 × size + grade + 1 for all 196 patients with grade (0 mismatches at tolerance 0.05).
- Full 198: ER− 64 (18 five-y events) / ER+ 134 (17); age < 50: 131 (25), ≥ 50: 67 (10). Age range 24–60.
- Analysis population 196: ER− 64 (18) / ER+ 132 (17); age < 50: 130 (25), ≥ 50: 66 (10). Both flagged DEC-3 records are in the 196.
- No TDM time falls within ±6 days of the 5-y horizon, so the horizon definition (1,826.25 d) doesn't move any patient between strata.
- Grade: 30 / 83 / 83 (grades 1 / 2 / 3).
- Mac VM: 4 cores, about 3 GB RAM, Python 3.10.12. scikit-learn and scikit-survival not installed.
- GUSTO-I code facts, from the N5 zip: `Section 4_3.do` draws the 752 with `set seed 123456789`, `runiform`, keeping 699 survivors and 53 deaths. `Section 4_1.do` uses all 40,830 patients (2,851 events), unpenalised `logistic`, `bsample` ×500, and MAPE = `rowmean` over the 500 bootstrap errors.

---

## Verification record (Rule 3), 4 Oct 2026
**Fact**
- Every dataset number in §4 and §7 was **recomputed this session** from `data/GSE7390_clinical.csv` by a script run on the Mac (listed in §20). None is recalled.
- Every literature number has a card reference, checked against the card text this session: 0.0027 and max 0.02 [01 p. 10]; 0.019 [01 p. 13; N5 Fig S2]; Lee's δ = 0.2 at 12 months and 50% 2-y deaths [N13]; B ≥ 200 [01; N14 S2]; m = 0.632n and m = 0.5n [N6; N9].
- The GUSTO-I code facts (seed, `runiform`, 699 + 53, `rowmean` over 500) were read from the `.do` files in the N5 zip this session.
- **Unverified, and labelled as such in the text:** the randomForestSRC default nodesize (15); Stata `lasso`'s default tuning; the existence of any √(m/n)-type correction for individual instability. The calibration method (metric 10) is a placeholder, not a specification.

**Reliability**
- The design rests mainly on Strong sources (peer-reviewed methods papers by the framework's authors). Weak points:
  - The bootstrap(m) arm rests on one low-dimensional paper [N6].
  - The "subsampling for p ≫ n" recommendation rests on N2 (illustrative) and N3.
  - The only evidence that tuning adds RF instability is a single supplement figure [N5 Fig S3].
- Every ◇ choice (α, thresholds, δ, RSF settings, interpretation bands, the Q2 criteria) is **judgement**, fixed in advance so that it can't be tuned to the results. None is derived from data we have looked at.

**Error check (our own work)**
- **D25:** `08_next_steps.md`, STATUS and card N14 §8 list Riley 2025's "threshold-straddle share" as a metric to *add*. It is the same quantity as Riley 2023's classification instability index (up to a 1/(B + 1) denominator). Merged into metric 4 and credited once.
- **D26:** `08` §3 step 3 sets the GUSTO-I target as "LASSO MAPE ≈ 0.019 … within Monte-Carlo error". That can't be met as written: Riley's 752 patients were drawn with Stata's RNG, which we can't reproduce. Replaced by G1a (full data, tight) plus G1b (distributional).
- **D27:** `05_reading_list.md` §2 insight 4 lists the clinical comparator as "age, size, grade, ER, NPI". In this node-negative cohort NPI = 0.2 × size + grade + 1 exactly, so NPI is collinear with size and grade. M0 drops NPI.
- **D28 (two drafting errors, caught before freezing):** (a) the first draft gave the subgroup counts for the full 198, not the 196 analysis patients (ER+ 134 vs 132; age groups 131/67 vs 130/66); (b) the header said the protocol drew on "the §8 of every carded paper", but only the design-relevant cards were re-read this session. Both corrected.
- **Also checked, no error found:** m = round(0.632 × 196) = 124; stratum sizes 35/161; events per resample 35/22/18; the M0 parameter count of 5; no TDM time near the 5-y boundary; and that the two DEC-3 records are in the 196.

**Scope for improvement**
1. Read Austin 2020 (#17) and Uno 2011 (#18) before G2, to replace the metric 10 placeholder and fix the C-index estimator. These are build-step method reads, allowed under DEC-5.
2. Consider registering this protocol on OSF (timestamped, public or embargoed). An internal SHA-256 is weaker evidence of pre-specification than a third-party timestamp. That's Vedant's call.
3. Write the simulation arm's full ADEMP amendment, including its own Monte Carlo sample-size reasoning, before it runs.
4. Have a second person (ideally Payam, after the first result) challenge the ◇ choices, especially T₁/T₂ and the Q2 criteria.
