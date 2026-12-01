# Experiment E1 — Pre-Registration Protocol

**Status:** FROZEN BEFORE TEST-SET EVALUATION  
**Date Frozen:** 2026-12-01  
**Governing Spec:** [EnzyStab_PRD_v1.1.md](../../EnzyStab_PRD_v1.1.md) (§5.2, §6.4, §14.1–14.4, §21)  
**Dataset Release:** `enzystab_phase1_v1` ([DATA_CARD.md](../../DATA_CARD.md))

---

## 1. Pre-Registered Primary Research Question & Comparison

- **Primary Research Question:** How well do supported general-purpose protein stability predictors transfer to enzyme proteins held out by 30%-identity sequence cluster with no known overlap with each baseline's supervised stability-training data?
- **Primary Head-to-Head Comparison:** **SPURS** vs. **ThermoMPNN** on the shared eligible `test` subset (`common-coverage slice`) where both predictors can execute with their documented structural input requirements.
- **Evaluated Models:**
  1. **ThermoMPNN** (`Kuhlman-Lab/ThermoMPNN`, `thermoMPNN_default.pt`, MIT)
  2. **SPURS** (`luo-group/SPURS`, `cyclization9/SPURS`, MIT) — subject to Phase 3 Step 2 CPU/memory pilot feasibility
  3. **Physicochemical + Local Structural Baseline** (regularized Ridge / HistGradientBoosting regressor fitted strictly on `train` split; never tuned on `test`)
  4. **Optional Sequence-Only Baseline (ESM-2)** — reported separately from structure-dependent predictors if feasible on CPU

---

## 2. Pre-Registered Primary Endpoint & Statistical Method

- **Primary Target:** `ddg_enzystab_kcal_mol` (kcal/mol; `< 0` stabilizing, `> 0` destabilizing).
- **Primary Metric:** **Cluster-macro MAE** (kcal/mol):
  1. Compute MAE within each independent 30%-identity test cluster $c \in \{1, \dots, C\}$.
  2. Average cluster-level MAEs equally ($\frac{1}{C} \sum_{c=1}^{C} \text{MAE}_c$) so clusters with more mutations do not dominate.
- **Primary Uncertainty Estimate:** **Paired cluster bootstrap 95% confidence interval** (`B = 10,000` bootstrap resamples of test clusters with replacement, fixed seed `42`) for the difference in cluster-macro MAE ($\Delta\text{MAE} = \text{MAE}_{\text{SPURS}} - \text{MAE}_{\text{ThermoMPNN}}$).

---

## 3. Secondary & Exploratory Metrics (Pre-Specified)

- **Regression (overall & cluster-macro):** RMSE, Pearson $r$, Spearman $\rho$.
- **Classification & Threshold Sensitivity (§5.2):**
  - Primary 3-class thresholds: `< -0.5` Stabilizing, `[-0.5, +0.5]` Neutral, `> +0.5` Destabilizing.
  - Sensitivity thresholds: `< -1.0` Stabilizing, `[-1.0, +1.0]` Neutral, `> +1.0` Destabilizing.
  - Binary stabilizing vs. non-stabilizing: **PR-AUC** (primary imbalanced metric), MCC, macro-F1, balanced accuracy, per-class precision/recall.
- **Exploratory Ranking (§6.5 Gate 3 Disclosure):** `Precision@K` (`K = 5, 10, 20`) and `Enrichment@K` with cluster-bootstrap CIs. Explicitly marked **exploratory/descriptive** because the untouched test split contains only `14` stabilizing mutations (`< 50` confirmatory threshold).
- **Coverage & Operational Metrics:** Eligible record count, missing/failed inference counts, P50/P95 inference latency, peak memory, and hardware/environment specification.

---

## 4. Reporting Slices & Disclosures

1. **Evaluation Slices (§14.1):**
   - `(a)` Full eligible `test` set (`12` clusters, `126` mutations)
   - `(b)` Common-coverage `test` slice (records where all compared structure-based predictors succeeded)
   - `(c)` Exposure-stratified slices:
     - **MegaScale zero-known-overlap** (neither SPURS nor `thermoMPNN_default.pt` trained on MegaScale hits; note `12/12` test clusters satisfy this)
     - **Strict joint zero-known-overlap** (zero overlap with MegaScale AND `ThermoMPNN/dataset_splits/fireprot_splits.pkl` `train+val`; `12/12` test clusters satisfy this)
     - **Known-overlap** / **Exposure unknown** slices (evaluated on `train`/`calibration` clusters where overlap exists, for transparent contrast—never mixed into unseen-cluster test claims)
   - `(d)` Subgroups (EC class, structure source, biological assembly vs. monomer, pLDDT/resolution band) where sample counts permit.
2. **Mandatory Disclosures:**
   - **EC 3 skew:** `66.2%` of clean dataset records (`1,385 / 2,092`) belong to EC 3 (Hydrolases).
   - **Foundation pretraining caveat:** `no_known_supervised_overlap` refers strictly to auditable supervised stability-training datasets (MegaScale and FireProt `train+val`), not un-auditable ESM-2/ProteinMPNN sequence/structure pretraining corpora.
   - **Common-structure policy:** All structure-dependent predictors in head-to-head comparison receive the exact same resolved structure, chain, and residue mapping; any monomer-PDB export transformation from mmCIF is explicitly recorded.
