# Experiment E3 & E4 Pre-Registration — Phase 5 Uncertainty, OOD & Catalytic-Context Audit (Gate F)

**Date:** 2026-12-01  
**Status:** Locked prior to any conformal coverage or abstention evaluation on untouched `test`  
**Governing Spec:** [EnzyStab_PRD_v1.1.md](../../EnzyStab_PRD_v1.1.md) (§5.4, §5.5, §7.4, §7.5, §8.8, §9, §11 FR-08–FR-11, §14.3, §14.4)  
**Predecessor:** [PHASE4_GATE_E_REPORT.md](../PHASE4_GATE_E_REPORT.md) (Custom stacker `NO-GO`; V1 serves normalized `SPURS` + `ThermoMPNN` side-by-side + disagreement)

---

## 1. Calibration Population, Exchangeability Unit & Disclosure

- **Reserved Calibration Partition (`calibration`):** `20` independent 30%-identity clusters (`269` total mutations).
- **Common-Eligible Calibration Subset:** **`19` clusters / `255` mutations** (`100%` `joint_zero_overlap == True`; `14` rows across `3` clusters failed common mapping/WT verification cleanly due to `AMBIGUOUS_OR_LOW_COVERAGE` [`12`] or structure WT mismatch [`2`]).
- **Untouched Evaluation Partition (`test`):** `12` total clusters (`126` muts) / `10` common-eligible clusters (`117` muts) — remains unopened until all calibration quantiles and OOD thresholds are fixed.
- **Exchangeability Unit:** The **protein sequence cluster (`30%` identity)**, never individual mutation rows (PRD §5.5, §8.8). Naive row-weighted or cluster-weighted quantiles are prohibited.
- **Mandatory Target-Size Disclosure (`M = 19 < 20`):** PRD §8.8 targets `>= 20` independent calibration clusters for a nominal `90%` conformal interval. Because common-eligible calibration has `M = 19` clusters, every conformal interval reported in V1 MUST be labeled **`exploratory / coarse (M = 19 < 20)`**, accompanied by raw inter-model disagreement, and no universal or family-conditional coverage guarantee is claimed.

---

## 2. Pre-Registered Group-Conformal Procedures (Experiment E4)

Calibrated strictly on the `M = 19` common-eligible `calibration` clusters separately for **SPURS** and **ThermoMPNN** (EnzyStab sign convention, `kcal/mol`):

1. **`cluster_max_90` (Simultaneous Cluster-Level Split Conformal, Nominal `90%`, $\alpha = 0.10$):**
   - Cluster residual $S_c^{(\max)} = \max_{i \in C_c} |y_i - \hat{y}_i|$.
   - Conformal rank $k = \lceil (M + 1)(1 - \alpha) \rceil = 18 / 19$.
   - *Coverage Target:* Finite-sample simultaneous coverage across all mutations in a new exchangeable cluster ($\ge 1 - \alpha$). Known limitation: tail cluster maxima in `calibration` (`15.88–22.75 kcal/mol`) yield very wide `~±16 kcal/mol` intervals at $M = 19$.
2. **`cluster_single_rep_90` (Cluster-Exchangeable Single-Representative Conformal, Nominal `90%`, $\alpha = 0.10$):**
   - Repeated cluster subsampling (Dunn, Wasserman, Ramdas 2022): sample 1 mutation uniformly from each calibration cluster $c \in \{1, \dots, 19\}$ over $R = 1,000$ deterministic draws (`seed = 42`), taking the mean rank-$18/19$ quantile.
   - *Coverage Target:* Marginal `~90%` coverage **per randomly selected mutation from a new exchangeable cluster** (NOT simultaneous coverage across a full protein saturation scan). Labelled `exploratory / coarse (M = 19 < 20)`.
3. **`cluster_max_80` (Simultaneous Sensitivity, Nominal `80%`, $\alpha = 0.20$):**
   - Rank $k = \lceil (M + 1)(0.80) \rceil = 16 / 19$, avoiding the extreme `18/19` tail spike.

---

## 3. Pre-Registered Multi-Signal OOD & Abstention Policy (FR-10)

Thresholds locked strictly from `train` + `calibration` summary statistics (before touching `test`):
- **Model Disagreement:** $| \Delta\Delta G_{\text{SPURS}} - \Delta\Delta G_{\text{ThermoMPNN}} |$. High-disagreement warning threshold locked at **`>= 0.80 kcal/mol`** (`train` P90 = `0.767`, `calibration` P90 = `0.794` kcal/mol). Directional disagreement flagged whenever one predictor predicts Stabilizing (`< -0.5`) and the other Destabilizing (`> +0.5`), or opposite signs outside `±0.2`.
- **Sequence Novelty (MMseqs2 vs. `train`):** Nearest sequence identity to any `train` enzyme cluster; `< 0.30` (30% MMseqs2 threshold) triggers **`ood_novel_cluster_warning`**.
- **Embedding Space Distance:** Standardized Euclidean/cosine distance from `train` `ESM-2 8M` mean-pooled enzyme embeddings (where sequence length `<= 1022` aa; sequences `> 1022` aa explicitly flagged as `embedding_ood_unavailable_over_1022aa`).
- **Structure Quality & Mapping:** Hard **`insufficient_evidence`** abstain state when `has_coordinates == False` / missing structure / `mapping_status != OK` / AF2 `local_plddt < 50.0`; warning **`low_structure_confidence`** when AF2 `local_plddt < 70.0`.
- **E4 Evaluation:** Report Spearman/Pearson correlation of `(disagreement, nearest_train_seq_id, embedding_distance)` with `|error|`; risk-coverage curves across disagreement and combined uncertainty percentiles; and empirical conformal coverage + width across overall `test`, per cluster, structure source, EC class, and exposure slice.

---

## 4. Experiment E3 — Catalytic, Ligand & Oligomer-Context Audit (FR-08, FR-09)

- Quantify annotation coverage across the `97`-protein (`2,092`-mutation) benchmark and `3` representative full-chain saturation scans (`SPURS` + `ThermoMPNN`), separating:
  1. `mcsa_curated` (M-CSA manually curated catalytic residues matched to exact UniProt accession),
  2. `mcsa_homology` (explicitly distinguished/labeled lower confidence where present; never conflated with curated sites),
  3. `uniprot_feature` (`Active site`, `Binding site`, `Metal binding`, `Site`),
  4. Structure-derived non-polymer contacts (`metal_ion`, `cofactor_or_nucleotide`, `unclassified_ligand`; strictly filtering out `water` and `crystallization_additive_or_buffer`),
  5. Biological-assembly interface context ($\Delta\text{rSASA}_{\text{interface}} = \text{rSASA}_{\text{chain}} - \text{rSASA}_{\text{assembly}} > 0.1$ or `local_contacts_8a_inter > 0`).
- Measure top-$K$ (`K = 5, 10, 20`) proximity overlap rates on full saturation scans using minimum heavy-atom Euclidean distance bands (`Direct overlap`, `< 5 Å`, `5–8 Å`, `> 8 Å`, `No mapped annotation`).
- **Interpretation Constraint (PRD §5.4):** All E3 metrics are descriptive **risk-annotation audits**. Stability is not activity; absence of annotation never implies absence of functional importance.
