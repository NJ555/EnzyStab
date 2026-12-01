# Phase 5 — Uncertainty Calibration, OOD Detection & Catalytic-Context Audit Report (Experiments E3 & E4 / Gate F)

**Date:** 2026-12-01  
**Pre-Registration Protocol:** [docs/experiments/E3_E4_PREREGISTRATION.md](experiments/E3_E4_PREREGISTRATION.md)  
**Full Experiment Results JSON:** [docs/experiments/E3_E4_results.json](experiments/E3_E4_results.json)  
**Modules Delivered:** [uncertainty.py](../ml/calibration/uncertainty.py), [catalytic_audit.py](../ml/evaluation/catalytic_audit.py), [prioritization.py](../ml/evaluation/prioritization.py), [run_phase5_analysis.py](../scripts/run_phase5_analysis.py)  
**3 Enzyme Case Studies:** [P00720 (EC 3)](case_studies/P00720_T4_Lysozyme_EC3.md) | [P9WGE7 (EC 1)](case_studies/P9WGE7_Iron_SOD_EC1.md) | [P00918 (EC 4)](case_studies/P00918_Carbonic_Anhydrase_II_EC4.md)  
**Gate F Status:** **PASS** (Ready for user review before Phase 6 Full-Stack Integration & Demo Pack)

---

## 1. Experiment E4 — Cluster-Aware Conformal Calibration & OOD Evaluation

### 1.1 Calibration Population & Mandatory PRD §8.8 Disclosure
- Reserved `calibration` partition (`20` 30%-identity clusters, `269` mutations; `100%` `joint_zero_overlap == True`).
- Common-eligible (`SPURS` & `ThermoMPNN` both valid): **`M = 19` independent clusters (`255` mutations)** (`14` rows across `3` clusters dropped cleanly for `AMBIGUOUS_OR_LOW_COVERAGE` or structure residue WT mismatch).
- **Disclosure:** Because `M = 19 < 20` eligible clusters, all conformal prediction intervals in V1 are explicitly labeled **`exploratory / coarse (M = 19 < 20)`** per PRD §8.8, and no universal or EC-family-conditional coverage guarantee is claimed.

### 1.2 Measured Conformal Coverage on Untouched `common_test` (`10` Clusters / `117` Muts)

| Predictor & Method | Coverage Target | Calib `M` | Half-Width (`kcal/mol`) | Empirical Mutation Cov (`n=117`) | Cluster-Macro Cov (`n=10`) | Simultaneous Cluster Cov (`clusters / 10`) |
|---|---|---:|---:|---:|---:|---:|
| `SPURS` `cluster_single_rep_90` | Marginal `90%` per new mutation | `19` | **`±5.3131`** | **`0.9573` (`112/117`)** | `0.8324` | `0.70` (`7/10`) |
| `ThermoMPNN` `cluster_single_rep_90` | Marginal `90%` per new mutation | `19` | **`±5.3643`** | **`0.9573` (`112/117`)** | `0.8324` | `0.70` (`7/10`) |
| `SPURS` `cluster_max_80` | Simultaneous `80%` per cluster | `19` | `±5.5458` | `0.9573` | `0.8324` | `0.70` (`7/10`) |
| `ThermoMPNN` `cluster_max_80` | Simultaneous `80%` per cluster | `19` | `±5.4417` | `0.9573` | `0.8324` | `0.70` (`7/10`) |
| `SPURS` `cluster_max_90` | Simultaneous `90%` per cluster | `19` | `±15.8758` | `1.0000` (`117/117`) | `1.0000` | `1.00` (`10/10`) |
| `ThermoMPNN` `cluster_max_90` | Simultaneous `90%` per cluster | `19` | `±16.7439` | `1.0000` (`117/117`) | `1.0000` | `1.00` (`10/10`) |

- **Subgroup Coverage (`cluster_single_rep_90`):**
  - `alphafold_db` (`2` clusters / `25` muts): **`100.0%`** for both predictors.
  - `experimental_pdb` (`8` clusters / `92` muts): **`94.57%`** mutation coverage (`79.04%` cluster-macro, `5/8` simultaneous).
  - By EC (`SPURS`): `EC 1` (`1` cl / `4` muts) `100%`; `EC 2` (`3` cl / `41` muts) `90.24%` (`77.45%` macro); `EC 3` (`2` cl / `2` muts including the `-8.64 kcal/mol` `P03958` outlier) **`50.0%` (`1/2`)** — demonstrating empirically why conditional coverage is not uniform across enzyme classes.
- **Methodological Trade-Off:** `cluster_max_90` satisfies formal finite-sample simultaneous guarantees (`10/10` test clusters), but extreme calibration tail outliers (`15.88–22.75 kcal/mol`) inflate its width to `~32–33 kcal/mol`; `cluster_single_rep_90` (`~±5.31 / ±5.36 kcal/mol`) yields actionable per-mutation intervals achieving `95.73%` untouched empirical coverage.

### 1.3 OOD Correlation & Risk-Coverage / Abstention Analysis

| Uncertainty / OOD Signal vs. Absolute Error | `common_test` (`n=117`, `95` ESM-2) | `calibration` Reference (`n=255`) |
|---|---|---|
| `nearest_train_seq_id` vs `err_spurs` | **$\rho = -0.4330$, $r = -0.4074$** | $\rho = -0.0929$, $r = -0.0412$ |
| `nearest_train_seq_id` vs `err_thermompnn` | **$\rho = -0.3152$, $r = -0.3401$** | $\rho = -0.0869$, $r = -0.0398$ |
| `esm2_cosine_dist` vs `err_spurs` | **$\rho = +0.3750$, $r = +0.4392$** | $\rho = +0.1552$, $r = +0.4107$ |
| `esm2_cosine_dist` vs `err_thermompnn` | **$\rho = +0.2911$, $r = +0.3766$** | $\rho = +0.1427$, $r = +0.3960$ |
| `abs_disagreement` vs `err_spurs` / `err_th` | $\rho = -0.0082$ / $+0.0332$ | $\rho = +0.1479$ / $+0.2242$ |

- **Abstention & Risk-Coverage Curve (Honest Finding):**
  - On full `test` (`126` mutations): **`15`** were abstained as **`insufficient_evidence`** (`9` missing/unmapped coordinates + `6` with high inter-model disagreement `>= 0.80 kcal/mol`), **`57`** received **`caution`** (novel cluster `< 30%` seq identity / moderate flags), and **`54`** were `sufficient` (note: all unseen zero-overlap `test` clusters had `nearest_train_seq_id < 0.30` or MMseqs2 hit structure differences; `54` had `>= 0.30` partial fragment/domain homology < cluster threshold).
  - Filtering solely by `abs_disagreement < 0.80` (`94.87%` common-test coverage, `111/117`) leaves `SPURS` / `ThermoMPNN` cluster-macro MAE at `2.2989` / `2.2569` (vs `2.1394` / `2.1925` full), because both predictors share a ProteinMPNN structural backbone and often *both* underpredict shared extreme outliers (e.g., `P03958`). Sequence/embedding OOD signals correlate significantly better with error (`|rho| ~ 0.32–0.43`).

---

## 2. Experiment E3 — Catalytic, Ligand & Oligomer-Context Audit

### 2.1 Full Benchmark Annotation Coverage (`97` Proteins / `2,092` Mutations)
- **Functional Sequence/Mechanism Annotations (`89 / 97` proteins = `91.8%`):**
  - `M-CSA` manually curated catalytic sites: **`26`** proteins.
  - `UniProtKB` curated/experimental features (`ECO:0000269/303/305/312` + unmarked manual): **`70`** proteins.
  - `UniProtKB` homology / motif-rule features (`ECO:0000250/255/256`): **`38`** proteins (explicitly labeled lower-confidence tier).
- **Non-Polymer HETATM Filtering & Biological Assembly Context:**
  - Biological `metal_ion` or `cofactor_or_nucleotide` entities found in **`21 / 97`** proteins (`24` muts `< 5 Å`, `43` muts `5–8 Å`); unclassified ligands in **`36 / 97`** proteins.
  - **`21,992` solvent water and crystallization buffer/additive entities** (`HOH`, `SO4`, `GOL`, `PEG`, etc.) were explicitly filtered out rather than mislabeled as ligands.
  - **`34`** benchmark mutations triggered **`possible_oligomer_interface_flag`** ($\Delta\text{rSASA}_{\text{interface}} > 0.1$); `45` had inter-chain `8 Å` contacts.
- **Distance Bands (`2,092` mutations):** `127` `Direct overlap`, `511` `< 5 Å`, `333` `5–8 Å`, `942` `> 8 Å`, `179` `No mapped annotation`.

### 2.2 Live Full-Chain Saturation Scan Audit (`3` Case Studies, `11,780` Total Mutants)

| Enzyme (`UniProt` / EC / Structure) | Scanned Mutants | Abstained (`>=0.80`) | `both_stabilizing` | Top-5 `SPURS` / `Thermo` `< 5 Å` Rate | Top-20 `SPURS` / `Thermo` Within `8 Å` or Interface | Non-Dominated Pareto Frontier Count | Key Architectural Takeaway |
|---|---:|---:|---:|---|---|---|---|
| **`P00720`** (`EC 3`, `2LZM`, M-CSA `2`, UniProt `6`) | `3,078` | `280` | `1` | `20%` / `20%` | `45%` / `25%` | `20` | Classic **`C54T`** leads all 3 views cleanly (`17.42 Å` M-CSA). |
| **`P9WGE7`** (`EC 1`, `1IDS` 4-chain tetramer + `4` `FE`) | `3,762` | `562` | `55` | `40%` / `40%` *(80–100% `<=8 Å`)* | **`75%` / `100%`** | `21` | `E63C` (`> 8 Å` seq) flagged by **assembly `ΔrSASA=0.3527`**; **`D101A`** (`20.0 Å` clearance) highlighted by Pareto view. |
| **`P00918`** (`EC 4`, `test` `AF-P00918-F1`, M-CSA `6`, UniProt `10`) | `4,940` | `696` | `23` | `20%` / **`100%`** | `65%` / `60%` | `16` | Stability-first #1 (`N67W`) hits **Direct Overlap (`0.0 Å`)**; Pareto finds **`V222L`** (`7.29 Å`) & **`K39I`** (`18.02 Å`) with OOD `caution`. |

> **Mandatory Disclaimer (PRD §5.4):** All E3 risk flags are descriptive triage annotations (*"Stability is not activity"*). Missing annotation never proves absence of function, and low functional proximity never proves activity preservation.

---

## 3. Automated Tests & Gate F Decision

- Added [tests/test_phase5_uncertainty_and_context.py](../tests/test_phase5_uncertainty_and_context.py) verifying cluster-exchangeability protection against bloated DMS clusters, `train`/`test` conformal leakage rejection, `M < 20` coarse flagging, OOD / `insufficient_evidence` triggers, UniProt ECO tier separation, Pareto frontier non-domination, PRD §9.3 prohibited-phrase enforcement, and `E3_E4_results.json` schema consistency.
- **Gate F: PASS.** Ready for user review before **Phase 6 (Product Integration, Worker Queue, Mol* Visualization & Offline Demo Pack)**.
