# Experiment E2 & E5 Pre-Registration — Phase 4 Conditional Custom Model & Ablations (Gate E)

**Date:** 2026-12-01  
**Status:** Locked prior to Phase 4 model tuning or any untouched `test` evaluation  
**Governing Spec:** [EnzyStab_PRD_v1.1.md](../../EnzyStab_PRD_v1.1.md) (§8.1, §8.4, §8.6, §8.7, §14.3, §14.4, §16.1, §17.3)  
**Predecessor:** [E1_PREREGISTRATION.md](E1_PREREGISTRATION.md) & [PHASE3_GATE_D_REPORT.md](../PHASE3_GATE_D_REPORT.md) (`common_test`: SPURS `2.1394`, ThermoMPNN `2.1925`, `ΔMAE = -0.0530 [-0.2713, +0.1051]`)

---

## 1. Frozen Partition Guardrails (`calibration` & `test` Untouched)

- **Tuning Partition (`train`):** `53` independent 30%-identity clusters (`1,697` total mutations; **`48` clusters / `1,610` mutations** common-eligible with valid structure mappings and both `SPURS` and `ThermoMPNN` predictions; `5` clusters / `87` mutations ineligible due to low coverage or missing coordinates).
- **Held-Out Calibration (`calibration`):** `20` clusters (`269` mutations) — **strictly untouched in Phase 4** (reserved exclusively for Phase 5 cluster-aware conformal calibration and OOD tuning).
- **Held-Out Test (`test`):** `12` clusters (`126` total mutations; `10` clusters / `117` common-eligible mutations) — **strictly untouched during CV, feature selection, and hyperparameter tuning**. Candidate models are frozen before a single final `test` evaluation pass.

---

## 2. Audit of `train` Supervised-Training Exposure Regimes

Auditing `e1_predictions.parquet` strictly within `proposed_split == "train"` yields:

| `train` Subset (Common-Eligible) | `spurs_exposure` (MegaScale) | `thermompnn_exposure` (MegaScale or FireProt `train+val`) | Clusters | Unique Proteins | Mutations | Exploratory In-Train SPURS / ThermoMPNN Cluster-Macro MAE (`kcal/mol`) |
|---|---|---|---:|---:|---:|---|
| MegaScale + FireProt overlap | `known_supervised_overlap` | `known_supervised_overlap` | `5` | `6` | `149` | Excluded from stacker training |
| FireProt `train+val` only *(MegaScale-unexposed)* | `no_known_supervised_overlap` | `known_supervised_overlap` | `21` | `26` | `1,394` | `1.0240` / `1.0992` |
| **Strict zero-known-overlap `train`** | `no_known_supervised_overlap` | `no_known_supervised_overlap` | **`22`** | `25` | **`67`** | `1.6455` / `1.7239` |
| **MegaScale-unexposed `train`** *(union of rows 2 & 3)* | `no_known_supervised_overlap` | mixed *(21 FireProt, 22 none)* | **`43`** | `51` | **`1,461`** | `1.3420` / `1.4188` |
| *Total common-eligible `train`* | — | — | `48` | `57` | `1,610` | `1.2770` / `1.3357` |

**Exposure Design Rationale (PRD §8.4):**
1. Neither `cyclization9/SPURS` (`best.ckpt`) nor `thermoMPNN_default.pt` trained on `fireprot_splits.pkl` (both published configs train on `MegaScale`). However, `ThermoMPNN` distributes `fireprot_splits.pkl`, and empirical error on those `21` FireProt clusters is lower (`~1.02–1.10`) than on the `22` strict zero-overlap clusters (`~1.65–1.72`).
2. Meanwhile, **Strict zero-known-overlap `train`** contains only **`67` mutations across `22` clusters** (1–9 mutations per cluster).
3. Therefore, Path A will evaluate **both** training regimes inside `train` `GroupKFold(cluster_id)` CV before freezing a single primary Path A model:
   - **Regime A (`strict_zero_overlap`):** `22` clusters / `67` mutations.
   - **Regime B (`megascale_unexposed`):** `43` clusters / `1,461` mutations (excluding the `5` MegaScale-overlapping clusters, with explicit disclosure of the `21` FireProt clusters).

---

## 3. Pre-Registered GO / NO-GO Decision Rule (PRD §8.4, §8.7)

Evaluate the single frozen primary Path A stacker **once** on untouched `common_test` (`10` clusters, `117` mutations):

- **Primary Metric:** Cluster-macro MAE (`kcal/mol`, EnzyStab sign convention `< 0` stabilizing) with paired cluster bootstrap `95% CI` (`B = 10,000`, `seed = 42`, resampling clusters).
- **Strict Acceptance (`GO` for V1) Criteria:** Path A is retained in V1 **ONLY IF ALL** of the following hold on `common_test`:
  1. Path A cluster-macro MAE is strictly lower than **both** `SPURS` (`2.1394`) and `ThermoMPNN` (`2.1925`),
  2. Paired cluster bootstrap `95% CI` for `(PathA - SPURS)` and `(PathA - ThermoMPNN)` shows credible support (upper CI `< 0` or consistent cluster-level gains not driven by a single cluster outlier), AND
  3. No material degradation (`> 0.03`) in Spearman $\rho$ relative to the constituent baselines or degradation in stabilizing PR-AUC(`<-0.5`).
- **Otherwise (`NO-GO`):** Explicitly drop the custom consensus/stacker from V1 user predictions per PRD §8.4 & §8.7, report the negative result honestly, and retain side-by-side normalized `SPURS` and `ThermoMPNN` estimates plus model disagreement (`|SPURS - ThermoMPNN|`) without forcing a consensus score.

---

## 4. Experiment E2 & E5 Design Matrix

### Experiment E2 — Path A Regularized Exposure-Aware Stacker (`ml/models/stacker.py`)
- **Inputs:**
  - Base predictions: `pred_spurs`, `pred_thermompnn`, `pred_mean`, `pred_disagreement = |pred_spurs - pred_thermompnn|`, `pred_signed_diff = pred_spurs - pred_thermompnn`.
  - Auditable Biotite structural & confidence features: `rsasa_chain`, `rsasa_assembly`, `delta_rsasa_interface`, `local_contacts_8a_intra`, `local_contacts_8a_inter`, `secondary_structure` (one-hot), `structure_source` (PDB vs AlphaFold), `struct_confidence` (normalized quality proxy from resolution / local pLDDT), `sequence_length`, `rel_seq_pos`.
  - Compact mutation physicochemical deltas: `delta_vol`, `abs_delta_vol`, `delta_hyd`, `delta_chg`, `wt_to_pro`, `gly_to_other`.
- **Candidate Model Families (all compact/regularized):**
  - `Ridge` (`alpha` grid `{1.0, 10.0, 50.0, 100.0, 500.0}`)
  - `ElasticNet` (`alpha` grid `{0.05, 0.1, 0.5, 1.0}`, `l1_ratio` `{0.2, 0.5, 0.8}`)
  - `HuberRegressor` (`alpha` grid `{1.0, 10.0, 50.0}`, `epsilon` `{1.35, 1.75}`)
  - `HistGradientBoostingRegressor` (shallow: `max_depth` `{1, 2}`, `l2_regularization` `{5.0, 20.0, 50.0}`, `min_samples_leaf` `{10, 20}`, deterministic seeds `[42, 43, 44]`)
- **Sample Weighting Check in CV:** Compare uniform row weighting vs. cluster-balanced weighting (`weight_i = 1 / n_{cluster(i)}`, aligned with the cluster-macro MAE endpoint so large clusters with 489 mutations do not dominate small enzyme clusters).
- **CV Selection Rule:** Select the primary Path A pipeline solely by `5-fold GroupKFold(groups=cluster_id)` cluster-macro MAE inside `train` before ever inspecting `test`.

### Experiment E5 — Component & Path B Ablation Matrix
Evaluated under the exact same `common_test` (`10` clusters / `117` muts) and full `test` (`12` clusters / `126` muts where eligible) protocol:
1. `ESM-2 (8M) Seq-Only` (already verified in E1; coverage `95/117` common, `103/126` full)
2. `Physicochemical + Biotite Descriptors` (`Ridge` & `GBDT`, zero foundation predictions)
3. `Path B (Frozen ESM-2 8M + Biotite Descriptors)` — Ridge / shallow head trained on `train` (lightweight CPU check; `SaProt/Foldseek` omitted per PRD §8.3 fallback rule; `Path C` omitted per Gate B)
4. `ThermoMPNN` alone (single structure baseline)
5. `SPURS` alone (single sequence+structure baseline)
6. `SPURS + ThermoMPNN (Base-Only Stacker)` — same Path A learner without Biotite structural/physicochemical descriptors
7. `SPURS + ThermoMPNN + Biotite Structural + Physicochemical (Path A Full)` — isolates incremental value of structural/interface/physicochemical context on top of base predictors.
