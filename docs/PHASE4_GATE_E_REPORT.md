# Phase 4 — Conditional Custom Model & Ablation Report (Experiments E2 & E5 / Gate E)

**Date:** 2026-12-01  
**Pre-Registration Protocol:** [docs/experiments/E2_E5_PREREGISTRATION.md](experiments/E2_E5_PREREGISTRATION.md)  
**Train CV Selection Table:** [docs/experiments/E2_train_cv_selection.json](experiments/E2_train_cv_selection.json)  
**Frozen Config & Results JSON:** [ml/configs/e2_e5_config.json](../ml/configs/e2_e5_config.json) | [docs/experiments/E2_E5_results.json](experiments/E2_E5_results.json)  
**Calibration Partition Status:** `untouched_reserved_for_phase5` (`20` clusters / `269` mutations never inspected or fitted)  
**Gate E Decision:** **NO-GO on Custom Stacker for V1** (Scientific Gate E **COMPLETE** — retain side-by-side `SPURS` + `ThermoMPNN` + explicit model disagreement per PRD §8.4 & §8.7)

---

## 1. Exposure Audit Inside `train` Partition (Before Model Selection)

Auditing the `53`-cluster `train` split (`1,697` total mutations; `48` clusters / `1,610` common-eligible mutations with valid structures and both `SPURS` and `ThermoMPNN` predictions):

| `train` Regime (Common-Eligible) | Clusters | Unique Proteins | Mutations | Exploratory In-Train SPURS / ThermoMPNN Cluster-Macro MAE | Notes |
|---|---:|---:|---:|---|---|
| MegaScale + FireProt overlap *(excluded)* | `5` | `6` | `149` | `—` | Excluded from all meta-regressor training |
| **Strict zero-known-overlap `train`** (`joint_zero_overlap`) | **`22`** | `25` | **`67`** | `1.6455` / `1.7239` | 1–9 mutations per cluster; insufficient sample count for complex stackers |
| **MegaScale-unexposed `train`** (`spurs_exposure = no_known_supervised_overlap`) | **`43`** | `51` | **`1,461`** | `1.3420` / `1.4188` | Includes `21` FireProt `train+val` clusters (`1,394` muts; neither `SPURS best.ckpt` nor `thermoMPNN_default.pt` trained on FireProt) |

---

## 2. `5-Fold GroupKFold(cluster_id)` CV Inside `train` (Pre-Freeze Model Selection)

Evaluating compact regularized families (`Ridge`, `ElasticNet`, `HuberRegressor`, shallow `HistGradientBoostingRegressor` averaged over seeds `[42, 43, 44]`) with `uniform` vs `cluster_balanced` weighting strictly inside `train`:

| Regime & Feature Set | In-Slice `SPURS` / `ThermoMPNN` MAE | Top CV Candidate | CV Cluster-Macro MAE | CV Row MAE | CV Spearman $\rho$ |
|---|---:|---|---:|---:|---:|
| `strict_zero_overlap` (`full`, 22 cl / 67 muts) | `1.6455` / `1.7239` | `gbdt_d1_l210_leaf10_uniform` | `1.7337` | `1.5179` | `0.2980` |
| `strict_zero_overlap` (`base_only`, 22 cl / 67 muts) | `1.6455` / `1.7239` | `ridge_a50_cluster_balanced` | `1.6960` | `1.4142` | `0.4161` |
| `megascale_unexposed` (**Primary Path A `full`**, 43 cl / 1,461 muts) | `1.3420` / `1.4188` | **`enet_a0.2_l10.8_uniform`** | **`1.3689`** | `0.8814` | `0.6867` |
| `megascale_unexposed` (`base_only`, 43 cl / 1,461 muts) | `1.3420` / `1.4188` | **`huber_a50_e1.75_uniform`** | **`1.3370`** | `0.8641` | `0.6824` |
| Path B (`ESM-2 8M + Biotite`, 47 cl / 1,685 muts) | `—` | `Ridge(alpha=5000.0, uniform)` | `1.5822` | `—` | `—` |

**Pre-Freeze Structural Insight (`enet_a0.2_l10.8_uniform`):** L1 regularization shrunk 16 of 20 standardized features to **exact `0.0`**, retaining only:
- `pred_spurs`: `+0.45372`, `pred_mean`: `+0.40821`, `rsasa_chain`: **`-0.08709`** *(buried sites have larger destabilizing magnitudes)*, `pred_thermompnn`: `+0.06930`, `intercept`: `+1.29754`.

---

## 3. Experiment E2 & E5 Results on Untouched `common_test` (`10` Clusters / `117` Muts)

| Component / Model | Coverage (`n` / `117`) | Cluster-Macro MAE `[95% Boot CI]` | Cluster Median MAE | Row MAE | RMSE | Spearman $\rho$ | PR-AUC (`<-0.5`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `ESM-2 (8M) Seq-Only` *(train Ridge)* | `95` (`9` cl) | `2.6150` `[1.1224, 4.7409]` | `1.2767` | `1.6993` | `2.5551` | `0.0887` | `0.1235` |
| `Physicochemical + Biotite Ridge` | `117` (`10` cl) | `2.6215` `[1.2813, 4.4975]` | `1.4955` | `1.6684` | `2.4294` | `0.1503` | `0.1096` |
| `Physicochemical + Biotite GBDT` | `117` (`10` cl) | `2.6195` `[1.3877, 4.3382]` | `1.7196` | `1.7199` | `2.9724` | `0.0252` | `0.0920` |
| **`Path B: ESM-2 8M + Biotite`** *(train Ridge)* | `95` (`9` cl) | `2.4355` `[0.9673, 4.6210]` | `1.3675` | `1.6575` | `2.3982` | `0.0244` | `0.0923` |
| **`ThermoMPNN`** *(single 3D predictor)* | `117` (`10` cl) | `2.1925` `[0.9569, 3.9154]` | `1.0939` | `1.3915` | **`2.1046`** | **`0.4602`** | `0.5739` |
| **`SPURS`** *(single seq+3D predictor)* | `117` (`10` cl) | **`2.1394`** `[0.8788, 3.8500]` | **`0.8867`** | `1.3662` | `2.1064` | `0.4118` | **`0.6642`** |
| `E5: Base-Only Stacker` *(Huber, MegaScale-unexp)* | `117` (`10` cl) | `2.1778` `[0.9196, 3.9375]` | `1.0442` | **`1.3244`** | `2.1267` | `0.4272` | `0.6578` |
| **`E2: Path A Primary`** *(ElasticNet full, MegaScale-unexp)* | `117` (`10` cl) | **`2.1756`** `[0.9225, 3.9686]` | `1.0188` | `1.3357` | `2.1623` | `0.4349` | `0.6400` |
| *Sensitivity:* `Strict Zero-Overlap Full` *(GBDT)* | `117` (`10` cl) | `2.2007` `[0.9406, 4.0274]` | `1.0851` | `1.7723` | `2.9677` | `-0.0763` | `0.1565` |
| *Sensitivity:* `Strict Zero-Overlap Base` *(Ridge)* | `117` (`10` cl) | `2.1004` `[0.8776, 3.8293]` | `0.9311` | `1.4326` | `2.2007` | `0.4178` | `0.5857` |

*(Full `test` partition: `12` clusters / `126` muts; `ESM-2 8M` and `Path B` cover `103/126` across `10` clusters due to the `1022` aa length limit, yielding `2.9094` vs `2.6738` cluster-macro MAE.)*

### Paired Cluster Bootstrap Differences (`B = 10,000`, `seed = 42`)

| Comparison (`A - B`) | Slice (`clusters / muts`) | $\Delta$ Cluster-Macro MAE (`kcal/mol`) | `95% Bootstrap CI` | Interpretation |
|---|---|---:|---|---|
| **`Path A Primary - SPURS`** | `10 / 117` | **`+0.0362`** | **`[-0.1547, +0.2587]`** | **Fails acceptance:** worse point MAE than SPURS; CI crosses zero |
| **`Path A Primary - ThermoMPNN`** | `10 / 117` | **`-0.0169`** | **`[-0.1332, +0.1194]`** | No credible gain over ThermoMPNN |
| `Path A Primary - Base-Only Stacker` *(Biotite + Phys ablation)* | `10 / 117` | `-0.0022` | `[-0.0797, +0.0747]` | Adding Biotite + physicochemical descriptors gives zero net gain |
| `Base-Only Stacker - SPURS` | `10 / 117` | `+0.0384` | `[-0.1048, +0.2149]` | No gain over SPURS |
| `Strict Zero-Overlap Base - SPURS` | `10 / 117` | `-0.0390` | `[-0.1545, +0.0658]` | Inconclusive; worse row MAE (`1.4326`) & PR-AUC (`0.5857`) |
| `Path B (ESM-2 + Biotite) - Phys Ridge` | `9 / 95` | **`-0.3421`** | **`[-0.7126, -0.0439]`** | Statistically significant gain over non-PLM Ridge |
| `Path B (ESM-2 + Biotite) - ESM-2 Seq-Only` | `9 / 95` | `-0.1795` | `[-0.5110, +0.1638]` | Directional MAE help from Biotite context, but $\rho = 0.0244$ |

### Per-Cluster & Outlier Sensitivity Diagnostics (`P03958`)
- Excluding outlier cluster `ae372e92c280` (`P03958`, `1` mutation with $\Delta\Delta G = -8.64\text{ kcal/mol}$) leaves **`9` clusters / `116` mutations**:
  - `SPURS` MAE = `1.3888` `[0.7167, 2.2479]`, `ThermoMPNN` MAE = `1.4451` `[0.7958, 2.2093]`, `Path A Primary` MAE = `1.3846` `[0.7536, 2.1030]` (`-0.0042` difference — parity with `SPURS`), `Base-Only Stacker` = `1.4119`.
  - On `P03958`, Path A's positive training intercept (`+1.2975`) increased error (`9.2951` vs `SPURS` `8.8951` and `ThermoMPNN` `8.9187`).
- Excluding `SaProt / Foldseek` per the PRD §8.3 fallback rule is validated by E5: adding Biotite descriptors to frozen `ESM-2 8M` (`Path B`) still lags `SPURS` and `ThermoMPNN` by `~0.24–0.30 kcal/mol` on MAE with `rho = 0.0244`, whereas `SPURS` + `ThermoMPNN` already capture deep 3D inverse-folding geometry without Foldseek installation risk.

---

## 4. Gate E Decision & Implications for Phase 5

1. **Verdict: `NO-GO` for shipping the Phase 4 custom stacker in V1 (PRD §8.4, §8.7).**
   - Path A Primary (`2.1756`) failed both acceptance gates (`beats_both_point_mae = false`, `credible_bootstrap_ci_vs_both = false`).
   - Preserving negative findings per PRD §14.4 (`"Preserve negative or inconclusive findings"`) avoids shipping an unvalidated consensus score.
2. **V1 Inference Policy Going Forward:**
   - Serve normalized **`SPURS`** and **`ThermoMPNN`** side-by-side rather than averaging or overriding them with a learned stacker.
   - Surface explicit **inter-model disagreement** (`|SPURS - ThermoMPNN|`) alongside **Phase 5 cluster-aware conformal prediction intervals, OOD distance signals, and catalytic/ligand/interface risk flags**.
3. **Automated Tests:** Added [tests/test_phase4_stacker_and_ablations.py](../tests/test_phase4_stacker_and_ablations.py) covering split-leakage guards (`calibration` / `test`), exposure filtering, cluster-balanced sample weights, `GroupKFold` fold disjointness, deterministic single/multi-seed inference, and Gate E schema consistency.
