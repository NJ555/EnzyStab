# Phase 3 — Leakage-Controlled Benchmarking Report (Experiment E1 / Gate D)

**Date:** 2026-12-01  
**Pre-Registration Protocol:** [docs/experiments/E1_PREREGISTRATION.md](experiments/E1_PREREGISTRATION.md)  
**Frozen Split Manifest Summary:** [docs/experiments/E1_split_manifest_summary.json](experiments/E1_split_manifest_summary.json) (local `split_manifest_v1.csv` SHA256: `1018f573185de8f1b8f428ce9f4498ed5050f490c1eb52e098d34c77956fddad`)  
**Full Aggregate Results JSON:** [docs/experiments/E1_results.json](experiments/E1_results.json)  
**Gate D Decision:** **PASS** (Ready for user review before Phase 4 Path A stacker experiment)

---

## 1. Environment, Adapter & Common-Structure Summary

- **Reference Machine:** Windows 11 (`10.0.26300-SP0`), Intel Core i5-1155G7 @ 2.50 GHz (8 logical cores), `15.65 GB` RAM, CPU-only (`torch==2.5.1+cpu`).
- **Isolated Adapters Verified:**
  - **ThermoMPNN:** `Kuhlman-Lab/ThermoMPNN` @ `370f76ec2bd929f7425e311d8df04a0d094990f` (`thermoMPNN_default.pt` SHA256 `af449118...`), `artifacts/envs/thermompnn`. Load `0.25 s`, total batch (`88` jobs) `85.28 s`, median per-protein `0.53 s` (`P95 = 1.76 s`), peak RSS **`1,867.57 MB`**, `0` failed jobs.
  - **SPURS:** `luo-group/SPURS` (`fix/py311-inference-beta`) @ `70cbb99af5cdf1f6da392389aaf93fd245610efb` (`cyclization9/SPURS` `best.ckpt` SHA256 `9a1fd0e0...`), `artifacts/envs/spurs`. Load `18.66 s`, total batch (`88` jobs) `1,048.66 s`, median per-protein `7.52 s` (`P95 = 28.65 s`), peak RSS **`5,684.38 MB`**, `0` failed jobs. Sign orientation verified on `DOCK1_MOUSE.pdb` (`W1A = +0.7214 kcal/mol`, `ddg_wt_control = 0.0`).
  - **Physicochemical Ridge & GBDT:** Fitted strictly on `train` split using AA properties + Biotite descriptors (`2.01 s`).
  - **ESM-2 (8M) Sequence-Only (`esm2_t6_8M_UR50D`):** Strictly separated sequence-only Ridge baseline fitted on `train` (`37.24 s`; skips sequences `>1022` aa, giving `103/126` full-test coverage and `95/117` common-test coverage).
- **Common Structure Coverage (`97` proteins / `2,092` mutations):**
  - `1,864` mutations resolved via experimental RCSB PDB; `228` via AlphaFold DB fallback.
  - `1,982 / 2,092` mutations (`94.7%`) passed mapping + coordinate checks (`1,610` train, `255` calibration, **`117/126` test** across **`10/12` independent test clusters**).
  - `9` test mutations were cleanly blocked (`8` from `P12497`/`P12528` due to `AMBIGUOUS_OR_LOW_COVERAGE` / missing coordinates, `1` from `P00509` `D11A` lacking coordinates).

---

## 2. Primary Pre-Registered Comparison (Common Untouched `test` Slice)

On the **shared eligible zero-known-overlap `test` slice** (`10` independent 30%-identity clusters, `117` mutations):

| Model | Coverage (`n`) | Cluster-Macro MAE `[95% Boot CI]` | Cluster Median MAE | Row MAE | RMSE | Spearman $\rho$ | Pearson $r$ | PR-AUC (`<-0.5`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **SPURS** | `117 / 117` | **`2.1394`** `[0.8788, 3.8500]` | **`0.8867`** | **`1.3662`** | `2.1064` | `0.4118` | **`0.4055`** | **`0.6642`** |
| **ThermoMPNN** | `117 / 117` | `2.1925` `[0.9569, 3.9154]` | `1.0939` | `1.3915` | **`2.1046`** | **`0.4602`** | `0.3947` | `0.5739` |
| **Physicochemical GBDT** *(train-fitted)* | `117 / 117` | `2.6195` `[1.3877, 4.3382]` | `1.7196` | `1.9201` | `2.9724` | `0.0038` | `-0.0426` | `0.1096` *(`0.0939` full)* |
| **Physicochemical Ridge** *(train-fitted)* | `117 / 117` | `2.6215` `[1.2813, 4.4975]` | `1.4955` | `1.6684` | `2.4294` | `0.1503` | `0.0169` | `0.1096` |
| **ESM-2 (8M) Seq-Only** *(train-fitted, seq-only)* | `95 / 117` | `2.6150` `[1.1224, 4.7409]` | `1.2893` | `1.9911` | `3.2184` | `0.0887` | `-0.0911` | `0.1082` *(`103` full)* |

- **Primary Paired Cluster Bootstrap Difference (`SPURS − ThermoMPNN`, `B = 10,000`):**
  - **$\Delta\text{MAE} = -0.0530\text{ kcal/mol}$ (`95% CI: [-0.2713, +0.1051]`)** — **no statistically significant difference** in cluster-macro MAE between SPURS and ThermoMPNN on unseen enzyme clusters, while ThermoMPNN is **~14× faster** per protein on CPU (`0.53 s` vs `7.52 s`) and uses **~3× less RAM** (`1,868 MB` vs `5,684 MB`).
- **Structure Foundation Predictors vs. Physicochemical GBDT:**
  - `SPURS − Phys GBDT`: **`-0.4800 kcal/mol`** (`95% CI: [-0.9814, -0.1189]`) — statistically significant improvement.
  - `ThermoMPNN − Phys GBDT`: **`-0.4270 kcal/mol`** (`95% CI: [-0.7178, -0.2159]`) — statistically significant improvement.

---

## 3. Threshold Sensitivity & Exploratory Ranking

| Model | `±0.5` Macro-F1 / MCC / BalAcc | `±1.0` Macro-F1 / MCC / BalAcc | Exploratory `P@5` / `P@10` / `P@20` *(13 positives, base rate `0.1111`)* |
|---|---|---|---|
| **SPURS** | `0.6025` / `0.3361` / `0.5973` | `0.5936` / `0.3027` / `0.5710` | `1.00` (`9.0×`) / `0.70` (`6.3×`) / `0.40` (`3.6×`) |
| **ThermoMPNN** | `0.5624` / `0.3198` / `0.5518` | `0.4438` / `0.1291` / `0.4300` | `0.80` (`7.2×`) / `0.60` (`5.4×`) / `0.35` (`3.15×`) |

*Gate 3 Disclosure:* Test stabilizing support is `13` (`< 50`); `Precision@K` and `Enrichment@K` are strictly exploratory.

---

## 4. Exposure-Stratified Analysis & Subgroup Findings

1. **Supervised-Training Exposure Contrast (Core Research Finding):**
   - On `nontest` clusters overlapping **MegaScale** (`5` clusters, `149` muts): ThermoMPNN cluster-macro MAE = **`0.6218`**, SPURS = **`0.7176`**.
   - On `nontest` clusters overlapping **MegaScale or FireProt `train+val`** (`26` clusters, `1,543` muts): ThermoMPNN cluster-macro MAE = **`1.0074`** ($\rho = 0.6497$), SPURS = **`0.9651`** ($\rho = 0.6891$).
   - On **zero-known-overlap** clusters: `test` (`10` clusters, `117` muts) jumps to **`2.1925`** / **`2.1394`**, and `nontest` zero-overlap (`41` clusters, `322` muts) shows **`1.9792`** ($\rho = 0.1999$) / **`1.9125`** ($\rho = 0.2480$).
   - **Conclusion:** Evaluating on overlapping proteins understates unseen-enzyme error by **~2× to ~3×**; exposure auditing and 30%-identity cluster splits are essential to avoid overstating generalization.
2. **Outlier & Subgroup Diagnostics (`test`):**
   - Cluster `ae372e92c280` (`P03958`, `1` mutation with extreme experimental $\Delta\Delta G = -8.64\text{ kcal/mol}$) yields MAE `~8.90 kcal/mol` for both models, inflating cluster-macro MAE (`2.14–2.19`) relative to median cluster MAE (`0.89–1.09`) and row MAE (`1.37–1.39`).
   - By structure source on `test`: AlphaFold DB (`2` clusters, `25` muts) had cluster-macro MAE `1.0472` (SPURS) / `1.0939` (ThermoMPNN); Experimental PDB (`8` clusters, `92` muts) had `2.4125` / `2.4671` (driven by `P03958` and `P00509` `MAE ~3.3–3.5`).
   - **EC 3 skew disclosure:** Clean dataset has `66.2%` EC 3 records; `test` EC counts are EC 4 (`67` muts, `3` clusters, SPURS $\rho = 0.7771$), EC 2 (`41` muts, `3` clusters, $\rho \approx 0$), EC 1 (`4` muts), EC 5 (`3` muts), EC 3 (`2` muts).

---

## 5. Automated Tests & Gate D Decision

- Added [tests/test_phase3_benchmark.py](../tests/test_phase3_benchmark.py) covering cluster-macro MAE weighting, paired cluster bootstrap, untouched test-set leakage guard, frozen split disjointness/exposure labels, SPURS sign/WT-zero verification, and `E1_results.json` schema checks.
- **Gate D: PASS.** Pre-registration, frozen split manifest, isolated SPURS & ThermoMPNN adapters, common-structure evaluation, exposure-stratified reporting, and statistical bootstrap CIs are complete. Ready for **Phase 4 (Conditional Path A Exposure-Aware Stacker Experiment)** upon user review.
