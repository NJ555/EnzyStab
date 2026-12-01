# EnzyStab V1 — Model Card (`MODEL_CARD.md`)

**Last Updated:** 2026-12-01  
**Status:** Phase 5 Calibration, OOD & Catalytic Audit Complete (Gate F — Primary Predictors + Cluster Conformal Intervals Verified)

---

## 1. Predictor Inventory & Provenance

| Model ID | Role | Repo / Commit | Checkpoint & SHA256 | Input Requirements | Sign Convention & Unit | License | Status in V1 |
|---|---|---|---|---|---|---|---|
| **ThermoMPNN** | Structure-based stability predictor (primary baseline) | `Kuhlman-Lab/ThermoMPNN` @ `370f76ec2bd929f7425e311d8df04a0d094990f` | `models/thermoMPNN_default.pt` (`af449118ccfb4e34971d802321907ed82a8a035ae80f055bf8fc56009a4a838a`) | Monomer chain `.pdb` coordinates + residue mapping | `< 0` stabilizing, `kcal/mol` (`multiplier = +1.0`) | MIT | **Retained (Active Primary)** |
| **SPURS** | Sequence + structure stability predictor (primary baseline) | `luo-group/SPURS` (`fix/py311-inference-beta`) @ `70cbb99af5cdf1f6da392389aaf93fd245610efb` | `cyclization9/SPURS` (`spurs/checkpoints/best.ckpt`: `9a1fd0e0b123dc74cc394591034288348594aa9b2f4d152ad808a24d4cd5c642`) | Monomer chain `.pdb` coordinates + standard AA sequence | `< 0` stabilizing, `kcal/mol` (`multiplier = +1.0`) | MIT | **Retained (Active Primary)** |
| **Physicochemical Ridge / GBDT** | Non-foundation tabular baseline (sequence + Biotite descriptors) | In-repo (`ml/models/physicochemical_baseline.py`) | Fitted deterministically (`seed=42`) strictly on frozen `train` split | AA properties + Biotite `rSASA`/contacts/SSE | `< 0` stabilizing, `kcal/mol` | Project code | **Benchmark Reference Only** |
| **ESM-2 (8M) Seq-Only** | Lightweight sequence-only foundation baseline (`esm2_t6_8M_UR50D`) | `facebookresearch/esm` (`fair-esm==2.0.0`) | `esm2_t6_8M_UR50D` frozen residue embeddings + Ridge head (`alpha=500.0`) fitted on `train` | Amino-acid sequence (`<= 1022` aa, no 3D coordinates) | `< 0` stabilizing, `kcal/mol` | MIT | **Benchmark / Sequence Fallback Reference** |
| **Path A Stacker** *(ElasticNet full)* | Experimental exposure-aware meta-regressor (`E2`) | In-repo (`ml/models/stacker.py`) | CV-tuned on `megascale_unexposed` `train` (`43` clusters / `1,461` muts; `enet_a0.2_l10.8_uniform`) | `SPURS` + `ThermoMPNN` + disagreement + Biotite + phys | `< 0` stabilizing, `kcal/mol` | Project code | **NO-GO / Dropped from V1** |
| **Path B Head** *(ESM-2 8M + Biotite)* | Experimental frozen PLM + local structure ablation (`E5`) | In-repo (`ml/models/esm2_seq_baseline.py`) | CV-tuned on `train` (`47` clusters / `1,685` muts; Ridge `alpha=5000.0`) | Sequence (`<= 1022` aa) + Biotite structural descriptors | `< 0` stabilizing, `kcal/mol` | Project code | **NO-GO / Ablation Only** |

---

## 2. Gate E Model-Selection Verdict (PRD §8.4, §8.7)

- Evaluated once on untouched zero-known-overlap `common_test` (`10` clusters, `117` mutations):
  - **Path A Primary (`ElasticNet` full, MegaScale-unexposed):** cluster-macro MAE `2.1756` (`95% CI [0.9225, 3.9686]`), failing to beat `SPURS` (`2.1394`, $\Delta = +0.0362\text{ kcal/mol}$, `95% CI [-0.1547, +0.2587]`).
- **Operational V1 Policy:** EnzyStab V1 drops custom consensus stacking and serves normalized **`SPURS`** and **`ThermoMPNN`** side-by-side alongside explicit inter-model disagreement (`|SPURS - ThermoMPNN|`).

---

## 3. Uncertainty Calibration & OOD Guarantees (Phase 5 / Experiment E4)

- **Calibration Set:** `20` total / **`19` common-eligible** 30%-identity enzyme clusters (`255` mutations, `100%` joint zero supervised-training overlap).
- **Mandatory `M = 19 < 20` Disclosure (PRD §8.8):** Because eligible calibration clusters `M = 19 < 20`, all prediction intervals are labeled **`exploratory / coarse`**. No universal conditional coverage guarantee is claimed across enzyme families or EC classes.
- **Measured Performance on Untouched `common_test` (`10` clusters / `117` muts):**
  - `cluster_single_rep_90` *(marginal per-mutation coverage on a new exchangeable cluster)*: half-width **`±5.3131 kcal/mol`** (`SPURS`) / **`±5.3643 kcal/mol`** (`ThermoMPNN`) -> **`95.73%` (`112/117`) empirical mutation coverage**, `83.24%` cluster-macro coverage, `7/10` clusters fully covered.
  - `cluster_max_90` *(simultaneous cluster-wise coverage)*: half-width `±15.8758` / `±16.7439 kcal/mol` -> `100%` (`10/10` clusters), wide due to tail calibration outliers (`15.88–22.75 kcal/mol`).
- **OOD & Disagreement Signals:** `nearest_train_seq_id` ($\rho = -0.4330$ vs SPURS error on `test`) and `esm2_cosine_dist` ($\rho = +0.3750$) track generalization risk better than shared-backbone disagreement alone ($\rho \approx 0$ on `test`). High-uncertainty, missing-coordinate, or high-disagreement (`>= 0.80 kcal/mol`) predictions trigger **`insufficient_evidence`**.

---

## 4. Supervised-Training Exposure & Safety Limitations

- **SPURS (`best.ckpt`):** Trains on `MegaScale`; `5` / `85` benchmark clusters overlap `MegaScale`.
- **ThermoMPNN (`thermoMPNN_default.pt`):** Trains on `MegaScale`; conservatively audited against `fireprot_splits.pkl` (`train + val`), leaving `57` strict joint-zero-overlap clusters (`471` mutations).
- **Pretraining corpus caveat:** `ProteinMPNN` and `ESM-2` pretraining corpora cannot be exhaustively audited.
- **Intended use & safety:** Research triage only. Predictions and E3 catalytic/ligand/interface proximity bands do **not** predict enzyme catalytic activity, substrate specificity, or expression, and absence of annotation never implies absence of function. **Stability is not activity.**
