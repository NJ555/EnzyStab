# EnzyStab V1 — Model Card (`MODEL_CARD.md`)

**Last Updated:** 2026-12-01  
**Status:** Phase 4 Gate E Decision Complete (Custom Stacker: **NO-GO / Dropped**; Primary Predictors Retained Side-by-Side)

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
  - **Path A Primary (`ElasticNet` full, MegaScale-unexposed):** cluster-macro MAE `2.1756` (`95% CI [0.9225, 3.9686]`), failing to beat `SPURS` (`2.1394`, $\Delta = +0.0362\text{ kcal/mol}$, `95% CI [-0.1547, +0.2587]`) and showing no credible gain over `ThermoMPNN` (`2.1925`, $\Delta = -0.0169$, `[-0.1332, +0.1194]`).
  - **Path B (`ESM-2 8M + Biotite`):** cluster-macro MAE `2.4355` (`95/117` muts, $\rho = 0.0244$) improves over Physicochemical Ridge (`-0.3421`, `95% CI [-0.7126, -0.0439]`), but trails 3D inverse-folding predictors `SPURS` and `ThermoMPNN`.
- **Operational V1 Policy:** Per PRD §8.4 and §8.7, EnzyStab V1 drops the custom stacker consensus and displays normalized **`SPURS`** and **`ThermoMPNN`** predictions side-by-side alongside explicit model disagreement (`|SPURS - ThermoMPNN|`).

---

## 3. Supervised-Training Exposure & Limitations

- **SPURS (`best.ckpt`):** Published configuration (`spurs/.hydra/config.yaml`) trains on `MegaScale` (`datamodule._target_: megascale`). In our Phase 1 enzyme dataset (`85` clusters), **`5` clusters overlap MegaScale** and **`80` clusters (`1,918` mutations) have no known supervised MegaScale overlap**.
- **ThermoMPNN (`thermoMPNN_default.pt`):** Published `config.yaml` trains on `datasets: [megascale]`. Conservatively, we also audit against `ThermoMPNN/dataset_splits/fireprot_splits.pkl` (`train + val`), yielding **`57` strict joint-zero-overlap clusters (`471` mutations)** and **`28` known-overlap clusters**.
- **Pretraining corpus caveat:** Underlying backbones (`ProteinMPNN`, `ESM-2`) were pretrained on broad PDB/UniRef corpora that cannot be exhaustively audited; `no_known_supervised_overlap` applies strictly to supervised stability-training datasets.
- **Intended use & safety:** Research triage only. Predictions do **not** predict enzyme catalytic activity, substrate specificity, or expression. **Stability is not activity.**
