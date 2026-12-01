# EnzyStab V1 — Model Card (`MODEL_CARD.md`)

**Last Updated:** 2026-12-01  
**Status:** Phase 3 Benchmark Baseline Registry (before Experiment E1 test evaluation)

---

## 1. Predictor Inventory & Provenance

| Model ID | Role | Repo / Commit | Checkpoint & SHA256 | Input Requirements | Sign Convention & Unit | License |
|---|---|---|---|---|---|---|
| **ThermoMPNN** | Structure-based stability predictor (primary baseline) | `Kuhlman-Lab/ThermoMPNN` @ `370f76ec2bd929f7425e311d8df04a0d094990f` | `models/thermoMPNN_default.pt` (`af449118ccfb4e34971d802321907ed82a8a035ae80f055bf8fc56009a4a838a`) | Monomer chain `.pdb` coordinates + residue mapping | `< 0` stabilizing, `kcal/mol` (`multiplier = +1.0`) | MIT |
| **SPURS** | Sequence + structure stability predictor (primary baseline) | `luo-group/SPURS` (`fix/py311-inference-beta`) @ `70cbb99af5cdf1f6da392389aaf93fd245610efb` | `cyclization9/SPURS` (`spurs/checkpoints/best.ckpt`: `9a1fd0e0b123dc74cc394591034288348594aa9b2f4d152ad808a24d4cd5c642`) | Monomer chain `.pdb` coordinates + standard AA sequence | `< 0` stabilizing, `kcal/mol` (`multiplier = +1.0`) | MIT |
| **Physicochemical Ridge / GBDT** | Non-foundation tabular baseline (sequence + Biotite descriptors) | In-repo (`ml/models/physicochemical_baseline.py`) | Fitted deterministically (`seed=42`) strictly on frozen `train` split | AA properties + Biotite `rSASA`/contacts/SSE | `< 0` stabilizing, `kcal/mol` | Project code |
| **ESM-2 (8M) Seq-Only** | Lightweight sequence-only foundation baseline (`esm2_t6_8M_UR50D`) | `facebookresearch/esm` (`fair-esm==2.0.0`) | `esm2_t6_8M_UR50D` frozen residue embeddings + Ridge head fitted strictly on `train` | Amino-acid sequence only (no 3D coordinates) | `< 0` stabilizing, `kcal/mol` | MIT |

---

## 2. Supervised-Training Exposure & Limitations

- **SPURS (`best.ckpt`):** Published configuration (`spurs/.hydra/config.yaml`) trains on `MegaScale` (`datamodule._target_: megascale`). In our Phase 1 enzyme dataset (`85` clusters), **`5` clusters overlap MegaScale** and **`80` clusters (`1,918` mutations) have no known supervised MegaScale overlap**.
- **ThermoMPNN (`thermoMPNN_default.pt`):** Published `config.yaml` trains on `datasets: [megascale]`. Conservatively, we also audit against `ThermoMPNN/dataset_splits/fireprot_splits.pkl` (`train + val`), yielding **`57` strict joint-zero-overlap clusters (`471` mutations)** and **`28` known-overlap clusters**.
- **Pretraining corpus caveat:** Underlying backbones (`ProteinMPNN`, `ESM-2`) were pretrained on broad PDB/UniRef corpora that cannot be exhaustively audited; `no_known_supervised_overlap` applies strictly to supervised stability-training datasets.
- **Intended use & safety:** Research triage only. Predictions do **not** predict enzyme catalytic activity, substrate specificity, or expression. **Stability is not activity.**
