# Phase 1 — Dataset Audit & Feasibility Report (Gate B)

**Date:** 2026-12-01  
**Source of Truth:** [EnzyStab_PRD_v1.1.md](../EnzyStab_PRD_v1.1.md) (§6.5)  
**Data Card:** [DATA_CARD.md](../DATA_CARD.md)  
**Machine-Readable Audit:** `artifacts/processed/phase1_audit_report.json` (gitignored)

---

## 1. Environment & Licensing Pre-Checks Completed

1. **WSL2 + MMseqs2 ([PHASE1_WSL2_MMSEQS2_SETUP.md](PHASE1_WSL2_MMSEQS2_SETUP.md)):**
   - Installed Ubuntu `26.04.1 LTS` in WSL2 (`C:` 148.95 GB free; Windows Python envs untouched; Docker not installed).
   - Installed `mmseqs2` `18-8cc5c+ds-1` and verified `--min-seq-id 0.3 -c 0.8 --cov-mode 0` clustering.
2. **6-Dimension Dataset License Audit ([THIRD_PARTY_LICENSES.md](../THIRD_PARTY_LICENSES.md)):**
   - Documented website/service terms, download terms, academic research use, local derived features, redistribution rules, attribution, and unresolved ambiguities separately for FireProtDB 2.0, ThermoMutDB 2.0, EMBL-EBI umbrella vs UniProt/M-CSA/AlphaFold DB, wwPDB, MegaScale, and Domainome.
   - All raw downloads (`387.8 MB` FireProtDB dump, `17.0 MB` + `8.47 MB` ThermoMutDB JSON) and derived tables remain strictly in gitignored `artifacts/`.

---

## 2. Quantitative Dataset Summary

### 2.1 Raw vs. Filtered Record Counts

- **FireProtDB 2.0:** `5,465,664` experiments, `12,915,271` measurements -> **`6,974`** active non-proxy single-point `DDG` measurements (`6,974` matched WT sequence; `4,870` single-point `DTM` stored separately). Excluded `8,142,376` Domainome DDG/STD, `1,183,342` Domainome Fitness/STD, `604,920` MegaScale DDG (+ proteolysis proxies), and `1,314` multi-mutants/indels.
- **ThermoMutDB 2.0:** `15,098` raw rows -> **`8,686`** verified legacy single-point `ddg` rows (`5,397` single `dtm` stored separately). Excluded **`112`** legacy rows with `EFFECT_SIGN_CONFLICT` (`effect` contradicted `ddg` sign) and **`978`** single-`ddg` rows from the 2026 addition (`effect=None`, mixed/unverified sign polarity).
- **Harmonization & Enzyme Filtering (Traceable EC 1–7 only):**
  - Dropped `7,881` non-enzyme rows (`3,602` FireProtDB + `4,279` ThermoMutDB) without EC numbers.
  - Dropped `141` ThermoMutDB rows missing UniProt sequences and `2,464` ThermoMutDB rows with PDB-offset/WT mismatch against canonical UniProt (never silently shifted).
  - Retained **`5,174`** harmonized enzyme observations -> collapsed **`1,285`** exact/cross-DB duplicates -> summarized **`521`** consistent replicate groups by median -> excluded **`261`** **`CONFLICTED`** mutations (spread `> 1.0 kcal/mol` or opposing stabilizing/destabilizing signs).
- **Final Clean Eligible Enzyme $\Delta\Delta G$ Dataset:**
  - **`2,092`** unique clean enzyme single-point mutations
  - **`97`** unique enzyme sequences (`99` UniProt accessions)
  - **`85`** independent sequence clusters at **30% identity / 80% coverage** (`83` at `c=0.5`, `89` at `50%` identity)
  - Class balance: `1,243` Destabilizing (`59.4%`), `672` Neutral (`32.1%`), `177` Stabilizing (`8.5%`)

### 2.2 EC 1–EC 7 Distribution (Clean Dataset)

- `EC 1`: `153` mutations (`13` seqs, `12` clusters)
- `EC 2`: `215` mutations (`32` seqs, `27` clusters)
- **`EC 3`: `1,385` mutations (`34` seqs, `29` clusters) — `66.2%` of dataset (>60% skew warning triggered)**
- `EC 4`: `207` mutations (`12` seqs, `11` clusters)
- `EC 5`: `128` mutations (`5` seqs, `5` clusters)
- `EC 6`: `12` mutations (`3` seqs, `3` clusters)
- `EC 7`: `1` mutation (`1` seq, `1` cluster)

---

## 3. Baseline Supervised-Training Exposure Audit

Evaluated via WSL2 `mmseqs easy-search` (`--min-seq-id 0.3 -c 0.5 --cov-mode 1`) against:
1. **MegaScale** (`740,205` sequences from FireProtDB MegaScale — the published training corpus for both **SPURS** `spurs/checkpoints/best.ckpt` and **ThermoMPNN** `thermoMPNN_default.pt`).
2. **ThermoMPNN `fireprot_splits.pkl` (`train` + `val` PDBs)** — included conservatively as an extra audit layer for FireProt-derived overlap.

| Exposure Slice | Overlapping Clusters | Zero-Overlap Clusters | Zero-Overlap Mutations |
|---|---:|---:|---:|
| **SPURS (`MegaScale`)** | `5` | **`80`** | **`1,918`** (`158` stabilizing) |
| **ThermoMPNN (`MegaScale` + `fireprot_splits train/val`)** | `28` | **`57`** | **`471`** (`55` stabilizing) |
| **Joint Zero-Known-Overlap (strict union)** | `28` | **`57`** | **`471`** (`55` stabilizing) |

*Note:* The `23` enzyme clusters overlapping `fireprot_splits.pkl` (`train+val`) but NOT `MegaScale` account for `1,447` mutations (including `P00644` 515 muts, `P00720` 259 muts, `P00698` 179 muts, `P00648` 166 muts). Because `thermoMPNN_default.pt` (`config.yaml`) trained only on `MegaScale`, Phase 3 benchmarks will report **both** the MegaScale-unexposed slice (`80` clusters) and the stricter joint zero-overlap slice (`57` clusters / `12` untouched test clusters).

---

## 4. PRD Section 6.5 Provisional Feasibility Gates

| Gate | Target Threshold | Measured Value | Status |
|---|---|---|---|
| **1. Confirmatory unseen-cluster benchmark** | $\ge 30$ train clusters, $\ge 10$ untouched test clusters, $\ge 100$ test mutations | **`53`** train clusters, **`12`** joint-zero-overlap test clusters, **`126`** test mutations | **PASS** |
| **2. Group-level uncertainty calibration** | $\ge 20$ independent calibration clusters | **`20`** joint-zero-overlap calibration clusters (`269` mutations) | **PASS** |
| **3. Confirmatory positive-class ranking** | $\ge 50$ stabilizing test mutations across $\ge 5$ clusters | **`14`** stabilizing test mutations across `5` clusters (joint-zero-overlap test) | **FAIL** *(mark Precision@K exploratory with low-N CIs)* |
| **4. Trainable enzyme-specific stacker/head** | $\ge 30$ train clusters, sufficient non-overlapping data, $\ge 500$ eligible labels | `53` train clusters & `2,092` total labels (**PASS overall**), **but only `76` joint-zero-overlap mutations in `train`** vs `1,621` overlapping `fireprot_splits`; **`80` MegaScale-zero-overlap clusters (`1,918` muts)** | **CONDITIONAL PASS** |

---

## 5. Sign Normalization & Automated Tests

- `pytest -v` passed **10 / 10** tests across [test_phase0_sign_conventions.py](../tests/test_phase0_sign_conventions.py), [test_phase0_thermompnn_integration.py](../tests/test_phase0_thermompnn_integration.py), and [test_phase1_pipeline.py](../tests/test_phase1_pipeline.py) (EC format enforcement, ThermoMutDB sign inversion + conflict/2026 separation, zero cluster leakage, and unique clean `(seq_sha256, mutation)` invariants).

---

## 6. Custom-Model GO / NO-GO Recommendation (Gate B)

1. **NO-GO for training a large enzyme-only neural head from scratch (Path C)** or claiming general EC 1–EC 7 family generalization:
   - `66.2%` of clean mutations sit in `EC 3`, stabilizing mutations are sparse (`8.5%`, failing Gate 3 on the strict joint-zero-overlap test split), and `1,621` of the `2,092` mutations overlap `ThermoMPNN/fireprot_splits.pkl` (`train+val`).
2. **CONDITIONAL GO for Path A (compact, regularized exposure-aware meta-regressor / stacker) ONLY:**
   - Because **`thermoMPNN_default.pt` and `SPURS` were both trained on `MegaScale`**, **`80 / 85` enzyme clusters (`1,918` mutations)** have **zero known overlap with MegaScale**.
   - In Phase 4, Path A (a lightweight Ridge/Elastic-Net or small GBDT stacker using normalized baseline predictions + structural descriptors) is justified for testing with cluster-grouped CV—strictly evaluated against individual predictors on the identical untouched `12`-cluster test set. If Path A does not demonstrate measurable improvement, it will be dropped cleanly per PRD §8.4.
3. **Positive-class ranking (`Precision@K`)** must be reported as **exploratory/descriptive** due to Gate 3 (`14 < 50` stabilizing test mutations).
4. **EC 3 skew (`66.2%`)** must be disclosed prominently alongside all benchmark tables.

**Ready for user review of Gate B before proceeding to Task 3 / Phase 2 (Structure Resolution, Numbering Mapping & Early Vertical Slice).**
