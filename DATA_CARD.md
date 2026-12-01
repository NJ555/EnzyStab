# EnzyStab V1 — Data Card (`DATA_CARD.md`)

**Dataset Release:** `enzystab_phase1_v1`  
**Build Date:** 2026-12-01  
**Pipeline Commit:** Phase 1 audit (`ml/data_pipeline/`)  
**License Policy:** See [THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md). Raw dumps and derived full record tables are stored locally in gitignored `artifacts/` and are **not** redistributed.

---

## 1. Data Sources & Provenance

| Source | Access Date | Version / Snapshot | Role in EnzyStab V1 | Raw Volume |
|---|---|---|---|---|
| **FireProtDB 2.0** (`loschmidt.chemi.muni.cz/static/fireprotdb/fireprotdb_dump_2025_09_22.zip`) | 2026-12-01 | Dump `2025-09-20` (archive `2025_09_22`, site updated `Oct 15, 2025`) | Primary curated experimental $\Delta\Delta G$ source (`ProTherm`, `COZYME`); `MegaScale` sequences extracted separately for baseline exposure auditing | `5,465,664` experiments; `12,915,271` measurements |
| **ThermoMutDB 2.0** (`thermomutdb.pathotrack.health/rawdata-nosql`) | 2026-12-01 | Live NoSQL export (`15,098` records, incl. 2026 update) | Complementary curated thermodynamic $\Delta\Delta G$ source (verified legacy subset only) | `15,098` records |
| **UniProtKB REST API** (`rest.uniprot.org`) | 2026-12-01 | Live REST lookup (cached in `artifacts/cache/uniprot_ec_cache.json`) | Authoritative canonical sequences & traceable EC 1–EC 7 annotations | `341` unique accessions queried |

---

## 2. Target Separation & Sign-Normalization Rules

- **Primary target:** `ddg_enzystab_kcal_mol` (continuous $\Delta\Delta G$ in kcal/mol):
  - `< 0` = Stabilizing (`< -0.5` = `Stabilizing`)
  - `[-0.5, +0.5]` inclusive = `Neutral`
  - `> +0.5` = `Destabilizing`
- **Source sign conversions (unit-tested in `tests/test_phase0_sign_conventions.py` & `tests/test_phase1_pipeline.py`):**
  - **FireProtDB 2.0 (`DDG`):** `source_sign_multiplier = +1.0` (negative = stabilizing).
  - **ThermoMutDB 2.0 (`VERIFIED_LEGACY` `ddg`):** `source_sign_multiplier = -1.0` ($\Delta\Delta G = \Delta G_{\text{WT}} - \Delta G_{\text{mut}}$; verified against `effect` labels).
- **Strictly excluded from primary $\Delta\Delta G$ target:**
  - `Domainome DDG` (`4,071,188` rows + `4,071,188` std) & `Domainome FITNESS` (`591,671` + `591,671` std) — homolog predictions/fitness, not experimental $\Delta\Delta G$.
  - `MegaScale` (`604,920` `DDG`, `780,672` `DG`, `769,050` `TRYPSIN_ML`, `768,452` `CHYMOTRYPSIN_ML`) — proteolysis stability proxies, used **only** for baseline training-exposure auditing.
  - $\Delta T_m$ (`5,995` FireProtDB `DTM` / `4,870` single; `5,397` ThermoMutDB single `dtm`) — stored separately, never converted to $\Delta\Delta G$.
  - Multi-mutants & indels (`1,314` in FireProtDB direct `DDG`).
  - ThermoMutDB `EFFECT_SIGN_CONFLICT` (`112` rows where `effect` disagreed with `ddg` sign) and `UNVERIFIED_2026` (`978` single-`ddg` rows from the 2026 addition where `effect` is null and paper-level sign polarity varies).
  - ThermoMutDB records with missing UniProt sequence (`141` rows) or PDB-offset/WT mismatch against canonical UniProt (`2,464` rows — retained out of clean Phase 1 labels rather than silently shifting residue numbering).

---

## 3. Filtering Funnel & Enzyme Selection

Enzyme inclusion requires an explicit, traceable **EC number (EC 1–EC 7)** from FireProtDB `EC_NUMBER` or UniProtKB. Proteins are **never** classified as enzymes from protein names alone.

| Filtering Stage | Record Count | Notes |
|---|---:|---|
| FireProtDB raw measurements | `12,915,271` | Includes Domainome (`9.33M`) and MegaScale (`~3.5M`) |
| FireProtDB direct active single-point `DDG` | `6,974` | `186` unique sequences (`ProTherm` + `COZYME`) |
| ThermoMutDB raw records | `15,098` | `13,335` legacy + `1,763` 2026 |
| ThermoMutDB verified single-point `ddg` | `8,686` | Excluded `112` sign-conflicts & `978` unverified 2026 |
| Non-enzymes excluded (no EC) | `-7,881` | `3,602` FireProtDB + `4,279` ThermoMutDB |
| ThermoMutDB missing seq / PDB-offset mismatch | `-2,605` | `141` missing UniProt seq + `2,464` PDB/WT mismatch |
| **Harmonized EC-annotated enzyme observations** | **`5,174`** | Pre-deduplication |
| Exact / cross-source duplicates collapsed | `-1,285` | Collapsed on `(seq_sha256, mutation, round(ddg,2), pmid)` |
| Consistent replicate groups summarized (median) | `521` groups | Spread $\le 1.0$ kcal/mol and no opposing $\pm 0.5$ classes |
| Conflicted mutations excluded (`CONFLICTED`) | `-261` | Spread $> 1.0$ kcal/mol or opposing stabilizing/destabilizing |
| **Final clean eligible enzyme $\Delta\Delta G$ dataset** | **`2,092`** | **`97` unique sequences**, **`99` UniProt accessions**, **`85` clusters** |

---

## 4. EC 1–EC 7 Distribution & Target Statistics

| EC Class | Pre-Dedup Records | Clean Records | Clean Sequences | Clean Clusters (30% id) | Share of Clean Records |
|---|---:|---:|---:|---:|---:|
| **EC 1** (Oxidoreductases) | `298` | `153` | `13` | `12` | `7.3%` |
| **EC 2** (Transferases) | `421` | `215` | `32` | `27` | `10.3%` |
| **EC 3** (Hydrolases) | `3,493` | `1,385` | `34` | `29` | **`66.2%` (>60% skew warning)** |
| **EC 4** (Lyases) | `647` | `207` | `12` | `11` | `9.9%` |
| **EC 5** (Isomerases) | `307` | `128` | `5` | `5` | `6.1%` |
| **EC 6** (Ligases) | `24` | `12` | `3` | `3` | `0.6%` |
| **EC 7** (Translocases) | `2` | `1` | `1` | `1` | `0.05%` |

*(Note: A small number of bifunctional enzymes carry two EC classes, so per-EC counts sum to 2,101 vs 2,092 unique records.)*

- **Class balance (`±0.5 kcal/mol`):** `Destabilizing`: `1,243` (`59.4%`), `Neutral`: `672` (`32.1%`), `Stabilizing`: `177` (`8.5%`).
- **Continuous $\Delta\Delta G$ (kcal/mol):** min `-13.70`, Q25 `+0.10`, median `+0.885`, mean `+1.230`, Q75 `+2.20`, max `+23.21`.
- **Experimental condition completeness (clean table):** method `100.0%`, measure `99.95%`, pH `100.0%`, temperature `100.0%`.

---

## 5. Sequence Clustering & Train/Calibration/Test Splits

- **Primary clustering:** WSL2 `mmseqs easy-cluster` (`18-8cc5c+ds-1`) at `--min-seq-id 0.3 -c 0.8 --cov-mode 0` -> **`85` independent clusters** (`83` at `c=0.5`, `89` at `50%` identity).
- **Cluster-disjoint partition:**

| Split | Clusters | Sequences | Mutations | Stabilizing | Neutral | Destabilizing |
|---|---:|---:|---:|---:|---:|---:|
| **Train** | `53` | `63` | `1,697` | `126` | `569` | `1,002` |
| **Calibration** | `20` | `22` | `269` | `37` | `70` | `162` |
| **Test (untouched)** | `12` | `12` | `126` | `14` | `33` | `79` |

Every `test` (`12/12`) and `calibration` (`20/20`) cluster has **zero known supervised-training overlap** with both MegaScale and ThermoMPNN's `fireprot_splits.pkl` (`train+val`).

---

## 6. Known Limitations

1. **Severe EC 3 skew (`66.2%`):** Dominated by classic model hydrolases (`P00644` Staphylococcal nuclease, `P00720` T4 lysozyme, `P00698`, `P00648`). EC 6 and EC 7 are severely underrepresented (`12` and `1` mutations).
2. **Small stabilizing class (`8.5%`):** Only `177` stabilizing mutations overall (`14` in the untouched zero-overlap test split).
3. **ThermoMutDB PDB-offset exclusions (`2,464` rows) & 2026 unverified-sign exclusions (`978` rows):** Preserved out of clean labels until explicit PDB-to-UniProt mapping (Phase 2) or paper-level sign checks.
4. **Foundation pretraining exposure:** Zero-known-overlap applies strictly to auditable supervised stability-training datasets (MegaScale and ThermoMPNN FireProt train/val); ESM-2/ProteinMPNN pretraining corpora cannot be exhaustively audited.
