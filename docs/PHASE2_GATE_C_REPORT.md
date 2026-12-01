# Phase 2 — Structure Resolution, Mapping, Annotations & Vertical Slice Report (Gate C)

**Date:** 2026-12-01  
**Source of Truth:** [EnzyStab_PRD_v1.1.md](../EnzyStab_PRD_v1.1.md) (§4.3, §5, §7, §11, §13, §16, §17)  
**Gate C Decision:** **PASS** (Ready for user review before Phase 3 benchmarking)

---

## 1. Deliverables Implemented

| Component | Module / Path | Summary |
|---|---|---|
| **Biotite Structure Library** | `requirements-core.txt` (`biotite==1.8.0`) | Installed and pinned (BSD-3-Clause); used for PDB/mmCIF parsing, BLOSUM62 alignment, ProtOr SASA, `CellList` contacts, and `annotate_sse`. |
| **Input & Structure Resolver** | [ml/structure/resolver.py](../ml/structure/resolver.py) | Validates FASTA / UniProt / PDB / uploaded `.pdb` & `.cif` inputs; resolves in priority order (Upload → RCSB PDB + `-assembly1.cif` biological assembly → AlphaFold DB fallback → explicit `none` sequence-only). Selects highest-coverage UniProt PDB cross-references before resolution to avoid truncated constructs. |
| **Numbering & Residue Mapper** | [ml/structure/mapping.py](../ml/structure/mapping.py) | Maps `input_pos`, `canonical_pos`, `chain_id`, `auth_seq_id`, `label_seq_id`, `ins_code`, and `coord_0idx`; queries EBI SIFTS when available; enforces wild-type residue verification and blocks ambiguous/low-coverage mappings (`identity < 0.80` or `coverage < 0.50`). Supports `input_sequence`, `canonical_uniprot`, and `pdb_author` numbering selectors. |
| **Biotite Descriptors & HETATM Filter** | [ml/structure/descriptors.py](../ml/structure/descriptors.py) | Computes `rSASA_chain`, `rSASA_assembly`, `delta_rSASA_interface`, `local_contacts_8a_intra`/`inter`, `secondary_structure`, `local_plddt`, and physicochemical deltas (`Δvolume`, `Δhydropathy`, `Δcharge`). Classifies non-polymer components (`water`, `crystallization_additive_or_buffer`, `metal_ion`, `cofactor_or_nucleotide`, `unclassified_ligand`) so waters/buffers are never treated as functional ligands. |
| **Catalytic & Functional Context** | [ml/structure/annotations.py](../ml/structure/annotations.py) | Integrates M-CSA curated catalytic residues (strictly filtered by `residue_sequences.uniprot_id`) and UniProtKB functional features (`Active site`, `Binding site`, `Metal binding`, `Site`) with heavy-atom minimum distance bands (`Direct overlap`, `< 5 Å`, `5–8 Å`, `> 8 Å`, `No mapped annotation`) and the *"Stability is not activity"* disclaimer. |
| **FastAPI + SQLite WAL Vertical Slice** | [backend/app/](../backend/app/main.py), [scripts/run_vertical_slice.py](../scripts/run_vertical_slice.py) | Implemented `/api/v1/health`, `/api/v1/models`, `/api/v1/proteins/resolve`, `/api/v1/predictions/single`, `/api/v1/reports/{run_id}` (`json`), SQLite WAL persistence, and SHA256 content-addressed caching (`backend/app/services/cache.py`). |

---

## 2. Live End-to-End Vertical Slice Verification (`P00720` `T157I`)

Executed `python scripts/run_vertical_slice.py --input-type uniprot --value P00720 --mutation T157I --numbering-reference canonical_uniprot`:

- **Resolved Protein:** `P00720` (*Endolysin*, Enterobacteria phage T4, EC `3.2.1.17`, `164` aa)
- **Resolved Structure:** RCSB `5JDT` (`X-RAY DIFFRACTION`, `1.0 Å`, `biological_assembly`, Chain `A`, SIFTS `unp:1-164 -> auth:1-164`, identity `96.95%`, coverage `100%`)
- **ThermoMPNN Prediction (CPU):** `ddg_enzystab_kcal_mol = +1.6609 kcal/mol` (`Destabilizing`; load `0.1231 s`, inference `0.1753 s`, total subprocess `5.1678 s`; second run served with `cache_hit = true`)
- **Biotite Descriptors:** `rSASA_chain = 0.2948`, `rSASA_assembly = 0.2948` (`delta_rsasa_interface = 0.0`), `local_contacts_8a_intra = 7`, `secondary_structure = coil`, `304` water/additive entities ignored, `Δvolume = +50.6 Å³`, `Δhydropathy = +5.2`
- **Catalytic Context:** `curated_mcsa_count = 2` (`Glu11` at `16.11 Å`, `Asp20` at `24.45 Å`), `uniprot_feature_count = 6` (`15.90–24.92 Å`), band `> 8 Å`, with explicit `"Stability is not activity..."` disclaimer exported in JSON (`artifacts/reports/run_a141be0e922e.json`).

---

## 3. Automated Test Results (`pytest -v`)

All **17 / 17** unit and integration tests passed in `28.73 s` (0 skipped, 0 failed):
- **Phase 0 (7 tests):** Sign conventions (`ml/models/sign_conventions.py`) + ThermoMPNN `2OCJ` reference reproduction (`3,880` rows, `max_abs_diff < 1e-3`).
- **Phase 1 (3 tests):** EC format filtering, ThermoMutDB sign/conflict/2026 separation, and clean cluster-disjoint dataset invariants.
- **Phase 2 (7 tests):**
  - [tests/test_phase2_structure_and_mapping.py](../tests/test_phase2_structure_and_mapping.py): FASTA validation, non-polymer HETATM classification, offset numbering (`100..106`) + insertion codes (`101A`) + missing internal coordinates + dimer interface `ΔrSASA` & inter-chain contacts, and M-CSA/UniProt provenance + missing-annotation distinction.
  - [backend/tests/test_phase2_vertical_slice_api.py](../backend/tests/test_phase2_vertical_slice_api.py): `/api/v1/health` (SQLite WAL verified), `/api/v1/models`, sequence-only blocking of structure-dependent predictors, and live `2OCJ` prediction + SHA256 cache hit + JSON report export.

---

## 4. Key Risks & Findings Surfaced in Phase 2

1. **Gap-indexed PDB parsing in ThermoMPNN:** `alt_parse_PDB` inserts `'-'` gaps for missing integer residue IDs between `min_resn` and `max_resn`. Fixed in `ml/adapters/thermompnn_runner.py` by mapping `(auth_seq_id, ins_code)` directly using `alt_parse_PDB`'s exact gap-aware coordinate index table.
2. **Truncated high-resolution PDBs vs. full-length structures:** UniProt's highest-resolution PDB (`2O7A`, `0.84 Å`) for `P00720` was a circularly permuted deletion construct (`1-11, 59-164`). Fixed by ranking PDB cross-references by **residue span coverage first**, then resolution (note: `5JDT` still has 5 engineered point mutations vs WT `P00720` at `96.95%` identity—flagged transparently in `alignment_identity`).
3. **M-CSA `/api/residues/?uniprot_id=...` query behavior:** The M-CSA REST endpoint returned all `5,248` curated M-CSA residues regardless of the query string. Fixed by caching `all_curated_residues.json` once and filtering strictly on `residue_sequences[].uniprot_id`.
4. **Deferred to Phase 3 / Phase 6:**
   - **SPURS** & **Physicochemical** baseline adapters + **ESM-2** sequence-only fallback will be integrated in Phase 3 (`Task 4`).
   - Full asynchronous saturation-scan worker (`worker.py`), CSV/HTML exports, Next.js UI, and Mol* viewer remain scheduled for Phases 6–7 per PRD roadmap.

---

## 5. Gate C Decision

**Gate C: PASS.** Structure resolution, biological assembly handling, Biotite descriptors, sequence-to-structure/author numbering, M-CSA/UniProt catalytic provenance, SQLite WAL persistence, SHA256 caching, and the ThermoMPNN single-mutation vertical slice + JSON export are operational and verified. Ready for **Phase 3 (Task 4): Leakage-Controlled Benchmarking (Experiment E1)** upon user approval.
