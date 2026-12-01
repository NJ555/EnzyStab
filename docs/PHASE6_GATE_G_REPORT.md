# Phase 6 — Full-Stack Product Integration, Persistent Worker, Mol* Viewer & Offline Demo Pack Report (Gate G)

**Date:** 2026-12-01  
**Governing Spec:** [EnzyStab_PRD_v1.1.md](../EnzyStab_PRD_v1.1.md) (§4.2, §5.4, §9, §10, §11 FR-01–FR-15, §12, §13, §15.4, §16, §17)  
**Architecture Delivered:** Next.js + React + TypeScript + Mol* UI (`frontend/`) | FastAPI REST Contract (`backend/app/api/v1.py`) | Separate SQLite WAL Background Worker (`backend/app/workers/scan_worker.py`) | License-Cleared EC 1–EC 4 Offline Demo Pack (`artifacts/demo_fixtures/` built via `scripts/build_demo_fixtures.py`)  
**Gate G Decision:** **PASS** (Ready for user review before Phase 7 Docker Compose Packaging, Clean-Clone Verification & Viva Prep Documentation)

---

## 1. Persistent SQLite WAL Worker & Complete `/api/v1` Contract

1. **Separate Persistent Background Worker ([scan_worker.py](../backend/app/workers/scan_worker.py)):**
   - Polls the durable `scan_jobs` SQLite table in **WAL mode** (`PRAGMA journal_mode=WAL; PRAGMA busy_timeout=15000;`) independently from FastAPI HTTP workers (`python -m backend.app.workers.scan_worker`), ensuring queued scans survive API restarts.
   - Implements `recover_stale_running_jobs()` on startup to re-queue interrupted `"running"` jobs left behind by an unclean worker exit.
   - Explicitly records unmapped/missing-coordinate/mismatched-WT positions in `failed_variants` and `failed_variants_detail` rather than silently dropping variants.
2. **Completed `/api/v1` Endpoints ([v1.py](../backend/app/api/v1.py), [pipeline_service.py](../backend/app/services/pipeline_service.py), [reporting.py](../backend/app/services/reporting.py)):**
   - `GET /api/v1/health` & `GET /api/v1/models` (dual primary predictors `ThermoMPNN` + `SPURS`, commits, licenses, WAL + queue counts).
   - `POST /api/v1/proteins/upload` & `POST /api/v1/proteins/resolve` (FASTA, UniProt, PDB ID, `.pdb`/`.cif`/`.mmcif` upload up to 50 MB, returning biological assembly vs. asymmetric unit context, HETATM filtering counts, M-CSA/UniProt counts, and CC0/CC BY 4.0 provenance).
   - `GET /api/v1/structures/{structure_key}` (sanitized path-traversal-guarded `.cif`/`.pdb` serving for Mol*).
   - `POST /api/v1/predictions/single` (side-by-side normalized `SPURS` + `ThermoMPNN`, `input_sequence`/`canonical_uniprot`/`pdb_author` [`chain_id` + `auth_seq_id` + `ins_code`], inter-model disagreement, exploratory conformal intervals `M=19 < 20`, OOD/abstention state, Biotite descriptors, M-CSA/UniProt annotations, and explicit blocking when 3D structure is absent).
   - `POST /api/v1/predictions/scan`, `GET /api/v1/jobs`, `GET /api/v1/jobs/{job_id}`, `GET /api/v1/jobs/{job_id}/results` (`pareto_frontier`, `stability_first`, `evidence_first` views).
   - `GET /api/v1/reports/{id}?format=csv|json|html` (reproducible exports including protein/sequence SHA256, model commits/hashes, structure provenance, `M=19 < 20` disclosure, citations, and mandatory *"Stability is not activity"* banner; PDF remains deferred as P1 per PRD).

---

## 2. License-Verified Offline Demo Fixture Pack (`EC 1 – EC 4`)

Built via [build_demo_fixtures.py](../scripts/build_demo_fixtures.py) (`16.77 s`) inside gitignored `artifacts/demo_fixtures/`, strictly excluding FireProtDB 2.0 and ThermoMutDB 2.0 experimental measurement rows:

| Accession | EC Class | Enzyme & Biological Highlight | Resolved Structure | Total Scanned Variants | Pareto Rank #1 Count |
|---|---|---|---|---:|---:|
| **`P9WGE7`** | `EC 1` (`1.15.1.1`) | *M. tuberculosis* Iron SOD (`SodA`) — 4-chain biological assembly + `FE` metal ions | `1IDS` (`experimental_pdb`, biological assembly) | `3,762` | `21` |
| **`Q7KIF2`** | `EC 2` (`2.5.1.18`) | Glutathione S-Transferase — 2-chain dimer + `GSH` cofactors | `1JLV` (`experimental_pdb`, biological assembly) | `3,933` | `27` |
| **`P00720`** | `EC 3` (`3.2.1.17`) | T4 Lysozyme — classic stability benchmark + M-CSA curated catalytic sites | `2LZM` (`experimental_pdb`, biological assembly) | `3,078` | `20` |
| **`P00918`** | `EC 4` (`4.2.1.1`) | Carbonic Anhydrase II — untouched `test` cluster + AlphaFold DB + `<30%` OOD caution | `AF-P00918-F1` (`alphafold_db`, predicted monomer) | `4,940` | `16` |

- `ml/structure/resolver.py` and `ml/structure/mapping.py` now support `offline_only=True` across UniProt/RCSB/AlphaFold DB/SIFTS resolution so `ENZYSTAB_OFFLINE_DEMO=true` completes with **zero outbound HTTP calls** (verified in `pytest` with `httpx.Client.send` hard-blocked on external hosts).

---

## 3. Next.js + React + TypeScript UI & Mol* 3D Viewer (`frontend/`)

Implemented all **6 PRD §10.1 researcher screens** cleanly with `Next.js 15.5.29`, `React 18.3.1`, `TypeScript 5.7.3`, and `molstar 4.10.0`:
- **Screen 1 ([page.tsx](../frontend/app/page.tsx)):** Input selector (`FASTA` / `UniProt` / `PDB` + `.pdb`/`.cif` upload), one-click **Offline Demo Pack** launcher, and persistent *"Stability is not activity"* safety banner visible before prediction.
- **Screen 2:** Protein/EC/sequence preview, structure provenance (`experimental_pdb CC0` vs `alphafold_db CC BY 4.0` vs `user_uploaded`), alignment identity/coverage, M-CSA/UniProt counts, and biological HETATM vs ignored water/additive breakdown.
- **Screen 3:** Single mutation + scan builder (`site_saturation` / `range` / `full_chain`) with explicit `NumberingReference` selector (`input_sequence`, `canonical_uniprot`, `pdb_author` requiring `chain_id` + `auth_seq_id` + `ins_code`), live coordinate preview, and persistent SQLite WAL job progress polling.
- **Screen 4 ([ResultsDashboard.tsx](../frontend/components/ResultsDashboard.tsx), [ParetoScatterPlot.tsx](../frontend/components/ParetoScatterPlot.tsx)):** View switcher (`Risk-Aware Pareto Frontier`, `Stability-First`, `Evidence-First`), multi-criteria filters, interactive clickable scatter plot, glossary tooltips, text+badge labels, and `CSV`/`JSON`/`HTML` exports.
- **Screen 5 ([MutationDetailPanel.tsx](../frontend/components/MutationDetailPanel.tsx), [MolstarViewer.tsx](../frontend/components/MolstarViewer.tsx)):** Local `molstar.js` 3D viewer synced to `/api/v1/structures/{id}` (explicit unavailable state for sequence-only inputs), side-by-side `SPURS` + `ThermoMPNN` estimates, disagreement, exploratory conformal intervals (`M=19 < 20`), OOD basis, Biotite structural descriptors, and PRD §9.3 compliant triage notes.
- **Screen 6:** SQLite WAL scan job & single-run history inspector, active model cards, and one-click exports.

---

## 4. Measured Reference-Laptop Timings & Automated Verification

Live 3-process verification (`uvicorn` `:8000` + `scan_worker.py` + `next start` `:3000`, `ENZYSTAB_OFFLINE_DEMO=true` on Windows 11, Core i5-1155G7, CPU-only):
- `GET /api/v1/health`: **`20.8 ms`** (`sqlite_wal_enabled = true`)
- `GET http://127.0.0.1:3000/`: **`19.8 ms`**
- `GET /api/v1/demos` via Next.js proxy: **`67.4 ms`**
- **Offline Demo Load + Pareto Top-200 Slice:**
  - `P9WGE7` (`3,762` muts): load `623.4 ms`, Pareto results `638.3 ms`
  - `Q7KIF2` (`3,933` muts): load `806.1 ms`, Pareto results `601.4 ms`
  - `P00720` (`3,078` muts): load `551.0 ms`, Pareto results `432.5 ms`
  - `P00918` (`4,940` muts): load `807.8 ms`, Pareto results `770.7 ms`
- `GET /api/v1/structures/1IDS` via Next.js proxy (Mol* `.cif`): **`58.4 ms`**
- `GET /api/v1/reports/{job_id}?format=html`: **`501.7 ms`**

*(Note: Offline full-chain scan payloads contain 3,078–4,940 rows on disk (~430–808 ms load/slice latency), reported honestly as measured without asserting unsupported sub-200-ms claims.)*

- **Automated Test Coverage:**
  - Added [backend/tests/test_phase6_worker_and_offline_demo.py](../backend/tests/test_phase6_worker_and_offline_demo.py) covering persistent WAL worker crash recovery, 19-variant site-saturation scans, explicit missing-coordinate `failed_variants` tracking, upload validation, CSV/JSON/HTML exports, and zero-network Offline Demo Pack operation.
  - Added [frontend/tests/frontend_logic.test.mjs](../frontend/tests/frontend_logic.test.mjs) verifying disclaimer constants and zero prohibited PRD §9.3 wording across all UI components (`tsc --noEmit`, `next build`, and `npm test` all passing).
- **Gate G: PASS.** Ready for Phase 7 (Docker Compose packaging, clean-clone verification, final checks & `docs/INTERVIEW_PREP_SUMMARY.md`).
