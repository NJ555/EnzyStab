# EnzyStab V1 — System Architecture (`ARCHITECTURE.md`)

**Governing Specification:** [EnzyStab_PRD_v1.1.md](EnzyStab_PRD_v1.1.md)  
**Target Environment:** ₹0 Budget Local Workstation (Windows 11 + WSL2 Ubuntu / Docker Compose)

---

## 1. High-Level System Overview

EnzyStab V1 separates interactive web serving (`Next.js`), API validation & scientific context resolution (`FastAPI` + `Biotite`), asynchronous batch mutation execution (`scan_worker.py` + `SQLite WAL`), and model-specific deep-learning dependencies (`ThermoMPNN` and `SPURS` isolated virtual environments) across strict process boundaries:

```mermaid
flowchart LR
    UI["Next.js 15 + React 18 UI<br/>Mol* 4.10.0 Viewer<br/>(Port 3000)"] -->|/api/v1/* proxy| API["FastAPI Backend<br/>(backend/app/api/v1.py)<br/>(Port 8000)"]
    API -->|WAL Read / Write| DB[("SQLite WAL DB<br/>scan_jobs, prediction_runs,<br/>protein_cache")]
    API -->|Sync Single Mutation| PIPE["Structure & Context Pipeline<br/>(ml/structure/*, ml/calibration/*)"]
    W["Persistent Scan Worker<br/>(backend/app/workers/scan_worker.py)"] -->|Poll & Atomic Claim| DB
    W -->|Execute Batch Scan| PIPE
    PIPE -->|Subprocess JSON Bridge| TH["ThermoMPNN Runner<br/>(Py 3.12 Isolated Venv)"]
    PIPE -->|Subprocess JSON Bridge| SP["SPURS Runner<br/>(Py 3.12 Isolated Venv)"]
    PIPE -->|Biotite 1.8.0 + HTTP / Offline Cache| EXT["RCSB PDB / AlphaFold DB /<br/>UniProtKB / M-CSA / SIFTS"]
    API -->|Static Demo Seed| DEMO[("Offline Demo Pack<br/>artifacts/demo_fixtures/")]
```

---

## 2. Repository & Module Boundaries

| Layer | Directory / File | Responsibility |
|---|---|---|
| **Frontend UI** | [`frontend/`](frontend/package.json) | 6-screen researcher UI (`page.tsx`), interactive Pareto scatter plot (`ParetoScatterPlot.tsx`), sortable results dashboard (`ResultsDashboard.tsx`), mutation triage drawer (`MutationDetailPanel.tsx`), local Mol* 3D viewer (`MolstarViewer.tsx`), and PRD §9.3 disclaimer enforcement tests (`tests/frontend_logic.test.mjs`). |
| **API Layer** | [`backend/app/api/v1.py`](backend/app/api/v1.py), [`backend/app/schemas/api.py`](backend/app/schemas/api.py) | Pydantic v2 request/response contracts, 50 MB upload limits, path-traversal-guarded `.cif`/`.pdb` structure serving, `202 Accepted` scan job enqueueing, and reproducible `CSV`/`JSON`/`HTML` report generation ([`reporting.py`](backend/app/services/reporting.py)). |
| **Worker & Persistence** | [`backend/app/core/database.py`](backend/app/core/database.py), [`backend/app/workers/scan_worker.py`](backend/app/workers/scan_worker.py), [`backend/app/services/cache.py`](backend/app/services/cache.py) | SQLite WAL (`PRAGMA journal_mode=WAL; PRAGMA busy_timeout=15000;`) job queue, startup `recover_stale_running_jobs()` crash recovery, input-hash result caching (`single_predictions`), and structured `failed_variants_detail` logging. |
| **Structure & Functional Context** | [`ml/structure/`](ml/structure/resolver.py) | `resolver.py` (PDB/AlphaFold DB/Upload/Sequence fallback + biological assembly vs asymmetric unit descriptors + HETATM solvent/buffer filtering), `mapping.py` (`input_sequence` / `canonical_uniprot` / `pdb_author` `(chain_id, auth_seq_id, ins_code)` numbering + SIFTS), `descriptors.py` (Biotite SASA/`rSASA`, SSE, contact number, `interface_delta_rsasa`), `annotations.py` (M-CSA + UniProtKB ECO evidence tiers + minimum atom distances). |
| **Isolated Predictor Adapters** | [`ml/adapters/`](ml/adapters/thermompnn_adapter.py) | Versioned subprocess JSON runners bridging `backend` (Python 3.13) with `ThermoMPNN` (`thermompnn_runner.py`, Py 3.12) and `SPURS` (`spurs_runner.py`, Py 3.12), plus ESM-2 8M runner (`esm2_seq_runner.py`). |
| **Uncertainty, Prioritization & Sign Normalization** | [`ml/calibration/uncertainty.py`](ml/calibration/uncertainty.py), [`ml/evaluation/prioritization.py`](ml/evaluation/prioritization.py), [`ml/models/sign_conventions.py`](ml/models/sign_conventions.py) | Canonical `< 0 = stabilizing` (`kcal/mol`) normalization, `M=19 < 20` exploratory cluster-aware conformal quantiles, `nearest_train_seq_id` / `esm2_cosine_dist` / inter-model disagreement OOD gating, and multi-view `pareto_frontier` / `stability_first` / `evidence_first` ranking. |
| **Dataset & Benchmark Pipeline** | [`ml/data_pipeline/`](ml/data_pipeline/harmonize_and_audit.py), [`ml/evaluation/`](ml/evaluation/metrics.py), [`scripts/`](scripts/run_benchmark.py) | FireProtDB 2.0 + ThermoMutDB 2.0 harmonization, MMseqs2 30%-identity clustering, MegaScale/FireProt supervised-overlap auditing, E1–E5 benchmark runners, and latency/demo-fixture builders. |

---

## 3. Isolated Subprocess Predictor Contract

PyTorch / PyG / CUDA wheels required by `ThermoMPNN` and `SPURS` often conflict with core `FastAPI` + `Biotite` dependencies and with each other. EnzyStab resolves this cleanly without monolithic containers:

1. `backend/app/core/config.py` configures separate Python interpreter executables (`ENZYSTAB_THERMOMPNN_PYTHON`, `ENZYSTAB_SPURS_PYTHON`), repository roots, and checkpoint paths.
2. Adapters write normalized monomer `.pdb` inputs and mutation descriptors into isolated temporary working payloads, invoke the target runner over `subprocess.run` with explicit timeouts, and parse strict JSON outputs back into the core process.
3. On startup and `GET /api/v1/health`, the API validates checkpoint existence and environment readiness (`thermompnn_available`, `spurs_available`).
4. Canonical sign normalization ([`sign_conventions.py`](ml/models/sign_conventions.py)) enforces **`ΔΔG < 0 kcal/mol = stabilizing`** (`+1.0` multiplier for both `ThermoMPNN` and `SPURS`), preventing silent sign-inversion bugs during cross-model comparisons.

---

## 4. Structure Resolution, Numbering & Functional Context Pipeline

```mermaid
flowchart TD
    IN["Input: Upload (.pdb/.cif) / PDB ID / UniProt / FASTA"] --> RES{"Structure Resolution<br/>(ml/structure/resolver.py)"}
    RES -->|"1. User Upload"| UP["Uploaded Coordinates"]
    RES -->|"2. Experimental PDB"| PDB["RCSB PDB Biological Assembly<br/>(fallback: Asymmetric Unit, CC0)"]
    RES -->|"3. UniProt Mapping"| AF["AlphaFold DB v4 (CC BY 4.0)"]
    RES -->|"4. No Structure"| SEQ["Sequence-Only Mode<br/>(3D Predictors Blocked Explicitly)"]
    UP & PDB & AF --> BIO["Biotite 1.8.0 Extraction<br/>Monomer Chain + Biological Assembly<br/>+ 21,992 Solvent/Buffer Filtered"]
    BIO --> MAP["3-System Numbering Map<br/>input_sequence | canonical_uniprot |<br/>pdb_author (chain_id, auth_seq_id, ins_code)"]
    MAP --> ANN["M-CSA (Curated Catalytic) + UniProtKB<br/>(ECO Curated vs Homology) + Biological HETATM"]
    ANN --> OUT["3D Descriptors + Risk Distance Bands<br/>Direct / <5 A / 5-8 A / >8 A / Interface"]
```

- **Explicit Non-Silent Failures:** Any mutation targeting a gap, missing heavy-atom coordinate, `>1022` sequence limit, or wild-type mismatch against resolved PDB/UniProt coordinates is rejected or logged in `failed_variants_detail` rather than silently shifted.

---

## 5. Persistent SQLite WAL Worker Lifecycle & Offline Demo Mode

1. **API Enqueue:** `POST /api/v1/predictions/scan` hashes the canonical request payload (`protein_cache` + `numbering_reference` + scan mode + `models`) and inserts a `queued` row into `scan_jobs`, returning `202 Accepted` with `job_id`.
2. **Worker Claim & Execution:** `backend/app/workers/scan_worker.py` runs independently of `uvicorn`, calls `recover_stale_running_jobs()` at startup, polls every `1.0 s`, atomically claims `queued` jobs (`running`), evaluates each mutation through `SPURS`, `ThermoMPNN`, `Biotite`, E3 annotations, and E4 conformal/OOD logic, writes batch progress updates, and transitions the job to `completed` (or `completed_with_warnings` / `failed`).
3. **Offline Demo Mode (`ENZYSTAB_OFFLINE_DEMO=true`):** When loading or resolving any of the 4 reference enzymes (`P9WGE7`, `Q7KIF2`, `P00720`, `P00918`), `seed_offline_cache_from_demo()` serves license-cleared metadata, structures, annotations, and precomputed dual-model saturation scans from `artifacts/demo_fixtures/` with **zero outbound network requests**.
4. **Conformal & OOD Policy (V1 Final):** Following Gate E (`NO-GO` on custom consensus stacking), V1 serves normalized **`SPURS`** and **`ThermoMPNN`** side-by-side with `|SPURS - ThermoMPNN|`, **exploratory cluster-aware conformal intervals (`M = 19 < 20`)**, `nearest_train_seq_id` / `esm2_cosine_dist` OOD risk bands, and multi-view sorting (`Pareto`, `Stability-First`, `Evidence-First`).
