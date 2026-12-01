# Phase 7 — Final Validation, Packaging, Clean-Clone Verification & Defense Preparation (Gate H)

**Date:** 2026-12-01  
**Governing Spec:** [EnzyStab_PRD_v1.1.md](../EnzyStab_PRD_v1.1.md) (§12.1, §13.2, §16, §17.4, §19, §22)  
**Deliverables Verified:** Compose & Native Launchers · Latency Benchmark ([latency_benchmark_v1.json](experiments/latency_benchmark_v1.json)) · Complete Documentation Suite · Viva Prep Summary ([INTERVIEW_PREP_SUMMARY.md](INTERVIEW_PREP_SUMMARY.md))  
**Gate H Verdict:** **PASS — EnzyStab V1 Release Ready**

---

## 1. Docker Compose & Native One-Command Setup (PRD §12.2, §13.2, §19.1)

- Created repeatable packaging & local orchestration without violating the ₹0 SQLite-WAL boundary (zero PostgreSQL, Redis, Celery, or auth):
  - [`docker-compose.yml`](../docker-compose.yml) defining `api`, `worker`, and `frontend` services sharing `./artifacts:/app/artifacts` (`yaml.safe_load` syntax verified: `['api', 'worker', 'frontend']`).
  - [`backend/Dockerfile`](../backend/Dockerfile) (`python:3.13-slim`, shared by FastAPI API and `scan_worker.py`) and [`frontend/Dockerfile`](../frontend/Dockerfile) (`node:20-alpine` multi-stage build with `NEXT_PUBLIC_API_ORIGIN`).
  - Updated [`requirements-core.txt`](../requirements-core.txt) (`uvicorn[standard]`, `python-multipart`, `pyarrow`) and [`.env.example`](../.env.example).
  - Created one-command native launchers [`scripts/start_local.ps1`](../scripts/start_local.ps1) (Windows PowerShell) and [`scripts/start_local.sh`](../scripts/start_local.sh) (POSIX/WSL2) starting API + persistent SQLite WAL worker + Next.js UI.
- **Host Verification Caveat:** Docker Desktop / `docker` CLI is not installed on this Windows 11 host, so live container builds (`docker compose up --build`) were not executed on this machine; YAML validity was checked and the complete 3-process architecture was executed natively.

---

## 2. Measured Latency & Resource Benchmark (PRD §12.1, §15.4)

Executed [`scripts/benchmark_latency.py`](../scripts/benchmark_latency.py) (`exit 0`, `81.39 s`) on the reference workstation (`Windows 11 10.0.26300-SP0`, `Intel Core i5-1155G7 @ 2.50 GHz`, `8` logical cores, `15.65 GB RAM`, CPU-only — [`docs/experiments/latency_benchmark_v1.json`](experiments/latency_benchmark_v1.json)):

| Benchmark Operation | Measured Value | Target / Context |
|---|---:|---|
| `GET /api/v1/health` (`n=15`) | `P50 5.05 ms`, `P95 17.19 ms` | Instant readiness probe |
| Cached protein resolve (`P00720`, `164` aa, `n=5`) | **`P50 192.62 ms`**, `P95 276.14 ms` | Meets `< 500 ms` PRD target |
| Single mutation cold (`P00720 T157I`, both models) | `36,980.91 ms` (`36.98 s`) | Cold subprocess CPU run |
| Single mutation warm cache (`n=5`) | **`P50 583.73 ms`**, `P95 596.90 ms` | ~63× cache speedup |
| Live `19`-mut site saturation (`P00720`, both models) | HTTP `202` `173.07 ms`; worker `36.75 s` | Non-blocking WAL queue |
| Offline Demo Pack (`EC 1–4`, `3,078–4,940` variants) | Load `149.76–243.96 ms`; Pareto-200 `143.12–247.92 ms` | Zero outbound HTTP |
| Full-scan exports (`CSV` / `JSON` / `HTML`, `n=4`) | `P50 189.23 ms` / `195.60 ms` / `113.56 ms` | Includes full provenance footer |

- **E1 Predictor CPU Profile (`88` enzyme batch):** `ThermoMPNN` median `0.53 s` (`P95 1.76 s`, peak RSS `1,867.57 MB`) vs `SPURS` median `7.52 s` (`P95 28.65 s`, peak RSS `5,684.38 MB`, ~14× slower).

---

## 3. Documentation & Viva Preparation Suite

- Updated/authored cross-verified project documentation with zero fabricated results and strict separation between V1 retained baselines and NO-GO custom models:
  - [`README.md`](../README.md) · [`ARCHITECTURE.md`](../ARCHITECTURE.md) · [`CITATION.cff`](../CITATION.cff) · [`CONTRIBUTING.md`](../CONTRIBUTING.md)
  - [`DATA_CARD.md`](../DATA_CARD.md) · [`MODEL_CARD.md`](../MODEL_CARD.md) · [`THIRD_PARTY_LICENSES.md`](../THIRD_PARTY_LICENSES.md)
  - [`docs/INTERVIEW_PREP_SUMMARY.md`](INTERVIEW_PREP_SUMMARY.md) (B.Tech Viva/Interview defense guide covering motivation, leakage controls, E1–E5 metrics, Gate E `NO-GO` rationale, conformal/OOD limits, E3 case studies, and Q&A).

---

## 4. Clean-Clone Verification & PRD §17.4 E2E Acceptance Scenarios

Verified from a fresh `git clone` (`%TEMP%\enzystab_clean_clone`, `135` tracked files, removed after test):

1. **Tracked Asset & Secret Audit:** `0` secret/key pattern hits; zero `.pt`, `.ckpt`, `.parquet`, `.sqlite`, `.env`, or raw FireProtDB/ThermoMutDB data files in git.
2. **Clean-Clone Python Suite (zero local `artifacts/`):** `29 passed, 7 skipped` in `6.15 s` (`7` artifact-dependent skips behave cleanly when weights/processed parquets/demo fixtures are absent).
3. **Clean-Clone Frontend Build & Safety Tests (`%TEMP%\enzystab_clean_clone\frontend`):** `npm ci` (`310` packages + local Mol* `postinstall`), `tsc --noEmit`, `next build`, and `npm test` (`3/3` pass).
4. **All 8 PRD §17.4 End-to-End Acceptance Scenarios:**
   - **Scenario 1 (Resolve & Structure Source):** `POST /api/v1/proteins/resolve` on `P00720` -> `experimental_pdb`, `2LZM`, `mapping_status=OK`.
   - **Scenario 2 (Mutation Mapping Confirmation):** `T157` confirmed (`wt_aa=T`, `auth_seq_id=157`, `chain=A`).
   - **Scenario 3 (Single Substitution + Provenance):** `T157I` returned `thermompnn=1.3657`, `spurs=1.4795`, `disagreement=0.1138`, `exploratory_coarse=True`.
   - **Scenario 4 (19-Variant Site Saturation via Worker):** `POST /api/v1/predictions/scan` (`202`, `total_variants=19`) processed by `process_one_queued_job` -> `completed_variants=19`.
   - **Scenario 5 (Ranked Table + Context):** `GET /api/v1/jobs/{job_id}/results?view=pareto_frontier` returned `19` ranked variants (`top=T157S`, `pareto_optimal=True`, conformal/OOD/catalytic distance fields present).
   - **Scenario 6 (3D Structure Alignment for Mol\*):** `GET /api/v1/structures/2LZM` served `164,966` bytes alongside verified [`MolstarViewer.tsx`](../frontend/components/MolstarViewer.tsx).
   - **Scenario 7 (Audit Reports):** `CSV`, `JSON`, and `HTML` exports for `job_id` all include `"Stability is not activity"`, provenance, and disclaimers.
   - **Scenario 8 (Reproducible Benchmark Execution):** Loaded [`ml/configs/e1_benchmark.json`](../ml/configs/e1_benchmark.json) & [`ml/configs/e2_e5_config.json`](../ml/configs/e2_e5_config.json) cleanly and executed `compute_slice_metrics` & `paired_cluster_bootstrap_diff` (`E1`, `seed=42`).

---

## 5. PRD §22 Definition of Done — Final V1 Checklist

- [x] **FireProtDB 2.0 / ThermoMutDB 2.0 ingestion & filtering documented:** `ml/data_pipeline/`, `DATA_CARD.md`, `PHASE1_GATE_B_REPORT.md`.
- [x] **Source-specific $\Delta\Delta G$ sign conversion tests pass:** `tests/test_phase0_sign_conventions.py`, `ml/models/sign_conventions.py`.
- [x] **Duplicate and conflicting measurement rules documented:** `1,285` deduped, `521` median-collapsed, `261` conflicted excluded.
- [x] **Enzyme-only dataset audit & class distribution published:** `2,092` clean muts, `85` clusters, `66.2%` `EC 3` skew warning in `DATA_CARD.md`.
- [x] **Cluster-disjoint train/calibration/test split produced and reviewed:** `53` / `20` / `12` clusters (MMseqs2 30% id / 80% cov).
- [x] **EC 1–EC 7 counts reported through filtering stages:** `PHASE1_GATE_B_REPORT.md` & `DATA_CARD.md`.
- [x] **Baseline supervised-training exposure audit completed; unknown exposure disclosed:** MegaScale + FireProt overlap audited (`MODEL_CARD.md` §4).
- [x] **Primary endpoint, comparison & slice pre-registered before test evaluation:** `E1_PREREGISTRATION.md`, `E2_E5_PREREGISTRATION.md`, `E3_E4_PREREGISTRATION.md`.
- [x] **Data leakage audit and overlap analysis completed:** Demonstrated `2×–3×` MAE inflation on overlapping clusters (`0.62–0.72` vs `2.14–2.19`).
- [x] **Model baselines pinned and run on fixed partitions:** Commits & SHA256 hashes pinned in `MODEL_CARD.md`.
- [x] **Custom head evaluated & explicitly omitted with evidence-based rationale:** Gate E `NO-GO` (`Path A` `2.1756` vs `SPURS` `2.1394`).
- [x] **Calibration, OOD and catalytic-annotation limits reported:** `M = 19 < 20` `exploratory / coarse`, `PHASE5_GATE_F_REPORT.md`.
- [x] **Final test set used only after model freeze:** Strictly enforced across Gates D/E/F.
- [x] **FASTA / UniProt / PDB resolution works:** Verified in `ml/structure/resolver.py` & API routes.
- [x] **Residue mapping visible and validated:** 3-system mapping + non-silent mismatches (`failed_variants_detail`).
- [x] **Single mutation & site-saturation workflows work:** Verified via live predictors + SQLite WAL worker.
- [x] **Full scan runs asynchronously and reports failures:** Separate `scan_worker.py` + startup crash recovery.
- [x] **3D visualization matches selected structure & mapping:** Local Mol* `4.10.0` + `/api/v1/structures/{id}`.
- [x] **Catalytic annotations show evidence source and tier:** M-CSA vs UniProt curated vs homology ECO + HETATM filtering.
- [x] **Uncertainty/OOD warnings appear when applicable:** Conformal bands + sequence/embedding OOD + disagreement flags.
- [x] **CSV, JSON and HTML reports export required provenance (PDF deferred P1):** Verified in `reporting.py`.
- [x] **Offline demo fixture pack works with network disabled:** `EC 1–4` demo fixtures verified with external `httpx` hard-blocked.
- [x] **"Stability is not activity" disclaimer visible:** Enforced in UI, API, and exports (`frontend_logic.test.mjs`).
- [x] **Clean-clone local setup works using documented steps:** Verified in `%TEMP%\enzystab_clean_clone` (`29 passed, 7 skipped` pre-artifacts + frontend build/test pass; native Windows/WSL2 verified, Docker daemon absent on host).
- [x] **Unit, integration and E2E tests pass:** Latest full post-edit test run reported below.
- [x] **Model/data license audit complete:** `THIRD_PARTY_LICENSES.md` + `artifacts/demo_fixtures/NOTICE.md`.
- [x] **Performance measured with hardware and cache state recorded:** `docs/experiments/latency_benchmark_v1.json`.
- [x] **No credentials or restricted raw assets committed:** Verified via tracked-file & regex scans (`0` hits).
- [x] **README, PRD, Architecture, Data Card, Model Card, Licenses & `docs/experiments/` current:** Verified on `main`.
- [x] **Demo uses no mandatory paid API or hosting service:** Strictly ₹0 local stack throughout V1.

---

## 6. Final Post-Edit Test Verification

- **Python Test Suite (`python -m pytest -v --tb=short` in `e:\Major_27`):** **`36 passed, 0 failed`** (`2` sklearn warnings, `288.00 s` including live ThermoMPNN + SPURS + Offline Demo Pack + SQLite WAL persistent worker integration tests).
- **Frontend Verification (`cd frontend && npm run typecheck && npm run build && npm test`):** **`tsc --noEmit` (exit 0)**, **`next build` (compiled in `3.9 s`, exit 0)**, **`npm test` (`3/3` pass, exit 0)**.
