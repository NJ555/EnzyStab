# EnzyStab V1 — Leakage-Controlled, Functional-Context-Aware Enzyme Mutation Stability Workbench

**Author:** Neeraj Jayaswal (`23111032`, B.Tech Major Project)  
**Governing Spec:** [EnzyStab_PRD_v1.1.md](EnzyStab_PRD_v1.1.md) | **Architecture:** [ARCHITECTURE.md](ARCHITECTURE.md) | **Data Card:** [DATA_CARD.md](DATA_CARD.md) | **Model Card:** [MODEL_CARD.md](MODEL_CARD.md)

EnzyStab V1 is an open-source, ₹0-budget scientific workbench for ranking candidate single-point mutations in enzymes ($\Delta\Delta G$, `< 0 kcal/mol = stabilizing`) while accounting for **30%-identity cluster leakage**, **supervised-training overlap**, **exploratory cluster-aware conformal uncertainty (`M = 19 < 20`)**, **sequence/embedding OOD signals**, and **catalytic/ligand/oligomer interface risks**.

> **Mandatory Scientific Disclaimer (PRD §5.4):**  
> **Stability is not activity.** Predicted $\Delta\Delta G$ estimates reflect thermodynamic or thermal stability signals only and do **not** predict catalytic turnover, substrate binding, expression level, or folding kinetics. Functional proximity flags (`M-CSA`, `UniProt`, `HETATM`, oligomer interfaces) are descriptive warnings; absence of annotation never guarantees safety or preserved function.

---

## 1. Key Capabilities (V1 Delivered)

- **Side-by-Side Structure-Based Predictors (`MIT`):** Isolated subprocess inference for **SPURS** (`70cbb99af5c`) and **ThermoMPNN** (`370f76ec2bd`) with canonical sign normalization (`< 0 = stabilizing`, `kcal/mol`) and explicit inter-model disagreement (`|SPURS - ThermoMPNN|`). Following pre-registered **Experiment E2 (`NO-GO`)**, EnzyStab V1 intentionally avoids forced consensus stacking.
- **Structure Resolution & Biological Assembly (`Biotite 1.8.0`):** Supports `.pdb`/`.cif` upload (50 MB limit), RCSB PDB (biological assembly priority + asymmetric fallback), AlphaFold DB fallback (`AF-*-F1`), explicit `input_sequence` / `canonical_uniprot` / `pdb_author` (`chain_id`, `auth_seq_id`, `ins_code`) numbering reconciliation, and `21,992` solvent/crystallization buffer entities filtered out cleanly.
- **Exploratory Conformal Calibration & OOD Guardrails (`E4`):** Cluster-aware calibration (`M = 19` common-eligible clusters / `255` mutations, labeled **`exploratory / coarse (M = 19 < 20)`**) plus `nearest_train_seq_id` and `esm2_cosine_dist` OOD risk bands with explicit `insufficient_evidence` abstention.
- **Catalytic, Ligand & Interface Audit (`E3`):** Annotates distance to `M-CSA` curated active sites, `UniProtKB` ECO evidence tiers, biological cofactors/metals, and oligomeric assembly $\Delta\text{rSASA}_{\text{interface}}$.
- **Full-Stack Product & Offline Demo Pack (`₹0` Local Stack):** FastAPI (`/api/v1`), persistent SQLite WAL job queue (`scan_worker.py` with crash recovery), Next.js `15` + React `18` + TypeScript + local **Mol\* `4.10.0`** 3D viewer across 6 screens, `CSV`/`JSON`/`HTML` exports, and a zero-network **EC 1–EC 4 Offline Demo Pack** (`P9WGE7`, `Q7KIF2`, `P00720`, `P00918`).

---

## 2. Scientific Benchmark Highlights (E1–E5)

- **Cluster-Disjoint Clean Dataset (`DATA_CARD.md`):** Harmonized `FireProtDB 2.0` + `ThermoMutDB 2.0` -> **`2,092`** unique clean enzyme single-point mutations (`97` sequences, **`85`** MMseqs2 30%-identity clusters: `train` `53`, `calibration` `20`, `test` `12`; `66.2%` `EC 3` skew disclosed).
- **Primary Unseen-Enzyme Comparison (`E1`, untouched zero-overlap `common_test`, `10` clusters / `117` muts):**
  - `SPURS`: cluster-macro MAE **`2.1394`** `[0.8788, 3.8500]`, Spearman $\rho = 0.4118$, PR-AUC `0.6642`.
  - `ThermoMPNN`: cluster-macro MAE **`2.1925`** `[0.9569, 3.9154]`, Spearman $\rho = 0.4602$, PR-AUC `0.5739`.
  - Paired cluster bootstrap difference ($\Delta\text{MAE} = -0.0530$, `95% CI [-0.2713, +0.1051]`): **statistical parity**, while ThermoMPNN runs **~14× faster on CPU** (`0.53 s` vs `7.52 s` median) and uses **~3× less RAM** (`1,868 MB` vs `5,684 MB`).
- **Overlap Optimism Finding:** Evaluating on MegaScale-overlapping clusters (`5` clusters, `149` muts) lowers MAE to `0.6218–0.7176`, understating unseen-enzyme error by **2×–3×**.
- **Custom Model Gate E (`NO-GO`):** `Path A` (`ElasticNet` on MegaScale-unexposed `train`) obtained `2.1756` MAE vs SPURS `2.1394` ($\Delta = +0.0362$, CI crossing zero); `Path B` (`ESM-2 8M + Biotite`) reached `2.4355` MAE (`9/95`).
- **Conformal & OOD (`E4`):** `cluster_single_rep_90` (`±5.3131 / ±5.3643 kcal/mol`) achieved **`95.73%` (`112/117`)** untouched mutation coverage; `nearest_train_seq_id` ($\rho = -0.4330$) and `esm2_cosine_dist` ($\rho = +0.3750$) tracked unseen error far better than shared-backbone disagreement ($\rho \approx 0$).

---

## 3. Quick Start

### Option A — Native Local Launch (Windows / macOS / Linux)

1. **Install Core Python (`>=3.11`) & Node (`>=20`) Dependencies:**
   ```powershell
   copy .env.example .env
   pip install -r requirements-core.txt
   cd frontend
   npm ci
   npm run build
   cd ..
   ```
   *(Optional live inference: provision isolated Python 3.12 virtual environments from `requirements-thermompnn.txt` and `requirements-spurs.txt` and configure `ENZYSTAB_THERMOMPNN_*` / `ENZYSTAB_SPURS_*` in `.env`.)*

2. **Build the License-Cleared Offline Demo Pack (if `artifacts/demo_fixtures/` is not yet present):**
   ```powershell
   python scripts/build_demo_fixtures.py
   ```

3. **Start API + Persistent Worker + Frontend UI (One Command):**
   - **Windows PowerShell:**
     ```powershell
     .\scripts\start_local.ps1
     ```
   - **macOS / Linux / WSL2:**
     ```bash
     bash scripts/start_local.sh
     ```
   Open [http://localhost:3000](http://localhost:3000) (API docs at [http://127.0.0.1:8000/docs](http://127.0.0.1:8000/docs)).

### Option B — Docker Compose (`api` + `worker` + `frontend`)

```bash
cp .env.example .env
docker compose up --build
```
`docker-compose.yml` mounts `./artifacts:/app/artifacts` across `api`, `worker`, and `frontend` using SQLite WAL (`db/enzystab.sqlite3`), with zero PostgreSQL or Redis services. *(Note: `docker compose` files are provided and validated syntactically; local workstation verification on this machine ran natively because Docker Desktop is not installed on the Windows host.)*

---

## 4. Measured Reference-Laptop Latencies (CPU-Only)

Measured on Windows 11 (`Intel Core i5-1155G7 @ 2.50 GHz`, `15.65 GB RAM`, CPU-only — [`docs/experiments/latency_benchmark_v1.json`](docs/experiments/latency_benchmark_v1.json)):

| Operation | Measured Timing | Notes |
|---|---|---|
| `GET /api/v1/health` | `P50 5.05 ms` (`P95 17.19 ms`) | `n = 15` |
| Cached protein resolve (`P00720`, `164` aa) | **`P50 192.62 ms`** (`P95 276.14 ms`) | `n = 5`, `< 500 ms` target met |
| Single mutation cold (`SPURS` + `ThermoMPNN`) | `36.98 s` (`36,980.91 ms`) | CPU subprocess execution |
| Single mutation warm cache | **`P50 583.73 ms`** (`P95 596.90 ms`) | `n = 5`, ~63× cache speedup |
| Live `19`-mutant site saturation | HTTP `202` `173.07 ms`; worker `36.75 s` | SQLite WAL async queue |
| Offline Demo Pack (`3,078–4,940` muts, `EC 1–4`) | `149.76–243.96 ms` load; `143.12–247.92 ms` Pareto-200 | Zero outbound HTTP |
| Full-scan exports (`CSV` / `JSON` / `HTML`) | `P50 189.23 ms` / `195.60 ms` / `113.56 ms` | Includes reproducibility footer |

---

## 5. Verification, Licensing & Documentation Index

- **Automated Verification:** Run `pytest -v` (backend, ML, E1–E5, worker, offline demo tests) and `cd frontend && npm run typecheck && npm run build && npm test`.
- **Phase Reports & Viva Prep:**
  - Interview / Viva Summary: [docs/INTERVIEW_PREP_SUMMARY.md](docs/INTERVIEW_PREP_SUMMARY.md)
  - Phase Gate Reports: [Gate A](docs/PHASE0_GATE_A_REPORT.md) · [Gate B](docs/PHASE1_GATE_B_REPORT.md) · [Gate C](docs/PHASE2_GATE_C_REPORT.md) · [Gate D](docs/PHASE3_GATE_D_REPORT.md) · [Gate E](docs/PHASE4_GATE_E_REPORT.md) · [Gate F](docs/PHASE5_GATE_F_REPORT.md) · [Gate G](docs/PHASE6_GATE_G_REPORT.md) · [Gate H](docs/PHASE7_GATE_H_REPORT.md)
  - Case Studies (`EC 3`, `EC 1`, `EC 4`): [P00720](docs/case_studies/P00720_T4_Lysozyme_EC3.md) · [P9WGE7](docs/case_studies/P9WGE7_Iron_SOD_EC1.md) · [P00918](docs/case_studies/P00918_Carbonic_Anhydrase_II_EC4.md)
- **Licensing & Attribution:** Strictly respects `FireProtDB 2.0` and `ThermoMutDB 2.0` redistribution limits (zero raw experimental rows committed or packaged in `artifacts/demo_fixtures/`). See [THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md) and [CITATION.cff](CITATION.cff).
