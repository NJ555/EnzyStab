# Phase 0 — Environment, Licensing & Baseline Feasibility Report (Gate A)

**Date:** 2026-12-01  
**Project:** EnzyStab V1 (Source of truth: [EnzyStab_PRD_v1.1.md](../EnzyStab_PRD_v1.1.md))  
**Gate A Decision:** **PASS (with documented environment actions before Phase 1/3)**

---

## 1. Deliverables Completed

| Deliverable | Artifact / Evidence | Status |
|---|---|---|
| Safe Git Baseline | Initialized Git repo on `main` (`c92f87c`) preserving all 3 original `.docx` / `.md` files untouched | Done |
| Repository Skeleton | PRD §19.2 layout (`frontend/`, `backend/`, `ml/`, `notebooks/`, `scripts/`, `tests/`, `docs/`, `artifacts/`) + `.gitignore`, `.env.example`, `pyproject.toml`, `README.md` | Done |
| Hardware & Software Inventory | Measured local Windows 11, CPU, RAM, storage, Python/Node/Git/WSL2/Docker status in [PHASE0_ENV_AND_DEPENDENCIES.md](PHASE0_ENV_AND_DEPENDENCIES.md) | Done |
| Licensing Audit | Verified code, checkpoint, dataset, and binary terms in [THIRD_PARTY_LICENSES.md](../THIRD_PARTY_LICENSES.md) | Done |
| Pinned Dependency & Env Plan | Isolated `requirements-core.txt`, `requirements-thermompnn.txt`, and manifest adapter contract | Done |
| Reproducible Baseline Inference | Isolated **ThermoMPNN** subprocess adapter (`ml/adapters/thermompnn_adapter.py` + `ml/adapters/thermompnn_runner.py`) running on local CPU (`torch==2.5.1+cpu`) | Done |
| ΔΔG Sign & Unit Verification | Canonical normalizer (`ml/models/sign_conventions.py`) + 5 unit tests covering FireProtDB, ThermoMutDB sign inversion, MegaScale, ThermoMPNN, and SPURS | Done |
| Published Reference Reproduction | Reproduced `examples/ThermoMPNN_inference_2OCJ.csv` across all **3,880** rows (`max_abs_diff = 0.000597 kcal/mol`) | Done |

---

## 2. Hardware & Software Feasibility Summary

- **Machine:** Windows 11 (`10.0.26300-SP0`), Intel Core i5-1155G7 @ 2.50 GHz (8 logical cores), **15.65 GB RAM** (~4.67 GB free during audit), Intel Iris Xe integrated GPU (**no NVIDIA CUDA GPU**).
- **Storage:** `C:` 149.25 GB free, `D:` 41.46 GB free, `E:` 20.64 GB free.
- **Installed:** Git `2.47.1`, Python `3.13.1` (default), `3.12.0` (`py -3.12`), `3.11.9` (`py -3.11`), Node.js `v22.13.1`, npm `11.0.0`, WSL2 kernel `2.6.1.0`.
- **Missing / Deferred:**
  - **WSL2 Ubuntu distro:** WSL2 kernel is present, but no Linux distro is installed yet (`wsl -l -v`). Needed before Phase 1/3 **MMseqs2** clustering.
  - **Docker Desktop:** Not installed yet; not blocking Phase 1–5 research, needed for Phase 7 Docker Compose deliverable.
  - **NVIDIA GPU:** Absent locally. Local CPU handles ThermoMPNN (~8.3 s inference on 2OCJ full chain), Biotite, FastAPI, SQLite, and scikit-learn. Larger batch runs (SPURS with ESM-2 650M, ESM-2 embeddings) will use free Kaggle/Colab GPU notebooks or small-batch CPU runs.

---

## 3. Baseline Reproduction & Sign-Convention Verification

### 3.1 ThermoMPNN `2OCJ` (Chain A) Published Reference Check

- **Pinned Repo:** `Kuhlman-Lab/ThermoMPNN` commit `370f76ec2bd929f7425e311d8df04a0d094990f` (MIT)
- **Checkpoint:** `models/thermoMPNN_default.pt` (SHA256: `af449118ccfb4e34971d802321907ed82a8a035ae80f055bf8fc56009a4a838a`)
- **Runtime Environment:** Isolated `artifacts/envs/thermompnn` (Python 3.12.0, `torch==2.5.1+cpu`, `cpu`)
- **Measured Timings (CPU):**
  - Model checkpoint load: `0.6198 s`
  - Chain SSM inference (3,880 variants): `8.2645 s`
  - End-to-end subprocess invocation (incl. Python/PyTorch cold import): `29.9162 s`
- **Numerical Agreement vs. Published `examples/ThermoMPNN_inference_2OCJ.csv`:**
  - Matched rows: **3,880 / 3,880**
  - Mean absolute difference: **`0.000102 kcal/mol`**
  - Max absolute difference: **`0.000597 kcal/mol`** (within expected float32 CPU vs. upstream CUDA precision tolerance)
- **Sign-Orientation Controls Observed:**
  - `pos 4 Q→P`: `+1.4316 kcal/mol` (published `+1.4315`, Destabilizing)
  - `pos 5 K→E`: `-0.4506 kcal/mol` (published `-0.4507`, mild stabilizing / near-neutral)
  - `pos 0 S→S`: `0.0000 kcal/mol` (published `0.0`, wild-type control)

### 3.2 Automated Test Results (`pytest -v`)

All **7 / 7** Phase 0 tests passed in `46.97 s`:
- `tests/test_phase0_sign_conventions.py` (5 passed): adapter multiplier registry, inclusive `[-0.5, +0.5]` class thresholds, ThermoMutDB sign-inversion controls, FireProtDB/ThermoMPNN reference controls, NaN/Inf/unknown-source rejection.
- `tests/test_phase0_thermompnn_integration.py` (2 passed): full 3,880-row `2OCJ` reference reproduction (`< 1e-3 kcal/mol` tolerance) and single-mutation `list` mode + wild-type mismatch rejection.

---

## 4. Blockers, Risks & Mitigations

| Item | Severity | Status / Plan |
|---|---|---|
| **No WSL2 Linux distro installed** | Medium (blocks Phase 1/3 MMseqs2) | Install Ubuntu on WSL2 (`wsl --install -d Ubuntu`) and `mmseqs2` before Phase 1 clustering. |
| **No local NVIDIA GPU + ~4.7 GB free RAM** | Medium | ThermoMPNN runs smoothly on CPU; SPURS (`esm2_t33_650M_UR50D`) requires ~2.6 GB+ weights/activations—run SPURS batch benchmarks on free Colab/Kaggle GPU or after closing background RAM consumers. |
| **FireProtDB 2.0 non-commercial terms** | High (compliance) | Keep raw FireProtDB downloads inside gitignored `artifacts/` / `data/raw/`; never redistribute bulk dumps; cite Musil et al. (`10.1093/nar/gkaf1211`). |
| **Foldseek GPL-3.0 license** | Medium | Only invoke as an external CLI subprocess if Path B SaProt-35M is selected in Phase 4; never link or bundle binaries. |
| **ThermoMPNN training overlap with FireProt/MegaScale** | Critical (scientific) | `Kuhlman-Lab/ThermoMPNN/dataset_splits/` includes `fireprot_splits.pkl`, `mega_splits.pkl`, and `megascale_vs_fireprot_homologues.m8`, enabling direct Phase 1 exposure auditing. |

---

## 5. Gate A Decision

**Gate A: PASS.**  
Legal/licensing terms are audited, the repository and isolated adapter contract are established, sign normalization is unit-tested, and **ThermoMPNN** reproduces its published `2OCJ` reference predictions on local CPU hardware at `₹0` cost. Ready for **Phase 1 (Task 2): Dataset Audit & Feasibility** upon user review.
