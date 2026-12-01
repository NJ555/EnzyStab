# Phase 0 — Hardware, Software & Pinned Dependency Plan

**Audit Date:** 2026-12-01  
**Target Budget:** ₹0 mandatory spend (local laptop + free-tier notebooks only when GPU is needed)

---

## 1. Local Hardware & OS Inventory

| Resource | Measured Value | Implication for EnzyStab V1 |
|---|---|---|
| **OS** | Windows 11 (`Windows-11-10.0.26300-SP0`) | Native dev works for Python/FastAPI/Next.js/ThermoMPNN; Linux/WSL2 Ubuntu needed for MMseqs2/Foldseek |
| **CPU** | 11th Gen Intel Core i5-1155G7 @ 2.50 GHz (8 logical threads) | Sufficient for API, SQLite worker, Biotite, sklearn, and lightweight CPU inference |
| **RAM** | 15.65 GB Total (~4.67 GB free during audit) | Tight for 650M-parameter models (SPURS uses ESM-2 650M); comfortable for ThermoMPNN (~39 MB) and compact ML heads |
| **GPU / VRAM** | Intel Iris Xe Graphics only (**No NVIDIA CUDA GPU**) | All local PyTorch runs on CPU; heavy GPU tasks (SPURS full-dataset sweep, ESM-2 650M batch embeddings) must use free Kaggle/Colab GPU or CPU-scaled subsets |
| **Storage** | `C:` 149.25 GB free / 359.95 GB; `D:` 41.46 GB free; `E:` 20.64 GB free | Workspace is on `E:` (20.64 GB free). Large raw datasets/checkpoints should be monitored and kept lightweight or stored on `C:` if needed |

---

## 2. Software & Tooling Inventory

| Tool | Installed Status | Version / Path | Gap / Action Needed |
|---|---|---|---|
| **Git** | Installed | `2.47.1.windows.2` | Initialized repo baseline at `e:\Major_27` |
| **Python 3.13** | Installed (default) | `3.13.1` (`C:\Python313\python.exe`) | Good for core API/tests (`fastapi 0.115.6`, `pydantic 2.10.4`, `scikit-learn 1.9.1`, `pandas 3.0.5` present globally), though isolated venvs will be used |
| **Python 3.12** | Installed | `3.12` (`py -3.12`) | Recommended for isolated `ThermoMPNN` CPU venv (`torch 2.5.1+cpu` compatible) |
| **Python 3.11** | Installed (Store) | `3.11.9` (`py -3.11`) | Available fallback if needed |
| **Node.js / npm** | Installed | Node `v22.13.1`, npm `11.0.0` | Ready for Next.js + TypeScript + Mol* frontend in Phase 6 |
| **WSL2** | Kernel installed, **no distro** | WSL `2.6.1.0`, kernel `6.6.87.2-1` | **Blocker for Phase 1/3 MMseqs2:** must install Ubuntu in WSL2 (`wsl --install -d Ubuntu`) before Phase 1/3 clustering |
| **Docker** | **Not installed** | — | Needed before Phase 7 Docker Compose deliverable; native local run works until then |
| **Conda / uv / poetry** | **Not installed** | — | Standard `python -m venv` + pinned `requirements*.txt` satisfies environment isolation with zero extra tooling |
| **MMseqs2 / Foldseek** | **Not installed** | — | Install MMseqs2 inside WSL2 Ubuntu (or run Phase 1 clustering in WSL2/Colab) |

---

## 3. Isolated Model-Environment Plan

Per PRD §13.2, predictors MUST NOT share one monolithic Python environment:

| Environment | Python | Purpose | Key Pinned Dependencies | Execution Mode |
|---|---|---|---|---|
| `enzystab-core` (`.venv`) | Python 3.12 / 3.13 | FastAPI, SQLite worker, Biotite, data pipeline, evaluation, stacker/calibration | `fastapi`, `pydantic`, `sqlalchemy`, `biotite`, `pandas`, `numpy`, `scipy`, `scikit-learn`, `pytest`, `httpx` | Local CPU |
| `thermompnn-env` (`artifacts/envs/thermompnn`) | Python 3.12 | Isolated **ThermoMPNN** inference adapter (`Kuhlman-Lab/ThermoMPNN` @ `370f76ec2bd`) | `torch==2.5.1+cpu`, `pytorch-lightning`, `torchmetrics`, `biopython`, `omegaconf`, `pandas`, `numpy`, `tqdm`, `joblib` | Subprocess via JSON manifest |
| `spurs-env` (WSL2 / Kaggle / Colab or separate venv) | Python 3.11 | **SPURS** inference (`luo-group/SPURS` `fix/py311-inference-beta`) | `torch>=2.3`, `fair-esm>=2.0.0`, `e3nn>=0.5.6`, `fairscale>=0.4.13`, `huggingface_hub`, `omegaconf`, `biopython`, `einops` | Subprocess / batch artifact export (note: loads ESM-2 650M, ~2.6 GB RAM; GPU notebook recommended for large benchmark sweeps) |
| `esm2-env` (conditional Phase 4) | Python 3.12 | Frozen **ESM-2** sequence-only baseline (`esm2_t6_8M` / `esm2_t12_35M` / `esm2_t30_150M` scaled to RAM) | `torch+cpu`, `fair-esm` or `transformers` | Local CPU for small checkpoints; Colab/Kaggle GPU for larger |
| `wsl2-bio` (WSL2 Ubuntu) | Linux | **MMseqs2** (MIT) sequence clustering & exposure audit; optional **Foldseek** (GPL-3.0) if SaProt is pursued | `mmseqs2`, optional `foldseek` | CLI invoked from pipeline |

---

## 4. Handoff Contract Between Core Orchestrator and Model Adapters

- **Input manifest (`request.json`):** `run_id`, `protein_id`, `pdb_path`, `chain_id`, `numbering_mode`, `mutations[]`, `model_version`.
- **Output manifest (`result.json` + `predictions.csv`/`.parquet`):** `adapter_name`, `repo_commit`, `checkpoint_hash`, `raw_unit`, `raw_sign_convention`, `source_sign_multiplier`, `elapsed_seconds`, `device`, `predictions[]` with `ddg_raw` and `ddg_enzystab_kcal_mol`.
