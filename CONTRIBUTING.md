# Contributing to EnzyStab V1

Thank you for contributing to **EnzyStab V1**. Every contribution must preserve EnzyStab's scientific integrity, leakage controls, licensing boundaries, and reproducibility guarantees defined in [EnzyStab_PRD_v1.1.md](EnzyStab_PRD_v1.1.md).

## 1. Scientific & Licensing Rules

1. **Zero Restricted Dataset Commits:** Never commit raw or derived experimental measurement rows from `FireProtDB 2.0` or `ThermoMutDB 2.0` (`artifacts/`, `data/raw/`, `.parquet`, `.db`, `.sqlite`, `.ckpt`, `.pt`). See [THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md) and [DATA_CARD.md](DATA_CARD.md).
2. **Preserve Leakage Boundaries:** Do not train, tune, or select models using the frozen `calibration` (`20` clusters) or `test` (`12` clusters) partitions. Any new experiment on `test` requires a committed pre-registration file in `docs/experiments/` before execution.
3. **Preserve Original Proposal Artifacts:** Keep the original project `.docx` proposals and `EnzyStab_PRD_v1.1.md` unmodified.
4. **Honest Safety & Calibration Disclaimers:**
   - Never strip *"Stability is not activity"* from UI components, API responses, or exported reports.
   - Retain `exploratory / coarse` (`M = 19 < 20`) conformal labeling until an expanded independent calibration set reaches `M >= 20`.
   - Do not use prohibited clinical/causal claims (`guaranteed`, `safe to mutate`, `will stabilize`, `preserves activity`) — enforced by `frontend/tests/frontend_logic.test.mjs`.

## 2. Environment & Code Style

- Keep predictor environments strictly isolated (`requirements-core.txt` for Python 3.13 + FastAPI + Biotite; separate Python 3.12 virtualenvs for `ThermoMPNN` and `SPURS` invoked via subprocess JSON adapters).
- Keep the V1 ₹0 local architecture clean: SQLite WAL + standalone `scan_worker.py` + FastAPI + Next.js. Do not introduce PostgreSQL, Redis, Celery, or paid third-party APIs into V1 branches.
- Write type-checked Python (`backend/`, `ml/`) and strict TypeScript (`frontend/`).

## 3. Required Pre-PR Verification Checklist

Before committing or opening a PR, run all automated checks from the repository root:

```powershell
# Backend & ML test suite (offline/unit/API/worker/conformal/OOD)
pytest -v

# Frontend static checks, production build, and PRD safety assertion test
cd frontend
npm run typecheck
npm run build
npm test
```

If you modify API contracts, database tables, or offline demo fixtures, also regenerate and verify `artifacts/demo_fixtures/` via `python scripts/build_demo_fixtures.py` (making sure zero experimental database rows are written to `artifacts/demo_fixtures/`).
