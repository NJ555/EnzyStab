# EnzyStab — Enzyme-Aware Mutation Prioritization & Stability Intelligence Platform

> **Scientific Disclaimer:** No prediction from EnzyStab is experimental confirmation, proof of activity retention, or a substitute for laboratory validation. **Stability is not activity.**

## Current Status: Phase 0 (Environment, Licensing & Baseline Feasibility)

- **Technical Specification:** [EnzyStab_PRD_v1.1.md](EnzyStab_PRD_v1.1.md)
- **Project Proposal:** [Enzyme Stability Mutation Prediction Proposal.docx](Enzyme%20Stability%20Mutation%20Prediction%20Proposal.docx)
- **Phase 0 Deliverables:**
  - [THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md) — Code, checkpoint, dataset, and binary license ledger
  - [docs/PHASE0_ENV_AND_DEPENDENCIES.md](docs/PHASE0_ENV_AND_DEPENDENCIES.md) — Hardware/software inventory and pinned isolated-environment plan
  - [docs/PHASE0_GATE_A_REPORT.md](docs/PHASE0_GATE_A_REPORT.md) — Baseline inference verification, sign-convention tests, and Gate A decision

## Repository Layout

```text
EnzyStab/
├── frontend/       # Next.js + React + TypeScript + Mol* UI (Phase 6)
├── backend/        # FastAPI + Pydantic + SQLite WAL + persistent worker (Phase 2/6)
├── ml/             # Data pipeline, Biotite structure/context, adapters, evaluation
├── notebooks/      # Exploratory audits and error analysis
├── scripts/        # CLI utilities and reproducible pipeline runners
├── tests/          # Unit, integration, and scientific regression tests
├── docs/           # Phase reports, architecture, experiments, case studies
└── artifacts/      # Gitignored local caches, isolated envs, and downloaded weights
```
