# EnzyStab V1 — B.Tech Major Project Thesis Report Outline

**Project Title:** *EnzyStab V1: Leakage-Controlled, Uncertainty-Calibrated, Functional-Context-Aware Workbench for Enzyme Point-Mutation Stability Triage*  
**Candidate:** Neeraj Jayaswal (`23111032`) — B.Tech Biotechnology  
**Baseline Release Tag:** `v1.0.0-enzystab-v1` (commit `c0b6d79`) | **Governing PRD:** [`EnzyStab_PRD_v1.1.md`](../EnzyStab_PRD_v1.1.md)

Every chapter section below maps directly to verified source files, gate reports, frozen experiment JSONs, and rendered `300 DPI` figures already committed in this repository—eliminating guesswork when drafting the final thesis PDF/DOCX.

---

## Front Matter & Declarations

- **Abstract:** Concise summary (`~250–300` words) grounded in [`README.md`](../README.md) & [`docs/INTERVIEW_PREP_SUMMARY.md`](INTERVIEW_PREP_SUMMARY.md) §1: `2,092` clean muts / `85` 30%-id clusters -> `2×–3×` overlap error gap -> `SPURS` (`2.1394`) vs `ThermoMPNN` (`2.1925`) parity + `14×` CPU efficiency -> Gate E `NO-GO` (`2.1756`) -> `M=19 < 20` exploratory conformal (`95.73%` test coverage) & OOD ($\rho = -0.4330$) -> E3 active-site/oligomer audit (`21,992` crystal additives excluded) -> Full-stack `₹0` workbench (`36/36` tests).
- **Certificate / Declaration / Ethics & Licensing Statement:** Cite [`THIRD_PARTY_LICENSES.md`](../THIRD_PARTY_LICENSES.md) and [`artifacts/demo_fixtures/NOTICE.md`](../artifacts/demo_fixtures/NOTICE.md) confirming zero raw `FireProtDB 2.0` / `ThermoMutDB 2.0` row redistribution.
- **Abbreviations & Nomenclature:** $\Delta\Delta G$ (`< 0 kcal/mol = stabilizing`), `rSASA`, $\Delta\text{rSASA}_{\text{interface}}$, `OOD`, `EC 1–EC 7`, `M-CSA`, `ECO`, `WAL`, `SIFTS`, `pLDDT`, `MAE`, `PR-AUC`, `MCC`.

---

## Chapter 1 — Introduction

| Section | Core Content & Citations | Primary Repo References |
|---|---|---|
| **1.1 Industrial & Biocatalytic Motivation** | Need for thermostable engineered enzymes in bioprocessing vs experimental saturation screening cost. | `Enzyme Stability Mutation Prediction Proposal.docx`, PRD §1 |
| **1.2 Failure Modes of Naive $\Delta\Delta G$ Tools** | Homology & supervised overlap inflation (`2×–3×`), sign polarity contradictions, UniProt-to-PDB residue numbering shifts, monomer blindness to oligomer interfaces & buffer HETATMs, and the *stability-activity trade-off*. | [`docs/INTERVIEW_PREP_SUMMARY.md`](INTERVIEW_PREP_SUMMARY.md) §2, [`docs/PHASE1_GATE_B_REPORT.md`](PHASE1_GATE_B_REPORT.md) |
| **1.3 Problem Statement & V1 Scope Boundaries** | Explicit P0 delivery vs P1/P2 deferrals (`₹0` budget, single-point $\Delta\Delta G$, PDF deferred P1, no epistasis/wet-lab DB/auth in V1). | [`EnzyStab_PRD_v1.1.md`](../EnzyStab_PRD_v1.1.md) §1–§4 |
| **1.4 Summary of Contributions & Gate Governance** | Phases 0–7 gated lifecycle (Gates A–H) ensuring pre-registered validation before product integration. | [`docs/PHASE7_GATE_H_REPORT.md`](PHASE7_GATE_H_REPORT.md) §5 |

---

## Chapter 2 — Literature Review & Baseline Audit

| Section | Core Content & Citations | Primary Repo References |
|---|---|---|
| **2.1 Empirical Thermodynamic Databases** | `FireProtDB 2.0` (manual vs high-throughput `MegaScale` / `Domainome` blocks) and `ThermoMutDB 2.0` (legacy vs 2026 additions). | [`DATA_CARD.md`](../DATA_CARD.md), [`ml/data_pipeline/`](../ml/data_pipeline/harmonize_and_audit.py) |
| **2.2 Physics, PLM & Inverse-Folding Stability Predictors** | Contrast sequence-only `ESM-2`, tabular physicochemical descriptors, and 3D inverse-folding architectures (`ProteinMPNN` -> `ThermoMPNN`, `SPURS`), plus explicit `SaProt`/`Foldseek` GPL/install boundary rationale. | [`MODEL_CARD.md`](../MODEL_CARD.md) §1, [`docs/PHASE0_GATE_A_REPORT.md`](PHASE0_GATE_A_REPORT.md), [`docs/PHASE4_GATE_E_REPORT.md`](PHASE4_GATE_E_REPORT.md) §3 |
| **2.3 Functional Annotation & Structure Resources** | `wwPDB` (`CC0`), `AlphaFold DB` (`CC BY 4.0`), `UniProtKB` ECO evidence ontology, `SIFTS` residue mapping, `M-CSA`, and `Biotite` biological-assembly geometry. | [`THIRD_PARTY_LICENSES.md`](../THIRD_PARTY_LICENSES.md), [`ml/structure/`](../ml/structure/annotations.py) |
| **2.4 Conformal Prediction & Group Exchangeability in Protein Engineering** | Why correlated deep mutational scanning clusters violate row-level conformal assumptions; cluster-level (`M = 19 < 20` exploratory) guarantees and OOD limits. | [`ml/calibration/uncertainty.py`](../ml/calibration/uncertainty.py), [`docs/experiments/E3_E4_PREREGISTRATION.md`](experiments/E3_E4_PREREGISTRATION.md) |

---

## Chapter 3 — Dataset Construction, Harmonization & Leakage Controls (Phases 0–1)

| Section | Core Content & Exact Tables / Figures | Primary Repo References |
|---|---|---|
| **3.1 Canonical Sign Normalization & Verification** | `< 0 kcal/mol = stabilizing` rule, source-specific multipliers, `2OCJ` reference reproduction (`max_abs_diff = 0.000597 kcal/mol`), and automated sign-inversion unit tests. | [`ml/models/sign_conventions.py`](../ml/models/sign_conventions.py), [`tests/test_phase0_sign_conventions.py`](../tests/test_phase0_sign_conventions.py) |
| **3.2 Multi-Source Ingestion & Hygiene Rules** | Traceable `EC 1–7` extraction, removal of `8,142,376 + 1,183,342` Domainome & `604,920` MegaScale proxy records, `112` `EFFECT_SIGN_CONFLICT` rows, `978` unverified 2026 rows, `2,464` WT/offset mismatches, `1,285` dupes, and `261` conflicted replicate groups (`> 1.0 kcal/mol`). | [`docs/PHASE1_GATE_B_REPORT.md`](PHASE1_GATE_B_REPORT.md) §2, [`ml/data_pipeline/thermomutdb_ingest.py`](../ml/data_pipeline/thermomutdb_ingest.py) |
| **3.3 WSL2 MMseqs2 Clustering & Disjoint Splitting** | Setup (`Ubuntu 26.04.1 LTS`, `mmseqs2 18-8cc5c+ds-1`, `--min-seq-id 0.3 -c 0.8 --cov-mode 0`) -> **`85` clusters**: `train` (`53 cl / 1,697`), `calibration` (`20 cl / 269`), `test` (`12 cl / 126`). | [`docs/PHASE1_WSL2_MMSEQS2_SETUP.md`](PHASE1_WSL2_MMSEQS2_SETUP.md), [`docs/experiments/E1_split_manifest_summary.json`](experiments/E1_split_manifest_summary.json) |
| **3.4 Feasibility Gates (Gate B) & EC Skew Disclosure** | Dataset funnel + `EC 1–7` breakdown (**Figure 1**), Gate 1 & 2 `PASS`, Gate 3 `FAIL` (`14` test stabilizers), Path C `NO-GO` vs Path A `CONDITIONAL`. | **Figure:** [`fig1_data_funnel_and_ec_skew.png`](figures/fig1_data_funnel_and_ec_skew.png); [`DATA_CARD.md`](../DATA_CARD.md) |
| **3.5 Supervised-Training Exposure Audit** | `mmseqs easy-search` against `740,205` MegaScale sequences + `fireprot_splits.pkl` -> `80` MegaScale-clean / `57` joint-zero-overlap clusters (`100%` of `calibration` & `test` clean). | [`docs/PHASE1_GATE_B_REPORT.md`](PHASE1_GATE_B_REPORT.md) §3 |

---

## Chapter 4 — Structure Resolution, Functional Context & Full-Stack System Engineering (Phases 2 & 6–7)

| Section | Core Content & Diagrams | Primary Repo References |
|---|---|---|
| **4.1 System Architecture & Process Isolation** | Subprocess JSON contract isolating Python `3.12` `ThermoMPNN`/`SPURS` envs from Python `3.13` core, eliminating PyTorch/PyG/FastAPI dependency clashes. | **Diagram:** [`ARCHITECTURE.md`](../ARCHITECTURE.md) §1–§3, [`ml/adapters/`](../ml/adapters/thermompnn_adapter.py) |
| **4.2 Structure Resolution & 3-System Numbering Pipeline** | Priority order (`Upload -> RCSB Biological Assembly -> AlphaFold DB -> Blocked Seq-Only`), `Biotite 1.8.0` parsing, explicit `(chain_id, auth_seq_id, ins_code)` mapping, and non-silent `failed_variants_detail` reporting. | **Diagram:** [`ARCHITECTURE.md`](../ARCHITECTURE.md) §4, [`ml/structure/resolver.py`](../ml/structure/resolver.py), [`docs/PHASE2_GATE_C_REPORT.md`](PHASE2_GATE_C_REPORT.md) |
| **4.3 Persistence, Crash Recovery & API Contract** | FastAPI `/api/v1` endpoints, SQLite **WAL** (`busy_timeout=15000`), standalone [`scan_worker.py`](../backend/app/workers/scan_worker.py) with `recover_stale_running_jobs()`, and auditable `CSV`/`JSON`/`HTML` exports. | [`backend/app/api/v1.py`](../backend/app/api/v1.py), [`backend/app/services/reporting.py`](../backend/app/services/reporting.py) |
| **4.4 Next.js Researcher Interface, Mol\* Viewer & Offline Demo Pack** | 6-screen interactive dashboard (`Risk-Aware Pareto`, `Stability-First`, `Evidence-First`), custom Pareto plot, local `molstar@4.10.0`, PRD §9.3 disclaimer tests, and `EC 1–4` zero-network demo fixtures. | [`frontend/components/`](../frontend/components/ResultsDashboard.tsx), [`docs/PHASE6_GATE_G_REPORT.md`](PHASE6_GATE_G_REPORT.md) |
| **4.5 Packaging, Launchers & Benchmark Performance** | Native `.ps1`/`.sh` launchers, Docker Compose specification (`Host Caveat`: Docker daemon absent natively verified), and measured CPU workstation timings. | [`docker-compose.yml`](../docker-compose.yml), [`docs/experiments/latency_benchmark_v1.json`](experiments/latency_benchmark_v1.json) |

---

## Chapter 5 — Scientific Experiments, Benchmarking & Model Selection (Phases 3–5)

| Section | Experiment & Key Tables / Figures | Primary Repo References |
|---|---|---|
| **5.1 Pre-Registration Governance** | Locking endpoints (`cluster_macro_mae`), `B = 10,000` cluster bootstrap, and test-set guards prior to unblinding. | [`E1_PREREGISTRATION.md`](experiments/E1_PREREGISTRATION.md), [`E2_E5_PREREGISTRATION.md`](experiments/E2_E5_PREREGISTRATION.md), [`E3_E4_PREREGISTRATION.md`](experiments/E3_E4_PREREGISTRATION.md) |
| **5.2 Experiment E1 — Baseline Benchmarking & Leakage Proof** | Common `test` (`10` cl / `117` muts): `SPURS` (`2.1394`) vs `ThermoMPNN` (`2.1925`) statistical parity ($\Delta = -0.0530$), `14×` CPU speedup, significance over Phys/ESM-2 8M, `P03958` sensitivity, and `2×–3×` exposure optimism proof. | **Figure:** [`fig2_exposure_inflation_and_e1_parity.png`](figures/fig2_exposure_inflation_and_e1_parity.png); [`E1_results.json`](experiments/E1_results.json), [`PHASE3_GATE_D_REPORT.md`](PHASE3_GATE_D_REPORT.md) |
| **5.3 Experiments E2 & E5 — Custom Stacker (`NO-GO`) & Feature Ablations** | `GroupKFold` CV selection, `Path A` ElasticNet failing to beat `SPURS` (`+0.0362 [-0.1547, +0.2587]`), `Path B` (`ESM-2 8M + Biotite`) structural gain over `Phys Ridge` (`-0.3421`) yet trailing 3D baselines, justifying Gate E `NO-GO`. | **Figure:** [`fig3_gate_e_stacker_and_e5_ablations.png`](figures/fig3_gate_e_stacker_and_e5_ablations.png); [`E2_E5_results.json`](experiments/E2_E5_results.json), [`PHASE4_GATE_E_REPORT.md`](PHASE4_GATE_E_REPORT.md) |
| **5.4 Experiment E4 — Exploratory Conformal Intervals & OOD Analysis** | `calibration` `M = 19 < 20` intervals (`±5.31 / ±5.36 kcal/mol` -> `95.73%` test coverage; `cluster_max_90` tail width cost), and sequence/ESM-2 OOD ($\rho = -0.4330, +0.3750$) outperforming shared-backbone disagreement ($\rho \approx 0$). | **Figure:** [`fig4_e4_ood_and_e3_catalytic_triage.png`](figures/fig4_e4_ood_and_e3_catalytic_triage.png) (Panel A); [`E3_E4_results.json`](experiments/E3_E4_results.json), [`PHASE5_GATE_F_REPORT.md`](PHASE5_GATE_F_REPORT.md) |
| **5.5 Experiment E3 — Catalytic, Ligand & Biological-Assembly Triage** | `89/97` (`91.8%`) benchmark annotation coverage, `21,992` solvent/buffer exclusions, top-`K` stability hazard rates (`25–100%`), and multi-view Pareto triage. | **Figure:** [`fig4_e4_ood_and_e3_catalytic_triage.png`](figures/fig4_e4_ood_and_e3_catalytic_triage.png) (Panel B); [`catalytic_audit.py`](../ml/evaluation/catalytic_audit.py) |

---

## Chapter 6 — Biological Case Studies & Software Validation

| Section | Core Content & Evidence | Primary Repo References |
|---|---|---|
| **6.1 Case Study 1 — T4 Lysozyme (`P00720`, `2LZM`, EC 3)** | `3,078` mutants scanned (`2` crystal mismatches skipped safely); classical stabilizer `C54T` (`-0.6942 / -0.8110`, `17.42 Å` M-CSA) leads all views cleanly. | [`case_studies/P00720_T4_Lysozyme_EC3.md`](case_studies/P00720_T4_Lysozyme_EC3.md) |
| **6.2 Case Study 2 — Iron SOD (`P9WGE7`, `1IDS`, EC 1)** | 4-chain biological assembly + `4 FE` ions (`656` `HOH` filtered); `E63C` interface burial (`ΔrSASA = 0.3527`) vs safe Pareto pick `D101A` (`20.0 Å`). | [`case_studies/P9WGE7_Iron_SOD_EC1.md`](case_studies/P9WGE7_Iron_SOD_EC1.md) |
| **6.3 Case Study 3 — Carbonic Anhydrase II (`P00918`, `AF-P00918-F1`, EC 4)** | Unseen `test` cluster OOD `caution` + AlphaFold coordinates; `N67W` direct active-site hit (`0.0 Å`) vs Pareto trade-off `V222L` (`7.29 Å`) / `K39I` (`18.02 Å`). | [`case_studies/P00918_Carbonic_Anhydrase_II_EC4.md`](case_studies/P00918_Carbonic_Anhydrase_II_EC4.md) |
| **6.4 Offline Demo Verification (`Q7KIF2`, EC 2) & Automated Suite** | GST dimer (`1JLV`, `456` interface flags, `T165M`); `36/36` Python tests, frontend checks, clean-clone `29 passed / 7 skipped` (pre-artifacts), and all `8` PRD §17.4 E2E acceptance scenarios. | [`PHASE7_GATE_H_REPORT.md`](PHASE7_GATE_H_REPORT.md) §4–§6, [`tests/`](../tests/test_phase0_sign_conventions.py) |

---

## Chapter 7 — Conclusion, Honest Limitations & Future Scope

- **7.1 Synthesis of Findings:** Revisit how rigorous leakage control and honest `NO-GO` model selection produce a trustworthy scientific workbench without paid compute.
- **7.2 Limitations:** Sample size (`M = 19 < 20`), hydrolase skew (`66.2%` EC 3), low stabilizing count in test (`13` common-test), shared ProteinMPNN representation blind spots, lack of kinetic/expression/pH modeling, and *stability != activity*.
- **7.3 V2 Research Roadmap:** Cluster-disjoint calibration expansion (`M >= 30`, Mondrian EC strata), epistatic multi-mutation prediction (`ThermoMPNN-D`), direct $\Delta T_m$ and reaction-condition predictors, active wet-lab feedback integration, and optional P1 PDF export.

---

## Appendices & Bibliography

- **Appendix A — PRD §22 Definition of Done & Gate Sign-Off Matrix:** Direct reference to [`PHASE7_GATE_H_REPORT.md`](PHASE7_GATE_H_REPORT.md) §5 (all 30 checklist items).
- **Appendix B — Reproducibility Commands, Environment Versions & Checksums:** Pinned commits/SHA256s from [`MODEL_CARD.md`](../MODEL_CARD.md), [`scripts/generate_thesis_figures.py`](../scripts/generate_thesis_figures.py), and [`docs/VIVA_DEMO_RUNBOOK.md`](VIVA_DEMO_RUNBOOK.md).
- **Appendix C — Third-Party Licenses & Dataset Governance:** [`THIRD_PARTY_LICENSES.md`](../THIRD_PARTY_LICENSES.md) and [`DATA_CARD.md`](../DATA_CARD.md).
- **Bibliography / References:** Seed directly from [`CITATION.cff`](../CITATION.cff) (Dieckhaus et al. 2024 *PNAS* ThermoMPNN; Luo 2025 SPURS; Kunzmann & Hamacher 2023 *BMC Bioinformatics* Biotite; FireProtDB 2.0 2025; ThermoMutDB 2021 *NAR*; Steinegger & Söding MMseqs2; Lin et al. ESM-2; Ribeiro et al. M-CSA; wwPDB / UniProt / AlphaFold DB / Mol\*).
