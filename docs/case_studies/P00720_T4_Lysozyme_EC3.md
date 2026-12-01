# Case Study 1 — T4 Lysozyme (`P00720`, EC 3.2.1.17, Hydrolase)

> **Scientific Disclaimer:** *Stability is not activity.* Predicted $\Delta\Delta G$ values, conformal intervals, and catalytic-proximity bands are research triage annotations only and never constitute proof of preserved enzyme activity or a "safe mutation."

## 1. Protein & Structural Provenance
- **UniProtKB:** `P00720` (`EC 3`, Hydrolase, `164` aa; Phase 1 split: `train`, `nearest_train_seq_id = 1.0`).
- **Resolved Structure:** Experimental RCSB PDB **`2LZM`** (chain `A`, biological assembly monomeric; `118` solvent `HOH` molecules classified as water and excluded from ligand proximity).
- **Mapping Guardrail in Action:** Full-chain saturation scanning skipped `2` engineered crystal-vs-UniProt mismatch positions (`3,078` verified single mutants scanned across `162` matching residues; strict WT verification prevents silent coordinate shifts).
- **Functional Annotations Mapped:**
  - **`M-CSA` Manually Curated (`2` sites):** Catalytic residues (`Glu11`, `Asp20`).
  - **`UniProtKB` Curated Features (`6` sites):** Binding/active sites.
  - **Scan Distance Bands (`3,078` mutants):** `114` `Direct overlap`, `893` `< 5 Å`, `722` `5–8 Å`, `1,349` `> 8 Å`.

---

## 2. Uncertainty & Top-$K$ Risk Audit
- **Agreement & Abstention:** `280 / 3,078` mutations were flagged **`insufficient_evidence`** (abstained due to high model disagreement `|SPURS - ThermoMPNN| >= 0.80 kcal/mol`). Only `1` mutation met strict consensus stabilization (`< -0.5 kcal/mol` on **both** `SPURS` and `ThermoMPNN`), reflecting that T4 lysozyme is already well-packed and heavily studied near its native optimum.
- **Top-$K$ Stability-Ranked Overlap (`SPURS` / `ThermoMPNN`):**
  - Top-5: `20%` (`1/5`) within `< 5 Å` of annotated catalytic/functional sites (`> 8 Å` for `4/5`).
  - Top-10: `10–30%` within `8 Å` (`1/10` `< 5 Å` for both).
  - Top-20: **`25–45%` (`5–9 / 20`)** within `8 Å` (`20–25%` `< 5 Å`).

---

## 3. Side-by-Side Candidate Comparison (PRD §9.2 Views)

Using the exploratory cluster-representative `90%` conformal half-widths (`±5.3131 kcal/mol` for `SPURS`, `±5.3643 kcal/mol` for `ThermoMPNN`, `M = 19 < 20`):

| Mutation | View Highlight | `SPURS` ΔΔG (`kcal/mol`) | `ThermoMPNN` ΔΔG (`kcal/mol`) | `|Diff|` | Evidence Status | Functional Clearance & Band | Wet-Lab Triage Note |
|---|---|---:|---:|---:|---|---|---|
| **`C54T`** | **Top Stability, Evidence & Pareto #1** | **`-0.6942`** `[-6.01, +4.62]` | **`-0.8110`** `[-6.18, +4.55]` | `0.1168` (`both_stabilizing`) | **`sufficient`** | **`> 8 Å`** (`17.42 Å` M-CSA, `13.35 Å` UniProt) | Canonical cystine-free T4 lysozyme thermostabilizing control; both predictors stabilize and site is far from catalytic cleft. |
| **`N68R`** | Stability-First #2 *(borderline)* | `-0.5421` `[-5.86, +4.77]` | `-0.4509` `[-5.82, +4.91]` | `0.0912` (`mixed_disagreement`) | `caution` | **`5–8 Å`** (`11.17 Å` M-CSA, `7.03 Å` UniProt) | Borderline threshold split (`-0.54` vs `-0.45`) and moderate proximity to UniProt binding site; verify activity if tested. |
| **`N144E`** | Pareto Rank 1 *(conservative near-neutral)* | `-0.4190` | `-0.4091` | `0.0100` (`both_neutral`) | `sufficient` | **`> 8 Å`** (`10.17 Å` M-CSA & UniProt) | Tight consensus (`0.01`) and large clearance, though magnitude is within `[-0.5, 0.0]` near-neutral zone. |

**Key Takeaway:** Even without a custom stacker, exposing normalized **`SPURS`**, **`ThermoMPNN`**, disagreement, and M-CSA/UniProt distances highlights **`C54T`** cleanly while warning against uninspected top-20 picks (`25–45%` near functional residues).
