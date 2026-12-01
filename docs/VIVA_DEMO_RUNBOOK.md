# EnzyStab V1 — 10-Minute Viva & Live Offline Demo Runbook

**Project:** EnzyStab V1 — Leakage-Controlled, Functional-Context-Aware Enzyme Mutation Stability Workbench  
**Program:** B.Tech Biotechnology Major Project (Neeraj Jayaswal, `23111032`)  
**Release Tag:** `v1.0.0-enzystab-v1` (commit `c0b6d79`)  
**Companion Guide:** [INTERVIEW_PREP_SUMMARY.md](INTERVIEW_PREP_SUMMARY.md)

---

## 0. Pre-Flight Checklist (5 Minutes Before Examiner Enters)

Run everything locally in **zero-network Offline Demo Mode** (`ENZYSTAB_OFFLINE_DEMO=true` is enabled by default in [start_local.ps1](../scripts/start_local.ps1)):

```powershell
cd e:\Major_27
.\scripts\start_local.ps1
```

Wait for all 3 processes (`uvicorn` on `:8000`, `scan_worker.py`, `next start` on `:3000`) to print ready:
1. Open **[http://localhost:3000](http://localhost:3000)** in Chrome/Edge.
2. Confirm the top status pill displays **`Offline Demo Mode`** and the prominent **Scientific Integrity Notice** (*"Stability is not activity"*) is visible before any protein is loaded.
3. *(Optional API check tab)* Keep **[http://127.0.0.1:8000/docs](http://127.0.0.1:8000/docs)** open in a second tab (`GET /api/v1/health` shows `sqlite_wal_enabled: true`, `offline_demo: true`).

---

## 1. Minute-by-Minute 10-Minute Defense Script

| Time | Segment | Key Talking Points & Grounded Figures ([INTERVIEW_PREP_SUMMARY.md](INTERVIEW_PREP_SUMMARY.md)) | Action / Click |
|---|---|---|---|
| **0:00 – 1:30** | **1. Biotechnology Motivation & Leakage Problem** | Why enzyme stability predictors fail in practice: (a) published benchmarks inflate accuracy via sequence homology & MegaScale/FireProt overlap (**2×–3× MAE distortion**: `0.62–0.72` overlap vs **`2.14–2.19 kcal/mol`** on unseen 30%-identity clusters); (b) *Stability is not activity* — core cavity fills hit catalytic pockets; (c) monomer tools miss oligomer interfaces & buffer HETATMs. | Show landing UI (`EnzyStab V1 — Enzyme Stability Intelligence`) & point to the **Scientific Integrity Notice** banner. |
| **1:30 – 3:00** | **2. Dataset Rigor, E1 Parity & Honest Gate E `NO-GO`** | Harmonized `FireProtDB 2.0` + `ThermoMutDB 2.0` -> **`2,092`** clean enzyme muts across **`85`** MMseqs2 30%-id clusters (`66.2%` EC 3 skew disclosed). On untouched zero-overlap `common_test` (`10` cl / `117` muts), **SPURS (`2.1394`)** and **ThermoMPNN (`2.1925`)** are at statistical parity ($\Delta = -0.0530$), with ThermoMPNN **~14× faster on CPU** (`0.53 s` vs `7.52 s`). Explain why we rejected our Phase 4 stacker (**Gate E `NO-GO`**: `2.1756` MAE failed to beat SPURS) and show SPURS + ThermoMPNN side-by-side with explicit disagreement (`|SPURS - ThermoMPNN|`). | Scroll briefly to the **Active Model Cards / History** or summarize verbally while opening the **Offline Demo Fixture Pack (EC 1 – EC 4)** section. |
| **3:00 – 4:45** | **3. Demo 1 — `P00720` T4 Lysozyme (`EC 3`, `2LZM`)** | Validate classical baseline + coordinate guardrails: `2LZM` experimental biological assembly (`164` aa), `118` crystal `HOH` waters ignored, `2` engineered crystal-vs-UniProt mismatches skipped safely instead of silent coordinate shifts, M-CSA `Glu11`/`Asp20` active site (`2` M-CSA + `6` UniProt sites). | Click **`P00720` (`EC 3`, `2LZM`)** in the **Offline Demo Fixture Pack (EC 1 – EC 4)** panel (`~150–215 ms` load, `3,078` mutants). |
| | | Inspect **`C54T`** (canonical cystine-free stabilizer): `SPURS = -0.6942`, `ThermoMPNN = -0.8110`, `|Diff| = 0.1168`, status **`sufficient`**, clearance **`> 8 Å`** (`17.42 Å` M-CSA). Also point out **`±5.31 / ±5.36 kcal/mol`** conformal interval (`exploratory / coarse, M = 19 < 20`). | Keep **`Risk-Aware Pareto`** view active; type **`C54T`** in **`Filter Mutation Text`** (or click it at Rank #1) -> inspect **Mol\* 3D Structure Viewer** & right-hand detail drawer (`Triage Notes (PRD §9.3)`). |
| **4:45 – 6:45** | **4. Demo 2 — `P9WGE7` Iron SOD (`EC 1`, `1IDS`)** | Show why monomer-only pipelines fail oligomeric metalloenzymes: `1IDS-assembly1.cif` is a **4-chain homotetramer** with **`4` biological `FE` ions** (while `656` `HOH` waters are filtered out). In `ThermoMPNN` top-20 stability picks, **`70%` (`14/20`)** hit `<5 Å` sites, `FE` pocket, or oligomer interface! | Clear filter -> click **`P9WGE7` (`EC 1`, `1IDS`)** (`3,762` mutants, `21` Pareto Rank #1). |
| | | Compare **`E63C`** vs **`D101A`**: `E63C` stabilizes (`-1.0004 / -1.0025`) and looks safe by sequence distance (`> 8 Å`, `15.97 Å` UniProt / `18.70 Å` `FE`), **but Biotite biological assembly catches deep interface burial (`Interface ΔrSASA = 0.3527`)**! Then filter/click **`D101A`** (`-0.7970 / -0.8300`, `ΔrSASA = 0.0`, **`20.0 Å` clearance**). | Type **`E63C`** in **`Filter Mutation Text`**, highlight `Interface ΔrSASA: 0.3527` (`Oligomer Interface` flag) in `MutationDetailPanel` + Mol\*, then type **`D101A`** to show clean Pareto selection. |
| **6:45 – 8:30** | **5. Demo 3 — `P00918` Carbonic Anhydrase II (`EC 4`, `AF-P00918-F1`)** | Showcase **unseen `test` cluster (`< 30%` seq id) + AlphaFold fallback + active-site trap**: `nearest_train_seq_id = 0.0`, `ESM-2 cosine dist = 0.02129`, so every mutation carries OOD **`caution`** (`exploratory / coarse`, zero assembly evidence since `AF-P00918-F1` is a predicted monomer). | Clear filter -> click **`P00918` (`EC 4`, `AF-P00918-F1`)** (`4,940` mutants, `16` Pareto Rank #1). |
| | | Switch view to **`Stability-First`** -> #1 is **`N67W`** (`-1.3323 / -1.3918`), which hits **`Direct overlap` (`0.0 Å` UniProt, `3.03 Å` M-CSA)** (`100%` of ThermoMPNN Top-5 fall `<5 Å`). Switch to **`Risk-Aware Pareto`** -> surfaces **`V222L`** (`-1.2662 / -1.2800`, `7.29 Å` M-CSA, `pLDDT 98.25`) and `K39I` (`18.02 Å`) with OOD `caution` clearly flagged. | Click **`Stability-First`** (point out **`N67W`** hazard on plot & Mol\*) -> click **`Risk-Aware Pareto`** -> inspect **`V222L`** (`5–8 Å`) on plot/table. |
| **8:30 – 9:30** | **6. Demo 4 — `Q7KIF2` GST Dimer (`EC 2`, `1JLV`) & Auditable Export** | Wrap the EC 1–4 tour with `Q7KIF2` (`1JLV` **2-chain dimer + `GSH` cofactors**, `3,933` variants, `456` oligomer interface flags, `27` Pareto Rank #1 led by **`T165M`**: `SPURS -1.4356 / ThermoMPNN -1.0942`, `> 8 Å`, `ΔrSASA = 0.0`, `8.95 Å` ligand clearance). Export an auditable standalone report. | Click **`Q7KIF2` (`EC 2`, `1JLV`)** -> glance at **`T165M`** in Pareto view -> click **`Export HTML`** (or **`Export JSON`**) and show provenance hashes, `M=19 < 20` note, and disclaimer in downloaded report. |
| **9:30 – 10:00** | **7. Architecture & Honest Limits Summary** | Summarize ₹0 decoupled engineering (FastAPI + SQLite WAL persistent `scan_worker.py` with crash recovery + isolated Python 3.12 `SPURS`/`ThermoMPNN` subprocess adapters) and state honest limits (`M=19 < 20` calibration size, `66.2%` EC 3 skew, `13` test stabilizers, *stability != activity*). | Invite examiner questions (refer to Section 7 Q&A in [INTERVIEW_PREP_SUMMARY.md](INTERVIEW_PREP_SUMMARY.md)). |

---

## 2. Quick Cheat-Sheet of Verified Numbers for Viva Questions

- **Clean Benchmark Dataset (`DATA_CARD.md`):** `2,092` mutations / `97` seqs / `85` clusters (`train` `53`, `calibration` `20`, `test` `12`; `66.2%` EC 3; `8.5%` stabilizing).
- **E1 Unseen-Cluster Test (`common_test`, `10` cl / `117` muts):** `SPURS` MAE `2.1394` (`PR-AUC 0.6642`) vs `ThermoMPNN` `2.1925` ($\rho = 0.4602$, **~14× faster on CPU**: `0.53 s` vs `7.52 s`; `1,868 MB` vs `5,684 MB` peak RSS).
- **Overlap Inflation Proof (`nontest`):** MegaScale overlap MAE `0.62–0.72` vs zero-overlap test `2.14–2.19` (**2×–3× optimism gap**).
- **Gate E Stacker Rejection:** `Path A` ElasticNet MAE `2.1756` ($\Delta = +0.0362$ vs SPURS, CI `[-0.1547, +0.2587]`) -> **NO-GO**; V1 serves both predictors side-by-side.
- **Conformal & OOD (`calibration` `M = 19 < 20` -> `exploratory / coarse`):** `cluster_single_rep_90` half-widths `±5.3131` / `±5.3643 kcal/mol` achieved **`95.73%` (`112/117`)** untouched mutation coverage; `nearest_train_seq_id` ($\rho = -0.4330$) and `esm2_cosine_dist` ($\rho = +0.3750$) outperform shared-backbone disagreement ($\rho \approx 0$) on `test`.
- **HETATM Hygiene & Annotations (`E3`):** `89/97` (`91.8%`) benchmark proteins annotated (`26` M-CSA, `70` curated UniProt, `38` homology ECO); **`21,992` solvent/buffer entities excluded** cleanly.
- **Automated Verification (`c0b6d79`):** `36/36` Python tests + `frontend` (`tsc --noEmit`, `next build`, `3/3` safety tests) + clean-clone & all 8 PRD §17.4 E2E scenarios passing (`₹0` budget).
