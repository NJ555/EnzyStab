# Case Study 2 — Iron Superoxide Dismutase `SodA` (`P9WGE7`, EC 1.15.1.1, Oxidoreductase)

> **Scientific Disclaimer:** *Stability is not activity.* Biological-assembly interface flags ($\Delta\text{rSASA}_{\text{interface}} > 0.1$) and `FE` metal proximity annotations are structural context warnings only, not predictions of activity loss or oligomer disruption.

## 1. Protein, Biological Assembly & Cofactor Provenance
- **UniProtKB:** `P9WGE7` (`Mycobacterium tuberculosis` Iron Superoxide Dismutase `SodA`, `EC 1`, Oxidoreductase, `207` aa; Phase 1 split: `train`, `nearest_train_seq_id = 1.0`).
- **Resolved Structure:** Experimental RCSB PDB **`1IDS`** biological assembly (**`1IDS-assembly1.cif`**, **4-chain homotetramer**), selected chain `A`.
- **Non-Polymer HETATM Filtering:** Explicitly detected **`4` biological `metal_ion` (`FE`) entities** while strictly ignoring **`656` crystallographic water (`HOH`) entities** (avoiding false ligand contacts).
- **Functional Annotations & Assembly Context (`3,762` single mutants scanned):**
  - `UniProtKB` curated metal-binding features (`4` sites; M-CSA entries `0`).
  - **Oligomer Interface Burial:** **`1,102 / 3,762` (`29.3%`)** mutations have `ΔrSASA_interface > 0.1` (`1,330` have inter-chain $C_\beta$ contacts within `8 Å`).
  - **Metal Proximity (`FE`):** `152` mutants `< 5 Å`, `247` mutants `5–8 Å`.

---

## 2. Why Monomer-Only / Unfiltered Stability Ranking Fails on Oligomeric Metalloenzymes
- `562 / 3,762` mutants were abstained (`insufficient_evidence` via high disagreement `>= 0.80 kcal/mol`); `55` passed consensus `both_stabilizing`.
- **Top-$K$ Risk Audit (Experiment E3):**
  - **Top-5 (`SPURS` & `ThermoMPNN`):** `40%` `< 5 Å` from annotated metal-binding ligands; **`80%` (SPURS) to `100%` (ThermoMPNN)** fall within `8 Å` of functional sites!
  - **Top-20 (`ThermoMPNN`):** **`70%` (`14/20`)** hit either `< 5 Å` functional sites (`7`), `< 5 Å` `FE` metal (`1`), or **oligomer interface (`8 / 20`)**! (`SPURS` top-20 hits `45%` `< 5 Å` / interface, `75%` within `8 Å` / interface.)

---

## 3. Side-by-Side Candidate Trade-Offs (Assembly & Metal Context)

| Mutation | View Role | `SPURS` ΔΔG | `ThermoMPNN` ΔΔG | `|Diff|` | Oligomer $\Delta\text{rSASA}$ (Flag) | Functional & Metal Clearance | Wet-Lab Triage Note |
|---|---|---:|---:|---:|---|---|---|
| **`H73W`** | Stability-First #1 *(HAZARD)* | **`-1.7160`** | **`-1.5763`** | `0.1397` (`both_stabilizing`) | `0.0579` (`False`) | **`< 5 Å`** (`3.51 Å` UniProt metal site, `8.78 Å` `FE`) | Largest predicted stabilization, but directly crowds a metal-coordinating histidine pocket (`3.51 Å`). |
| **`E63C`** | Monomer-Blind Trap | `-1.0004` | `-1.0025` | `0.0021` (`both_stabilizing`) | **`0.3527` (`True`!)** | **`> 8 Å`** seq (`15.97 Å` UniProt, `18.70 Å` `FE`) | Sequence/monomer catalytic check looks clean (`> 8 Å`), **but biological-assembly SASA detects deep tetramer-interface burial (`ΔrSASA = 0.3527`)!** |
| **`A127V`** | Moderate-Clearance Candidate | `-1.3273` | `-1.3419` | `0.0146` (`both_stabilizing`) | `0.0534` (`False`) | `5–8 Å` (`7.65 Å` UniProt, `13.03 Å` `FE`) | Strong dual stabilization (`-1.33 / -1.34`), tight agreement (`0.015`), outside interface, `13.03 Å` from `FE`. |
| **`D101A`** | **Pareto High-Clearance Candidate** | **`-0.7970`** | **`-0.8300`** | `0.0327` (`both_stabilizing`) | **`0.0` (`False`)** | **`> 8 Å` (`20.0 Å` clearance!)** | Consensus stabilizing (`-0.80 / -0.83`), non-interface, well clear of `FE` and annotated metal-binding residues; prioritize for experimental validation. |

**Key Takeaway:** Comparing `E63C` (`ΔrSASA = 0.3527`) vs `D101A` (`ΔrSASA = 0.0`, `20.0 Å` clearance) proves why biological-assembly processing via Biotite (`1IDS-assembly1.cif`) is indispensable alongside catalytic site mapping.
