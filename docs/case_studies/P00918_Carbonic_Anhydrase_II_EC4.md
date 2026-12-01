# Case Study 3 — Human Carbonic Anhydrase II (`P00918`, EC 4.2.1.1, Lyase)

> **Scientific Disclaimer:** *Stability is not activity.* `P00918` belongs to the untouched zero-known-overlap `test` set (`< 30%` sequence identity to `train`) and uses predicted AlphaFold DB coordinates; all scores carry **`caution` / novel-cluster OOD warnings** and heuristic proximity bands only.

## 1. Protein, OOD & Predicted-Structure Provenance
- **UniProtKB:** `P00918` (Human Carbonic Anhydrase II, `EC 4`, Lyase, `260` aa).
- **Split & Novelty Status:** Held-out zero-known-overlap **`test` cluster** (`nearest_train_seq_id = 0.0` at 30% MMseqs2 cutoff; `ESM-2 8M` cosine distance `0.02129`) -> every scan prediction triggers **`ood_novel_cluster_warning` (`evidence_status = caution`)** rather than `sufficient`.
- **Resolved Structure:** AlphaFold DB predicted monomer **`AF-P00918-F1`** (`alphafold_db`, chain `A`, mean pLDDT tracked per residue). *Per PRD §7.1, predicted monomer coordinates carry zero biological-assembly oligomer evidence.*
- **Functional Annotations Mapped (`4,940` single mutants scanned):**
  - **`M-CSA` Manually Curated (`6` sites)** + **`UniProtKB` Curated Features (`10` sites)** covering the catalytic Zn-coordination sphere and proton-shuttle network.
  - *Note:* Because `AF-P00918-F1` is a predicted apo structure (`0` HETATMs), ligand proximity relies on mapped `M-CSA` and `UniProtKB` annotations rather than bound crystallographic Zn coordinates.

---

## 2. Active-Site Saturation Bias & Why Unfiltered Top-$K$ Ranking Fails
- `696 / 4,940` mutants were abstained (`insufficient_evidence` from disagreement `>= 0.80 kcal/mol`); only `23` passed consensus `both_stabilizing`.
- **Top-$K$ Stability-Ranked Risk Audit (Experiment E3):**
  - **`ThermoMPNN` Top-5:** **`100%` (`5 / 5`)** hit within `< 5 Å` or directly overlap annotated catalytic/binding residues! (`70%` Top-10, `55%` Top-20).
  - **`SPURS` Top-5 / Top-10 / Top-20:** `20%` (`1/5`), **`40%` (`4/10`)**, **`55%` (`11/20`)** hit `< 5 Å` or direct overlap (`65%` within `8 Å`).
  - *Biophysical Explanation:* Carbonic anhydrase II maintains a polar, hydrated active-site cleft to bind Zn and shuttle protons; hydrophobic cavity-filling substitutions (`N67W`) appear strongly stabilizing thermodynamically while directly mutating annotated functional architecture.

---

## 3. Side-by-Side Candidate Trade-Offs (Pareto & AlphaFold Confidence)

| Mutation | View Role | `SPURS` ΔΔG | `ThermoMPNN` ΔΔG | `|Diff|` | Local `pLDDT` | Evidence Status | Functional Clearance & Band | Wet-Lab Triage Note |
|---|---|---:|---:|---:|---:|---|---|---|
| **`N67W`** | Stability-First #1 *(ACTIVE SITE HIT)* | **`-1.3323`** | **`-1.3918`** | `0.0595` (`both_stabilizing`) | `97.69` | `caution` *(OOD)* | **`Direct overlap`** (`0.0 Å` UniProt, `3.03 Å` M-CSA!) | **Severe functional hazard:** #1 stability candidate directly mutates a curated UniProt binding-pocket residue next to the M-CSA catalytic site. |
| **`V222L`** | Pareto Intermediate Trade-off | `-1.2662` | `-1.2800` | `0.0138` (`both_stabilizing`) | `98.25` | `caution` *(OOD)* | `5–8 Å` (`7.29 Å` M-CSA & UniProt) | Retains almost all stabilization (`-1.27/-1.28`) while stepping out of direct contact (`7.29 Å` clearance); check activity experimentally. |
| **`K39I`** | **Pareto High-Clearance Candidate** | **`-0.7438`** | **`-0.7476`** | `0.0039` (`both_stabilizing`) | `97.69` | `caution` *(OOD)* | **`> 8 Å`** (`18.02 Å` M-CSA, `19.73 Å` UniProt) | Strong agreement (`0.0039`), high AlphaFold backbone confidence (`97.69`), and `> 18 Å` from mapped catalytic sites; retain exploratory conformal width (`±5.31 / ±5.36 kcal/mol`) and novel-cluster OOD caution during wet-lab triage. |

**Key Takeaway:** On an unseen `test` AlphaFold enzyme (`P00918`), pure stability sorting puts a **direct binding-site mutation (`N67W`) at Rank #1**, whereas the PRD §9.2 **Pareto Frontier view** immediately reveals **`V222L`** (`7.29 Å`) and **`K39I`** (`18.02 Å`) while keeping novel-cluster OOD (`caution`) and exploratory conformal intervals visible.
