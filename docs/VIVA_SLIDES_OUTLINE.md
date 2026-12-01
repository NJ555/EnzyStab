# EnzyStab V1 — 14-Slide B.Tech Viva Presentation Blueprint

**Total Defense Timing:** `10–12` Minutes (`~45–55 s` per slide + `~2 min` live demo on Slide 11, followed by Examiner Q&A)  
**Presenter:** Neeraj Jayaswal (`23111032`) — B.Tech Biotechnology Major Project  
**Pinned Baseline:** `v1.0.0-enzystab-v1` (`c0b6d79`) | **All Figures Pre-Rendered in:** [`docs/figures/`](figures/)  
**Live Demo Companion:** [`docs/VIVA_DEMO_RUNBOOK.md`](VIVA_DEMO_RUNBOOK.md)

---

### Slide 1 — Title, Problem Statement & Core Thesis Contribution (0:00 – 0:45)

- **Slide Title:** *EnzyStab V1: Leakage-Controlled, Functional-Context-Aware Enzyme Mutation Stability Workbench*
- **Visual Layout:** Clean title banner (`EnzyStab V1 | Tag v1.0.0-enzystab-v1`) on top; 3-pillar summary strip at center (`Leakage-Audited Benchmarking` | `Exploratory Uncertainty & OOD` | `Catalytic & Oligomer Triage`); bottom persistent red/amber banner displaying **"Mandatory Principle: Stability Is Not Activity"**.
- **Slide Bullet Points:**
  - **Core Gap (PRD §1.4):** Most ML $\Delta\Delta G$ pipelines evaluate on homolog-leaked proteins, mix sign conventions, ignore numbering offsets, and rank catalytically lethal active-site mutations #1.
  - **EnzyStab V1 Solution:** Side-by-side normalized **`SPURS`** + **`ThermoMPNN`** inference (`< 0 kcal/mol = stabilizing`) wrapped in 30%-cluster leakage controls, **`M=19 < 20`** exploratory conformal bands, OOD gating, and `Biotite` + `M-CSA` + `UniProt` structural context.
  - **Zero-Cost Engineering:** Full-stack **Next.js + Mol\* + FastAPI + SQLite WAL worker** running locally (`₹0` budget) with an **EC 1–4 Offline Demo Pack**.
- **Spoken Script / Speaker Notes:**
  > "Good morning to the examination panel. My Major Project, EnzyStab V1, tackles a real bottleneck in computational enzyme engineering: ML stability predictors routinely boast sub-1 kcal/mol errors on paper, yet wet-lab teams still break active sites or see wildly worse accuracy on novel enzymes. Instead of blindly training another deep model on leaked benchmarks, EnzyStab builds a leakage-controlled benchmarking harness first, integrates two leading MIT-licensed structure predictors side-by-side over isolated adapters, pairs them with exploratory conformal uncertainty and OOD warnings, and surfaces catalytic, cofactor, and biological-assembly interface hazards inside a local zero-cost 3D workbench."
- **Mandatory Scientific Guardrail:** Explicitly state at the start that **`Stability is not activity`** — predicted $\Delta\Delta G$ is a thermodynamic stability estimate only, not an activity, expression, or $k_{\text{cat}}$ prediction.

---

### Slide 2 — Biological & Engineering Pitfalls in Current Stability Tools (0:45 – 1:30)

- **Slide Title:** *Four Failure Modes Breaking Naive Enzyme $\Delta\Delta G$ Workflows*
- **Visual Layout:** 2×2 problem grid with crisp visual icons: (1) *Homology & Training Overlap Inflation*, (2) *Wild-Type Offset & Sign Polarity Bugs*, (3) *Monomer Blindness to Oligomers & Crystal Additives*, (4) *The Stability–Activity Trade-Off*.
- **Slide Bullet Points:**
  - **Overlap Leakage:** Evaluating predictors on proteins seen in `MegaScale` or `FireProt` understates true unseen-enzyme MAE by **2×–3×**.
  - **Numbering & Sign Traps:** PDB `auth_seq_id` + insertion codes differ from UniProt/FASTA indices (`2,464` offset mismatches caught in ThermoMutDB); opposing sign polarities (`112` sign conflicts caught).
  - **Monomer & HETATM Blindness:** Monomer chains miss subunit interfaces (`34` benchmark mutations $\Delta\text{rSASA} > 0.1$) or mistake crystallization waters/buffers (`21,992` entities) for ligands.
  - **Active-Site Rigidification:** Hydrophobic core-packing stabilizers crowd catalytic triads and metal pockets (`P00918` stability #1 `N67W` hits `0.0 Å` active pocket).
- **Spoken Script / Speaker Notes:**
  > "Why don't standard web servers translate reliably in biotechnology labs? Four reasons emerged during our engineering audit. First, training-corpus overlap makes benchmarks look artificially easy. Second, PDB author residue numbering routinely shifts relative to UniProt, and datasets even contradict themselves on sign convention. Third, evaluating an asymmetric monomer blinds the model to biological-assembly interfaces—critical in tetrameric metalloenzymes—and treats crystallization buffers like sulfate or glycerol as biological cofactors. Fourth, stabilizing a catalytic pocket often rigidifies transition-state motion and kills catalysis."
- **Mandatory Scientific Guardrail:** Absence of an annotated catalytic or ligand site never implies safety or preserved function.

---

### Slide 3 — End-to-End System Architecture (`₹0` Local-First Design) (1:30 – 2:15)

- **Slide Title:** *Decoupled Local Architecture: Next.js + FastAPI + SQLite WAL Worker + Isolated Runners*
- **Visual Layout:** Embed the high-level system Mermaid diagram from [`ARCHITECTURE.md`](../ARCHITECTURE.md) (§1) cleanly on the left; architectural justification table on the right.
- **Slide Bullet Points:**
  - **UI Layer (`frontend/`):** Next.js `15.5.29` + React `18.3.1` + TypeScript `5.7.3` + local **Mol\* `4.10.0`** 3D viewer across `6` researcher screens.
  - **API & Persistence (`backend/`):** FastAPI `/api/v1` + **SQLite WAL** (`busy_timeout=15000`) + separate **`scan_worker.py`** polling process with startup `recover_stale_running_jobs()` crash recovery.
  - **Isolated Subprocess Adapters (`ml/adapters/`):** Python `3.13` core communicates via versioned JSON contracts with Python `3.12` virtualenvs for `ThermoMPNN` and `SPURS` (preventing PyTorch/PyG/FastAPI dependency conflicts).
  - **No Paid Infrastructure:** Zero PostgreSQL, Redis, Celery, or cloud GPU bills (`Docker Compose` + native `.ps1`/`.sh` launchers).
- **Spoken Script / Speaker Notes:**
  > "Under our zero-budget workstation constraint, we intentionally avoided heavyweight distributed stacks like Redis, Celery, and PostgreSQL. Instead, SQLite in WAL mode handles concurrent FastAPI reads while a standalone Python polling worker executes multi-thousand-variant scans asynchronously and recovers crashed jobs on startup. Just as importantly, ThermoMPNN and SPURS run inside pinned Python 3.12 virtual environments over strict subprocess JSON adapters—solving PyTorch dependency clashes while staying 100% reproducible."
- **Mandatory Scientific Guardrail:** Offline demo packaging uses only `CC0` (RCSB PDB), `CC BY 4.0` (UniProt/AlphaFold DB), `M-CSA`, and `MIT` predictions—zero restricted `FireProtDB` or `ThermoMutDB` measurements are redistributed.

---

### Slide 4 — Data Engineering, Sign Normalization & Leakage Controls (2:15 – 3:05)

- **Slide Title:** *Gate B: Ingestion Funnel, Sign Controls & 30%-Identity Cluster Splits*
- **Visual Layout:** Full-width display of **[`docs/figures/fig1_data_funnel_and_ec_skew.png`](figures/fig1_data_funnel_and_ec_skew.png)** (`Panel A: Filtering Funnel`, `Panel B: EC 1–7 Skew`).
- **Slide Bullet Points:**
  - **Ingestion Funnel (`DATA_CARD.md`):** `12,915,271` FireProtDB 2.0 + `15,098` ThermoMutDB 2.0 -> `15,660` single-point verified $\Delta\Delta G$ -> **`2,092`** unique clean enzyme mutations (`97` sequences).
  - **Strict Quality Hygiene:** Purged Domainome/MegaScale proxy blocks from ground truth, `112` sign conflicts, `978` unverified 2026 rows, `2,464` WT/offset mismatches, `1,285` dupes, and `261` conflicted replicate groups (`> 1.0 kcal/mol`).
  - **MMseqs2 Cluster Splits (WSL2 `18-8cc5c+ds-1`, 30% ID / 80% Cov):** **`85`** independent clusters -> **`53` `train`** (`1,697` muts) / **`20` `calibration`** (`269` muts) / **`12` untouched `test`** (`126` muts).
- **Spoken Script / Speaker Notes:**
  > "Figure 1 summarizes Phase 1. Starting from nearly 13 million raw rows across FireProtDB 2.0 and ThermoMutDB 2.0, we stripped high-throughput Domainome/MegaScale proxies, rejected 112 internal sign-polarity contradictions and 2,464 coordinate-offset mismatches, collapsed replicates, and clustered surviving enzymes at 30% sequence identity using MMseqs2 inside WSL2. That yielded 2,092 ultra-clean enzyme mutations across 85 sequence clusters, split disjointly into 53 train, 20 calibration, and 12 untouched test clusters. Notice Panel B candidly exposes our dataset's biases."
- **Mandatory Scientific Guardrail:** Prominently disclose **`EC 3` skew (`66.2%` Hydrolases)** and **`Gate 3 FAIL`** (`177` stabilizing overall [`8.5%`]; only `14` stabilizing in `test` / `13` in `common_test` -> all `Precision@K` ranking metrics are strictly **exploratory**).

---

### Slide 5 — Supervised-Training Exposure Audit & Experiment E1 Pre-Registration (3:05 – 3:45)

- **Slide Title:** *Auditing Baseline Training Exposure Before Touching the Test Set*
- **Visual Layout:** Left: Exposure stratification table (`MMseqs2` `--min-seq-id 0.3 -c 0.5 --cov-mode 1` vs `MegaScale` `740,205` seqs + `ThermoMPNN fireprot_splits.pkl`); Right: Pre-registration governance workflow badge (`E1`, `E2/E5`, `E3/E4` locked before evaluation).
- **Slide Bullet Points:**
  - **Two-Layer Exposure Audit:** Screened all `85` benchmark clusters against **`MegaScale`** (published supervised set for both `SPURS best.ckpt` and `thermoMPNN_default.pt`) and **`fireprot_splits.pkl` (`train + val`)**.
  - **Quantified Exposure:** `5 / 85` clusters overlap `MegaScale` (`80` MegaScale-clean clusters / `1,918` muts); `28 / 85` clusters overlap the conservative union -> **`57` strict joint-zero-overlap clusters (`471` muts)**, including **all `20` `calibration` and `12` `test` clusters (`100%`)**.
  - **Pre-Registered Protocol:** Locked primary metric (**cluster-macro MAE**, equal cluster weights preventing large DMS skew) and `B = 10,000` paired cluster bootstrap before any test run.
- **Spoken Script / Speaker Notes:**
  > "Clustering our own benchmark isn't enough if pre-trained deep models already memorized those proteins during upstream training. So we ran MMseqs2 homology search against both MegaScale—over 740,000 sequences used to train SPURS and ThermoMPNN—and ThermoMPNN's FireProt splits. Every single cluster in our calibration and test sets has zero known supervised overlap, while overlapping clusters in train gave us a natural control group to measure just how badly data leakage inflates performance."
- **Mandatory Scientific Guardrail:** Unsupervised inverse-folding and PLM pretraining corpora (`ProteinMPNN`, `ESM-2`) cannot be exhaustively audited and are explicitly disclosed (`MODEL_CARD.md` §4).

---

### Slide 6 — Experiment E1: Unseen-Cluster Parity, `14×` Speedup & `2×–3×` Leakage Proof (3:45 – 4:40)

- **Slide Title:** *Experiment E1 Results: Statistical Parity on Unseen Enzymes & Overlap Optimism*
- **Visual Layout:** Full-width **[`docs/figures/fig2_exposure_inflation_and_e1_parity.png`](figures/fig2_exposure_inflation_and_e1_parity.png)** alongside a compact CPU resource callout (`ThermoMPNN` `0.53 s` vs `SPURS` `7.52 s`).
- **Slide Bullet Points:**
  - **Zero-Overlap `common_test` (`10` cl / `117` muts):** **`SPURS`** `2.1394` `[0.8788, 3.8500]` (`PR-AUC 0.6642`) vs **`ThermoMPNN`** `2.1925` `[0.9569, 3.9154]` ($\rho = 0.4602$). Paired $\Delta\text{MAE} = -0.0530$ `[-0.2713, +0.1051]` (**statistical parity**).
  - **Statistical Edge Over Simple Baselines:** Structure predictors beat `Physicochemical GBDT` (`2.6195`) & `ESM-2 8M` (`2.6150`, `9/95`) significantly (`-0.43` to `-0.48 kcal/mol`).
  - **2×–3× Leakage Inflation Proof:** On `nontest` clusters overlapping `MegaScale` (`5` cl / `149` muts), MAE drops to **`0.6218–0.7176 kcal/mol`** vs **`2.14–2.19 kcal/mol`** on unseen enzymes!
  - **CPU Efficiency:** `ThermoMPNN` is **~14× faster per protein** (`0.53 s` vs `7.52 s` median) with **~3× lower peak RSS** (`1,868 MB` vs `5,684 MB`).
- **Spoken Script / Speaker Notes:**
  > "Figure 2 delivers two headline scientific results. Look first at the left bars: when SPURS and ThermoMPNN are tested on clusters overlapping MegaScale, MAE is a rosy 0.62 to 0.72 kcal/mol—the headline numbers people see in papers. Move to zero-overlap clusters on the untouched test set, and error more than triples to 2.14 and 2.19 kcal/mol, heavily influenced by extreme outliers like P03958 (-8.64 kcal/mol; excluding that single outlier yields 1.39 vs 1.45 kcal/mol). Between SPURS and ThermoMPNN, accuracy is statistically tied, yet ThermoMPNN runs 14 times faster on CPU and uses three times less RAM."
- **Mandatory Scientific Guardrail:** Gate 3 (`13` common-test stabilizing muts `< 50`) means exploratory `P@5` (`1.00` SPURS / `0.80` ThermoMPNN) carries wide uncertainty and cannot support claims of universal EC 1–7 ranking superiority.

---

### Slide 7 — Experiments E2 & E5: Conditional Custom Stacker & Honest Gate E `NO-GO` (4:40 – 5:25)

- **Slide Title:** *Gate E Decision: Rejecting an Underperforming Stacker (`NO-GO`)*
- **Visual Layout:** Full-width forest plot **[`docs/figures/fig3_gate_e_stacker_and_e5_ablations.png`](figures/fig3_gate_e_stacker_and_e5_ablations.png)**.
- **Slide Bullet Points:**
  - **Experimental Protocol:** Evaluated compact regularized stackers (`Ridge`, `ElasticNet`, `Huber`, shallow `GBDT` inside `train` via 5-fold `GroupKFold`, `calibration` kept untouched).
  - **Primary E2 Outcome (`common_test`, `10` cl / `117` muts):** `Path A Primary` (`ElasticNet` on `43` MegaScale-unexposed clusters) scored **`2.1756`** MAE vs **`SPURS` `2.1394`** ($\Delta = +0.0362$, `95% CI [-0.1547, +0.2587]`) -> **Fails Gate E acceptance criteria (`NO-GO`)**.
  - **E5 Ablations:** Adding `Biotite`+physicochemical features to `SPURS`/`ThermoMPNN` gave zero stacker gain (`-0.0022`); pairing `Biotite` with frozen `ESM-2 8M` (`Path B`, `9/95`) improved over `Phys Ridge` (`-0.3421 [-0.7126, -0.0439]`) but still lagged 3D inverse-folding (`2.4355` MAE, $\rho = 0.0244$).
- **Spoken Script / Speaker Notes:**
  > "Many ML student projects force a custom meta-model into production even when it barely helps. Following PRD Section 8.4, we pre-registered strict Gate E acceptance criteria. As Figure 3 shows, our L1-regularized ElasticNet stacker obtained +0.0362 kcal/mol higher error than standalone SPURS, with its confidence interval crossing zero—largely because a positive intercept added error on extreme stabilizers and both predictors share a ProteinMPNN prior. So we declared an honest NO-GO, kept SPURS and ThermoMPNN side-by-side in V1, and surfaced model disagreement directly."
- **Mandatory Scientific Guardrail:** Omitting the custom stacker prevented shipping biased consensus scores; this negative result directly strengthens EnzyStab V1's scientific credibility.

---

### Slide 8 — Experiment E4: Exploratory Conformal Calibration & OOD Detection (5:25 – 6:15)

- **Slide Title:** *Cluster-Aware Uncertainty Calibration & Why Disagreement Isn't Enough*
- **Visual Layout:** Left: **[`docs/figures/fig4_e4_ood_and_e3_catalytic_triage.png`](figures/fig4_e4_ood_and_e3_catalytic_triage.png) (`Panel A`)**; Right: Conformal coverage summary table from `calibration` (`M = 19`) to `common_test` (`10` cl / `117` muts).
- **Slide Bullet Points:**
  - **Cluster Exchangeability:** Calibrated on untouched **`calibration`** split (**`M = 19` common-eligible clusters / `255` muts**), avoiding row-level DMS cluster inflation.
  - **`M = 19 < 20` Mandatory Label (PRD §8.8):** Because `M = 19 < 20`, all prediction intervals carry **`exploratory / coarse`** status with zero claim of uniform EC-conditional coverage.
  - **Untouched Test Coverage:** `cluster_single_rep_90` (`±5.3131` SPURS / `±5.3643 kcal/mol` ThermoMPNN) achieved **`95.73%` (`112/117`) empirical coverage** (`83.24%` macro; `EC 3` outlier cluster `50%`). `cluster_max_90` (`±15.88/16.74`) covered `10/10` clusters simultaneously.
  - **OOD Insight (Panel A):** `nearest_train_seq_id` ($\rho = -0.4330$) and `esm2_cosine_dist` ($\rho = +0.3750$) track unseen error cleanly, whereas `|SPURS - ThermoMPNN|` correlates near zero ($\rho \approx -0.02$ to $+0.03$) due to shared `ProteinMPNN` blind spots!
- **Spoken Script / Speaker Notes:**
  > "Once we kept SPURS and ThermoMPNN side-by-side, we needed honest uncertainty estimates. Deep mutational scanning datasets can dump hundreds of rows per enzyme, breaking standard row-level conformal exchangeability. We therefore calibrated at the 30%-identity cluster level on our reserved 19-cluster calibration split—and because 19 falls one short of PRD's 20-cluster floor, our UI flags every interval as 'exploratory/coarse'. Look closely at Panel A: model disagreement alone barely correlates with test error because SPURS and ThermoMPNN share a ProteinMPNN backbone and often miss outliers together. Sequence identity to train and ESM-2 embedding distance catch that domain shift instead."
- **Mandatory Scientific Guardrail:** Always state **`exploratory / coarse (M = 19 < 20)`** and show why `abstain_insufficient_evidence` triggers on missing coordinates, low sequence homology, or high disagreement (`>= 0.80 kcal/mol`).

---

### Slide 9 — Experiment E3: Catalytic, Ligand & Biological-Assembly Triage (6:15 – 7:00)

- **Slide Title:** *Protecting Function: M-CSA, UniProt ECO Tiers, HETATM Hygiene & Assembly SASA*
- **Visual Layout:** Right: **[`docs/figures/fig4_e4_ood_and_e3_catalytic_triage.png`](figures/fig4_e4_ood_and_e3_catalytic_triage.png) (`Panel B`)**; Left: `97`-protein E3 annotation coverage breakdown (`89 / 97 = 91.8%`) and `21,992` solvent/buffer exclusion bar.
- **Slide Bullet Points:**
  - **Multi-Source Coverage (`97` benchmark proteins):** **`89 / 97` (`91.8%`)** annotated via **`M-CSA`** (`26` curated catalytic sites), **`UniProtKB` Curated** (`70`), and **`UniProtKB` Homology/Rule ECO** (`38`, separated lower-confidence tier).
  - **HETATM Hygiene:** Preserved `21` enzymes with genuine biological metals/cofactors while explicitly filtering **`21,992` solvent waters & crystallization additives** (`HOH`, `SO4`, `GOL`, `PEG`).
  - **Biological Assembly SASA (`Biotite 1.8.0`):** Computes chain vs assembly $\Delta\text{rSASA}_{\text{interface}}$ (`34` benchmark hits `> 0.1`); flags predicted AlphaFold monomers as carrying zero oligomer evidence.
  - **Panel B (`11,780` Live Scan Variants):** Unfiltered stability top-20 selections hit functional or interface zones **`25–75%` (`SPURS`) to `25–100%` (`ThermoMPNN`)** of the time!
- **Spoken Script / Speaker Notes:**
  > "To keep researchers from destabilizing an enzyme's biological machinery, Experiment E3 fuses three context layers: manually curated M-CSA catalytic mechanisms, UniProt features split strictly by ECO experimental vs homology evidence tiers, and Biotite structural distances against biological assemblies rather than raw monomers. Crucially, we filtered nearly 22,000 crystallographic waters and buffer additives so enzymes aren't falsely flagged by sulfate ions. Panel B proves why this matters: across three full-chain scans, naive stability top-5 to top-20 lists hit active pockets or assembly interfaces up to 100% of the time."
- **Mandatory Scientific Guardrail:** Repeat explicitly: **E3 bands (`Direct overlap`, `< 5 Å`, `5–8 Å`, `> 8 Å`, `Interface`) are descriptive triage warnings (`Stability is not activity`)—never activity predictions.**

---

### Slide 10 — Case Study Deep-Dive: `P9WGE7` Tetrameric SOD & `P00918` Carbonic Anhydrase II (7:00 – 7:55)

- **Slide Title:** *Pareto Multi-View Rescue: Oligomer Traps (`P9WGE7`) & OOD Active-Site Traps (`P00918`)*
- **Visual Layout:** Split comparison cards: Left = **`P9WGE7` (`EC 1`, `1IDS` 4-chain tetramer + `4 FE`, `3,762` muts)** comparing `E63C` vs `D101A`; Right = **`P00918` (`EC 4`, `AF-P00918-F1` test OOD, `4,940` muts)** comparing `N67W` vs `V222L` / `K39I`.
- **Slide Bullet Points:**
  - **`P9WGE7` (`SodA`, `1IDS-assembly1.cif`):**
    - Monomer-Blind Trap **`E63C`** (`-1.0004 / -1.0025 kcal/mol`, `> 8 Å` from UniProt/FE sites) -> caught by assembly **`Interface ΔrSASA = 0.3527`**!
    - Pareto Choice **`D101A`** (`-0.7970 / -0.8300 kcal/mol`, `ΔrSASA = 0.0`, **`20.0 Å` clearance**).
  - **`P00918` (`CA2`, `AF-P00918-F1`, untouched `test` OOD):**
    - `Stability-First` #1 **`N67W`** (`-1.3323 / -1.3918`, `pLDDT 97.69`) -> hits **`Direct overlap` (`0.0 Å` UniProt / `3.03 Å` M-CSA)**.
    - `Risk-Aware Pareto` surfaces **`V222L`** (`-1.2662 / -1.2800`, `7.29 Å`) and **`K39I`** (`-0.7438 / -0.7476`, `18.02 Å`) flagged **`caution` (OOD novel cluster `< 30%`)**.
- **Spoken Script / Speaker Notes:**
  > "Two case studies crystallize the biological value of EnzyStab. On M. tuberculosis Iron SOD—a 4-chain tetramer binding four catalytic irons—mutation E63C looks wonderfully safe if you inspect a single chain in isolation: it's 16 Å away from catalytic annotations. Our biological-assembly SASA check immediately catches that E63C buries across the tetramer interface (delta rSASA 0.3527), guiding users toward D101A at 20 Å clearance instead. Meanwhile, on unseen Human Carbonic Anhydrase II modeled with AlphaFold, sorting strictly by stability puts N67W right at Rank 1—directly colliding with the binding pocket at zero Angstroms—whereas our Risk-Aware Pareto frontier lifts V222L and K39I alongside honest OOD caution flags."
- **Mandatory Scientific Guardrail:** Both Pareto picks (`D101A`, `V222L`) remain triage hypotheses requiring wet-lab thermostability ($T_m$) and catalytic assay validation; `AF-P00918-F1` has zero oligomer assembly evidence.

---

### Slide 11 — Live Offline Demo Checkpoint (`100%` Zero-Network Walkthrough) (7:55 – 9:55)

- **Slide Title:** *Live System Demonstration: EC 1–EC 4 Offline Demo Pack (`http://localhost:3000`)*
- **Visual Layout:** High-level 4-stop live demo cue card referencing [`docs/VIVA_DEMO_RUNBOOK.md`](VIVA_DEMO_RUNBOOK.md) (`.\scripts\start_local.ps1`, `ENZYSTAB_OFFLINE_DEMO=true`), showing live browser screen flow (`Input -> Protein/Mapping -> Pareto Plot + Table -> Mol* 3D + Detail Drawer -> Export`).
- **Slide Bullet Points:**
  - **Stop 1 (`P00720`, `2LZM`, `EC 3`):** Load `3,078` mutants (`~150–215 ms`), show `2` skipped engineered mismatch guardrails & canonical **`C54T`** (`-0.69 / -0.81`, `17.42 Å`) in Mol\*.
  - **Stop 2 (`P9WGE7`, `1IDS`, `EC 1`):** Filter **`E63C`** (`ΔrSASA = 0.3527` interface flag) vs **`D101A`** (`20.0 Å` clearance) on tetramer structure.
  - **Stop 3 (`P00918`, `AF-P00918-F1`, `EC 4`):** Toggle **`Stability-First`** (**`N67W`** at `0.0 Å`) -> **`Risk-Aware Pareto`** (**`V222L`** at `7.29 Å` + OOD **`caution`**).
  - **Stop 4 (`Q7KIF2`, `1JLV`, `EC 2`):** Inspect **`T165M`** (`GSH` dimer, `456` interface flags) -> click **`Export HTML`** verifying hashes, `M=19 < 20` warning, and *"Stability is not activity"* disclaimer.
- **Spoken Script / Speaker Notes:**
  > "Let me switch directly to the live running application launched locally with zero internet dependencies. Notice the Offline Demo Mode badge and the persistent Stability Is Not Activity notice at the top. Loading T4 lysozyme loads 3,078 mutants cleanly and highlights C54T in Mol* at 17 Å clearance. Switching to Iron SOD exposes E63C's tetramer-interface warning versus D101A. Switching to unseen Carbonic Anhydrase II visually demonstrates the active-site trap when clicking Stability-First versus Pareto Frontier. Finally, exporting an HTML report from Glutathione S-Transferase packages sequence SHA256s, exact model commits, exploratory M=19 intervals, and citations in an auditable file."
- **Mandatory Scientific Guardrail:** Explicitly remind examiners that Offline Demo fixtures serve CC0/CC BY 4.0 structures and precomputed MIT-model predictions cleanly for deterministic offline demonstration—arbitrary novel FASTA inputs require live structure resolution & predictors.

---

### Slide 12 — Software Engineering Rigor, Latency & Clean-Clone Verification (9:55 – 10:35)

- **Slide Title:** *Gate G & Gate H: Measured Workstation Latencies & Reproducibility Verification*
- **Visual Layout:** Left: Reference-laptop benchmark table from [`docs/experiments/latency_benchmark_v1.json`](experiments/latency_benchmark_v1.json); Right: Clean-clone & CI verification badge card (`v1.0.0-enzystab-v1` / `c0b6d79`).
- **Slide Bullet Points:**
  - **Measured Latencies (Windows 11, i5-1155G7, 15.65 GB RAM, CPU-Only):**
    - `GET /api/v1/health`: `P50 5.05 ms` | Cached protein resolve (`P00720`): **`P50 192.62 ms`** (`< 500 ms` met).
    - Single mut cold (`SPURS`+`ThermoMPNN`): `36.98 s` -> warm SQLite cache: **`P50 583.73 ms`** (~63× speedup).
    - Live `19`-mut site saturation: HTTP `202` `173.07 ms`, WAL worker `36.75 s`.
    - Offline Demo Pack (`3,078–4,940` muts): `143–248 ms`; `CSV`/`JSON`/`HTML` exports: `P50 114–196 ms`.
  - **Automated & Clean-Clone Tests (`PHASE7_GATE_H_REPORT.md`):** **`36 / 36` Python tests pass**, `frontend` (`tsc --noEmit`, `next build`, `3/3` safety tests) passes, **`0` secrets/restricted assets**, and **all 8 PRD §17.4 E2E acceptance scenarios pass** from a fresh `git clone`.
- **Spoken Script / Speaker Notes:**
  > "Every number we report on engineering speed was measured directly on this CPU-only laptop. Cached protein resolution finishes in 193 ms median, warm SQLite prediction cache drops cold dual-model runs from 37 seconds to 584 ms, and site-saturation jobs enqueue non-blockingly in 173 ms before the standalone WAL worker completes all 19 variants. Finally, under Gate H we validated a fresh git clone with zero uncommitted artifacts: 0 secrets, clean frontend Mol* build, 36 out of 36 full test suite checks passing, and all 8 PRD end-to-end acceptance scenarios verified."
- **Mandatory Scientific Guardrail:** Candidly note that `Docker Desktop` is absent on this Windows evaluation host, so Compose YAML syntax and Dockerfiles were verified statically while the identical 3-process stack (`uvicorn`, `scan_worker.py`, `next start`) ran natively.

---

### Slide 13 — Honest Limitations, Licensing Hygiene & V2 Roadmap (10:35 – 11:10)

- **Slide Title:** *Known Scientific Boundaries, IP Hygiene & Disciplined V2 Scope*
- **Visual Layout:** Three vertical columns: *Statistical & Data Boundaries* | *Modeling & Biophysical Limits* | *Future V2 Extensions (Strictly Out of V1)*.
- **Slide Bullet Points:**
  - **Dataset & Statistical Boundaries:** `M = 19 < 20` calibration clusters (`exploratory / coarse` coverage); **`66.2%` `EC 3` bias**; only `14` test stabilizers (`13` in `common_test` — Gate 3 `FAIL`).
  - **Biophysical & Assay Blind Spots:** Stability ($\Delta\Delta G$) ignores $k_{\text{cat}}/K_M$, substrate specificity, soluble expression, pH/ionic strength/cosolvent conditions, and multi-mutant **epistasis**; low model disagreement still fails when `ProteinMPNN` shares blind spots.
  - **Strict License Boundaries:** Zero raw `FireProtDB 2.0` / `ThermoMutDB 2.0` rows in git or Demo Pack (`THIRD_PARTY_LICENSES.md`).
  - **Deferred V2 Directions (Not Implemented in V1):** Expand calibration clusters (`M >= 30`, Mondrian EC strata), multi-point epistasis (`ThermoMPNN-D`), direct $\Delta T_m$ & pH/temperature heads, and wet-lab assay feedback loops (PDF report deferred as P1).
- **Spoken Script / Speaker Notes:**
  > "Strong engineering requires owning your boundaries. First, 19 eligible calibration clusters leave our conformal intervals exploratory rather than guaranteeing conditional EC coverage, and 66% of clean mutations come from hydrolases. Second, thermodynamic stability never guarantees catalytic turnover or expression under industrial pH and solvent conditions, and single-point predictions neglect epistasis. Those exact gaps motivate clean V2 extensions like multi-mutant ThermoMPNN-D, condition-aware fine-tuning, and expanding cluster-disjoint calibration beyond 30 enzymes—none of which we blurred into V1."
- **Mandatory Scientific Guardrail:** Maintain clear V1 vs V2 separation—no unverified V2 features or conditional-coverage promises are claimed.

---

### Slide 14 — Conclusion & Anticipated Examiner Q&A Cheat-Sheet (11:10 – 12:00+)

- **Slide Title:** *Summary of Gates A–H & Key Defense Takeaways*
- **Visual Layout:** Gate A–H milestone timeline ribbon along the top (`PASS / COMPLETE` across all 8 gates) + concise 5-question Q&A matrix referencing [`docs/INTERVIEW_PREP_SUMMARY.md`](INTERVIEW_PREP_SUMMARY.md) §7.
- **Slide Bullet Points:**
  - **What We Built (`v1.0.0-enzystab-v1`):** First-principles leakage-controlled enzyme stability workbench combining dual MIT predictors (`SPURS` + `ThermoMPNN`), `Biotite` biological-assembly context, `M-CSA`/`UniProt` risk tiers, exploratory conformal + OOD guardrails, and an interactive **Mol\* Pareto UI**.
  - **Why Examiners Can Trust It:** Proven `2×–3×` overlap warning, honest Gate E **`NO-GO`** custom stacker rejection, `21,992` crystal additive exclusions, `36/36` passing automated tests, and `0` restricted data/paid services.
  - **Quick Q&A Anchors:** *(1) Why keep a NO-GO negative result? (2) Why subprocess venvs over one environment? (3) Why cluster-level conformal vs row-level? (4) Why SQLite WAL vs Redis/Celery? (5) How is FireProtDB/ThermoMutDB licensing respected?*
- **Spoken Script / Speaker Notes:**
  > "To conclude: EnzyStab V1 passed all eight PRD gates from environment reproducibility to clean-clone release. Its core thesis contribution is as much methodological as software: we showed empirically that overlap inflates enzyme ddG accuracy two-to-three fold, had the discipline to reject our own custom stacker when it failed to beat SPURS on unseen clusters, exposed sequence-based OOD failure modes, and unified structural catalytic and oligomer warnings inside a zero-cost tool that biologists can run offline today. Thank you—I welcome your questions."
- **Mandatory Scientific Guardrail:** Keep `"Stability is not activity"` and `"exploratory / coarse (M = 19 < 20)"` front-and-center during examiner Q&A.
