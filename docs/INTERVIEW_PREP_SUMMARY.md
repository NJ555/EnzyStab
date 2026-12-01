# EnzyStab V1 — Interview & Viva Preparation Summary

**Project Title:** EnzyStab V1 — Leakage-Controlled, Functional-Context-Aware Enzyme Mutation Stability Workbench  
**Author:** Neeraj Jayaswal (`23111032`, B.Tech Major Project)  
**Governing Specification:** [EnzyStab_PRD_v1.1.md](../EnzyStab_PRD_v1.1.md)  
**Status:** All Scientific Experiments (E1–E5) & Product Delivery (Phases 0–7) Complete

---

## 1. Elevator Pitch (30 Seconds)

> **What problem does EnzyStab solve?**  
> Standard protein stability ($\Delta\Delta G$) predictors look artificially accurate in published papers because models evaluate on proteins closely related to or duplicated from their training sets, silently flip stabilizing/destabilizing sign conventions, ignore numbering offsets between FASTA/UniProt/PDB structures, and rank destabilizing or catalytically lethal active-site mutations highly.  
> **EnzyStab V1** is an end-to-end, ₹0-budget scientific workbench that integrates dual inverse-folding predictors (**SPURS** and **ThermoMPNN**) over isolated process boundaries, audits true unseen-enzyme generalization under strict 30%-identity clustering and supervised-training overlap controls, wraps predictions in **exploratory cluster-aware conformal uncertainty + sequence/embedding OOD warnings**, annotates **catalytic, cofactor, metal, and biological-assembly interface proximity** via Biotite/M-CSA/UniProt, and presents mutation candidates in an interactive **Next.js + Mol\* 3D Pareto frontier interface** backed by a persistent **SQLite WAL worker**.

---

## 2. Why Enzymes Break Naive $\Delta\Delta G$ Pipelines (Core Problem Statement)

1. **Data Leakage & Overlap Inflation:** Benchmark proteins in enzyme engineering frequently overlap with MegaScale (`Tsuboyama et al.`) or FireProt training splits, or exceed 30% sequence identity with training proteins.
2. **Stability-Activity Trade-Off ("Stability Is Not Activity"):** Stabilizing a catalytic triad or cofactor-binding pocket often rigidifies transition-state dynamics and kills catalysis (`11` of `15` classic literature stabilizers sit close to functional machinery; in our `P00918` Carbonic Anhydrase II scan, ThermoMPNN's #1 stability hit `N67W` directly hits a curated catalytic/active-site coordinate at `0.0 Å`).
3. **Structure Resolution & Oligomer Blindness:** Many enzymes are oligomeric metalloenzymes (e.g., `P9WGE7` Iron SOD `1IDS` is a 4-chain tetramer with 4 catalytic `FE` atoms). Evaluating only an asymmetric-unit monomer without biological assembly context or ligand filtering misses subunit interfaces (`34` mutations in our benchmark had interface $\Delta\text{rSASA} > 0.1$) or treats crystallization additives (`HOH`, `SO4`, `GOL`) as biological ligands.
4. **Silent Numbering & Sign Errors:** PDB `auth_seq_id` (plus insertion codes `ins_code`) frequently differs from canonical UniProt residue indices and FASTA positions, and different predictors use opposite signs (`< 0` stabilizing vs `> 0` stabilizing).

---

## 3. Data Pipeline & Strict Leakage Controls (Phase 1 — Gate B)

### Ingestion Funnel ([DATA_CARD.md](../DATA_CARD.md), [PHASE1_GATE_B_REPORT.md](PHASE1_GATE_B_REPORT.md))
- **Raw Sources:** `FireProtDB 2.0` (`12,915,271` raw measurements; `5,465,664` experiments) + `ThermoMutDB 2.0` (`15,098` raw rows).
- **Rigorous Filtering:**
  - Excluded high-throughput non-enzyme/proxy Domainome (`8,142,376 + 1,183,342` rows) and MegaScale (`604,920` rows) blocks from benchmark ground truth, retaining only single-point experimental enzyme $\Delta\Delta G$ records with traceable `EC 1–7` numbers.
  - Caught & excluded **`112`** legacy ThermoMutDB rows with internal `EFFECT_SIGN_CONFLICT`, **`978`** 2026 ThermoMutDB additions with unverified sign polarity, **`2,464`** PDB-offset/WT mismatches, **`1,285`** duplicates, and **`261`** **`CONFLICTED`** replicate groups (`spread > 1.0 kcal/mol` or opposite signs).
- **Final Clean Enzyme Benchmark:** **`2,092`** unique clean mutations across **`97`** unique enzyme sequences (**`85`** sequence clusters at **30% identity / 80% coverage** via **MMseqs2 `18-8cc5c+ds-1`** inside WSL2 Ubuntu).
- **Honest Dataset Biases Tracked:**
  - **EC 3 Skew (`66.2%`):** `1,385 / 2,092` mutations belong to Hydrolases (`EC 3`).
  - **Class Imbalance:** Only **`8.5%`** (`177`) are stabilizing ($\Delta\Delta G \le -0.5\text{ kcal/mol}$), leaving just `14` stabilizing mutations in `test` (`13` in `common_test`).
- **Frozen Cluster-Disjoint Splits:**
  - **`train`**: `53` clusters / `1,697` mutations
  - **`calibration`**: `20` clusters / `269` mutations (never touched until Phase 5 conformal calibration)
  - **`test`**: `12` clusters / `126` mutations (`100%` zero known overlap with MegaScale & FireProt `train+val`; untouched during feature engineering & tuning)

---

## 4. Scientific Experiments & Honest Negative Findings (E1–E5)

### Experiment E1 — Leakage-Controlled Benchmarking (Phase 3 — Gate D)
On the untouched zero-known-overlap `common_test` slice (**`10` clusters / `117` mutations** across both 3D models):

| Predictor | Cluster-Macro MAE `[95% Boot CI]` | Cluster Median MAE | Row MAE | Spearman $\rho$ | PR-AUC (`<-0.5`) | CPU Median Latency / Peak RSS |
|---|---:|---:|---:|---:|---:|---|
| **SPURS** (`luo-group/SPURS`) | **`2.1394`** `[0.8788, 3.8500]` | **`0.8867`** | **`1.3662`** | `0.4118` | **`0.6642`** | `7.52 s` / `5,684 MB` |
| **ThermoMPNN** (`Kuhlman-Lab`) | `2.1925` `[0.9569, 3.9154]` | `1.0939` | `1.3915` | **`0.4602`** | `0.5739` | **`0.53 s`** (**~14× faster**) / `1,868 MB` |
| **Physicochemical GBDT** *(train-fit)* | `2.6195` `[1.3877, 4.3382]` | `1.7196` | `1.9201` | `0.0038` | `0.1096` | — |
| **ESM-2 (8M) Seq-Only** *(train-fit, 95/117)* | `2.6150` `[1.1224, 4.7409]` | `1.2893` | `1.9911` | `0.0887` | `0.1082` | — |

- **Key Result #1 (Parity + Speed):** Paired cluster bootstrap (`B = 10,000`) found **no statistically significant MAE difference** between SPURS and ThermoMPNN ($\Delta\text{MAE} = -0.0530$, `95% CI [-0.2713, +0.1051]`), while ThermoMPNN is **~14× faster on CPU** and uses **~3× less RAM**. Both beat physicochemical and ESM-2 8M baselines statistically (`~0.43–0.48 kcal/mol`).
- **Key Result #2 (Exposure Inflation Proof):** On `nontest` clusters overlapping **MegaScale** (`5` clusters, `149` muts), ThermoMPNN / SPURS achieved `0.6218` / `0.7176` MAE; on MegaScale/FireProt overlap (`26` clusters), `1.01` / `0.97` MAE — versus **`2.14–2.19 kcal/mol`** on truly unseen enzymes. **Standard benchmarks understate unseen-enzyme error by 2×–3×.**

### Experiments E2 & E5 — Custom Stacker (`NO-GO` Verdict! Phase 4 — Gate E)
- **What we tested:** Trained compact regularized stackers (`Path A`: `Ridge`, `ElasticNet`, `Huber`, shallow `GBDT`) strictly inside `train` (`5-fold GroupKFold(cluster_id)`) on MegaScale-unexposed clusters (`43` clusters / `1,461` muts) plus a frozen `ESM-2 8M + Biotite` ablation (`Path B`).
- **Result on untouched `common_test`:**
  - `Path A Primary` (`ElasticNet` full): cluster-macro MAE **`2.1756`** vs `SPURS` **`2.1394`** ($\Delta = +0.0362$, `95% CI [-0.1547, +0.2587]`) and vs `ThermoMPNN` `2.1925` ($\Delta = -0.0169$, `[-0.1332, +0.1194]`).
  - `Path B` (`ESM-2 8M + Biotite`, `9/95`): `2.4355` MAE (beats physicochemical Ridge by `-0.3421`, validating structural context helps PLMs, but still lags SPURS/ThermoMPNN by `~0.24–0.30 kcal/mol` with $\rho = 0.0244$).
- **Why declaring `NO-GO` was the right scientific decision:** Both SPURS and ThermoMPNN already share an inverse-folding (`ProteinMPNN`) structural prior and correlate strongly, so stacking with a modest dataset adds bias (e.g., training intercept `+1.2975` hurt extreme stabilizers like `P03958` `-8.64 kcal/mol`) without improving unseen-cluster MAE. **V1 drops forced consensus scoring and displays SPURS + ThermoMPNN side-by-side with explicit disagreement.**

### Experiments E3 & E4 — Conformal Intervals, OOD & Catalytic Audit (Phase 5 — Gate F)
- **Conformal Calibration (`calibration` split: `M = 19` common-eligible clusters / `255` muts):**
  - Because `M = 19 < 20` independent clusters, EnzyStab explicitly marks all intervals **`exploratory / coarse (M = 19 < 20)`** (PRD §8.8).
  - `cluster_single_rep_90`: half-widths **`±5.3131 kcal/mol`** (SPURS) and **`±5.3643 kcal/mol`** (ThermoMPNN) achieved **`95.73%` (`112/117`) empirical mutation coverage** (`83.24%` cluster-macro) on untouched `common_test`.
  - `cluster_max_90`: `±15.88 / ±16.74 kcal/mol` covered `10/10` clusters simultaneously, demonstrating the finite-sample width cost of extreme tail errors (`15.88–22.75 kcal/mol`).
- **Why Disagreement Alone Is Not Enough:** On `test`, inter-model disagreement `|SPURS - ThermoMPNN|` had near-zero correlation with error ($\rho \approx -0.01$ to $+0.03$) because shared ProteinMPNN backbones often fail *together* on novel enzymes. In contrast, **`nearest_train_seq_id` ($\rho = -0.4330$)** and **`esm2_cosine_dist` ($\rho = +0.3750$)** track unseen error meaningfully and drive OOD `caution` / `insufficient_evidence` flags.
- **Catalytic & Biological Assembly Audit (`97` proteins / `2,092` muts):**
  - **`89 / 97` (`91.8%`)** benchmark proteins annotated via M-CSA (`26`), curated UniProt ECO (`70`), and homology ECO (`38` separated tier).
  - Excluded **`21,992`** solvent water & crystallization buffer entities (`HOH`, `SO4`, `GOL`, `PEG`) while preserving `21` enzymes with biological metals/cofactors.
  - Full-chain saturation scans on **3 enzyme case studies (`11,780` total mutants)**:
    - `P00720` (T4 Lysozyme, `EC 3`, `2LZM`): classic `C54T` cleanly leads all views (`17.42 Å` from M-CSA).
    - `P9WGE7` (*M. tb* Iron SOD, `EC 1`, `1IDS` 4-chain + `FE`): oligomer assembly check caught interface mutation `E63C` (`>8 Å` monomer annotation, but `interface_delta_rsasa = 0.3527`), while Pareto surfaced safe stabilizer `D101A` (`20.0 Å`).
    - `P00918` (Carbonic Anhydrase II, `EC 4`, `AF-P00918-F1` untouched `test` cluster): Stability-first #1 (`N67W`) hit `Direct Overlap (0.0 Å)`; Pareto surfaced `V222L` / `K39I` under OOD `caution`.

---

## 5. Software Engineering Architecture & Measured Performance

- **Technology Stack (₹0 Budget):**
  - **Frontend:** Next.js `15.5.29`, React `18.3.1`, TypeScript `5.7.3`, **Mol\* `4.10.0`** (local bundle in `public/molstar`), custom SVG Pareto scatter plot (`ParetoScatterPlot.tsx`), 6 PRD screens.
  - **Backend:** FastAPI (`backend/app/api/v1.py`), Pydantic v2, Biotite `1.8.0`, SQLAlchemy + **SQLite WAL** (`busy_timeout=15000`), reproducible `CSV`/`JSON`/`HTML` exports (PDF intentionally deferred as P1).
  - **Worker:** Separate [`scan_worker.py`](../backend/app/workers/scan_worker.py) process with atomic job claiming + `recover_stale_running_jobs()` crash recovery.
  - **Predictors:** Python `3.13` core invoking Python `3.12` isolated venvs (`ThermoMPNN`, `SPURS`) over JSON subprocess adapters (`ml/adapters/`).
  - **Zero-Network Offline Demo Pack:** [`artifacts/demo_fixtures/`](../artifacts/demo_fixtures/NOTICE.md) containing CC0/CC BY 4.0 structures (`EC 1–4`) with zero restricted FireProtDB/ThermoMutDB rows.
- **Measured CPU-Only Laptop Latencies** (`Windows 11`, `i5-1155G7`, `15.65 GB RAM` — [`latency_benchmark_v1.json`](experiments/latency_benchmark_v1.json)):
  - `GET /api/v1/health`: P50 `5.05 ms` (`P95 17.19 ms`)
  - Cached protein resolve (`P00720`, `164` aa): P50 **`192.62 ms`** (`P95 276.14 ms`)
  - Single mutation cold (both predictors): `36.98 s` (`36,980.91 ms`) -> warm SQLite cache: P50 **`583.73 ms`** (`P95 596.90 ms`, ~63× speedup)
  - Live `19`-mutant site saturation: HTTP `202` enqueue `173.07 ms`, worker execution `36.75 s` (`36,753.20 ms`)
  - Offline Demo Pack (`3,078–4,940` variants): `149.76–243.96 ms` load, `143.12–247.92 ms` Pareto top-200 slice; full-scan exports P50 CSV `189.23 ms` / JSON `195.60 ms` / HTML `113.56 ms`.

---

## 6. Known Honest Limitations & Future Work

1. **Calibration Sample Size (`M = 19 < 20`):** Limits conformal guarantees to `exploratory / coarse` marginal bands; expanding cluster-disjoint calibration enzymes (`EC 1–7`) beyond `M >= 20` (and stratified Mondrian conformal per EC/structure tier) is the top scientific priority.
2. **EC 3 Skew & Few Tested Stabilizers:** `66.2%` of benchmark mutations are `EC 3`, and only `13` stabilizing mutations sit in `common_test`.
3. **Shared Inverse-Folding Blind Spots:** Because both SPURS and ThermoMPNN rely on ProteinMPNN representations, low disagreement does not prove low error when sequence similarity to `train` is low (`< 30%`).
4. **Stability != Activity / Expression:** M-CSA, UniProt, and HETATM distances warn against disrupting known pockets/interfaces, not functional fitness or conformational kinetics.
5. **CPU Batch Speed & Packaging Scope:** Full-chain saturation (`~3,000+` variants) runs cleanly in seconds to ~1 minute on CPU via `ThermoMPNN`, while `SPURS` uses ~5.7 GB peak RSS (`~7.5 s` median protein batch); P1 PDF export and P2 multi-mutation epistasis / MD / wet-lab feedback loops remain explicitly out of V1 scope.

---

## 7. Anticipated Viva / Interview Q&A

- **Q1: Why didn't you deploy your custom ML stacker (Phase 4)? Isn't a negative result a failure?**  
  *Answer:* On the contrary — rejecting a custom model under pre-registered rules (`Gate E`) proves scientific rigor. Our ElasticNet stacker obtained `2.1756` cluster-macro MAE vs `2.1394` for SPURS ($\Delta = +0.0362$, CI crossing zero). Shipping a worse consensus score just to claim "custom ML" would violate leakage-controlled benchmarking principles. Keeping SPURS + ThermoMPNN side-by-side gives engineers transparent uncertainty when two top models disagree.
- **Q2: Why did you isolate ThermoMPNN and SPURS into separate subprocess virtualenvs instead of one Python environment?**  
  *Answer:* Upstream research repositories pin incompatible PyTorch, PyG, and Transformers/Fair-ESM versions with FastAPI/Biotite (`Python 3.13` vs `3.12`). Subprocess JSON bridges keep each predictor pinned to its exact upstream commit and weight SHA256 without dependency hell, while remaining containerizable via Compose.
- **Q3: Why use `cluster_id` conformal calibration instead of standard row-level split conformal?**  
  *Answer:* Protein mutations within the same enzyme family are heavily correlated (one DMS protein can contribute hundreds of rows). Row-level calibration violates exchangeability and drastically under-covers unseen enzymes; cluster-level calibration uses independent 30%-identity enzyme clusters as the exchangeability unit.
- **Q4: Why SQLite WAL + a Python polling worker instead of Redis + Celery + PostgreSQL?**  
  *Answer:* Under a ₹0 local workstation constraint, SQLite in WAL mode (`busy_timeout=15000`) plus a single lightweight worker handles concurrent FastAPI reads and durable background writes with zero external daemon overhead, surviving API restarts and supporting automatic `running`-job crash recovery at startup.
- **Q5: How do you prevent licensing violations when shipping an Offline Demo?**  
  *Answer:* `artifacts/demo_fixtures/` includes only CC0 (RCSB PDB), CC BY 4.0 (UniProt, AlphaFold DB), M-CSA curated site metadata, and MIT model predictions (`SPURS`/`ThermoMPNN`). Zero rows from `FireProtDB 2.0` or `ThermoMutDB 2.0` are committed or bundled.
