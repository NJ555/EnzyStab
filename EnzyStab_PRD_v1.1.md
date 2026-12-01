# EnzyStab — Product Requirements Document (PRD)

**Product:** EnzyStab — Enzyme-Aware Mutation Prioritization & Stability Intelligence Platform  
**Document:** Product Requirements Document  
**Version:** 1.1 — Final Reviewed Baseline (Pre-Implementation)  
**Date:** 15 November 2026  
**Project owner:** Neeraj Jayaswal  
**Project type:** B.Tech Biotechnology Major Project; computational / dry-lab research + software product  
**Target implementation window:** 6–8 months (solo student, part-time; subject to dataset and compute feasibility)  
**Budget constraint:** ₹0 mandatory spend; open-source software and free-tier compute only  
**Status:** Product scope and implementation controls consolidated after two independent AI reviews. Empirical dataset feasibility, exact model/checkpoint selection, licensing and deployment performance remain subject to the stated gates.

---

## 0. How to read and review this document

This PRD is intended to be understandable by a professor, computational biologist, AI/ML engineer, software engineer, or a future contributor who has not participated in the planning discussions.

- **Normative requirements** use the words **MUST**, **SHOULD**, and **MAY**.
- **V1** means the version intended for the B.Tech major-project delivery.
- **V1.5** means a high-value improvement only after V1's scientific pipeline is working.
- **V2** means a post-V1 research extension. V2 items are not required for the initial academic submission.
- A proposed model is not automatically selected. The PRD defines a controlled selection process and decision gates.
- Performance numbers are targets to measure, not claims of already-achieved performance.
- No prediction from EnzyStab is experimental confirmation, proof of activity retention, or a substitute for laboratory validation.

### Review status

| Area | Status | Owner / decision gate |
|---|---|---|
| Product vision and scope | Proposed baseline | Project owner approves |
| Dataset feasibility | Not yet measured | Data audit in Phase 1 |
| Model selection | Deliberately open | Benchmark gate in Phase 2 |
| Sign convention and labels | Defined below; source adapters must be tested | Data pipeline tests |
| Catalytic-risk policy | Heuristic annotations, not activity prediction | Scientific review |
| Latency targets | To be baselined on free hardware | Performance testing |
| Licensing | Must be audited for each exact dataset, code release and checkpoint | Week 1 gate |

### 0.1 Revision history and decisions from independent reviews

- **Version 1.0:** Initial product scope, scientific definitions, dataset plan, model strategy, architecture and 28-week roadmap.
- **Version 1.1:** Added pretrained-baseline exposure auditing; defined a primary endpoint; made custom-model training conditional and staged; introduced quantitative dataset gates; separated direct thermodynamic labels from proxies; added biological-assembly, oligomer-interface and ligand/cofactor context; added PDB-author numbering and common-structure comparison rules; isolated model adapters; selected SQLite/local worker as the zero-cost default; added an offline demo pack; moved the vertical slice earlier; reduced the roadmap to 22 planned weeks plus contingency; corrected the ThermoMutDB DOI and tightened license documentation.

### Review reconciliation

The two independent reviews were treated as technical input, not as automatic requirements. V1 adopts their strongest shared recommendations: baseline supervised-training-exposure audits, a conditional exposure-aware stacker as the first custom-model path, numeric data-feasibility gates, one pre-registered primary endpoint, oligomer/ligand context, explicit PDB-author numbering, isolated model environments, SQLite/local worker defaults, an early vertical slice and offline demo fixtures.

A five-fold CV+/jackknife+ implementation is not mandated because cross-validation conformal methods do not automatically solve cluster-level exchangeability, and naive cluster-weighted residual quantiles do not by themselves establish a coverage guarantee. Any alternative must be justified by a method-specific reference and evaluated at the cluster level. Similarly, the offline fixture pack is required to be network-independent after setup, but no unsupported `<200 ms` full-application guarantee is made.

## Contents

1. [Executive summary](#1-executive-summary)
2. [Product goals, non-goals and success definition](#2-product-goals-non-goals-and-success-definition)
3. [Target users and use cases](#3-target-users-and-use-cases)
4. [V1 scope and prioritization](#4-v1-scope-and-prioritization)
5. [Scientific definitions and interpretation policy](#5-scientific-definitions-and-interpretation-policy)
6. [Dataset strategy and data engineering](#6-dataset-strategy-and-data-engineering)
7. [Protein structure and functional annotation pipeline](#7-protein-structure-and-functional-annotation-pipeline)
8. [AI/ML strategy and model selection](#8-aiml-strategy-and-model-selection)
9. [Ranking and candidate prioritization](#9-ranking-and-candidate-prioritization)
10. [User interface requirements](#10-user-interface-requirements)
11. [Functional requirements and acceptance criteria](#11-functional-requirements-and-acceptance-criteria)
12. [Non-functional requirements](#12-non-functional-requirements)
13. [Technical architecture](#13-technical-architecture)
14. [Evaluation and validation plan](#14-evaluation-and-validation-plan)
15. [Free development and compute plan](#15-free-development-and-compute-plan)
16. [Development roadmap and project steps](#16-development-roadmap-and-project-steps)
17. [Testing strategy](#17-testing-strategy)
18. [Risk register and mitigations](#18-risk-register-and-mitigations)
19. [Deployment, repository and handover](#19-deployment-repository-and-handover)
20. [V2 roadmap](#20-v2-roadmap-not-v1-commitments)
21. [Open decisions before implementation freeze](#21-open-decisions-before-implementation-freeze)
22. [Definition of Done](#22-definition-of-done-v1-release-checklist)
23. [Glossary](#23-glossary)
24. [References and primary resources](#24-references-and-primary-resources)

---

# 1. Executive summary

## 1.1 Product definition

**EnzyStab is a research-oriented computational platform that helps enzyme researchers screen and prioritize candidate single-amino-acid mutations using experimentally grounded stability prediction, structural context, catalytic-region annotations, and transparent uncertainty information.**

A user provides an enzyme sequence or identifier and selects one mutation, a set of mutations, or a whole-protein saturation scan. EnzyStab resolves the relevant protein structure when available, maps sequence positions to structure residues, runs selected stability predictors, annotates the mutation's structural and catalytic context, and produces an explainable shortlist with provenance and downloadable results.

The product is not intended to claim that a stabilizing mutation necessarily preserves enzyme activity. The first release predicts or benchmarks **stability** and separately reports **potential functional-risk annotations**. It does not predict catalytic activity unless a separate, independently validated activity model is developed in the future.

## 1.2 The problem

Researchers can already access protein-stability models, mutation datasets, structure viewers, and catalytic-site databases. The workflow is fragmented, and model outputs can be difficult to interpret for a particular enzyme. Common risks include:

1. A general-purpose predictor may not generalize to an enzyme family absent from its training data.
2. A mutation index in a FASTA sequence may not match a PDB chain's residue numbering.
3. A predicted stability gain may be accompanied by a mutation at or near an annotated catalytic or ligand-binding residue.
4. A point estimate may appear precise even when the input is unfamiliar, the structure is low-confidence, or models disagree.
5. Training and testing on related proteins or duplicate measurements can produce inflated results.

EnzyStab brings these concerns into one reproducible workflow and makes its limits visible.

## 1.3 Core product promise

For a supported enzyme and candidate mutation set, EnzyStab should answer:

- What stability change do the selected model(s) predict?
- What is the predicted uncertainty or model disagreement?
- How similar is this input to proteins used during model development?
- Where is the mutation in the structure, and what is its local environment?
- Is the position annotated as catalytic, ligand-binding, metal-binding, or otherwise functionally important?
- Which candidates are worth reviewing first, and what evidence supports that ranking?
- Can another researcher reproduce the result from recorded data, model, structure and configuration versions?

## 1.4 Primary research contribution

The project will not claim to invent protein stability prediction. Its intended contribution is a **leakage-controlled, enzyme-focused evaluation and mutation-prioritization workflow** that investigates:

1. How well existing general-purpose stability predictors transfer to enzyme proteins and unseen enzyme sequence clusters.
2. Whether a lightweight enzyme-adapted model or calibrated combination of predictors improves held-out enzyme performance or ranking.
3. Whether uncertainty and catalytic-region annotations make mutation prioritization more transparent and appropriately cautious.

Any novelty claim must be revisited after a structured literature review. A negative result (for example, a general model outperforming the enzyme-adapted head) is still a valid research finding if the experiment is well designed and reported honestly.

---

# 2. Product goals, non-goals and success definition

## 2.1 Goals

| ID | Goal | Evidence of success |
|---|---|---|
| G-01 | Build a reliable enzyme mutation input and residue-mapping workflow | Automated validation tests; reviewed mapping case studies |
| G-02 | Benchmark relevant open stability predictors on an enzyme-focused dataset | Reproducible benchmark table with fixed splits and pinned versions |
| G-03 | Train and evaluate a compact enzyme-adapted predictor if data support it | Held-out cluster results, ablations and model card |
| G-04 | Report uncertainty and unfamiliar-input warnings | Calibration and OOD evaluation, with limitations stated |
| G-05 | Add catalytic/functional-region context without claiming activity prediction | M-CSA/UniProt provenance, distance annotations and 3D view |
| G-06 | Rank single-mutation candidates for researcher review | Ranked table and transparent multi-criteria view |
| G-07 | Deliver a usable web application and REST API | End-to-end tests; local Docker Compose demo |
| G-08 | Keep development cost at zero | No mandatory paid API, cloud GPU, hosting, or dataset purchase |
| G-09 | Make results reproducible | Versioned data/model/configuration manifest and exports |

## 2.2 Non-goals for V1

EnzyStab V1 will **not**:

- Train a protein foundation model from scratch.
- Claim state-of-the-art performance before an independent test demonstrates it.
- Predict enzyme activity, catalytic rate, substrate specificity, expression, solubility, thermostability under every condition, or production yield.
- Assume that a stability improvement means a better enzyme.
- Perform molecular dynamics simulations or full physics-based energy minimization for every candidate.
- Predict a new 3D structure for every mutant as part of the normal interactive request.
- Make multi-mutant epistasis or insertion/deletion prediction a V1 acceptance requirement.
- Treat FoldX-generated structures or scores as experimental ground-truth measurements.
- Require paid cloud services, paid model APIs, paid databases, or a continuously hosted GPU endpoint.
- Add user billing, subscriptions, Kubernetes, or microservices without an evidence-based need.

## 2.3 Success criteria

The project is successful when it can deliver a scientifically defensible, reproducible enzyme-focused benchmark and a working application that exposes the evidence and limitations behind candidate predictions. It is **not** necessary for the student model to outperform every published baseline to pass this success definition.

A credible result can be:

- The custom model improves ranking on a subset of held-out enzyme families; or
- It does not improve on SPURS/ThermoMPNN, but a carefully controlled benchmark reveals where the existing models generalize or fail; or
- The catalytic annotation and uncertainty layers provide useful triage information while stability prediction remains a baseline integration task.

---

# 3. Target users and use cases

## 3.1 Primary personas

### Persona A — Enzyme engineering student / wet-lab researcher

**Needs:** Screen a set of candidate mutations before ordering or constructing variants. Understand whether a candidate is predicted to be stabilizing, where it sits in the structure, and whether it lies near known catalytic or binding residues.

**Pain points:** Fragmented tools, manual residue mapping, hard-to-compare prediction scores, no visible uncertainty, and difficulty creating a reproducible shortlist.

### Persona B — Computational biology researcher

**Needs:** Compare stability-prediction approaches on a protein or dataset, inspect data provenance, and reproduce a benchmark run.

**Pain points:** Inconsistent sign conventions, duplicate measurements, hidden data leakage, unclear structure provenance, and model versions that change between runs.

### Persona C — Faculty reviewer / project evaluator

**Needs:** Understand the scientific question, data quality, model choices, evaluation design, limitations, and what is genuinely contributed by the student.

**Pain points:** Projects that are only a UI around a pretrained model, exaggerated novelty, random data splits, and unsupported claims about function or accuracy.

## 3.2 Core user journeys

### Journey 1 — Analyze one mutation

1. User enters a FASTA sequence, UniProt accession or PDB identifier.
2. System validates the sequence and resolves an appropriate structure if available.
3. System shows the selected canonical sequence, chain, structure source, and residue mapping.
4. User enters a substitution such as `A50V` using the displayed sequence numbering.
5. System validates wild-type residue and position.
6. System runs the configured predictor(s) and structural annotation pipeline.
7. Results show predicted ΔΔG, derived class, uncertainty, model agreement, structure confidence, and catalytic/binding-site context.
8. User opens the 3D view and exports a reproducible result.

### Journey 2 — Run a saturation scan

1. User resolves an enzyme.
2. User chooses a full sequence scan or a selected residue range.
3. System estimates the number of variants (`19 × scanned positions`) and displays expected resource requirements.
4. The scan runs as a background job with visible status and cancellation where feasible.
5. User reviews ranked mutations, filters by predicted stability, uncertainty, OOD status and catalytic proximity.
6. User views a Pareto-style comparison rather than relying on one opaque composite score.
7. User exports CSV/JSON/PDF outputs and configuration metadata.

### Journey 3 — Research benchmark

1. Researcher selects a frozen evaluation protocol and a benchmark dataset release.
2. Pipeline validates dataset manifest, splits and model versions.
3. Benchmark runs for selected predictors on the same records where each model's input requirements are satisfied.
4. Outputs include global and subgroup metrics, missing-coverage counts, confidence intervals, and failure analyses.
5. Results are exported with seeds, commit hashes, configuration and test-set identifiers.

---

# 4. V1 scope and prioritization

## 4.1 Priority definitions

- **P0 — Must ship:** Required for a scientifically credible V1 demonstration.
- **P1 — Should ship:** High-value if P0 pipeline is stable and timeline permits.
- **P2 — Future:** Planned extension after V1.
- **Out of scope:** Explicitly excluded from this project version.

## 4.2 Feature scope

| Feature | Priority | V1 definition |
|---|---|---|
| FASTA / UniProt / PDB input | P0 | Resolve and validate protein sequence; PDB/mmCIF upload after basic resolver is stable |
| Canonical, input-sequence and PDB-author numbering | P0 | User can select numbering reference; chain, `auth_seq_id` and insertion code are resolved explicitly |
| Sequence-to-structure mapping | P0 | Map input/canonical sequence to selected chain, author numbering and biological assembly; block ambiguous mappings |
| Structure provenance and quality | P0 | Experimental PDB vs AlphaFold vs user-uploaded; coverage, resolution/method, pLDDT and missing regions where available |
| Biological assembly context | P0 | Retrieve/use biological assembly when available; calculate chain-only and assembly-context interface descriptors |
| Ligand/cofactor/metal context | P0 | Annotate relevant non-polymer contacts using structure and curated annotations; do not treat every HETATM as functional |
| Single-mutation ΔΔG prediction | P0 | Continuous stability estimate from supported model(s), with sign and units |
| Site-saturation scan | P0 | Score all 19 alternative amino acids at a selected site; full scan is asynchronous |
| Existing model benchmarking | P0 | Benchmark SPURS and ThermoMPNN where installation, licenses and inputs permit; include a physicochemical baseline |
| Enzyme-specific learned component | P0, conditional | Prefer a small, exposure-aware meta-regressor/stacker over baseline predictions and descriptors; only train if dataset gates pass |
| Frozen-representation prediction head | P1, conditional | ESM-2 or SaProt representation + compact head as an ablation if data and free compute permit |
| Structural context | P0 | rSASA, local contacts, chain-vs-assembly exposure, secondary structure where available, pLDDT, physicochemical deltas |
| Catalytic and functional annotations | P0 | M-CSA and UniProt evidence with provenance and mapping confidence |
| Catalytic / ligand / oligomer-interface risk flags | P0 | Heuristic evidence flags, never an activity prediction or proof of functional loss |
| Uncertainty and OOD | P0 | Model disagreement and sequence-exposure warnings; cluster-aware intervals only when calibration supports them |
| Candidate shortlist and Pareto view | P0 | Expose stability, uncertainty, OOD and functional-context risk separately |
| 3D viewer | P0 | Mol* with mutation, assembly interface and curated functional annotations highlighted |
| Offline demo fixtures | P0 | Three or four curated enzyme examples with precomputed scans and cached annotation/structure assets, subject to license review |
| Reproducible exports | P0 | CSV, JSON and HTML report with provenance; PDF export is P1 |
| Reproducible experiment records | P0 | Store data/model/config/structure versions, training exposure and run provenance |
| Double/multi-mutation and epistasis | P2 | Separate evaluation after V1; compare additive baseline with specialist methods |
| ΔTm prediction | P2 | Separate endpoint/head/dataset; never mix with ΔΔG labels |
| Experimental-condition-aware model | P2 | Only after metadata completeness and data-volume audit |
| Automated combination design | P2 | Future, gated by multi-mutant validation |
| Molecular dynamics / per-mutant de novo folding | Out | Not suitable for the free/solo V1 scope |
| New foundation-model training | Out | Not required or feasible for this project |

### Thesis-critical versus application requirements

If the schedule becomes constrained, protect the scientific thesis-critical work first: data harmonization, baseline reproduction, baseline-exposure audit, cluster-disjoint evaluation, uncertainty evaluation where supported, and honest catalytic-context analysis. The application can be reduced to the working vertical slice, results table, 3D sample view and CSV/JSON/HTML export. PDF export, accounts, cloud persistence and cosmetic dashboard work must not delay the research.

## 4.3 MVP definition

The smallest complete end-to-end milestone is:

- Input one enzyme sequence, UniProt accession or PDB ID.
- Resolve a usable structure or explicitly report that structural context is unavailable.
- Map at least one mutation correctly, including the selected numbering reference.
- Run one validated baseline predictor on a single mutation.
- Display the normalized ΔΔG result, model/version, structure provenance and scientific limitations.
- Save the run and export JSON.

This vertical slice MUST be demonstrated by **Weeks 8–9**, using one sample enzyme and one baseline predictor. A mock-data UI may be developed earlier, but it must be clearly labelled as mock data and must not be presented as scientific output.

# 5. Scientific definitions and interpretation policy

## 5.1 Protein mutation notation

A substitution is represented as:

`<wild-type amino acid><1-based position><mutant amino acid>`

Example: `A50V` means alanine at position 50 is replaced with valine. The application MUST verify that the wild-type amino acid at the chosen position matches the provided sequence before running a prediction.

The PRD distinguishes:

- **Input sequence position:** 1-based position in the sequence provided by the user.
- **Canonical sequence position:** position in the selected UniProt/canonical sequence, if mapped.
- **Structure residue identifier:** chain ID, author residue number, insertion code and residue name in the selected PDB/mmCIF structure.

These identifiers MUST NOT be silently treated as interchangeable.

## 5.2 ΔΔG target and sign convention

Different databases and prediction tools have used different ΔΔG definitions and sign directions. EnzyStab therefore adopts an explicit internal convention and records source definitions.

**Internal EnzyStab convention:**

- `ΔΔG_EnzyStab < 0`: predicted/observed stabilizing change.
- `ΔΔG_EnzyStab ≈ 0`: little or no measured stability change.
- `ΔΔG_EnzyStab > 0`: predicted/observed destabilizing change.
- Unit: kcal/mol.

For ΔΔG-only classification in V1:

| Normalized ΔΔG | EnzyStab label |
|---:|---|
| `< -0.5 kcal/mol` | Stabilizing |
| `[-0.5, +0.5] kcal/mol` inclusive | Neutral / near-neutral |
| `> +0.5 kcal/mol` | Destabilizing |

For ΔΔG-only classification, these thresholds match the experimental ΔΔG rule documented by FireProtDB 2.0. They are not universal labels for every endpoint or assay. The continuous ΔΔG regression value is the primary output; three-class labels are secondary interpretations. A **±1.0 kcal/mol threshold sensitivity analysis** MUST be reported because experimental measurement noise can be substantial and near-threshold labels are fragile.

**Critical ingestion requirement:** source raw values MUST be preserved. A source-specific adapter MUST document the published formula and sign orientation and transform the source into the EnzyStab convention. ThermoMutDB's published convention is opposite to FireProtDB's sign interpretation; values MUST be transformed only after confirming the source definition. The same verification is required for every prediction model's output. Never infer sign from the size or distribution of values.

A sign-orientation unit test MUST use multiple independently checked stabilizing and destabilizing controls from each source/model adapter. For ThermoMutDB, the published definition is ΔΔG = ΔG(WT) − ΔG(mutant), where positive values indicate stabilizing mutations; conversion to the EnzyStab convention therefore requires sign inversion. FireProtDB's experimental ΔΔG class rule uses negative values for stabilizing mutations. Model-specific outputs MUST be verified separately. If controls do not validate an adapter, that adapter is blocked from training, comparison or consensus until corrected.

## 5.3 Do not combine different targets

- Experimental ΔΔG is the primary V1 regression target.
- ΔTm is a separate physical endpoint and is not a substitute for ΔΔG.
- Normalized ΔΔG, fitness scores, sequence likelihoods and model-specific scores are not silently mixed with experimental ΔΔG.
- FoldX/Rosetta or other computed energy estimates are not experimental labels.
- A mutation with conflicting or incompletely documented measurements is retained with conflict metadata and excluded from clean supervised training unless a defensible rule is established.

## 5.4 Stability is not activity

A more stable enzyme is not necessarily more active. Active-site residues and local flexibility can be essential for catalysis. EnzyStab will label its functional-context output as **catalytic proximity / functional-region risk annotation**, not predicted activity and not proof of functional loss.

## 5.5 Interpretation of uncertainty

Uncertainty is not a guarantee that a prediction is right or wrong. EnzyStab will distinguish:

- **Model disagreement:** variability among independently run predictors or ensemble members.
- **Prediction interval:** an empirically calibrated interval from a held-out calibration set, when supported by the data.
- **OOD warning:** a heuristic flag based on sequence similarity, embedding distance, structure confidence and training-set coverage.

**Calibration limitations:** Split conformal methods have finite-sample marginal coverage only under their exchangeability assumptions. Mutation rows from the same protein or homologous cluster are not treated as independent calibration units. The default must calibrate at the protein-cluster level or use a separately justified group-conformal method. It does not automatically guarantee conditional coverage for every enzyme family or under distribution shift. The application MUST state the calibration population, coverage unit, sample count and measured held-out coverage.

---

# 6. Dataset strategy and data engineering

## 6.1 Candidate data sources and their roles

| Source | Intended role | Key considerations |
|---|---|---|
| FireProtDB 2.0 | Primary discovery and training-data source for experimental stability measurements | Very large aggregate; filter to enzyme records and true experimental ΔΔG; record source/dataset fields; data may aggregate several underlying studies |
| ThermoMutDB 2.0 | Complementary curated thermodynamic records and condition metadata | Smaller than FireProtDB; overlaps with literature and potentially other databases; source sign convention differs and must be normalized; FoldX structures/scores are modeled, not ground truth |
| ProTherm / ProThermDB | Legacy-source cross-check where accessible and permitted | Potential overlap with FireProtDB/ThermoMutDB; do not count duplicates as independent evidence |
| MegaScale | Contextual benchmark / auxiliary analysis where appropriate | Includes short protein domains and is not a substitute for full-length enzyme data; FireProtDB may already include source datasets from large mutagenesis studies, so avoid duplicate use |
| UniProt | Canonical sequence, accession, protein name, EC number and functional annotations | Store accession/release and mapping evidence; follow CC BY 4.0 attribution requirements |
| RCSB PDB / wwPDB | Experimental structures, chain/ligand/coordinate records | PDB coordinate files are CC0 under wwPDB policy; cite original structure authors where possible |
| AlphaFold Protein Structure Database | Predicted structure fallback | AFDB data are CC BY 4.0; retain pLDDT/confidence and source metadata; do not treat predicted structures as experimental coordinates |
| M-CSA | Curated catalytic residues, mechanisms, reactants/products and enzyme identifiers | Use public API; distinguish manually curated residues from homology-derived annotations; homology matches may not retain the same function |
| InterPro / EC annotation | Optional enzyme-family and domain context | Include only after identifier and licensing audit |

### Data volume interpretation

FireProtDB 2.0 reports 12,923,886 measurements aggregated into 5,465,664 experiments across 2,762 proteins ([primary paper](https://doi.org/10.1093/nar/gkaf1211)). This does **not** mean there are 12.9 million independent enzyme mutations. The usable enzyme-only subset must be counted during Phase 1. FireProtDB 2.0 integrates different underlying sources, including high-throughput stability/proteolysis or abundance-derived datasets. V1 MUST distinguish direct thermodynamic ΔΔG measurements from stability proxies, normalized ΔΔG and fitness measurements. Only compatible, directly measured thermodynamic ΔΔG records enter the primary target unless a separate harmonization study justifies a proxy endpoint. The source dataset and original measurement type must remain attached to every record.

ThermoMutDB 2.0 reports 15,098 records across 614 proteins, including 1,763 newly curated records in its 2026 update ([primary paper](https://doi.org/10.1093/nar/gkag1116)). The paper reports 8,872 unique mutations overall in the updated resource (8,224 legacy + 648 new single substitutions, plus multiple mutants counted separately); this does not mean all records are enzyme single mutants or independent experiments. It is a complementary resource, not a replacement for FireProtDB. **Important:** ThermoMutDB 2.0 includes structural enrichment and FoldX-derived mutant structure/energy fields. FoldX-derived values are computational estimates and MUST NOT be relabelled as experimental ΔΔG ground truth; use them only as separately labelled computational features or comparison outputs.

## 6.2 Dataset ingestion rules

The ingestion pipeline MUST:

1. Record source name, source version/access date, record identifier, DOI/PMID and source URL.
2. Preserve original downloaded files or immutable manifests where permitted; do not commit large raw datasets to GitHub without rights and repository-size review.
3. Parse protein identity, sequence, organism, EC number, UniProt accession, PDB identifier, mutation notation, measurement type, unit, raw value, sign definition, experimental method, pH, temperature, buffer and other available conditions.
4. Resolve the source protein sequence and map mutation positions to the canonical sequence using documented alignment evidence.
5. Identify enzyme records using explicit EC/curation rules. Do not infer that a protein is an enzyme from its name alone.
6. Keep single substitutions for V1 supervised ΔΔG training. Store multi-mutation records separately for future work.
7. Keep ΔΔG as the V1 target. Store ΔTm and fitness data in separate columns/targets, not as equivalent labels.
8. Apply source-specific sign normalization into `ddg_enzystab_kcal_mol` while retaining `ddg_raw`, `source_formula`, `source_sign_multiplier` and `source_unit`.
9. Deduplicate records while retaining original source records and replicate provenance.
10. Generate an audit report with counts after each filtering stage.

## 6.3 Repeated measurements and conflicts

The pipeline MUST NOT average every record for the same mutation indiscriminately.

- Preserve individual observations.
- Group replicates only when mutation identity, assay definition, units, and sufficiently comparable experimental conditions are documented.
- Use a robust summary such as median only for an explicitly defined replicate group; retain dispersion and source links.
- Keep measurements from different pH, temperature, buffer or assay methods separate unless a justified normalization procedure is implemented.
- Mark conflicts as `CONFLICTED` or `INCONCLUSIVE` rather than forcing a stabilizing/destabilizing label.
- Exclude conflicted records from the primary clean training target unless a pre-registered conflict policy is justified.

## 6.4 Data leakage and deduplication

Leakage prevention is a first-class research requirement.

The pipeline MUST:

- Deduplicate exact source records and duplicate mutation measurements across datasets.
- Identify identical and highly similar protein sequences using MMseqs2 or an equivalent validated clustering/search tool.
- Assign entire sequence-similarity clusters to train, calibration and test partitions. No cluster may appear in more than one partition.
- Use a stringent primary sequence-identity threshold (initial target: 30% identity over a documented alignment coverage criterion) and report sensitivity analyses at less stringent thresholds if sample size permits.
- Group repeated measurements and multiple mutants from the same underlying protein carefully so that near-duplicate examples cannot leak across partitions.
- Preserve a final test set that is not used for feature selection, threshold tuning, model selection or hyperparameter search.
- Consider a second holdout by enzyme family / EC class where sample coverage permits.
- Publish a split manifest with protein IDs, cluster IDs and dataset record IDs (subject to redistribution permissions).

If a 30%-identity cluster split produces too few independent test clusters, the team MUST report this limitation rather than quietly weakening the split and continuing to claim strict family generalization.

## 6.5 Dataset feasibility gate

Before model training, Phase 1 MUST produce a dataset audit containing:

- Raw records and unique records per source and underlying source dataset.
- Unique protein sequences, canonical accessions and enzyme proteins with traceable EC annotations.
- Single-point substitutions with directly measured experimental ΔΔG, separately from proxy/fitness/normalized-ΔΔG records.
- Number of independent sequence clusters at the chosen identity/coverage threshold.
- Counts by top-level EC class (EC 1–EC 7) after every major filtering stage, with cluster and mutation counts. If one EC class contributes more than 60% of eligible records, report the skew prominently and avoid implying broad EC-class coverage.
- Stabilizing / neutral / destabilizing proportions after sign normalization, plus raw continuous ΔΔG distribution.
- Experimental-condition completeness, structure coverage at mutated positions and structure-source distribution.
- Records removed for duplicate, conflict, ambiguous sequence mapping or unsupported assay type.
- Cross-source overlap and known model-training-source overlap.

**Provisional quantitative gates (must be reviewed after the Phase 1 audit and frozen before looking at final test results):**

| Purpose | Planning minimum / target | Consequence if not met |
|---|---|---|
| Confirmatory unseen-cluster benchmark | Target at least 30 training clusters and 10 untouched test clusters; test set should contain at least 100 eligible mutation records | If fewer than 10 independent test clusters or very sparse per-cluster measurements remain, describe E1 as exploratory rather than a strong family-generalization result |
| Group-level uncertainty calibration | Target at least 20 independent calibration clusters for a nominal 90% interval | With fewer clusters, intervals are exploratory/coarse; do not advertise reliable 90% calibration |
| Confirmatory positive-class ranking | Target at least 50 stabilizing test mutations distributed across at least 5 independent clusters | If not met, Precision@K / enrichment analyses are descriptive and confidence intervals must show the low sample size |
| Trainable enzyme-specific stacker/head | Target at least 30 training clusters and sufficient non-overlapping model-exposure data; a provisional target of 500+ unique eligible single-mutation labels | If not met, do not force a neural head; ship the benchmark + annotation platform and a transparent calibration/heuristic layer instead |

These are project planning gates, not universal statistical laws. The exact split counts and gates MUST be finalized after the audit but **before** test-set results are inspected. A dataset that fails a gate does not invalidate the product; it limits the claims and removes the unsupported model-training requirement.

**Go/no-go rule:** proceed with a custom learned component only when independent cluster count, label provenance, baseline-training exposure and compute support its evaluation. Otherwise V1 remains a benchmark-and-annotation platform with no claim of a robust enzyme-specific trained model.

## 6.6 Data cards and versioning

Create `DATA_CARD.md` with:

- Dataset source and version.
- Access date and license/terms.
- Inclusion/exclusion rules.
- Filtering pipeline commit hash.
- Label definitions and sign mappings.
- Class/EC/protein/cluster distributions.
- Known overlaps and limitations.
- Structure source mapping rules.
- Train/calibration/test split strategy.

A changed data release or preprocessing rule requires a new dataset version and a new benchmark run.

---

# 7. Protein structure and functional annotation pipeline

## 7.1 Structure resolution priority and biological assembly

For each input protein, EnzyStab SHOULD use the following order:

1. User-selected or uploaded experimental PDB/mmCIF structure when chain identity, construct and mutation-site coverage are suitable.
2. A suitable experimental PDB entry retrieved from RCSB PDB, including its biological assembly file where the biological assembly is defined and available.
3. AlphaFold DB structure for the mapped UniProt accession when no suitable experimental structure exists. An AlphaFold monomer is not treated as evidence of the true oligomeric assembly.
4. Sequence-only mode only for predictors that explicitly support it; the V1 sequence-only fallback is a separately identified ESM-2 baseline, not SPURS or ThermoMPNN. Structure-dependent models MUST not be silently run without required structure inputs.

For enzymes that are oligomeric or form biologically relevant interfaces, the resolver MUST retain both the selected model chain and available biological-assembly context. Structure-based stability models receive the exact input form required by their published implementation; assembly context may be used separately for EnzyStab interface-risk descriptors when a model expects a monomer chain.

The resolver should show why a structure was selected and allow a different valid chain/structure to be chosen. Experimental structures are not automatically superior in every case: the selected chain may be truncated, mutated, ligand-bound, oligomeric, or missing the mutation site. Record construct mutations, chain coverage, biological assembly identifier/source, oligomeric status if known, ligand/cofactor presence and whether the assembly is experimentally supported or inferred.

RCSB provides biological assembly coordinate files in PDBx/mmCIF as well as asymmetric-unit files; use the appropriate assembly file when available rather than treating an asymmetric unit as the biological complex by default.

## 7.2 Sequence-to-structure mapping

Residue mapping is a critical correctness boundary.

The resolver MUST track:

- User input sequence position.
- Canonical UniProt position, if established.
- PDB chain ID.
- PDB author residue number (`auth_seq_id`), label residue number (`label_seq_id`) where present, insertion code, and residue identity.
- Alignment identity and coverage.
- Missing residues and unresolved regions.
- Whether the mutation site has coordinates.
- Selected numbering reference: input sequence, canonical UniProt sequence, or PDB author numbering.
- For PDB author numbering: chain ID, `auth_seq_id` and insertion code; retain the corresponding `label_seq_id` where available.

Use SIFTS mappings where available and pairwise alignment as a fallback. Ambiguous or low-coverage mappings MUST be flagged and block structure-dependent interpretation until resolved. Do not silently shift residue numbering or truncate the protein.

## 7.3 Structure quality metadata

For experimental structures, capture available method, resolution, chain coverage, missing residues, biological assembly context and ligand presence. For AlphaFold structures, capture pLDDT/confidence values, including local confidence around the mutation and catalytic residues.

A low-confidence structure should reduce the strength of structural claims. A pLDDT threshold such as 70 may be used as an initial warning band, but thresholds must be configurable and evaluated rather than described as universal biological boundaries.

## 7.4 Structural descriptors

Where structural coordinates are available and valid, calculate a compact, auditable descriptor set:

- Chain-only relative solvent-accessible surface area (`rSASA_chain`).
- Biological-assembly-context relative solvent-accessible surface area (`rSASA_assembly`) for the corresponding chain when assembly coordinates exist.
- Difference `ΔrSASA_interface = rSASA_chain − rSASA_assembly`; an initial configurable heuristic such as `>0.1` may flag possible oligomer-interface burial, but is not a universal interface threshold.
- Local residue or Cβ contact count using a documented distance cutoff, including inter-chain contacts when assembly coordinates exist.
- Secondary-structure assignment where available.
- Local backbone geometry (optional after validation).
- Local pLDDT for AlphaFold structures.
- Distance to known catalytic residues and relevant ligand/cofactor/metal-binding annotations.
- Proximity to biologically relevant PDB non-polymer entities (substrates, products, cofactors, prosthetic groups and metal ions) when identifiable.
- Wild-type to mutant physicochemical deltas: side-chain volume, hydropathy and charge category.

These are **contextual descriptors**, not proof of the causal mechanism of a predicted stability change. Any structural explanation must identify the underlying feature and its provenance.

## 7.5 Catalytic and functional-region annotation

Annotation sources:

- M-CSA manually curated catalytic residues and mechanism data.
- UniProt active-site, binding-site, metal-binding, cofactor and other relevant sequence annotations.
- PDB biological-assembly and non-polymer chemical-component records for relevant ligands, cofactors, substrates/products and metal ions.

PDB `HETATM` records MUST NOT all be treated as functional ligands. The pipeline should use chemical-component identity and available annotation to distinguish likely biological ligands/cofactors/metals from water, buffer components, crystallization additives and unknown heterogens. Unknown components remain visible as unclassified context rather than silently treated as catalytic evidence.

The annotation pipeline MUST distinguish:

1. Manually curated catalytic annotation.
2. Homology-derived annotation.
3. UniProt feature annotation.
4. Structure-derived ligand/metal proximity.

[M-CSA explicitly warns](https://www.ebi.ac.uk/thornton-srv/m-csa/download/) that homology-derived residues may not perform the same catalytic function in the target sequence. Therefore, homology-derived annotations must be labelled as lower-confidence evidence, not equivalent to manually curated catalytic residues.

Initial distance display bands (heuristic, configurable):

- Direct overlap / annotated catalytic residue.
- Less than 5 Å from an annotated catalytic residue.
- 5–8 Å from an annotated catalytic residue.
- Greater than 8 Å or no mapped catalytic annotation.
- Possible oligomer-interface risk based on chain-versus-assembly exposure/contact differences.
- Possible ligand/cofactor/metal proximity based on classified non-polymer entities.

These context layers are separate flags; they must not be collapsed into a claim of activity loss or safety. The distance definition (minimum heavy-atom distance or a different documented residue-level metric) MUST be consistent and displayed in the technical documentation. These bands are triage annotations, not universal functional cutoffs. A lack of annotation does not mean that a position is functionally irrelevant.

---

# 8. AI/ML strategy and model selection

## 8.1 General principles

- Do not train a foundation model from scratch.
- Begin with published predictors and simple baselines.
- Cache frozen protein representations and structure descriptors.
- Train only a compact task-specific head if the enzyme-filtered dataset has sufficient independent examples.
- Prefer measurable generalization and calibration over model size.
- Pin model repository commit, checkpoint version, tokenizer, preprocessing and software environment.
- Check model-weight and code licenses separately.

## 8.2 Candidate benchmark models

| Candidate | Intended use | Requirements / caveats |
|---|---|---|
| SPURS | Primary sequence + structure stability baseline; full single-mutant scanning candidate | Official implementation; combines ESM2 and ProteinMPNN-derived structural features; structure input is required for the published workflow; pin commit/checkpoint and validate installation |
| ThermoMPNN | Structure-based stability baseline | Requires a structure; published as a lightweight stability predictor using structural information/ProteinMPNN representations; code repository has an MIT license, but checkpoint and dependencies still need review |
| SaProt-35M | Candidate compact structure-aware representation for our head | Requires structure-derived 3Di tokens for its intended frozen-embedding use; 3Di generation adds Foldseek dependency; compare against simpler alternative before selecting |
| ESM-2 | Sequence-only baseline / fallback representation | Candidate size to be chosen after memory/time tests; sequence-only model does not directly supply local 3D geometry |
| ESMC-300M | Optional sequence-model ablation | Use only after exact current model terms and checkpoint license are reviewed; not a mandatory dependency |
| ThermoMPNN-D / UniStab | Optional multi-mutant baseline | V2 only; not required for V1 single-mutant deliverable |

The primary benchmark requirement is [SPURS](https://doi.org/10.1038/s41467-025-67609-4) and [ThermoMPNN](https://doi.org/10.1073/pnas.2314853121) where they can be run reproducibly on compatible inputs. At least one simple physicochemical baseline MUST also be included. SaProt-35M and/or ESM-2 are candidate representations for the custom model, not automatic final choices.

## 8.3 Model-selection and baseline-exposure gate

Before committing to a custom model, perform a pilot on a handful of proteins and a reproducible subset:

1. Confirm installation and inference on available free GPU or CPU resources.
2. Confirm required structures, biological assemblies and input formats can be obtained.
3. Benchmark memory use, inference time, failure rate and per-model input coverage.
4. Confirm code, checkpoint and dependency terms permit the intended academic use and any planned redistribution.
5. Verify output units and sign using known reference mutations.
6. Compare basic performance on a protein-cluster-disjoint enzyme pilot split.
7. Obtain each predictor's published supervised training dataset/split manifest where available and perform a baseline-training-exposure audit before making zero-shot claims.

**Baseline training-exposure audit:**

- For SPURS, inspect the published Megascale training/validation split and filtering protocol, and the exact checkpoint/repository version used.
- For ThermoMPNN, inspect the distributed dataset split manifests and its use of Megascale and FireProt-derived training data.
- Use FireProtDB source/provenance fields and cross-source deduplication to identify records likely represented in those supervised training sources.
- Compare test protein sequences/clusters with retrievable supervised training protein sequences using the same documented MMseqs2 identity/coverage procedure.
- Label each test cluster for each baseline as `known supervised-training overlap`, `no known supervised-training overlap`, or `exposure unknown`.
- Report performance separately for the full eligible test set and for the subset with no **known** overlap with the baseline's supervised stability-training data.
- Do not call that latter slice fully de novo: ESM-2, ProteinMPNN, SaProt and other foundation backbones may have seen related sequences/structures during broad pretraining, and complete pretraining-corpus auditing is usually not possible.

Choose the primary custom representation only after considering predictive quality, protein-family generalization, baseline exposure, compute cost, licensing clarity and implementation feasibility.

**Fallback rule:** if SaProt/Foldseek integration consumes disproportionate time or cannot run reliably on available free resources, use ESM-2 or a lighter representation plus auditable structural descriptors. This does not invalidate the product contribution.

## 8.4 Custom model candidate and preferred training regime

The custom component MUST be small, conditional on dataset feasibility, and tested against existing predictors. The preferred order is:

**Path A — Enzyme-aware meta-regressor / stacker (preferred first experiment):**

- Use normalized outputs from supported pretrained predictors (for example SPURS and ThermoMPNN) plus a small number of auditable structural descriptors.
- Fit a simple regularized model (for example ridge/elastic-net or a small gradient-boosted regressor) rather than a large neural model.
- Train/evaluate the meta-regressor with cluster-grouped folds. Where base predictors are retrained or tuned in this project, generate out-of-fold base predictions for meta-training to prevent leakage.
- Exclude or separately stratify records with known overlap with a baseline's supervised stability-training data. A stacker must not learn from labels already used to fit the base predictor without disclosure and a separate evaluation plan.
- Compare stacker performance against every individual component on the same untouched test clusters. If no improvement is demonstrated, retain individual model outputs and do not force a consensus score.

**Path B — Frozen foundation-representation head (conditional ablation):**

- Use frozen per-residue ESM-2 or SaProt embeddings plus mutation and local structural descriptors.
- Train a compact regression head only if the enzyme-only dataset has sufficient independent clusters and a reliable free compute path.
- SaProt-35M/650M frozen embeddings require structure-aware AA+3Di tokens for their intended structure-aware use; 3Di generation adds a Foldseek step. Sequence-only SaProt mode is not treated as equivalent to the structure-aware frozen representation.

**Path C — Enzyme-only head trained from scratch:**

- May be included as a simple experimental baseline, but is not the preferred main approach because a limited number of enzyme clusters can lead to severe overfitting.

A conventional physicochemical baseline (regularized regression or gradient boosting) MUST remain in the benchmark. A trainable component is not automatically required if the feasibility gate fails.

## 8.5 Anti-symmetric prediction experiment

A **P1 ablation** may test a physically motivated architectural constraint:

`prediction(A → B) = -prediction(B → A)`

for a matched pair of substitutions on the same protein under the same defined conditions.

This can be implemented using a shared scoring function whose forward and reverse outputs are antisymmetrized. However:

- It is an **ablation / candidate architecture**, not an assumed performance improvement.
- It must be compared against a conventional unconstrained head.
- Source labels must first be harmonized.
- Reverse mutations may be unmeasured or experimentally inconsistent due to differing conditions; the model constraint does not create missing ground truth. Evaluate the constraint only on matched, directionally compatible records measured under comparable conditions, and report how many such pairs are available.
- Report whether antisymmetry improves consistency, predictive error, or ranking on the held-out enzyme set.

## 8.6 Training procedure

A recommended initial training workflow:

1. Generate and cache embeddings for each unique wild-type protein/structure using a frozen backbone.
2. Construct mutation-specific examples without duplicating the backbone pass unnecessarily.
3. Train a simple baseline (physicochemical features + regularized regression / gradient boosting).
4. Train the compact neural head with a robust regression loss such as Huber loss.
5. Use fixed cluster-based train/calibration/test partitions, and track known overlap with baseline supervised training data.
6. Tune only on training/validation clusters; use calibration clusters only for uncertainty calibration.
7. Train at least three random seeds for an initial ensemble; increase to five only if compute/time permits.
8. Keep the final test set untouched until the model and thresholds are frozen.
9. Record all hyperparameters, software versions, checkpoint hashes, seeds and run time.

## 8.7 Multi-model comparison and consensus

The application may show outputs from SPURS, ThermoMPNN and the custom model side by side. It MUST NOT simply average raw outputs by default.

A consensus value may be provided only when:

- Output sign and units are normalized.
- Models are evaluated on a common calibration set.
- Systematic biases are measured and addressed.
- The consensus rule is fixed before final test evaluation.
- Consensus performance is compared against each constituent model.

If these conditions are not met, display **model disagreement** and individual model estimates instead of a combined value.

## 8.8 Uncertainty calibration and OOD detection

V1 should include:

- Ensemble spread or model disagreement.
- Cluster-aware split conformal intervals, if enough independent calibration clusters and an appropriate group-level nonconformity procedure are available.
- Sequence-similarity to training clusters (for example MMseqs2 nearest identity).
- Optional embedding-space distance as an additional warning signal.
- Local structure confidence and missing annotation/structure coverage.

The user interface should support an **insufficient evidence / abstain** state when inputs are outside a validated range, required structure is missing, mapping is ambiguous, or model disagreement is high.

Calibration evaluation MUST treat the protein sequence cluster as the exchangeability unit, not each mutation row as an independent calibration example. The V1 default is a separate cluster-level calibration partition with a pre-specified group-aware nonconformity score; the method must state whether its coverage target is per new mutation or for a set of mutations from a new cluster. A cluster-level maximum residual may be conservative but is preferable to falsely precise row-level intervals. Do not use a naive row-weighted or cluster-weighted quantile and call it a formal group-conformal guarantee.

Target at least 20 independent calibration clusters for a useful nominal 90% interval. If fewer are available, show ensemble/model disagreement and label intervals exploratory/coarse. A GroupKFold CV+ / jackknife+ variant MAY be studied later, but only with a method-specific justification for grouped exchangeability; cross-validation alone does not automatically solve cluster dependence. Always report empirical coverage, interval width, cluster count, and subgroup results. Do not state that a 90% interval has 90% conditional coverage for every family.

---

# 9. Ranking and candidate prioritization

## 9.1 Ranking principles

V1 is a mutation-prioritization tool, not an automatic enzyme-design engine.

The results view MUST expose separate dimensions:

1. Predicted ΔΔG and derived stability class.
2. Uncertainty interval / ensemble spread.
3. OOD warning and nearest training-cluster similarity.
4. Catalytic/functional annotation and distance band.
5. Structure source and confidence.

Do not hide all dimensions inside a single undocumented score.

## 9.2 Default candidate views

- **Stability-first view:** sort by predicted stabilizing ΔΔG, with uncertainty and catalytic flags visible.
- **Evidence-first view:** prioritize predictions with stronger calibration / lower disagreement and adequate structure coverage.
- **Risk-aware view:** show the stability-versus-catalytic-proximity Pareto frontier and let the user inspect trade-offs.

Any weighted composite ranking, if implemented, MUST disclose the formula, weights and limitations. It must be labelled a heuristic unless validated against independent outcomes.

## 9.3 Candidate recommendation language

Allowed:

- “Predicted stabilizing by model X.”
- “High model disagreement.”
- “Near a curated catalytic residue.”
- “Consider experimental validation before prioritization.”

Not allowed:

- “This mutation is guaranteed to stabilize the enzyme.”
- “Enzyme activity will be preserved.”
- “This is a safe mutation.”
- “The AI proves the catalytic mechanism is unchanged.”

---

# 10. User interface requirements

## 10.1 Main screens

### Screen 1 — Home / analysis start

- Clear one-sentence explanation of EnzyStab.
- Input type selector: FASTA, UniProt accession, PDB ID, optional PDB/mmCIF upload.
- Example input and validation guidance.
- Scientific disclaimer visible before prediction.

### Screen 2 — Protein resolution and mapping

- Protein name, accession, organism, EC number if known.
- Sequence length and sequence preview.
- Chosen structure, chain, biological assembly (when available) and source.
- Structure coverage, resolution / pLDDT and missing region warnings.
- Sequence-to-structure mapping quality, including input, canonical and PDB author numbering.
- Show ligand/cofactor/metal context and whether the file represents an asymmetric unit or biological assembly.
- Allow user to confirm/select chain, assembly and numbering before mutation scan.

### Screen 3 — Mutation selection

- Single mutation input (`A50V`).
- **Numbering reference selector:** input sequence / canonical UniProt / PDB author numbering. When PDB author numbering is selected, require chain ID, `auth_seq_id` and insertion code where applicable.
- Show the submitted mutation notation and its resolved canonical/input-sequence/structure mapping before execution.
- Position range selection.
- Site-saturation or full-protein scan.
- Variant count and estimated compute note.
- Warning if target position is missing from structure, maps ambiguously or does not match the expected wild-type residue.

### Screen 4 — Results dashboard

- Ranked results table.
- Filters: predicted class, predicted ΔΔG, uncertainty, OOD, catalytic-distance category, structure confidence.
- Individual model estimates and disagreement.
- Pareto plot: predicted stability vs catalytic proximity/uncertainty.
- Export actions.

### Screen 5 — Mutation detail / 3D viewer

- Selected residue highlighted in Mol*.
- Nearby residues and catalytic annotations highlighted separately.
- Structural descriptors and data provenance.
- Prediction model version and confidence details.
- Explanation generated from measured descriptors, not unsupported free-form mechanistic claims.

### Screen 6 — Run history / report

- Local analysis history.
- Re-run configuration metadata.
- Export CSV, JSON and PDF/HTML report.

## 10.2 Accessibility and usability

- Provide readable colors and text labels; do not use color alone to indicate stabilizing/destabilizing status.
- Tables must support sorting and filtering.
- Long scans must have visible status, progress and error messages.
- Every technical metric should have a tooltip or glossary entry.
- Users must be able to distinguish “no annotation found” from “confirmed absence of a functional site.”

---

# 11. Functional requirements and acceptance criteria

The requirements below are testable. Acceptance criteria apply to V1 unless otherwise stated.

## FR-01 — Protein input and sequence validation (P0)

**Requirement:** Accept FASTA sequence and supported identifiers (UniProt accession and PDB ID). PDB/mmCIF file upload is included after basic resolution is stable.

**Acceptance criteria:**
- Invalid residues, empty sequence and malformed identifiers produce actionable errors.
- Original input and normalized sequence are stored separately.
- Normalization does not silently remove internal residues or alter sequence meaning.
- Sequence length is checked against configured model limits; no silent truncation occurs.
- User receives a clear result when a sequence cannot be resolved.

## FR-02 — Structure retrieval and provenance (P0)

**Requirement:** Resolve an appropriate structure from a user upload, RCSB PDB or AlphaFold DB where available, including biological assembly context and relevant ligand/cofactor records when available.

**Acceptance criteria:**
- Source is labelled as experimental PDB, predicted AlphaFold, or user-uploaded.
- Chain, structure identifier, retrieval date, source link, construct/chain coverage and selected assembly identifier (if any) are stored.
- A biological assembly is retrieved or identified where available; whether the analysis uses the asymmetric unit, selected chain or biological assembly is explicitly recorded.
- PDB resolution / method or AlphaFold local confidence is displayed when available.
- The mutation site is checked for coordinate coverage.
- Relevant ligands/cofactors/metals are recorded only after classifying non-polymer components; waters, buffers and crystallization additives are not automatically treated as functional ligands.
- Missing/low-confidence structure context produces a warning. A sequence-only prediction may run only through a predictor whose published interface explicitly supports sequence-only input (for example, a separately configured ESM-2 baseline); structure-dependent predictors such as SPURS or ThermoMPNN MUST be skipped rather than silently run without required coordinates. The result must identify which input mode and model produced it.

## FR-03 — Sequence-to-structure residue mapping (P0)

**Requirement:** Align the input/canonical sequence to the selected chain and reconcile residue numbering.

**Acceptance criteria:**
- Mapping records input position, canonical position (if known), chain, author residue ID, label residue ID, insertion code, mapping score/status.
- User can specify mutations in canonical/input-sequence numbering or PDB author numbering (chain + `auth_seq_id` + insertion code); the API exposes the same explicit selector.
- Results display both the submitted numbering and resolved canonical/structure numbering.
- Wild-type residue identity is verified.
- Ambiguous or low-coverage alignment is flagged.
- A mutation cannot run on a mismatched wild-type residue.
- Mapping cases include structures with offset numbering, insertion codes, missing residues and partial chains in the automated test suite.

## FR-04 — Experimental data ingestion and audit (P0)

**Requirement:** Ingest eligible FireProtDB 2.0 and ThermoMutDB 2.0 records, with additional legacy sources only after overlap and license review.

**Acceptance criteria:**
- Dataset audit report includes counts at every cleaning stage and top-level EC class (EC 1–EC 7) distributions.
- Direct thermodynamic ΔΔG labels are separated from MegaScale/domainome or other high-throughput stability proxies, normalized scores and fitness labels.
- Dataset provenance fields are used to audit overlap with the supervised training data of benchmark predictors.
- Raw values and source sign/units remain traceable.
- Source-specific sign adapters pass known-example tests.
- ΔΔG, ΔTm, normalized ΔΔG and fitness remain distinct targets.
- Duplicate/conflicted records are flagged with documented logic.
- An immutable split manifest and data card are generated.

## FR-05 — Single-mutation prediction (P0)

**Requirement:** Predict ΔΔG for a supported single amino-acid substitution.

**Acceptance criteria:**
- Wild-type residue and 1-based position are validated.
- Result contains numerical estimate, kcal/mol unit, internal sign meaning, model name/version and input structure provenance.
- Unsupported model input requirements are detected rather than ignored.
- Prediction output is deterministic for a fixed model/configuration and deterministic inference settings, within documented hardware precision tolerance.

## FR-06 — Site-saturation and full-protein scan (P0)

**Requirement:** Generate and score the 19 possible non-wild-type substitutions at selected positions; support a full scan within configured model length and compute limits.

**Acceptance criteria:**
- Variant count equals 19 per scanned position excluding the wild-type residue.
- Single-site scan is synchronous when fast enough; full scan runs asynchronously.
- Job status includes queued/running/completed/failed.
- Failed variants do not silently disappear; failure count and reason are reported.
- Results are ordered by the documented sorting/ranking method.

## FR-07 — Baseline and custom-model benchmark (P0)

**Requirement:** Evaluate simple physicochemical baseline, SPURS, ThermoMPNN and the custom model where compatible.

**Acceptance criteria:**
- All evaluated models use identical eligible records and data partitions where possible.
- Input coverage and failed inference counts are reported per model.
- Sign and unit normalization is verified.
- The final untouched test set is only evaluated after model selection and hyperparameter freeze.
- Benchmark configuration and model commit/checkpoint hashes are recorded.

## FR-08 — Structural context (P0)

**Requirement:** Calculate and report available local environment descriptors.

**Acceptance criteria:**
- Each descriptor has a name, value, unit or definition, source structure and calculation version.
- Missing descriptors are marked unavailable, not imputed silently.
- Local contacts and SASA use documented cutoffs/software versions.
- Explanation text references observed features rather than asserting causal mechanisms.

## FR-09 — Catalytic and functional annotation (P0)

**Requirement:** Integrate M-CSA and UniProt annotations and calculate spatial proximity where mapping is reliable.

**Acceptance criteria:**
- Every annotation displays source and evidence category (curated, homology-derived, UniProt feature, structure-derived).
- Distance categories are labelled as heuristic.
- No annotation is not interpreted as no catalytic/functional relevance.
- Structure alignment/mapping confidence is displayed with the annotation.
- A direct catalytic-residue mutation is clearly flagged.

## FR-10 — Uncertainty and OOD warnings (P0)

**Requirement:** Display ensemble/model disagreement and calibrated prediction intervals where statistically supported; flag unfamiliar inputs.

**Acceptance criteria:**
- Calibration set is separate from training and final test set.
- Reported interval coverage is measured on an untouched test set with sample counts.
- OOD flag includes an explanation of its basis (nearest sequence identity, embedding distance, missing structure, low confidence, etc.).
- High-uncertainty/OOD predictions can be marked “insufficient evidence.”
- No universal conditional-coverage guarantee is claimed.

## FR-11 — Candidate prioritization (P0)

**Requirement:** Provide transparent candidate sorting and multi-criteria comparison.

**Acceptance criteria:**
- Stability, uncertainty, OOD and catalytic proximity remain separately visible.
- Default ranking rule is documented.
- Any composite score exposes weights/formula and is labelled heuristic unless independently validated.
- The interface does not use “safe mutation” or “activity preserved” wording.

## FR-12 — 3D visualization (P0)

**Requirement:** Use Mol* to display a structure with selected mutation and available annotations.

**Acceptance criteria:**
- Selected residue is highlighted.
- Catalytic/ligand annotations use distinguishable overlays and labels.
- Viewer corresponds to the exact structure version used for analysis.
- If no valid structure exists, the viewer is unavailable with a clear reason; a fabricated or mismapped structure is never shown.

## FR-13 — Report and data export (P0)

**Requirement:** Export CSV and JSON results and generate a human-readable HTML report. PDF export is P1 and may be added after core report reproducibility is stable.

**Acceptance criteria:**
- Exports include protein identifier, sequence hash, mutation, normalized ΔΔG, units, class, model/version, structure source, annotations, uncertainty/OOD, run timestamp and configuration ID.
- HTML reports contain a scientific-use disclaimer and “stability is not activity” statement.
- PDF export is not a V1 release blocker; when implemented, it must contain the same provenance and disclaimer fields.
- Data-source citations and license/attribution notices are included as required.

## FR-14 — Reproducibility and run provenance (P0)

**Requirement:** Every prediction run is traceable.

**Acceptance criteria:**
- Store data release/hash, preprocessing version, model repository commit, checkpoint hash, software environment, random seeds, configuration and structure provenance.
- A run can be re-created from a clean repository clone when required model files/data are obtained under their licenses.
- Model and dataset changes create new versions rather than overwriting prior run metadata.

## FR-15 — User accounts and cloud persistence (Out of V1)

V1 is local-first and does not require accounts or a hosted cloud database. Optional authentication may be added only if a public deployment is later approved and the security design is documented.

---

# 12. Non-functional requirements

## 12.1 Performance

Performance must be measured on a named reference environment (CPU/GPU model, RAM, OS, batch size, sequence length, model checkpoint, precision and cache state).

Initial engineering targets (to validate and adjust after prototype):

| Operation | Target / behaviour |
|---|---|
| API validation / cached metadata lookup | Target under 500 ms server-side, excluding external provider network delay |
| Warm-cache single mutation | Target under 1 s on the documented reference environment |
| Warm-cache single-site scan (19 variants) | Target under 3 s on the documented reference environment |
| Full-protein saturation scan | Asynchronous; report measured P50/P95 by sequence length and hardware, not one universal number |
| Cold structure retrieval / embedding creation | Asynchronous; show progress and measured stage timings |
| Export generation | Complete after prediction job; report measured runtime for large scans |

These are planning targets, not guarantees. If free-tier hardware cannot meet them, report the measured result and keep the application usable through asynchronous jobs and caching.

A separate **offline demo mode** MUST load only precomputed fixture results and bundled structure/annotation snapshots. It is not a promise that arbitrary new proteins can be processed offline or that full live model inference completes in a fixed sub-200-ms time. Report fixture load/render performance on the reference laptop; do not publish a latency number until measured.

## 12.2 Reproducibility

- Pin dependencies and model checkpoints where possible.
- Use deterministic seeds for benchmark training.
- Record model, dataset, preprocessing and structure versions.
- Keep raw data and processed data manifests distinct.
- Provide a one-command local start path where possible.

## 12.3 Reliability

- External database timeouts must not crash the whole API.
- Structure/model unavailability must produce a controlled fallback or explicit error.
- Jobs must have status and error details.
- Cache entries must be versioned by sequence/structure hash and model/preprocessing version.
- The system must not return stale results after a model version changes.

## 12.4 Portability and resource management

- Local development on a student laptop must support frontend, API, database and lightweight CPU tests.
- GPU model training/inference may run on free notebooks when available.
- Full structure-processing tools and model runners should be developed/tested in Linux; Windows users should use WSL2 Ubuntu for the complete MMseqs2/Foldseek workflow. Confirm platform support for each pinned release.
- A CPU fallback is required for lightweight integration tests and supported small-model inference.
- Full GPU functionality is not a prerequisite for every local development task.
- No paid GPU or 24/7 hosted endpoint is required for project completion.

## 12.5 Security

- Validate FASTA alphabet, sequence length, identifier format and file type/size.
- Treat uploaded PDB/mmCIF as untrusted input; parse safely and enforce file-size/resource caps.
- Do not execute uploaded files or embedded scripts.
- Restrict CORS to configured origins for hosted demos.
- Rate-limit public endpoints if exposed.
- Do not store user sequences outside the configured local workspace unless explicitly disclosed.
- Do not place API keys or credentials in source control.

## 12.6 Observability

V1 should log structured job events and capture:

- Request and job IDs.
- Validation / mapping / retrieval / embedding / inference timings.
- Model and dataset version.
- Cache hit/miss.
- Failure reason.
- CPU/GPU device and memory information where available.

Prometheus/OpenTelemetry are optional. Basic structured logs and a benchmark script are mandatory; a monitoring stack is not.

## 12.7 Accessibility and scientific integrity

- Use labels and text in addition to color.
- Display source, units and definitions beside values.
- Keep missing data distinct from negative evidence.
- Show uncertainty and warning states prominently.
- State that results are computational hypotheses requiring experimental validation.

---

# 13. Technical architecture

## 13.1 Architecture principles

1. Keep the system modular but not over-engineered.
2. Separate HTTP request handling from long-running scans/inference.
3. Cache sequence/structure representations, not only final predictions.
4. Make every expensive operation observable and reproducible.
5. Use local-first deployment to satisfy the ₹0 budget.
6. Add Redis or external object storage only when the measured workload justifies it.

## 13.2 Proposed stack

| Layer | V1 default | Optional / later | Rationale |
|---|---|---|---|
| Frontend | Next.js, React, TypeScript | — | Researcher-facing UI and resume value |
| API | Python, FastAPI, Pydantic | — | Typed contracts and Python ML integration |
| Scientific compute | PyTorch, scikit-learn | ONNX only after measured benefit | Frozen model inference and compact task head |
| Protein parsing / geometry | **Biotite** as primary structure-processing library | Biopython only for a specific missing utility | mmCIF/PDB parsing, coordinates, SASA and neighborhood analysis |
| Sequence clustering | MMseqs2 | — | Protein similarity search and cluster-disjoint evaluation |
| Structure-aware tokens | Foldseek, only if SaProt pipeline is selected | — | Generate 3Di structural alphabet |
| 3D viewer | Mol* | — | Interactive structure display |
| Database | **SQLite** with SQLAlchemy/SQLModel and WAL mode | PostgreSQL for multi-user/hosted deployment | Zero-config local-first storage and lower laptop resource use |
| Job handling | Separate lightweight worker process polling persistent SQLite jobs | Redis + RQ/Celery if measured concurrency demands it | Durable job state without requiring a broker in V1 |
| Artifact storage | Local filesystem with content hashes | S3-compatible object store only if required | Free, portable local artifacts |
| Model execution | Versioned model-adapter subprocess contract; one pinned environment per predictor | Separate Docker image per predictor if dependency conflicts require it | Avoid CUDA/PyTorch/torch-geometric/Foldseek dependency conflicts |
| Packaging | Docker Compose for repeatable local demo; native local run instructions | — | Reproducible deployment without paid infrastructure |
| Version control | Git + GitHub | — | Public source, issues and documentation |

**Database rule:** SQLite is the V1 default. PostgreSQL is an optional deployment profile, not a requirement. Use a single local worker with a persistent job table and SQLite WAL mode. Do not use FastAPI `BackgroundTasks` as the only execution mechanism for long GPU/structure jobs: heavy jobs must be handled by a separate process so the API can restart without losing queued job state. Redis/Celery is deferred unless a multi-user workload justifies the added service.

**Model environment rule:** Do not force every third-party predictor into one Python environment. Each predictor adapter may use a pinned virtual/conda environment or separate container. The orchestrator communicates through a versioned file contract: a JSON request manifest referencing input files/artifacts, and a JSON result manifest plus CSV/Parquet prediction output. Large tensors/embeddings are stored in versioned artifact files, not embedded into JSON. The main API must not import every model's dependencies.

**Platform rule:** Linux is the reference computational environment. On Windows, use WSL2 Ubuntu for the full sequence-clustering and structure-token pipeline. The core web interface and API may still be developed/tested natively where dependencies allow.

## 13.3 High-level system diagram

```mermaid
flowchart TD
    U[Researcher] --> FE[Next.js + TypeScript UI]
    FE --> API[FastAPI Gateway]
    API --> VAL[Input validation and numbering resolution]
    VAL --> DB[(SQLite job/result metadata)]
    VAL --> CACHE[(Local content-addressed cache)]
    VAL --> JOB[(Persistent job table)]
    JOB --> W[Separate worker process]
    W --> AD[Model adapter runner]
    AD --> SP[SPURS environment]
    AD --> TM[ThermoMPNN environment]
    AD --> CU[Selected custom model environment]
    W --> STR[Biotite structure + biological assembly pipeline]
    STR --> ANN[M-CSA / UniProt / ligand-cofactor annotations]
    SP --> RES[Normalized predictions]
    TM --> RES
    CU --> RES
    ANN --> RES
    RES --> DB
    RES --> FE
    FE --> VIEW[Mol* viewer]
    RES --> REP[CSV / JSON / HTML; PDF P1]
```

## 13.4 Request lifecycle

1. API receives and validates input, including numbering reference and chain where applicable.
2. Resolver obtains canonical sequence and candidate structure metadata.
3. Sequence-to-structure alignment resolves input, canonical, label and author numbering; ambiguous maps are blocked or sent for user selection.
4. Resolver obtains biological assembly context where available and classifies relevant non-polymer entities.
5. API checks a content-addressed cache using normalized sequence hash, selected structure/assembly hash, model version and preprocessing version.
6. Cached predictions may return immediately; cold scans create a persistent job row and return HTTP 202 plus job ID.
7. Separate worker claims the job and calculates structural features/embeddings once per protein, then scores requested mutations in batches.
8. Worker calls each model through its isolated adapter environment and normalizes units/signs.
9. Annotation pipeline adds catalytic, ligand/cofactor and oligomer-interface metadata.
10. Result rows, timing, baseline-exposure status and provenance are saved; UI retrieves results and enables exports.
11. Offline demo mode bypasses all external calls and loads precomputed fixture assets/results only.

## 13.5 API contract (proposed)

| Method | Endpoint | Purpose |
|---|---|---|
| `POST` | `/api/v1/proteins/resolve` | Validate sequence/accession/PDB ID and return resolved protein/structure mapping |
| `POST` | `/api/v1/predictions/single` | Submit a single mutation; return result or job ID depending on cache/model cost |
| `POST` | `/api/v1/predictions/scan` | Submit selected-position or full saturation scan |
| `GET` | `/api/v1/jobs/{job_id}` | Read job status and progress |
| `GET` | `/api/v1/jobs/{job_id}/results` | Read ranked prediction results |
| `GET` | `/api/v1/models` | List available models, versions and input requirements |
| `GET` | `/api/v1/reports/{job_id}` | Export CSV/JSON/PDF or HTML report |
| `GET` | `/api/v1/health` | Health check for API and worker dependencies |

### API behaviour requirements

- Use versioned endpoints (`/api/v1`).
- Use Pydantic schemas and explicit validation errors.
- Long jobs return HTTP 202 with a `job_id` and status URL.
- Use idempotency/cache keys to avoid repeating identical inference unnecessarily.
- Never expose file-system paths or secrets in API errors.
- Include model and dataset version in prediction responses.

## 13.6 Proposed data entities

| Entity | Key fields |
|---|---|
| `Protein` | protein_id, accession, name, organism, EC number, canonical_sequence_hash, sequence_length |
| `Structure` | structure_id, source, PDB ID, chain, assembly ID/source, retrieval date, resolution, pLDDT summary, coverage, ligand/cofactor metadata, file hash |
| `ResidueMapping` | input position, canonical position, chain, auth_seq_id, label_seq_id, insertion code, mapping score/status |
| `Mutation` | protein_id, wild-type residue, position, mutant residue, mutation notation |
| `Measurement` | mutation_id, raw value, raw unit, raw sign definition, canonical ΔΔG, assay conditions, source record, conflict status |
| `DatasetRelease` | source, version, access date, license note, file hash, processing version |
| `Annotation` | protein/residue, annotation type, source, evidence type, mapped structure position, confidence/status |
| `Model` | name, version, commit/checkpoint hash, license, input requirements, published supervised training data, exposure-audit status, sign adapter version |
| `PredictionRun` | run_id, protein, structure, model set, config hash, seed, status, timings |
| `Prediction` | run_id, mutation, model output, canonical ΔΔG, uncertainty, class, OOD status, annotation flags |
| `Job` | job_id, job type, queue status, created/updated time, worker lease, error code, progress |

## 13.7 Cache design

A cache key SHOULD include:

`SHA256(normalized_sequence + selected_structure_hash + model_version + preprocessing_version)`

Mutation-specific result keys additionally include mutation set and relevant inference configuration. Changing model weights, structure, tokenizer, feature calculation or sign adapter must invalidate affected cache entries.

---

# 14. Evaluation and validation plan

## 14.1 Data split, baseline exposure and primary endpoint

The primary evaluation split is protein-cluster-disjoint. Train, calibration and test sets must not share a sequence-similarity cluster under the chosen identity/coverage criteria. Group repeated measurements and homologous protein chains consistently. Where sample size permits, create a second held-out enzyme-family or EC-class analysis.

### Baseline training-exposure audit

The custom train/calibration/test split alone is not enough to establish that a published baseline has never seen a test protein. SPURS and ThermoMPNN have published supervised stability-training datasets that include Megascale and, for ThermoMPNN, FireProt-derived records. FireProtDB 2.0 itself aggregates data from multiple sources, including MegaScale and other high-throughput datasets. Therefore:

- Retrieve and version each baseline's published train/validation/test manifests and training protein sequences where available.
- Cross-match test clusters and source records against these known supervised-training sources using MMseqs2 and dataset provenance/VariBench annotations where available.
- For each baseline, classify a test protein/cluster as `known supervised-training overlap`, `no known supervised-training overlap`, or `exposure unknown`.
- Report model performance on (a) the full eligible enzyme test set, (b) the common-coverage slice, and (c) the zero-known-supervised-overlap slice for each baseline. A joint zero-known-overlap slice may be reported when comparing multiple baselines.
- State that ESM-2, ProteinMPNN, SaProt and other foundation-model pretraining corpora cannot generally be exhaustively audited; the zero-known-overlap label applies only to known supervised stability training, not all pretraining exposure.

If a baseline's training manifest cannot be retrieved or reliably reconstructed, its exposure status is `unknown`, not `unseen`.

**Common structure and construct policy:** for a given protein, all structure-dependent predictors in a head-to-head comparison MUST receive the same selected coordinate source, chain/construct and residue mapping whenever their published interfaces permit it. If a predictor requires a different representation (for example, a monomer chain rather than a biological assembly), record that transformation explicitly and report a separate common-input slice. Do not silently compare a PDB-based result from one model with an AlphaFold-based result from another as if only the model differed. Record ligand/cofactor state, oligomer/assembly context and missing residues; do not strip ligands or assembly chains without recording the reason and downstream feature implications.

### Primary analysis (pre-register before final test evaluation)

- **Primary research question:** How do the supported general-purpose stability predictors transfer to enzyme proteins that are held out by sequence cluster and have no known overlap with the baseline's supervised stability-training data?
- **Primary comparison:** SPURS versus ThermoMPNN on the shared eligible test subset where both can be run with their documented input requirements.
- **Primary metric:** cluster-macro mean absolute error (MAE) in EnzyStab-normalized kcal/mol. First compute MAE within each independent test cluster, then average cluster-level MAEs so one deep-mutational-scanning protein does not dominate the result.
- **Primary uncertainty estimate:** paired cluster bootstrap confidence interval for the difference in cluster-macro MAE.
- **Feasibility condition:** target at least 10 independent zero-known-overlap test clusters. If this is not achieved, the primary comparison is reported as exploratory/descriptive and no strong unseen-enzyme generalization claim is made.

All other metrics, subgroup slices, threshold analyses, custom model comparisons and structural-confidence breakdowns are secondary or exploratory unless separately preregistered. Do not select a headline result after examining many metrics.

A random mutation-level split may be included only as a leakage demonstration or historical comparison; it must not be used as the headline generalization result.

## 14.2 Metrics

| Task | Metrics |
|---|---|
| ΔΔG regression | MAE, RMSE, Pearson r, Spearman ρ |
| Stabilizing vs non-stabilizing / 3-class view | PR-AUC, MCC, macro-F1, balanced accuracy, per-class precision/recall |
| Candidate ranking | Precision@K, enrichment at K, Spearman ρ, NDCG where justified |
| Uncertainty | Empirical interval coverage, interval width, coverage by subgroup, error vs uncertainty, risk-coverage curve |
| OOD | Detection AUROC/AUPRC where defensible, plus thresholded false-accept/abstain analysis |
| Catalytic context | Annotation coverage, mapping accuracy, top-K catalytic-proximity rate; do not call this an activity metric |
| Runtime | P50/P95 latency, throughput, cache hit rate, memory and failure rate |

Accuracy alone is not acceptable as the primary metric because stability datasets can be imbalanced and neutral/stabilizing class proportions can vary by source and filtering.

## 14.3 Required experiments

### Experiment E1 — Generalization benchmark (primary)

Compare the physicochemical baseline, SPURS and ThermoMPNN on the fixed enzyme cluster test set. The primary comparison and metric are defined in §14.1. Report full-set, common-coverage, known-overlap, no-known-overlap and exposure-unknown slices. Stratify by EC class, protein length, structure source, assembly status and local structure confidence only where sample sizes permit.

### Experiment E2 — Enzyme adaptation (secondary)

If dataset gates pass, compare the exposure-aware meta-regressor/stacker against its individual predictors. An optional frozen ESM-2/SaProt representation head may be an additional ablation. Report improvement or lack of improvement on identical untouched test clusters. Avoid training an enzyme-only head from scratch as the main model unless data volume and independent clusters support it.

### Experiment E3 — Catalytic, ligand and oligomer-context audit (secondary)

Report annotation coverage and the proportion of stability-ranked top-K candidates that overlap or lie near curated catalytic residues, ligand/cofactor/metal contacts, or oligomer interfaces. This is a **risk-annotation audit**, not a direct test of activity prediction.

If sufficient mutation-level paired stability and experimentally measured enzyme activity/fitness data can be mapped to the same construct, mutation and comparable conditions, perform a separate retrospective check of whether the risk flags identify functionally sensitive sites. ProteinGym or literature datasets may be considered only after endpoint semantics and mutation mapping are verified. If suitable paired data are insufficient, keep E3 descriptive and explicitly state that risk flags have not been validated as predictors of activity loss.

### Experiment E4 — Uncertainty and OOD

Measure whether ensemble disagreement and OOD signals correlate with prediction error and whether abstaining on high-uncertainty inputs changes performance on accepted predictions. Evaluate cluster-level calibration intervals on the untouched test clusters. Report the coverage unit and number of calibration/test clusters.

### Experiment E5 — Model/feature ablations (secondary)

Compare sequence-only representation, structure-aware representation, local structural descriptors, assembly/interface features and combined features. Remove one component at a time to identify what contributes measurable value.

### Experiment E6 — Anti-symmetry ablation (P1)

Only if time and matched reverse-mutation data permit, compare conventional and antisymmetric heads. Report reverse-pair consistency and predictive metrics. If the antisymmetric model does not improve predictive accuracy, retain it only if it adds a measured consistency benefit without material loss. This experiment is not required for the thesis-critical V1 release.

## 14.4 Statistical reporting

- Report number of proteins, clusters and mutations with every metric.
- Report bootstrap confidence intervals with the protein/sequence cluster as the resampling unit; do not treat mutation rows from the same protein as independent replicates.
- For cluster-macro metrics, report cluster count, per-cluster record counts and the distribution of cluster-level results.
- Keep the primary metric and comparison fixed before opening the final test results.
- Show metrics per subgroup where the sample count permits.
- Record test-set composition and model coverage.
- Do not cherry-pick the best seed; report mean and variability across seeds where applicable.
- Preserve negative or inconclusive findings.

## 14.5 External validation

Candidate external sets (for example, published stability benchmarks such as S669 or T2837) may be used only after confirming:

- Their labels represent a compatible experimental ΔΔG endpoint.
- Their sign convention is normalized correctly.
- Protein and mutation overlaps with training/calibration data are removed or explicitly analysed.
- Their data license permits intended use.
- They contain enough enzyme representation to support the intended claim.
- Their proteins are checked against each baseline's supervised training data and foundation pretraining exposure limitations are disclosed.

If these conditions fail, report them as contextual benchmarks rather than independent enzyme validation.

---

# 15. Free development and compute plan

## 15.1 Budget policy

The project MUST be implementable without mandatory paid services. The plan uses free/open-source software and free compute tiers where available. “Free to access” does not automatically mean unrestricted redistribution or commercial use; all data and checkpoint terms must be checked.

## 15.2 Proposed free stack

| Need | V1 free option | Constraint / policy |
|---|---|---|
| IDE | VS Code or equivalent | Free desktop editor |
| Version control | Git + GitHub Free | Do not commit large data or model weights without checking size and rights |
| Local backend | Python + FastAPI | Free/open-source |
| Frontend | Next.js + React + TypeScript | Free/open-source |
| ML | PyTorch, scikit-learn | Free/open-source |
| Structure parsing | **Biotite** as primary; Biopython only for a specific missing utility | Free/open-source; pin versions |
| Sequence clustering | MMseqs2 | Check exact release and license; use Linux/WSL2 for the complete pipeline |
| Structure-aware tokens | Foldseek, only if SaProt structure-aware pipeline is selected | Check exact release license and platform requirements |
| Structure viewer | Mol* | Free/open-source; follow license/attribution |
| Database | **SQLite + SQLAlchemy/SQLModel, WAL mode** | PostgreSQL is optional only for a future multi-user deployment |
| Cache / jobs | Local content-addressed cache + persistent SQLite job table + one separate worker process | Redis/RQ/Celery is not mandatory for V1 |
| Artifact storage | Local filesystem with content hashes | Do not assume free cloud object storage |
| GPU notebook | Kaggle Notebooks / Google Colab Free when available | Quotas, availability and hardware are not guaranteed; save checkpoints and support resume |
| Structure sources | RCSB PDB / AlphaFold DB / UniProt / M-CSA | Follow resource-specific and upstream data-owner terms; preserve attribution/provenance |
| Report generation | Python or browser-based open-source tools | HTML + CSV/JSON are P0; PDF is P1 |
| Containerization | Docker Engine / Docker Compose | Local development; no paid hosted runtime required |

## 15.3 Free-tier limitations

- Free notebook sessions can disconnect and have quotas; checkpoints and resumable jobs are required.
- No always-on public GPU inference endpoint is assumed.
- The complete public demo may run locally on the presenter's machine.
- A static frontend deployment or free-tier service MAY be used if its current terms fit the project, but the project must remain demonstrable without it.
- If a model cannot run within free resource constraints, select a smaller checkpoint or use cached/offline inference; do not introduce an undisclosed paid dependency.

## 15.4 Model and data licensing

Maintain `THIRD_PARTY_LICENSES.md` as a licensing ledger with:

- Repository/code license.
- Exact checkpoint/model-weight license.
- Dataset terms and redistribution rules.
- Required citations and attribution.
- Whether use is academic, non-commercial, or commercially permitted.
- Date of verification and official source URL.
- Dataset-specific data-owner terms, including M-CSA and any data contributed to EMBL-EBI by third parties.
- Runtime/binary licenses for Foldseek (GPL-3.0 in the official repository) and MMseqs2 (check the exact official repository/tag used; the current official repository identifies MIT). Do not redistribute binaries unless the exact release terms and any bundled dependencies are verified.
- SaProt code and each checkpoint's separate model-card license; the repository code license does not by itself grant rights to every checkpoint or its training data.

Do not infer model-weight rights from the code repository license. Do not redistribute raw datasets or weights unless the exact terms allow it. The initial project is an academic student project; future commercialization would require a separate license audit.

---

## 16. Development roadmap and project steps

**Planning baseline:** 22 planned weeks plus a **2–4 week contingency buffer** (approximately 6 months of calendar time, depending on part-time availability and free compute). The first working vertical slice is moved forward to Weeks 8–9. The contingency buffer is reserved for dependency issues, model access, data cleaning and re-running experiments; it is not scope for new features.

| Phase | Timeline | Main work | Deliverables / exit gate |
|---|---|---|---|
| 0. Research, environment and licensing | Weeks 1–2 | Literature matrix, supervisor review, official model/data/license audit, repo skeleton, reproduce at least one published baseline inference and a documented metric where feasible | License ledger, dependency/environment plan, baseline reproduction note; execution alone is not enough—verify sign/preprocessing and a published reference result within a stated tolerance when the original protocol is reproducible |
| 1. Dataset audit and feasibility | Weeks 3–5 | FireProtDB/ThermoMutDB ingestion, source/proxy separation, sign normalization, dedup/conflict review, EC class counts, baseline-exposure inventory | Data audit, sign tests, overlap report, proposed cluster counts and go/no-go decision |
| 2. Structure mapping and early vertical slice | Weeks 4–9 (overlaps Phase 1) | Biotite PDB/mmCIF parsing; PDB author numbering selector; biological assembly and ligand/cofactor handling; one API/CLI path; one baseline; JSON result export | By Weeks 8–9: end-to-end single-enzyme/single-mutation flow, correct residue mapping, baseline prediction and JSON export |
| 3. Leakage-controlled benchmark | Weeks 10–12 | MMseqs2 cluster splits, model exposure slices, SPURS/ThermoMPNN/physicochemical baseline | Frozen split manifests; benchmark results on common and exposure-aware slices |
| 4. Custom model experiment | Weeks 13–15 | Exposure-aware stacker/meta-regressor first; optional frozen ESM/SaProt head only if data/compute gates pass | Comparison to individual predictors; written no-go if no robust custom model is justified |
| 5. Uncertainty and functional-context analysis | Weeks 16–18 | Cluster-aware calibration if adequately powered, OOD analysis, catalytic/ligand/cofactor/assembly annotation, case studies | Calibration/abstention report, functional-context audit and limitations |
| 6. Product integration and offline demo | Weeks 19–20 | Next.js UI, FastAPI, SQLite, worker, Mol*, CSV/JSON/HTML report, precomputed demo fixture pack | Local end-to-end application and network-independent demo mode |
| 7. Final validation and defense | Weeks 21–22 | Integration/performance tests, clean-clone setup, documentation, final case studies, report and viva | Reproducible project release, benchmark report, thesis/PPT and demo |

**Offline demo fixture requirement:** bundle or provide a documented download script for 3–4 representative enzyme fixtures spanning multiple EC classes (candidate examples may include T4 lysozyme, TEM-1 β-lactamase and PETase, subject to structure/annotation suitability and redistribution terms). Each fixture should include permitted structure/assembly files, sequence mapping, annotation snapshots, precomputed prediction/saturation results and a report. After installation, the demo must operate without external network calls. This requirement applies to the precomputed fixtures, not arbitrary new user proteins. Fixture loading/rendering latency is measured on the reference machine; no fixed sub-200-ms claim is required.

## 16.1 Milestone gates

- **Gate A (end Week 2):** legal and technical feasibility of at least one baseline is established; a reproducibility check is documented.
- **Gate B (end Week 5):** enzyme-only dataset quality, EC distribution, independent cluster counts and baseline-training overlap are known; custom-model go/no-go is recorded.
- **Gate C (end Week 9):** working vertical slice, sequence/structure mapping and numbering selector validated.
- **Gate D (end Week 12):** cluster-disjoint splits and exposure-aware baseline benchmark are frozen.
- **Gate E (end Week 15):** stacker/head evaluated or explicitly dropped; no custom model performance claims based only on training/validation.
- **Gate F (end Week 18):** calibration, OOD and catalytic/assembly annotations have evidence and documented limitations.
- **Gate G (end Week 20):** integrated application and offline demo operate locally.
- **Gate H (end Week 22):** clean-clone release, final test metrics and scientific claims are traceable. Use the 2–4 week buffer for unresolved blockers only.

## 16.2 Weekly execution discipline

Each week should end with:

1. A short research/engineering note.
2. A working code commit or documented blocker.
3. Updated issue status.
4. Experiment configuration and results committed (not large raw files).
5. One reproducible check or test.

AI coding tools may generate code, but the project owner is responsible for understanding, testing and defending it.

---

# 17. Testing strategy

## 17.1 Unit tests

- FASTA parsing and amino-acid validation.
- Mutation notation parser.
- Wild-type residue check.
- Source-specific ΔΔG sign conversions.
- Unit conversions.
- Duplicate/conflict classification.
- Residue numbering alignment and insertion codes.
- Canonical/input-sequence/PDB-author numbering selector conversion and inverse mapping.
- Biological assembly selection and chain-vs-assembly rSASA/contact calculations.
- Non-polymer component classification and water/crystallization-additive exclusions.
- Structure source metadata parsing.
- Distance computation and catalytic band assignment.
- Cache key invalidation when model/structure/preprocessing version changes.

## 17.2 Integration tests

- Resolve a known UniProt accession and PDB structure.
- Submit a single mutation and retrieve result.
- Submit a site saturation scan and retrieve all 19 variants.
- Submit a full scan and verify asynchronous status.
- Verify model failure is represented and does not silently drop variants.
- Load Mol* viewer for a known asymmetric-unit and biological-assembly structure.
- Verify chain-only vs assembly-context interface flags on a known oligomer.
- Export CSV/JSON/HTML and verify required metadata; PDF is tested if P1 implementation is completed.
- Run the pre-seeded offline demo with network access disabled and verify no external API request is required.

## 17.3 Scientific regression tests

- Known stabilizing and destabilizing examples verify sign orientation.
- Reverse mutation consistency tests for the anti-symmetric head.
- Identical sequence/structure/model configuration returns a cache-consistent result.
- No protein cluster overlaps across train/calibration/test partitions.
- Baseline supervised-training overlap statuses are generated and unknown exposure is not labelled unseen.
- No record from the final test set is used for tuning.
- Model outputs on fixed reference examples remain within a documented tolerance across supported precision modes.

## 17.4 End-to-end acceptance scenarios

V1 is not ready for release until the following can be demonstrated from a clean clone:

1. Resolve an enzyme sequence and identify its selected structure source.
2. Confirm the mapping for a known mutation position.
3. Predict a single substitution and show a normalized ΔΔG result with model provenance.
4. Run a site-saturation scan and return exactly 19 non-wild-type variants.
5. Show a ranked table with uncertainty/OOD/catalytic annotation fields.
6. Highlight mutation and annotated residues in the 3D viewer.
7. Export a report that another user can audit.
8. Re-run a benchmark from a documented configuration.

---

# 18. Risk register and mitigations

| Risk | Severity | Mitigation / response |
|---|---|---|
| Enzyme-only dataset too small after filtering | High | Run data feasibility first; reduce custom-model ambition and focus on benchmark + application if needed |
| Sign convention mismatch between datasets/models | Critical | Preserve raw values; source-specific adapters; unit tests on known controls |
| Homology leakage inflates test results | Critical | Cluster-level splits; cross-source dedup; untouched test set; publish split manifest |
| PDB residue numbering mismatch | Critical | SIFTS/alignment mapping; validate wild-type residue; show mapping in UI; block ambiguous mappings |
| Low-confidence AlphaFold region | High | Show local pLDDT and confidence warning; compare with sequence-only prediction; allow abstention |
| M-CSA coverage is incomplete | High | Combine with UniProt annotations; show annotation source/coverage; never equate no annotation with no function |
| Stability improvement harms activity | Critical | Prominent disclaimer; catalytic proximity warnings; never claim activity preservation without activity data |
| Model disagreement | Medium | Display estimates separately; calibrated consensus only after common validation |
| Conformal coverage fails under family shift | High | Report subgroup coverage and shift; use OOD warnings; do not claim universal conditional coverage |
| Free GPU quota unavailable | High | CPU-compatible workflow, smaller model, checkpoint/resume, local cached demo, institutional compute request if available (not assumed) |
| Model/checkpoint license incompatible | High | License audit before integration; replace model or do not redistribute weights |
| Dependency/environment conflicts | Medium | Separate environments/containers for baselines; pin versions; document setup |
| Baseline training-set overlap is mistaken for a clean external test | Critical | Audit each baseline's published supervised training sequences/splits; report known-overlap, no-known-overlap and unknown slices; disclose foundation-pretraining limits |
| Oligomeric interface is missed by monomer-only SASA | High | Retrieve biological assembly where available; compute chain and assembly context descriptors separately; flag missing assembly context |
| Relevant ligand/cofactor/metal is mistaken for a crystallization artifact (or vice versa) | High | Classify by chemical component and curated annotations; retain provenance and an unclassified state; do not infer function from HETATM alone |
| Model dependency conflicts | High | Separate model adapters into pinned virtual environments or containers and communicate through a versioned file contract |
| Local database/worker contention | Medium | Single V1 worker with SQLite WAL; keep PostgreSQL/Redis as optional scale-up profile; test recovery after process restart |
| External APIs are unavailable during viva | Medium | Include precomputed, license-cleared offline demo fixtures; distinguish fixture demo from live prediction |
| Scope creep | High | P0/P1/P2 gates; no V2 work until core benchmark and app pass acceptance |
| UI developed before science | High | Build with mock data only; final UI integration begins after stable API/result schema |

---

# 19. Deployment, repository and handover

## 19.1 Deployment modes

**Development mode:** Next.js and FastAPI run locally. SQLite stores metadata and persistent job state. A separate lightweight worker process polls/claims jobs and calls isolated model adapters. The API and worker share the configured local data/artifact directory.

**Research/demo mode:** Docker Compose may package the UI, API and worker. SQLite remains the default. Model environments may be separate virtual environments or containers; do not combine incompatible PyTorch/CUDA/Foldseek dependencies merely for packaging convenience. PostgreSQL and Redis are optional profiles for a future multi-user deployment, not V1 requirements.

**Offline demo mode:** A pre-seeded fixture pack supplies structures/assembly context, annotations and precomputed prediction results for selected sample enzymes. The UI, ranking filters, Mol* viewer and report export must work without calling RCSB, UniProt, AlphaFold DB or M-CSA at demo time. The offline fixture pack is not a promise of offline live inference for arbitrary proteins.

**No-cost constraint:** no always-on GPU server is part of the promised V1 deployment. A professor must be able to inspect the code, benchmark artifacts and execute the precomputed demo locally without paying for a hosted service.

## 19.2 Suggested repository structure

```text
EnzyStab/
├── README.md
├── PRD.md
├── ARCHITECTURE.md
├── DATA_CARD.md
├── MODEL_CARD.md
├── THIRD_PARTY_LICENSES.md
├── CONTRIBUTING.md
├── CITATION.cff
├── .env.example
├── docker-compose.yml
├── frontend/
│   ├── app/
│   ├── components/
│   ├── lib/
│   └── tests/
├── backend/
│   ├── app/
│   │   ├── api/
│   │   ├── core/
│   │   ├── schemas/
│   │   ├── services/
│   │   └── workers/
│   └── tests/
├── ml/
│   ├── data_pipeline/
│   ├── structure/
│   ├── features/
│   ├── models/
│   ├── calibration/
│   ├── evaluation/
│   └── configs/
├── notebooks/
│   ├── 01_data_audit.ipynb
│   ├── 02_structure_mapping.ipynb
│   └── 03_error_analysis.ipynb
├── scripts/
│   ├── download_metadata.py
│   ├── build_dataset.py
│   ├── cluster_proteins.py
│   ├── run_benchmark.py
│   └── benchmark_latency.py
├── tests/
├── docs/
│   ├── figures/
│   ├── experiments/
│   └── case_studies/
└── artifacts/  # ignored by Git; local model/data cache only
```

Large raw datasets and model weights should be downloaded through documented scripts or releases only where redistribution is allowed. Add checksums and version identifiers. Use Git LFS only if necessary and only after checking limits/licensing; it is not required for V1.

## 19.3 Required project documentation

Keep the public documentation set small enough for a solo student to maintain:

- `README.md`: product overview, local setup, offline demo instructions, sample screenshots, limitations and citations.
- `PRD.md`: this product specification.
- `ARCHITECTURE.md`: module boundaries, runner contract, sequence/structure data flow, API and deployment diagram.
- `DATA_CARD.md`: sources, provenance, label/sign semantics, filtering, EC coverage, splits and limitations.
- `MODEL_CARD.md`: predictor versions, training exposure, evaluation, intended use, uncertainty and failure modes.
- `THIRD_PARTY_LICENSES.md`: source-by-source code, checkpoint, dataset, runtime binary and attribution ledger.
- `docs/experiments/`: frozen experiment configs, logs, benchmark tables and case studies.

A separate `LIMITATIONS.md` or `EXPERIMENTS.md` root file is optional; keep limitations in README/MODEL_CARD and experiment protocols under `docs/experiments/` unless the project grows enough to justify standalone documents.

# 20. V2 roadmap (not V1 commitments)

Only after V1 acceptance criteria pass, consider:

1. **Double/multi-mutant scoring:** compare additive predictions against a specialist epistasis model such as ThermoMPNN-D or another validated model. Display higher uncertainty for unsupported combinations.
2. **ΔTm prediction:** train a separate model using a suitable thermal-denaturation dataset; do not convert it directly from ΔΔG.
3. **Condition-aware prediction:** include pH, temperature, buffer or assay features only if the data are sufficiently complete and comparable.
4. **Combination design:** build a constrained combinatorial search based on measured/validated pairwise interaction evidence. Do not treat additive sums as reliable epistasis predictions.
5. **Broader function evidence:** if paired mutation-specific activity/fitness data can be mapped reliably, conduct a separately validated activity-risk study. Do not relabel catalytic proximity as activity prediction.
6. **External structural calculations:** optional FoldX/Rosetta or molecular simulation workflows may be explored offline, clearly separated from experimental ground truth and normal low-latency requests.

---

## 21. Open decisions before implementation freeze

The product scope and default local stack are fixed. The following scientific choices remain gated by the Phase 1/2 evidence:

| Decision | Candidate options | Decision rule |
|---|---|---|
| Primary baseline comparison | SPURS vs ThermoMPNN | Use common eligible inputs and an exposure-aware test slice; report missing coverage |
| Baseline training overlap | Known / no known / unknown | Do not label a test protein unseen if its published supervised-training exposure cannot be audited |
| Preferred learned component | Small stacker/meta-regressor over baseline outputs + descriptors | Train only if data and exposure gates pass; compare against individual predictors |
| Frozen representation head | ESM-2 or SaProt-35M + 3Di | Optional ablation; choose based on data, compute, model terms and held-out results |
| Anti-symmetric head | Conventional vs anti-symmetric | P1 ablation only; require matched reverse records and measured benefit |
| Ensemble size | 3 or 5 seeds | Start with 3; expand only if free compute supports it |
| Uncertainty method | Cluster-level split conformal; group-CV+ only after method review | Choose based on independent calibration clusters and a valid group-level coverage unit; no naive row weighting |
| OOD threshold | Sequence identity + optional embedding distance + structure confidence | Tune on training/calibration only; report false warning/acceptance rates |
| Catalytic/ligand distance bands | Direct, <5 Å, 5–8 Å, >8 Å | Initial heuristics; report metric, provenance and missing annotation state |
| Database / worker | SQLite + one persistent worker process | PostgreSQL/Redis only if actual deployment/concurrency needs them |
| Offline fixtures | 3–4 enzyme examples across EC classes | Select after checking structure/annotation quality and licenses; bundle precomputed results |
| Public hosting | Local demo; optional free-tier frontend | No paid or always-on GPU dependency |

An implementation decision log MUST record date, decision, alternatives, evidence and consequences. The primary metric and analysis slice must be pre-registered before final test evaluation.

# 22. Definition of Done — V1 release checklist

A release candidate is ready only when all applicable items are checked:

### Data and science
- [ ] FireProtDB 2.0 / ThermoMutDB 2.0 ingestion and filtering rules documented.
- [ ] Source-specific ΔΔG sign conversion tests pass.
- [ ] Duplicate and conflicting measurement rules documented.
- [ ] Enzyme-only dataset audit and class distribution published.
- [ ] Cluster-disjoint train/calibration/test split produced and reviewed.
- [ ] EC 1–EC 7 counts reported through filtering stages.
- [ ] Baseline supervised-training exposure audit completed; unknown exposure is disclosed.
- [ ] Primary endpoint, primary comparison and analysis slice pre-registered before test evaluation.
- [ ] Data leakage audit and overlap analysis completed.
- [ ] Model baselines pinned and run on fixed partitions.
- [ ] Custom head either evaluated or explicitly omitted with evidence-based rationale.
- [ ] Calibration, OOD and catalytic-annotation limits reported.
- [ ] Final test set used only after model freeze.

### Application
- [ ] FASTA / UniProt / PDB resolution works for supported cases.
- [ ] Residue mapping is visible and validated.
- [ ] Single mutation and site-saturation workflows work.
- [ ] Full scan runs asynchronously and reports failures.
- [ ] 3D visualization matches the selected structure and residue mapping.
- [ ] Catalytic annotations show evidence source and confidence category.
- [ ] Uncertainty/OOD warnings appear when applicable.
- [ ] CSV, JSON and HTML reports export required provenance; PDF is optional P1.
- [ ] Offline demo fixture pack works with network access disabled.
- [ ] “Stability is not activity” disclaimer is visible.

### Engineering and documentation
- [ ] Clean-clone local setup works using documented steps.
- [ ] Unit, integration and end-to-end tests pass.
- [ ] Model/data license audit is complete.
- [ ] Performance measured with hardware and cache state recorded.
- [ ] No credentials or restricted raw assets committed.
- [ ] README, PRD, Architecture, Data Card, Model Card and Third-Party Licenses are current; experiment records are under `docs/experiments/`.
- [ ] Demo uses no mandatory paid API or hosting service.

---

# 23. Glossary

| Term | Meaning in this project |
|---|---|
| Enzyme | A biological catalyst; V1 focuses on proteins with traceable enzyme annotation such as EC classification |
| Mutation / variant | Change in one or more amino acids relative to a reference protein sequence |
| ΔΔG | Change in Gibbs free energy associated with a mutation; databases/models may use different sign definitions, so EnzyStab normalizes the source direction |
| ΔTm | Change in melting temperature; separate endpoint from ΔΔG |
| Saturation scan | Enumerating all 19 non-wild-type amino-acid substitutions at one or more positions |
| Protein language model | A model trained on protein sequences/representations that learns statistical patterns of proteins |
| Structure-aware model | A model that uses 3D or discretized structural information in addition to amino-acid sequence |
| Embedding | Numeric representation generated by a pretrained model for a protein or residue |
| rSASA | Relative solvent-accessible surface area; a measure of how exposed a residue is to solvent |
| pLDDT | AlphaFold per-residue confidence estimate; not an experimental accuracy guarantee |
| Catalytic residue | Residue with a curated or inferred role in enzyme catalysis |
| OOD | Out-of-distribution; an input unlike the data used to train or calibrate a model |
| Conformal prediction | A calibration framework that can create prediction intervals with marginal coverage under exchangeability assumptions |
| Epistasis | Non-additive interaction between the effects of multiple mutations |
| Pareto frontier | Set of candidates for which no other candidate is better in all considered objectives simultaneously |
| Data leakage | Information from evaluation/test examples indirectly entering model training, tuning or preprocessing |

---

# 24. References and primary resources

The following sources informed the current product scope and technical requirements. Before implementation, contributors must check the latest release, documentation and license for the exact artifact they use. Source access date: **15 November 2026**.

## Datasets and databases

1. Musil et al. (2025/2026). **FireProtDB 2.0: large-scale manually curated database of the protein stability data.** Nucleic Acids Research. https://doi.org/10.1093/nar/gkaf1211
2. FireProtDB official help and data definitions. https://loschmidt.chemi.muni.cz/fireprotdb/help/
3. FireProtDB official download page. https://loschmidt.chemi.muni.cz/fireprotdb/download/
4. FireProtDB official API documentation. https://loschmidt.chemi.muni.cz/fireprotdb/api-docs/
5. ThermoMutDB 2.0 (2026). **Semiautomated literature curation and structural enrichment of thermostability data for protein mutations.** Nucleic Acids Research. https://doi.org/10.1093/nar/gkag1116
6. ThermoMutDB original database paper (2021). **ThermoMutDB: a thermodynamic database for missense mutations.** https://doi.org/10.1093/nar/gkaa925
7. AlphaFold Protein Structure Database 2025 update. Nucleic Acids Research (2026 issue). https://doi.org/10.1093/nar/gkaf1226
8. AlphaFold DB download, terms and FAQ. https://alphafold.ebi.ac.uk/download and https://alphafold.com/faq
9. wwPDB usage policies. https://www.wwpdb.org/about/usage-policies
10. UniProt license. https://www.uniprot.org/help/license
11. M-CSA public API and documentation. https://www.ebi.ac.uk/thornton-srv/m-csa/download/

## Stability predictors and foundation models

12. SPURS (2025 online publication; 2026 journal volume). **Generalizable and scalable protein stability prediction with rewired protein generative models.** Nature Communications. https://doi.org/10.1038/s41467-025-67609-4
13. SPURS official repository. https://github.com/luo-group/SPURS
14. SPURS documentation. https://spurs.readthedocs.io/en/latest/
15. ThermoMPNN (2024). **Transfer learning to leverage larger datasets for improved prediction of protein stability changes.** PNAS. https://doi.org/10.1073/pnas.2314853121
16. ThermoMPNN official repository and license. https://github.com/Kuhlman-Lab/ThermoMPNN
17. SaProt (2024). **SaProt: Protein Language Modeling with Structure-aware Vocabulary.** ICLR. https://proceedings.iclr.cc/paper_files/paper/2024/hash/1c42513b8895ab11fbbb5b7e8e6b6b02-Abstract-Conference.html
18. SaProt official repository. https://github.com/westlake-repl/SaProt
19. Stability Oracle (2024). **A structure-based graph-transformer framework for identifying stabilizing mutations.** Nature Communications. https://doi.org/10.1038/s41467-024-49780-2
20. ProteinMPNN (2022). **Robust deep learning based protein sequence design using ProteinMPNN.** Science. https://doi.org/10.1126/science.add2187

## Methods and infrastructure

21. Foldseek official repository and documentation. https://github.com/steineggerlab/foldseek
22. MMseqs2 official repository and documentation. https://github.com/soedinglab/MMseqs2
23. Mol* molecular visualization platform. https://github.com/molstar/molstar
24. FastAPI documentation. https://fastapi.tiangolo.com/
25. PyTorch documentation. https://pytorch.org/docs/stable/index.html
26. PostgreSQL documentation. https://www.postgresql.org/docs/
27. Docker Compose documentation. https://docs.docker.com/compose/
28. Zhou et al. (2025/2026). **Conformal Prediction: A Data Perspective.** ACM Computing Surveys. https://doi.org/10.1145/3736575
29. RCSB PDB file download services, including biological assembly mmCIF files. https://www.rcsb.org/docs/programmatic-access/file-download-services
30. Biotite `CellList` documentation for local-neighbour searches. https://www.biotite-python.org/latest/apidoc/biotite.structure.CellList.html
31. Official Foldseek repository and license (GPL-3.0). https://github.com/steineggerlab/foldseek
32. Official MMseqs2 repository and current license. https://github.com/soedinglab/MMseqs2
33. EMBL-EBI Terms of Use (reviewed 14 October 2026); resource-specific/data-owner terms still apply. https://www.ebi.ac.uk/about/terms-of-use/
34. FastAPI documentation on background tasks and its guidance for heavier computation. https://fastapi.tiangolo.com/tutorial/background-tasks/

---

## Final product statement

**EnzyStab is an enzyme-aware, uncertainty-conscious mutation prioritization platform. It combines reproducible benchmarking of existing protein stability predictors with a compact enzyme-focused modeling experiment, structural and catalytic-region context, transparent candidate ranking, and a researcher-facing application. Its scientific value comes from careful data harmonization, baseline-training-exposure audits, cluster-disjoint evaluation, assembly-aware structural context, clear uncertainty reporting, and honest limits—not from claiming to have invented protein stability prediction.

---

## Appendix A — Key changes adopted from independent PRD reviews

The following review suggestions were incorporated into V1.1:

1. Baseline supervised-training overlap audit and separate known-overlap / no-known-overlap / unknown reporting slices.
2. A defined preferred custom-model regime: exposure-aware meta-regression/stacking first, frozen foundation representation head second, enzyme-only from-scratch head only as a baseline.
3. Quantitative provisional dataset gates, EC 1–EC 7 distribution audits, and an explicit go/no-go fallback.
4. One pre-registered primary question, comparison, metric and cluster-level bootstrap procedure.
5. Earlier vertical slice by Weeks 8–9 and a 22-week plan plus 2–4 week contingency.
6. Corrected ThermoMutDB original-paper DOI and additional primary resource references.
7. Explicit sequence-only model behavior, shared structure rules, and group-aware calibration caveats.
8. Oligomeric assembly, chain-vs-assembly rSASA/interface flags, ligand/cofactor/metal proximity and PDB author-numbering input.
9. Isolated model adapters and a versioned JSON/Parquet/artifact handoff contract.
10. SQLite + one persistent worker as the zero-cost V1 default; PostgreSQL/Redis deferred.
11. Precomputed offline demo fixtures for selected enzymes, subject to data and structure redistribution terms.
12. Biotite selected as the primary structure-processing library; PDF export and anti-symmetry moved to P1.

The following suggestions were **not adopted as unconditional guarantees**:

- **Five-fold cross-conformal with cluster-weighted quantiles:** not mandated because CV+/jackknife+ do not automatically provide valid coverage under arbitrary grouped dependence. A method-specific group-exchangeability argument is required. V1 uses cluster-level calibration and reports empirical coverage; alternative group-CV+ methods remain optional research work.
- **A <200 ms guarantee for a complete offline application flow:** rejected as an unsupported performance promise. Offline fixtures are precomputed and network-independent; rendering/interaction latency is measured on the reference machine.
- **Treating every HETATM as a biologically relevant ligand:** rejected. Chemical component classification and annotation provenance are required to distinguish ligands/cofactors/metals from water and crystallization additives.
- **Assuming the published baseline manifests completely describe foundation-model pretraining:** rejected. The PRD distinguishes auditable supervised stability-training exposure from un-auditable or partially auditable foundation pretraining exposure.
**
