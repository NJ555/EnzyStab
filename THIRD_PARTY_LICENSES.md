# Third-Party Licenses & Attribution Ledger

**Last Verified:** 2026-12-01  
**Project Scope:** B.Tech Major Project (Academic / Non-Commercial Dry-Lab Research).  
**Policy:** Code licenses, model-weight/checkpoint licenses, dataset terms, and binary tool licenses are audited independently. Ambiguous or unverified rights are explicitly marked **Unverified / Do Not Redistribute** rather than assumed permissive. Raw datasets and third-party model weights are **never** committed to or redistributed via this Git repository.

---

## 1. Datasets and Biological Databases (6-Dimension Audit)

| Resource | 1. Website / Service Terms | 2. Downloaded Dataset Terms | 3. Academic Research Use | 4. Local Processing & Derived Features | 5. Redistribution (Raw & Processed) | 6. Attribution & Citation Requirements | Unresolved / Ambiguous Rights |
|---|---|---|---|---|---|---|---|
| **FireProtDB 2.0** (`loschmidt.chemi.muni.cz/fireprotdb/`) | Loschmidt Labs Service License Agreement (`/fireprotdb/terms-of-use/`): non-exclusive, non-transferable license; non-profit service | Exported via CSV/TSV/JSONL/SQL & API; no standalone permissive CC license on bulk dump; aggregates upstream sources (ProTherm, MegaScale, Domainome, VariBench) | **Permitted** (non-commercial academic use; commercial use requires contacting `fireprot@sci.muni.cz`) | **Permitted locally** for internal research/benchmarking; do not transfer output rights to third parties | **Restricted — Do NOT redistribute** raw dumps or full processed FireProtDB tables publicly; store only in gitignored `artifacts/` | Musil et al. (2025/2026), *NAR*, DOI: `10.1093/nar/gkaf1211`; preserve proprietary/source notices & upstream dataset provenance | Whether publishing derived row-level split manifests from FireProtDB exports could conflict with the no-transfer-of-output clause; **conservative policy:** publish only aggregate statistics, pipeline code, and public UniProt/PDB IDs |
| **ThermoMutDB 2.0** (`biosig.lab.uq.edu.au/thermomutdb`) | Academic web portal & REST API (BioSig Lab, UQ/Melbourne); no separate clickwrap SLA found on landing/downloads page | Bulk JSON dump & PDB tarball on `/thermomutdb/downloads`; underlying *NAR* papers are CC BY 4.0, but `/downloads` lacks an explicit dump-level license file | **Permitted** for academic research | **Permitted locally**; FoldX-derived structures/energies must remain separated from experimental ΔΔG | **Do NOT redistribute** raw JSON/PDB tarballs in Git; keep in gitignored `artifacts/` | ThermoMutDB 2.0 (2026), *NAR*, DOI: `10.1093/nar/gkag1116`; Xavier et al. (2021), *NAR*, DOI: `10.1093/nar/gkaa925` | Bulk dump and precomputed FoldX structure tarball redistribution terms are **unverified** on `/thermomutdb/downloads` (CC BY 4.0 is verified only for the published papers) |
| **EMBL-EBI Portal (Umbrella)** (`ebi.ac.uk/about/terms-of-use/`) | EMBL-EBI Terms of Use (revised 14 Oct 2026): open access; defers to data-owner restrictions; resource-specific terms prevail on conflict | Varies by individual resource (see UniProt, AlphaFold DB, M-CSA below) | **Permitted** | **Permitted** subject to resource-specific / data-owner terms | Governed by each underlying resource's license, **not** EMBL-EBI general terms alone | Expects scientific attribution per resource page | Resource-specific data-owner terms may apply to third-party contributed data |
| **UniProtKB** (`uniprot.org/help/license`, `rest.uniprot.org`) | EMBL-EBI + UniProt Consortium terms | **CC BY 4.0** (verified per PRD §6.1 / UniProt policy) | **Permitted** | **Permitted** (canonical sequences, EC numbers, active/binding-site features) | **Permitted** with attribution (`CC BY 4.0`) | Cite UniProt Consortium; record accession & retrieval date | Website HTML returned JS-fallback during headless check; programmatic REST API (`rest.uniprot.org`) verified HTTP 200 |
| **M-CSA** (`ebi.ac.uk/thornton-srv/m-csa/`) | EMBL-EBI Terms of Use + M-CSA API documentation | Primary paper under **CC BY 4.0**; bulk `homologues_residues.json` & curated API `/api/residues/` | **Permitted** | **Permitted**; must separate manually curated catalytic residues from homology-transferred predictions | **Permitted** for attribution-compliant research outputs; avoid mirroring `>200 MB` homologues file | Cite M-CSA (EMBL-EBI / Thornton Group) & record evidence category (`curated` vs `homology`) | Distinguish EMBL-EBI general terms from any third-party PDB/literature data-owner caveats |
| **AlphaFold Protein Structure DB** (`alphafold.ebi.ac.uk`) | Google DeepMind & EMBL-EBI terms; EMBL-EBI Terms of Use | **CC BY 4.0** (verified per PRD §6.1) | **Permitted** | **Permitted**; retain per-residue pLDDT and version metadata | **Permitted** with attribution (`CC BY 4.0`) | Cite AlphaFold DB (`10.1093/nar/gkaf1226`) & DeepMind/EMBL-EBI | Check specific attribution string before bundling AFDB coordinates in Phase 6 offline demo fixtures |
| **RCSB PDB / wwPDB** (`files.rcsb.org`, `wwpdb.org/about/usage-policies`) | wwPDB & RCSB PDB usage policies | **CC0 1.0 Public Domain Dedication** for macromolecular coordinate files (per PRD §6.1 / wwPDB policy) | **Permitted** | **Permitted** (biological assemblies, ligands, coordinates) | **Permitted** (`CC0` coordinates); cite structure authors | Cite PDB ID and primary structure publication | `www.wwpdb.org` returned local Python SSL issuer check error during automated audit (`files.rcsb.org` returned HTTP 200); **verify exact `wwpdb.org` webpage text in browser before Phase 6 fixture bundling** |
| **MegaScale (Tsuboyama et al. 2023)** (Zenodo `7992926`) | Zenodo platform terms | **`cc-by-4.0`** (verified via Zenodo REST API `7992926`) | **Permitted** | **Permitted**; used in EnzyStab **only** as stability-proxy reference and for baseline training-exposure auditing | **Permitted** with CC BY 4.0 attribution; not bundled in repo | Cite Tsuboyama et al. (2023), *Nature* / Zenodo `7992926` | None for academic research & exposure audit |
| **Human Domainome 1** (Zenodo `14356805`) | Zenodo platform terms | **`cc-by-4.0`** (verified via Zenodo REST API `14356805`) | **Permitted** | **Excluded** from direct experimental enzyme $\Delta\Delta G$ target (contains predicted/fitness domain data; audited if present in FireProtDB) | **Permitted** with CC BY 4.0 attribution | Cite Domainome 1 (`10.1038/...` / Zenodo `14356805`) | None; explicitly excluded from direct $\Delta\Delta G$ supervision |

---

## 2. Stability Predictors, Foundation Models, and Checkpoints

| Component | Repository / Hub ID | Pinned Commit / Version | Code License | Checkpoint / Weights License | Academic Use & Redistribution Notes | Verified URL |
|---|---|---|---|---|---|---|
| **ThermoMPNN** | `Kuhlman-Lab/ThermoMPNN` | `370f76ec2bd929f7425e311d8df04a0d094990f` | MIT (`spdx: MIT`) | MIT (`models/thermoMPNN_default.pt`, SHA256 `af449118...`) | Permitted; weights kept in gitignored `artifacts/baselines/ThermoMPNN`. Uses MegaScale + FireProt training data (audited in Phase 1). | https://github.com/Kuhlman-Lab/ThermoMPNN |
| **SPURS** | `luo-group/SPURS` | `70cbb99af5cdf1f6da392389aaf93fd245610efb` (`fix/py311-inference-beta`) | MIT (`spdx: MIT`) | MIT (`cyclization9/SPURS`, `best.ckpt` SHA256 `9a1fd0e0b123dc74cc394591034288348594aa9b2f4d152ad808a24d4cd5c642`) | Permitted; loads `esm2_t33_650M_UR50D` + ProteinMPNN backbone; trained on MegaScale (`datamodule: megascale`). Isolated in `artifacts/envs/spurs` (`fairscale`, `e3nn`, `fair-esm`, `huggingface_hub`). | https://github.com/luo-group/SPURS |
| **ESM-2** | `facebookresearch/esm` | `2b369911bb5b` (`main`) | MIT (`spdx: MIT`) | MIT (weights via Meta ESM Hub) | Permitted; pretraining corpus (UniRef) cannot be exhaustively audited for overlap. | https://github.com/facebookresearch/esm |
| **SaProt (Conditional Phase 4)** | `westlake-repl/SaProt` | `e91e4858b559` (`main`) | MIT (`spdx: MIT`) | MIT (`westlake-repl/SaProt_35M_AF2` on HuggingFace Hub) | Permitted; structure-aware 3Di tokens require Foldseek (GPL-3.0). | https://github.com/westlake-repl/SaProt |

---

## 3. Software Libraries and CLI Binaries

| Tool / Library | Repository / Package | Pinned Commit / Target Version | License | Redistribution / Packaging Policy | Verified URL |
|---|---|---|---|---|---|
| **Biotite** | `biotite-dev/biotite` | `ce5a42261ff2` / PyPI pin in Phase 2 | BSD-3-Clause | Permitted; primary V1 structure/SASA/contact library | https://github.com/biotite-dev/biotite |
| **MMseqs2** | `soedinglab/MMseqs2` | Ubuntu `18-8cc5c+ds-1` (upstream `84c56329da45`) | MIT | Installed inside WSL2 Ubuntu 26.04.1 LTS; not bundled in Git | https://github.com/soedinglab/MMseqs2 |
| **Foldseek** | `steineggerlab/foldseek` | `b853a934220a` | **GPL-3.0** | **Copyleft warning:** invoke strictly as external CLI subprocess only if SaProt 3Di pipeline is used; never link or redistribute binaries | https://github.com/steineggerlab/foldseek |
| **Mol\*** | `molstar/molstar` | `87b02a34e03c` | MIT | Permitted for frontend 3D viewer | https://github.com/molstar/molstar |
| **FastAPI / Pydantic / SQLAlchemy** | PyPI | Pinned in `requirements-core.txt` | MIT | Permitted | https://fastapi.tiangolo.com/ |
| **Next.js / React / TypeScript** | npm | Pinned in `frontend/package-lock.json` (Phase 6) | MIT / Apache-2.0 | Permitted | https://nextjs.org/ |


---

## Offline Demo Pack & Container Packaging Boundary

- **`artifacts/demo_fixtures/` (`NOTICE.md` & `manifest.json`):** Generated locally via `scripts/build_demo_fixtures.py` using only wwPDB/RCSB (`CC0`), AlphaFold DB (`CC BY 4.0`), UniProtKB (`CC BY 4.0`), M-CSA catalytic site annotations, and MIT computational predictions (`SPURS`, `ThermoMPNN`). Zero FireProtDB 2.0 or ThermoMutDB 2.0 experimental measurements are packaged or committed.
- **UI & Visualization Bundle (`frontend/public/molstar/`):** Ignored in git; populated deterministically at `npm ci` / `npm install` via `frontend/package.json` `postinstall` from the `molstar@4.10.0` npm package (`MIT`).
- **Container Base Images (`docker-compose.yml`):** Standard upstream `python:3.13-slim` and `node:20-alpine` images; no proprietary or paid base images or managed services are used.
