# Third-Party Licenses & Attribution Ledger

**Last Verified:** 2026-12-01  
**Project Scope:** B.Tech Major Project (Academic / Non-Commercial Dry-Lab Research).  
**Policy:** Code licenses, model-weight/checkpoint licenses, dataset terms, and binary tool licenses are audited independently. Raw datasets and third-party model weights are **not** committed to or redistributed in this repository.

---

## 1. Datasets and Biological Databases

| Resource | Maintainer | License / Terms | Academic Use | Redistribution Rules | Verified Source URL | Required Attribution / Notes |
|---|---|---|---|---|---|---|
| **FireProtDB 2.0** | Loschmidt Laboratories (Masaryk University) | Free for academic and non-profit use only (Service License Agreement); commercial use requires separate license | Permitted | Do **not** redistribute bulk database dumps or resell/sublicense output data; store locally in gitignored `artifacts/` | https://loschmidt.chemi.muni.cz/fireprotdb/ | Cite Musil et al. (2025/2026), *NAR*, DOI: `10.1093/nar/gkaf1211`; preserve record IDs & underlying source dataset provenance |
| **ThermoMutDB 2.0** | BioSig Lab (UQ / Melbourne) | Published paper & data curation under CC BY 4.0 (verify per-record terms on download) | Permitted | Permitted with attribution under CC BY 4.0; keep FoldX computed columns separated from experimental ΔΔG | https://biosig.lab.uq.edu.au/thermomutdb | Cite ThermoMutDB 2.0 (2026), *NAR*, DOI: `10.1093/nar/gkag1116` & original paper `10.1093/nar/gkaa925` |
| **UniProtKB** | UniProt Consortium | CC BY 4.0 | Permitted | Permitted with attribution; store accession + release/access date | https://www.uniprot.org/help/license | Attribute UniProt Consortium; link accession |
| **RCSB PDB / wwPDB** | wwPDB | CC0 1.0 Public Domain Dedication (coordinate data files) | Permitted | Permitted; cite original structure authors / PDB IDs | https://www.wwpdb.org/about/usage-policies | Cite PDB ID and primary structure publication |
| **AlphaFold Protein Structure DB** | Google DeepMind & EMBL-EBI | CC BY 4.0 | Permitted | Permitted with attribution; retain pLDDT confidence metadata | https://alphafold.ebi.ac.uk/download | Attribute EMBL-EBI / AlphaFold DB (`10.1093/nar/gkaf1226`) |
| **M-CSA** | EMBL-EBI / Thornton Group | CC BY 4.0 (EMBL-EBI Terms of Use & data-owner terms apply) | Permitted | Permitted with attribution; clearly distinguish manually curated vs. homology-derived residues | https://www.ebi.ac.uk/thornton-srv/m-csa/download/ | Cite M-CSA; follow EMBL-EBI Terms of Use |

---

## 2. Stability Predictors, Foundation Models, and Checkpoints

| Component | Repository / Hub ID | Pinned Commit / Version | Code License | Checkpoint / Weights License | Academic Use & Redistribution Notes | Verified URL |
|---|---|---|---|---|---|---|
| **ThermoMPNN** | `Kuhlman-Lab/ThermoMPNN` | `370f76ec2bd` (`main`) | MIT (`spdx: MIT`) | MIT (hosted in `Kuhlman-Lab/ThermoMPNN/models/thermoMPNN_default.pt` & `vanilla_model_weights/`) | Permitted; do not commit weights to EnzyStab repo—download via setup script. Uses MegaScale + FireProt training data (must audit overlap in Phase 1). | https://github.com/Kuhlman-Lab/ThermoMPNN |
| **SPURS** | `luo-group/SPURS` | `45cf3d40431f` (`main`) / `fix/py311-inference-beta` | MIT (`spdx: MIT`) | MIT (`cyclization9/SPURS` on HuggingFace Hub) | Permitted; uses ESM-2 650M (`esm2_t33_650M_UR50D`) + ProteinMPNN backbone; trained on MegaScale (audit overlap in Phase 1). | https://github.com/luo-group/SPURS |
| **ESM-2** | `facebookresearch/esm` | `2b369911bb5b` (`main`) | MIT (`spdx: MIT`) | MIT (weights in `facebookresearch/esm` README/Hub) | Permitted; pretraining corpus (UniRef) cannot be exhaustively audited for overlap. | https://github.com/facebookresearch/esm |
| **SaProt (Optional P1/Ablation)** | `westlake-repl/SaProt` | `e91e4858b559` (`main`) | MIT (`spdx: MIT`) | MIT (`westlake-repl/SaProt_35M_AF2` on HuggingFace Hub) | Permitted; structure-aware 3Di tokens require Foldseek (GPL-3.0). | https://github.com/westlake-repl/SaProt |

---

## 3. Software Libraries and CLI Binaries

| Tool / Library | Repository / Package | Pinned Commit / Target Version | License | Redistribution / Packaging Policy | Verified URL |
|---|---|---|---|---|---|
| **Biotite** | `biotite-dev/biotite` | `ce5a42261ff2` / PyPI pin TBD in Phase 2 | BSD-3-Clause | Permitted; primary V1 structure/SASA/contact library | https://github.com/biotite-dev/biotite |
| **MMseqs2** | `soedinglab/MMseqs2` | `84c56329da45` (verify release tag at install) | MIT | Permitted; install via Linux/WSL2 package/release; do not bundle binaries in Git | https://github.com/soedinglab/MMseqs2 |
| **Foldseek** | `steineggerlab/foldseek` | `b853a934220a` | **GPL-3.0** | **Copyleft warning:** invoke strictly as an external CLI subprocess only if SaProt 3Di pipeline is used; do **not** link or redistribute Foldseek binaries inside EnzyStab releases | https://github.com/steineggerlab/foldseek |
| **Mol\*** | `molstar/molstar` | `87b02a34e03c` | MIT | Permitted for frontend 3D viewer | https://github.com/molstar/molstar |
| **FastAPI / Pydantic / SQLAlchemy** | PyPI | Pinned in `backend/requirements.txt` | MIT | Permitted | https://fastapi.tiangolo.com/ |
| **Next.js / React / TypeScript** | npm | Pinned in `frontend/package-lock.json` | MIT / Apache-2.0 | Permitted | https://nextjs.org/ |
