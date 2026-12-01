"""Build license-verified Offline Demo Fixture Pack for EnzyStab V1 (PRD §12.1, §15.4).

Includes 4 representative enzymes across EC 1–EC 4:
  - P9WGE7 (EC 1 Oxidoreductase, 1IDS 4-chain tetramer + FE metal ions)
  - Q7KIF2 (EC 2 Transferase, 1JLV 2-chain dimer + GSH cofactor)
  - P00720 (EC 3 Hydrolase, 2LZM monomer + M-CSA curated catalytic residues)
  - P00918 (EC 4 Lyase, AF-P00918-F1 AlphaFold DB + novel-cluster OOD + M-CSA)

Strictly copies ONLY permissible public structure/annotation assets (wwPDB CC0,
UniProtKB CC BY 4.0, AlphaFold DB CC BY 4.0, M-CSA curated residues) and EnzyStab's
own precomputed SPURS/ThermoMPNN prediction outputs—never raw FireProtDB/ThermoMutDB
experimental labels.
"""

from __future__ import annotations

import json
import shutil
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from ml.adapters.spurs_adapter import default_spurs_config, run_spurs_batch
from ml.adapters.thermompnn_adapter import default_thermompnn_config, run_thermompnn_batch
from ml.calibration.uncertainty import compute_esm2_embedding_ood, compute_nearest_train_seq_identity, fit_cluster_conformal
from ml.evaluation.prioritization import pareto_frontier_view
from ml.structure.annotations import STABILITY_NOT_ACTIVITY_DISCLAIMER
from ml.structure.resolver import _extract_uniprot_summary
from scripts.run_phase5_analysis import _finalize_case_study_scan, _prepare_case_study_inputs


DEMO_DESCRIPTIONS = {
    "P9WGE7": "Iron Superoxide Dismutase SodA (EC 1) — 4-chain biological assembly + FE metal ions",
    "Q7KIF2": "Glutathione S-Transferase (EC 2) — 2-chain dimer + bound GSH cofactors",
    "P00720": "T4 Lysozyme (EC 3) — Classic stability benchmark + M-CSA curated active site",
    "P00918": "Carbonic Anhydrase II (EC 4) — Untouched test cluster + AlphaFold DB + OOD caution",
}


def _copy_permissible_assets(
    acc: str,
    structure_source: str,
    structure_id: str,
    chain_pdb_path: str | None,
    src_cache: Path,
    dst_cache: Path,
) -> None:
    # 1. UniProt entry JSON (CC BY 4.0)
    unp_src = src_cache / "uniprot_entries" / f"{acc}.json"
    if unp_src.exists():
        (dst_cache / "uniprot_entries").mkdir(parents=True, exist_ok=True)
        shutil.copy2(unp_src, dst_cache / "uniprot_entries" / f"{acc}.json")

    # 2. Filtered M-CSA curated residue subset strictly for `acc` (EMBL-EBI M-CSA)
    mcsa_global = src_cache / "mcsa" / "all_curated_residues.json"
    if mcsa_global.exists():
        rows = json.loads(mcsa_global.read_text(encoding="utf-8"))
        matched = [
            it
            for it in rows
            if any(str(rs.get("uniprot_id") or "").upper() == acc for rs in (it.get("residue_sequences") or []))
        ]
        if matched:
            (dst_cache / "mcsa").mkdir(parents=True, exist_ok=True)
            (dst_cache / "mcsa" / f"{acc}.json").write_text(json.dumps(matched, indent=2), encoding="utf-8")

    # 3. Structure files (wwPDB CC0 / AlphaFold DB CC BY 4.0) + RCSB/SIFTS metadata
    (dst_cache / "structures").mkdir(parents=True, exist_ok=True)
    if structure_source == "experimental_pdb" and structure_id:
        for pat in (f"{structure_id}-assembly1.cif", f"{structure_id}.cif", f"{structure_id}_*_monomer.pdb"):
            for p in (src_cache / "structures").glob(pat):
                shutil.copy2(p, dst_cache / "structures" / p.name)
        meta_src = src_cache / "rcsb_meta" / f"{structure_id}.json"
        if meta_src.exists():
            (dst_cache / "rcsb_meta").mkdir(parents=True, exist_ok=True)
            shutil.copy2(meta_src, dst_cache / "rcsb_meta" / meta_src.name)
        sifts_src = src_cache / "sifts" / f"{structure_id.lower()}.json"
        if sifts_src.exists():
            (dst_cache / "sifts").mkdir(parents=True, exist_ok=True)
            shutil.copy2(sifts_src, dst_cache / "sifts" / sifts_src.name)
    elif structure_source == "alphafold_db" and structure_id:
        for p in (src_cache / "structures").glob(f"{structure_id}*"):
            if p.is_file():
                shutil.copy2(p, dst_cache / "structures" / p.name)
    if chain_pdb_path and Path(chain_pdb_path).exists():
        cp = Path(chain_pdb_path)
        shutil.copy2(cp, dst_cache / "structures" / cp.name)


def main() -> None:
    t0 = time.perf_counter()
    cache_dir = PROJECT_ROOT / "artifacts" / "cache"
    demo_dir = PROJECT_ROOT / "artifacts" / "demo_fixtures"
    dst_cache = demo_dir / "cache"
    scans_dir = demo_dir / "scans"
    scans_dir.mkdir(parents=True, exist_ok=True)

    df = pd.read_parquet(PROJECT_ROOT / "artifacts" / "processed" / "e1_predictions.parquet")
    e3_e4 = json.loads((PROJECT_ROOT / "docs" / "experiments" / "E3_E4_results.json").read_text(encoding="utf-8"))

    # Generate Q7KIF2 (EC 2) full saturation scan if not cached yet
    q_scan_path = PROJECT_ROOT / "artifacts" / "processed" / "case_study_Q7KIF2_scan.parquet"
    if not q_scan_path.exists():
        print("Generating precomputed saturation scan for Q7KIF2 (EC 2 Transferase)...", flush=True)
        train_df = df[df["proposed_split"] == "train"].copy()
        cal_df = df[df["proposed_split"] == "calibration"].copy()
        cal_spurs = fit_cluster_conformal(cal_df, "pred_spurs", "SPURS")
        cal_th = fit_cluster_conformal(cal_df, "pred_thermompnn", "ThermoMPNN")

        q_df = df[df["uniprot_kb"] == "Q7KIF2"].drop_duplicates("seq_sha256")
        seq_id_map = compute_nearest_train_seq_identity(
            q_df, train_df, work_dir=PROJECT_ROOT / "artifacts" / "reports" / "demo_q7kif2_mmseqs"
        )
        esm_ood_map = compute_esm2_embedding_ood(
            q_df,
            train_df,
            embedding_cache_dir=cache_dir / "esm2_8m",
            spurs_python=PROJECT_ROOT / "artifacts" / "envs" / "spurs" / "Scripts" / "python.exe",
        )
        prep = _prepare_case_study_inputs("Q7KIF2", df, cache_dir)
        jobs = [
            {
                "job_id": "Q7KIF2",
                "pdb_path": prep["chain_pdb"],
                "chain_id": prep["chain"],
                "mode": "list",
                "mutations": prep["mut_reqs"],
            }
        ]
        sp_job = run_spurs_batch(default_spurs_config(PROJECT_ROOT), jobs)["jobs"][0]
        th_job = run_thermompnn_batch(default_thermompnn_config(PROJECT_ROOT), jobs)["jobs"][0]
        _finalize_case_study_scan(prep, sp_job, th_job, cache_dir, seq_id_map, esm_ood_map, cal_spurs, cal_th)

    manifest_fixtures: list[dict[str, Any]] = []
    for acc in ("P9WGE7", "Q7KIF2", "P00720", "P00918"):
        scan_pq = PROJECT_ROOT / "artifacts" / "processed" / f"case_study_{acc}_scan.parquet"
        scan_df = pareto_frontier_view(pd.read_parquet(scan_pq))
        ref_row = df[df["uniprot_kb"] == acc].iloc[0]

        unp_entry = json.loads((cache_dir / "uniprot_entries" / f"{acc}.json").read_text(encoding="utf-8"))
        unp_info = _extract_uniprot_summary(unp_entry)

        src = str(ref_row["structure_source"])
        sid = str(ref_row["structure_id"])
        chain = str(ref_row["selected_chain"])
        chain_pdb = str(ref_row["chain_pdb_path"]) if pd.notna(ref_row["chain_pdb_path"]) else None
        _copy_permissible_assets(acc, src, sid, chain_pdb, cache_dir, dst_cache)

        # Clean scan rows strictly excluding any experimental benchmark ddG columns
        drop_raw_exp = [c for c in ("ddg_raw", "ddg_enzystab_kcal_mol", "source_db", "source_record_id") if c in scan_df.columns]
        clean_df = scan_df.drop(columns=drop_raw_exp)
        results_rows = clean_df.replace({np.nan: None}).to_dict(orient="records")

        nearest_id = float(results_rows[0]["nearest_train_seq_id"]) if results_rows and results_rows[0].get("nearest_train_seq_id") is not None else 1.0
        esm_dist = float(results_rows[0]["esm2_cosine_dist"]) if results_rows and results_rows[0].get("esm2_cosine_dist") is not None else 0.0

        scan_payload = {
            "job_id": f"demo_{acc.lower()}",
            "preprocessing_version": "phase6_v1.0",
            "from_offline_demo_fixture": True,
            "protein": {
                "input_type": "uniprot",
                "uniprot_accession": acc,
                "protein_name": unp_info["protein_name"] or str(ref_row["protein_name"]),
                "organism": unp_info["organism"] or str(ref_row["organism"]),
                "ec_numbers": unp_info["ec_numbers"] or list(ref_row["ec_top_classes"]),
                "sequence_length": int(ref_row["sequence_length"]),
                "sequence_hash": str(ref_row["seq_sha256"]),
            },
            "structure": {
                "structure_source": src,
                "structure_id": sid,
                "pdb_id": sid if src == "experimental_pdb" else None,
                "selected_chain": chain,
                "assembly_type": str(ref_row["assembly_type"]),
                "resolution_angstrom": float(ref_row["resolution_angstrom"]) if pd.notna(ref_row["resolution_angstrom"]) else None,
                "plddt_mean": float(ref_row["plddt_mean"]) if pd.notna(ref_row["plddt_mean"]) else None,
                "file_sha256": str(ref_row["structure_sha256"]) if pd.notna(ref_row.get("structure_sha256")) else None,
            },
            "mapping": {
                "alignment_identity": float(ref_row["alignment_identity"]),
                "alignment_coverage": float(ref_row["alignment_coverage"]),
                "mapping_status": str(ref_row["mapping_status"]),
            },
            "model_versions": {
                "spurs": "70cbb99af5c:cyclization9/SPURS",
                "thermompnn": "370f76ec2bd:thermoMPNN_default.pt",
            },
            "total_variants": len(results_rows),
            "completed_variants": len(results_rows),
            "failed_variants": 0,
            "failed_variants_detail": [],
            "results": results_rows,
            "disclaimer": STABILITY_NOT_ACTIVITY_DISCLAIMER,
        }
        scan_rel = f"scans/{acc}_scan.json"
        (demo_dir / scan_rel).write_text(
            json.dumps(scan_payload, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)),
            encoding="utf-8",
        )

        manifest_fixtures.append(
            {
                "uniprot_accession": acc,
                "protein_name": scan_payload["protein"]["protein_name"],
                "organism": scan_payload["protein"]["organism"],
                "ec_numbers": scan_payload["protein"]["ec_numbers"],
                "ec_top_class": str(list(ref_row["ec_top_classes"])[0]),
                "sequence_length": scan_payload["protein"]["sequence_length"],
                "sequence_hash": scan_payload["protein"]["sequence_hash"],
                "structure_source": src,
                "structure_id": sid,
                "selected_chain": chain,
                "assembly_type": scan_payload["structure"]["assembly_type"],
                "nearest_train_seq_id": nearest_id,
                "esm2_cosine_dist": esm_dist,
                "total_variants": len(results_rows),
                "pareto_optimal_count": int(clean_df["pareto_optimal"].sum()),
                "description": DEMO_DESCRIPTIONS[acc],
                "scan_results_file": scan_rel,
            }
        )

    manifest = {
        "pack_version": "1.0.0",
        "built_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "license_compliance_note": (
            "Contains only wwPDB (CC0 1.0), AlphaFold DB (CC BY 4.0), UniProtKB (CC BY 4.0), "
            "M-CSA curated residues (EMBL-EBI), and EnzyStab precomputed MIT-model scan outputs. "
            "No raw FireProtDB 2.0 or ThermoMutDB 2.0 measurement tables are included."
        ),
        "fixtures": manifest_fixtures,
    }
    (demo_dir / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    (demo_dir / "NOTICE.md").write_text(
        "# EnzyStab V1 Offline Demo Fixture Pack — Licensing & Attribution\n\n"
        "- **wwPDB / RCSB PDB Structures:** Public domain (CC0 1.0).\n"
        "- **AlphaFold DB (`AF-P00918-F1`):** CC BY 4.0, DeepMind / EMBL-EBI.\n"
        "- **UniProtKB Entries:** CC BY 4.0, The UniProt Consortium.\n"
        "- **M-CSA Curated Catalytic Residues:** EMBL-EBI Mechanism and Catalytic Site Atlas.\n"
        "- **SPURS & ThermoMPNN Outputs:** MIT-licensed computational predictions.\n"
        "- **Restricted Raw Databases Excluded:** Zero FireProtDB 2.0 or ThermoMutDB 2.0 experimental measurement rows are redistributed.\n",
        encoding="utf-8",
    )
    print(f"Built Offline Demo Pack ({len(manifest_fixtures)} fixtures) in {time.perf_counter() - t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
