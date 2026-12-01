"""Step 3: Common structure, construct, residue-mapping, and Biotite feature resolution
across all benchmark enzyme proteins (PRD §14.1).

Ensures ThermoMPNN, SPURS, and Physicochemical+Structure baselines receive the
identical coordinate source, chain, and residue mapping for head-to-head comparisons.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from ml.structure.descriptors import compute_descriptors_batch
from ml.structure.mapping import build_sequence_structure_mapping, resolve_mutation
from ml.structure.resolver import (
    InputProtein,
    _extract_uniprot_summary,
    _fetch_uniprot_entry,
    resolve_structure,
    sha256_text,
)


def resolve_all_benchmark_structures(
    clean_parquet: Path,
    cache_dir: Path,
    out_dir: Path,
    splits: tuple[str, ...] = ("train", "calibration", "test"),
) -> dict[str, Any]:
    df = pd.read_parquet(clean_parquet)
    df = df[df["proposed_split"].isin(splits)].copy()

    unique_prots = (
        df.groupby("seq_sha256", sort=True)
        .agg(
            wt_sequence=("wt_sequence", "first"),
            uniprot_kb=("uniprot_kb", "first"),
            pdb_id=("pdb_id", "first"),
            protein_name=("protein_name", "first"),
            split=("proposed_split", "first"),
            n_mutations=("mutation", "count"),
        )
        .reset_index()
    )

    protein_resolutions: dict[str, dict[str, Any]] = {}
    enriched_rows: list[dict[str, Any]] = []

    for row in unique_prots.itertuples():
        s_hash = row.seq_sha256
        wt_seq = str(row.wt_sequence)
        acc = str(row.uniprot_kb) if pd.notna(row.uniprot_kb) and row.uniprot_kb else None
        pdb_hint = str(row.pdb_id) if pd.notna(row.pdb_id) and row.pdb_id else None
        canon_seq = None

        if acc:
            try:
                u_entry = _fetch_uniprot_entry(acc, cache_dir)
                u_sum = _extract_uniprot_summary(u_entry)
                canon_seq = u_sum.get("sequence")
                if not pdb_hint and u_sum.get("pdb_xrefs"):
                    pdb_hint = u_sum["pdb_xrefs"][0]["pdb_id"]
            except Exception:
                pass

        inp_prot = InputProtein(
            input_type="uniprot" if acc else "fasta",
            raw_input=acc or wt_seq,
            normalized_sequence=wt_seq,
            sequence_hash=s_hash,
            uniprot_accession=acc,
            canonical_sequence=canon_seq or wt_seq,
            protein_name=row.protein_name,
            pdb_id_hint=pdb_hint,
        )

        # Resolve experimental PDB first; if mapping fails coverage/identity, try AlphaFold DB fallback
        structure = resolve_structure(inp_prot, cache_dir=cache_dir)
        mapping = build_sequence_structure_mapping(inp_prot, structure, cache_dir=cache_dir)

        if structure.structure_source == "experimental_pdb" and mapping.mapping_status != "OK" and acc:
            # Retry with AlphaFold DB monomer when experimental PDB is a truncated/mismatching construct
            inp_af = InputProtein(
                input_type="uniprot",
                raw_input=acc,
                normalized_sequence=wt_seq,
                sequence_hash=s_hash,
                uniprot_accession=acc,
                canonical_sequence=canon_seq or wt_seq,
                protein_name=row.protein_name,
                pdb_id_hint=None,
            )
            af_struct = resolve_structure(inp_af, cache_dir=cache_dir)
            if af_struct.structure_source == "alphafold_db":
                af_map = build_sequence_structure_mapping(inp_af, af_struct, cache_dir=cache_dir)
                if af_map.mapping_status == "OK":
                    af_struct.warnings.append(
                        f"Fell back from PDB {structure.pdb_id} due to {mapping.mapping_status} "
                        f"(id={mapping.alignment_identity:.2f}, cov={mapping.alignment_coverage:.2f})."
                    )
                    structure = af_struct
                    mapping = af_map

        protein_resolutions[s_hash] = {
            "seq_sha256": s_hash,
            "uniprot_kb": acc,
            "split": row.split,
            "n_mutations": int(row.n_mutations),
            "structure": structure.to_dict(),
            "mapping": mapping.to_summary_dict(),
        }

        sub_muts = df[df["seq_sha256"] == s_hash]
        sub_records = sub_muts.to_dict(orient="records")
        resolved_mut_objs = []
        valid_indices = []
        for idx_m, m_row in enumerate(sub_records):
            try:
                rm = resolve_mutation(
                    mapping=mapping,
                    mutation=m_row["mutation"],
                    numbering_reference="input_sequence",
                )
                resolved_mut_objs.append(rm)
                valid_indices.append(idx_m)
            except Exception as exc:
                m_row.update(
                    {
                        "structure_source": structure.structure_source,
                        "structure_id": structure.structure_id,
                        "selected_chain": structure.selected_chain,
                        "assembly_type": structure.assembly_type,
                        "resolution_angstrom": structure.resolution_angstrom,
                        "plddt_mean": structure.plddt_mean,
                        "chain_pdb_path": structure.chain_pdb_path,
                        "structure_sha256": structure.file_sha256,
                        "mapping_status": f"ERROR:{exc}",
                        "alignment_identity": mapping.alignment_identity,
                        "alignment_coverage": mapping.alignment_coverage,
                        "auth_seq_id": None,
                        "ins_code": "",
                        "coord_0idx": None,
                        "has_coordinates": False,
                        "rsasa_chain": None,
                        "rsasa_assembly": None,
                        "delta_rsasa_interface": None,
                        "possible_oligomer_interface_flag": None,
                        "local_contacts_8a_intra": None,
                        "local_contacts_8a_inter": None,
                        "secondary_structure": None,
                        "local_plddt": None,
                    }
                )
                enriched_rows.append(m_row)

        batch_descs = compute_descriptors_batch(structure=structure, mutations=resolved_mut_objs)
        for idx_m, res_mut, desc in zip(valid_indices, resolved_mut_objs, batch_descs):
            m_row = sub_records[idx_m]
            m_row.update(
                {
                    "structure_source": structure.structure_source,
                    "structure_id": structure.structure_id,
                    "selected_chain": structure.selected_chain,
                    "assembly_type": structure.assembly_type,
                    "resolution_angstrom": structure.resolution_angstrom,
                    "plddt_mean": structure.plddt_mean,
                    "chain_pdb_path": structure.chain_pdb_path,
                    "structure_sha256": structure.file_sha256,
                    "mapping_status": mapping.mapping_status,
                    "alignment_identity": mapping.alignment_identity,
                    "alignment_coverage": mapping.alignment_coverage,
                    "auth_seq_id": res_mut.auth_seq_id,
                    "ins_code": res_mut.ins_code,
                    "coord_0idx": res_mut.coord_0idx,
                    "has_coordinates": res_mut.has_coordinates,
                    "rsasa_chain": desc.rsasa_chain,
                    "rsasa_assembly": desc.rsasa_assembly,
                    "delta_rsasa_interface": desc.delta_rsasa_interface,
                    "possible_oligomer_interface_flag": desc.possible_oligomer_interface_flag,
                    "local_contacts_8a_intra": desc.local_contacts_8a_intra,
                    "local_contacts_8a_inter": desc.local_contacts_8a_inter,
                    "secondary_structure": desc.secondary_structure,
                    "local_plddt": desc.local_plddt,
                }
            )
            enriched_rows.append(m_row)

        if (len(protein_resolutions) % 10) == 0 or len(protein_resolutions) == len(unique_prots):
            print(f"[StructResolve] {len(protein_resolutions)}/{len(unique_prots)} proteins resolved.", flush=True)

    out_df = pd.DataFrame(enriched_rows)
    out_df.to_parquet(out_dir / "benchmark_dataset_with_features.parquet", index=False)
    (out_dir / "benchmark_resolved_structures.json").write_text(
        json.dumps(protein_resolutions, indent=2), encoding="utf-8"
    )

    summary = {
        "total_unique_proteins": len(unique_prots),
        "total_mutations": len(out_df),
        "structure_source_counts_mutations": out_df["structure_source"].value_counts().to_dict(),
        "mapping_status_counts_mutations": out_df["mapping_status"].value_counts().to_dict(),
        "has_coordinates_mutations": int(out_df["has_coordinates"].sum()),
        "eligible_structure_model_mutations": int(
            ((out_df["mapping_status"] == "OK") & out_df["has_coordinates"]).sum()
        ),
        "by_split_eligible": {
            sp: int(((g["mapping_status"] == "OK") & g["has_coordinates"]).sum())
            for sp, g in out_df.groupby("proposed_split")
        },
    }
    (out_dir / "benchmark_structure_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )
    return summary


if __name__ == "__main__":
    print(
        json.dumps(
            resolve_all_benchmark_structures(
                PROJECT_ROOT / "artifacts" / "processed" / "enzyme_clean_ddg.parquet",
                PROJECT_ROOT / "artifacts" / "cache",
                PROJECT_ROOT / "artifacts" / "processed",
            ),
            indent=2,
        )
    )
