"""Phase 5 Experiment E3 — Batch catalytic, ligand & oligomer-context risk audit.

Follows PRD §5.4, §7.4–7.5, §14.3 (E3) & FR-08/FR-09:
  - Separates M-CSA manually curated catalytic sites, UniProt curated/experimental
    features, UniProt homology/rule-inferred features, classified biological
    metal/cofactor HETATMs (ignoring water/buffer/additives), and oligomer
    interface context (delta_rsasa_interface > 0.1 or inter-chain contacts).
  - Computes consistent minimum heavy-atom Euclidean distances (Å) and heuristic
    triage bands (Direct overlap, < 5 Å, 5–8 Å, > 8 Å, No mapped annotation).
  - Explicitly preserves the disclaimer: Stability is not activity; absence of
    annotation does NOT imply absence of functional relevance.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import biotite.structure as struc
import numpy as np
import pandas as pd

from ml.structure.annotations import (
    STABILITY_NOT_ACTIVITY_DISCLAIMER,
    _extract_uniprot_functional_features,
    _fetch_mcsa_residues,
    assign_distance_band,
)
from ml.structure.descriptors import classify_non_polymer_resname
from ml.structure.mapping import build_sequence_structure_mapping
from ml.structure.resolver import InputProtein, ResolvedStructure, load_structure_atoms


def build_cached_resolved_structure(
    structure_source: str,
    structure_id: str,
    selected_chain: str,
    assembly_type: str,
    chain_pdb_path: str | None,
    cache_dir: Path,
    resolution_angstrom: float | None = None,
    plddt_mean: float | None = None,
) -> ResolvedStructure:
    """Reconstruct a `ResolvedStructure` strictly from local cached files."""
    struct_dir = cache_dir / "structures"
    asm_path: Path | None = None
    main_path: Path | None = None

    if structure_source == "experimental_pdb" and structure_id:
        cand_asm = struct_dir / f"{structure_id}-assembly1.cif"
        cand_raw = struct_dir / f"{structure_id}.cif"
        if cand_asm.exists():
            asm_path = cand_asm
        if cand_raw.exists():
            main_path = cand_raw
        elif cand_asm.exists():
            main_path = cand_asm
    elif structure_source == "alphafold_db" and structure_id:
        matches = sorted(struct_dir.glob(f"{structure_id}*.cif"))
        if matches:
            main_path = matches[0]

    if main_path is None and chain_pdb_path and Path(chain_pdb_path).exists():
        main_path = Path(chain_pdb_path)

    return ResolvedStructure(
        structure_source=structure_source,
        structure_id=structure_id,
        pdb_id=structure_id if structure_source == "experimental_pdb" else None,
        selected_chain=selected_chain,
        available_chains=[selected_chain] if selected_chain else [],
        assembly_id="1" if asm_path is not None else None,
        assembly_type=assembly_type,
        oligomeric_state=None,
        method=None,
        resolution_angstrom=resolution_angstrom,
        plddt_mean=plddt_mean,
        retrieval_date="cached",
        source_url=None,
        file_path=str(asm_path or main_path) if (asm_path or main_path) else None,
        assembly_file_path=str(asm_path) if asm_path else None,
        chain_pdb_path=chain_pdb_path if chain_pdb_path else None,
        file_sha256=None,
    )


def _residue_heavy_coords_by_key(atoms: struc.AtomArray) -> dict[tuple[str, int, str], np.ndarray]:
    heavy = atoms[(atoms.element != "H") & (~struc.filter_solvent(atoms))]
    if len(heavy) == 0:
        return {}
    chains = heavy.chain_id.astype(str)
    res_ids = heavy.res_id.astype(int)
    ins_codes = np.char.strip(heavy.ins_code.astype(str))
    out: dict[tuple[str, int, str], list[int]] = {}
    for idx in range(len(heavy)):
        key = (str(chains[idx]), int(res_ids[idx]), str(ins_codes[idx]))
        out.setdefault(key, []).append(idx)
    return {k: heavy.coord[idxs] for k, idxs in out.items()}


def _nonpolymer_groups(
    atoms: struc.AtomArray,
) -> tuple[dict[str, np.ndarray], dict[str, int]]:
    """Extract biological ligand/metal coordinates strictly filtering water & additives."""
    het_mask = (atoms.hetero == True) & (atoms.element != "H")  # noqa: E712
    het = atoms[het_mask]
    bio_coords: list[np.ndarray] = []
    unclass_coords: list[np.ndarray] = []
    counts = {
        "water": 0,
        "crystallization_additive_or_buffer": 0,
        "metal_ion": 0,
        "cofactor_or_nucleotide": 0,
        "unclassified_ligand": 0,
    }
    if len(het) > 0:
        seen_res: dict[tuple[str, str, int], list[int]] = {}
        for i in range(len(het)):
            key = (str(het.res_name[i]), str(het.chain_id[i]), int(het.res_id[i]))
            seen_res.setdefault(key, []).append(i)
        for (res_name, _, _), idxs in seen_res.items():
            cat = classify_non_polymer_resname(res_name)
            counts[cat] = counts.get(cat, 0) + 1
            coords = het.coord[idxs]
            if cat in {"metal_ion", "cofactor_or_nucleotide"}:
                bio_coords.append(coords)
            elif cat == "unclassified_ligand":
                unclass_coords.append(coords)

    grouped: dict[str, np.ndarray] = {}
    grouped["bio"] = np.vstack(bio_coords) if bio_coords else np.zeros((0, 3), dtype=float)
    grouped["unclass"] = np.vstack(unclass_coords) if unclass_coords else np.zeros((0, 3), dtype=float)
    return grouped, counts


def _min_euclid(c1: np.ndarray | None, c2: np.ndarray | None) -> float | None:
    if c1 is None or c2 is None or len(c1) == 0 or len(c2) == 0:
        return None
    dists = np.linalg.norm(c1[:, None, :] - c2[None, :, :], axis=-1)
    return round(float(dists.min()), 2)


def enrich_dataframe_with_catalytic_context(
    df: pd.DataFrame,
    cache_dir: Path,
    protein_meta_lookup: dict[str, dict[str, Any]] | None = None,
) -> pd.DataFrame:
    """Attach M-CSA, UniProt evidence-tiered, ligand/metal, and oligomer context offline."""
    out = df.copy()
    n = len(out)

    col_defaults: dict[str, list[Any]] = {
        "mcsa_curated_count": [0] * n,
        "uniprot_curated_count": [0] * n,
        "uniprot_homology_count": [0] * n,
        "direct_functional_overlap": [False] * n,
        "min_dist_curated_mcsa_angstrom": [np.nan] * n,
        "min_dist_uniprot_curated_angstrom": [np.nan] * n,
        "min_dist_uniprot_homology_angstrom": [np.nan] * n,
        "min_dist_metal_or_cofactor_angstrom": [np.nan] * n,
        "min_dist_unclassified_ligand_angstrom": [np.nan] * n,
        "ignored_water_additive_count": [0] * n,
        "bio_ligand_entity_count": [0] * n,
        "unclassified_ligand_entity_count": [0] * n,
        "heuristic_distance_band": ["No mapped annotation"] * n,
        "has_any_functional_annotation": [False] * n,
    }

    # Cache canonical -> structure mapping per unique protein/structure group
    group_cols = ["seq_sha256", "uniprot_kb", "structure_source", "structure_id", "selected_chain"]
    for _, grp in out.groupby(group_cols, dropna=False, sort=False):
        first = grp.iloc[0]
        seq_hash = str(first.get("seq_sha256") or "")
        acc = str(first.get("uniprot_kb") or "").strip().upper()
        src = str(first.get("structure_source") or "none")
        sid = str(first.get("structure_id") or "")
        chain = str(first.get("selected_chain") or "A")
        chain_pdb = str(first.get("chain_pdb_path") or "")
        wt_seq = str(first.get("wt_sequence") or "")

        # Fetch M-CSA & UniProt offline caches
        mcsa_raw = _fetch_mcsa_residues(acc, cache_dir, offline_only=True) if acc else []
        mcsa_positions: set[int] = set()
        for item in mcsa_raw:
            matched = item.get("_matched_residue_sequences") or []
            for rs in matched:
                if rs.get("resid") is not None:
                    mcsa_positions.add(int(rs["resid"]))

        unp_raw = _extract_uniprot_functional_features(acc, cache_dir) if acc else []
        unp_curated_pos: set[int] = {
            int(u["pos"]) for u in unp_raw if u.get("evidence_tier") != "homology_or_rule_inferred"
        }
        unp_hom_pos: set[int] = {
            int(u["pos"]) for u in unp_raw if u.get("evidence_tier") == "homology_or_rule_inferred"
        }

        all_canon_ann = mcsa_positions | unp_curated_pos | unp_hom_pos
        has_ann = len(all_canon_ann) > 0

        r_struct = build_cached_resolved_structure(
            structure_source=src,
            structure_id=sid,
            selected_chain=chain,
            assembly_type=str(first.get("assembly_type") or "unknown"),
            chain_pdb_path=chain_pdb,
            cache_dir=cache_dir,
        )
        struct_path = Path(r_struct.file_path) if r_struct.file_path else None
        coords_by_key: dict[tuple[str, int, str], np.ndarray] = {}
        nonpoly_coords: dict[str, np.ndarray] = {"bio": np.zeros((0, 3)), "unclass": np.zeros((0, 3))}
        nonpoly_counts: dict[str, int] = {}
        canon_to_key: dict[int, tuple[str, int, str]] = {}

        if struct_path is not None and struct_path.exists():
            atoms, _ = load_structure_atoms(struct_path, use_author_fields=True)
            coords_by_key = _residue_heavy_coords_by_key(atoms)
            nonpoly_coords, nonpoly_counts = _nonpolymer_groups(atoms)

            # Build mapping offline so we know canonical_pos -> (chain, auth_seq_id, ins_code)
            can_seq = wt_seq
            if acc and (cache_dir / "uniprot_entries" / f"{acc}.json").exists():
                unp_json = json.loads((cache_dir / "uniprot_entries" / f"{acc}.json").read_text(encoding="utf-8"))
                can_seq = ((unp_json.get("sequence") or {}).get("value")) or wt_seq

            prot = InputProtein(
                input_type="fasta",
                raw_input=wt_seq,
                normalized_sequence=wt_seq,
                sequence_hash=seq_hash,
                uniprot_accession=acc or None,
                canonical_sequence=can_seq,
            )
            mapping = build_sequence_structure_mapping(
                prot, r_struct, cache_dir, min_identity=0.50, min_coverage=0.50
            )
            for mrow in mapping.residues:
                if (
                    mrow.canonical_pos is not None
                    and mrow.has_coordinates
                    and mrow.chain_id is not None
                    and mrow.auth_seq_id is not None
                ):
                    canon_to_key[int(mrow.canonical_pos)] = (
                        mrow.chain_id,
                        int(mrow.auth_seq_id),
                        mrow.ins_code.strip(),
                    )
            input_to_canon = {
                int(mrow.input_pos): int(mrow.canonical_pos)
                for mrow in mapping.residues
                if mrow.input_pos is not None and mrow.canonical_pos is not None
            }
        else:
            input_to_canon = {}

        def _gather_coords(pos_set: set[int]) -> np.ndarray | None:
            pts = [coords_by_key[canon_to_key[p]] for p in pos_set if p in canon_to_key and canon_to_key[p] in coords_by_key]
            return np.vstack(pts) if pts else None

        mcsa_xyz = _gather_coords(mcsa_positions)
        unp_cur_xyz = _gather_coords(unp_curated_pos)
        unp_hom_xyz = _gather_coords(unp_hom_pos)
        ignored_cnt = nonpoly_counts.get("water", 0) + nonpoly_counts.get("crystallization_additive_or_buffer", 0)
        bio_cnt = nonpoly_counts.get("metal_ion", 0) + nonpoly_counts.get("cofactor_or_nucleotide", 0)
        uncl_cnt = nonpoly_counts.get("unclassified_ligand", 0)

        for idx in grp.index:
            pos_1 = int(out.at[idx, "position_1idx"])
            canon_pos = input_to_canon.get(pos_1, pos_1)
            auth_val = out.at[idx, "auth_seq_id"]
            ins_val = str(out.at[idx, "ins_code"] or "").strip()
            has_c = bool(out.at[idx, "has_coordinates"]) and pd.notna(auth_val)
            mut_xyz = coords_by_key.get((chain, int(auth_val), ins_val)) if has_c else None

            d_mcsa = _min_euclid(mut_xyz, mcsa_xyz)
            d_unp_cur = _min_euclid(mut_xyz, unp_cur_xyz)
            d_unp_hom = _min_euclid(mut_xyz, unp_hom_xyz)
            d_bio = _min_euclid(mut_xyz, nonpoly_coords["bio"])
            d_uncl = _min_euclid(mut_xyz, nonpoly_coords["unclass"])

            direct = canon_pos in all_canon_ann
            seq_dists = [d for d in (d_mcsa, d_unp_cur, d_unp_hom) if d is not None]
            min_seq_d = min(seq_dists) if seq_dists else None
            band = assign_distance_band(min_seq_d, direct)

            pos_i = out.index.get_loc(idx)
            col_defaults["mcsa_curated_count"][pos_i] = len(mcsa_positions)
            col_defaults["uniprot_curated_count"][pos_i] = len(unp_curated_pos)
            col_defaults["uniprot_homology_count"][pos_i] = len(unp_hom_pos)
            col_defaults["direct_functional_overlap"][pos_i] = direct
            col_defaults["min_dist_curated_mcsa_angstrom"][pos_i] = d_mcsa if d_mcsa is not None else np.nan
            col_defaults["min_dist_uniprot_curated_angstrom"][pos_i] = d_unp_cur if d_unp_cur is not None else np.nan
            col_defaults["min_dist_uniprot_homology_angstrom"][pos_i] = d_unp_hom if d_unp_hom is not None else np.nan
            col_defaults["min_dist_metal_or_cofactor_angstrom"][pos_i] = d_bio if d_bio is not None else np.nan
            col_defaults["min_dist_unclassified_ligand_angstrom"][pos_i] = d_uncl if d_uncl is not None else np.nan
            col_defaults["ignored_water_additive_count"][pos_i] = ignored_cnt
            col_defaults["bio_ligand_entity_count"][pos_i] = bio_cnt
            col_defaults["unclassified_ligand_entity_count"][pos_i] = uncl_cnt
            col_defaults["heuristic_distance_band"][pos_i] = band
            col_defaults["has_any_functional_annotation"][pos_i] = has_ann

    for k, vals in col_defaults.items():
        out[k] = vals
    return out


def summarize_e3_audit(annotated_df: pd.DataFrame) -> dict[str, Any]:
    """Summarize annotation coverage, HETATM filtering, interface flags, and proximity bands."""
    prot_df = annotated_df.drop_duplicates("seq_sha256")
    n_prot = int(len(prot_df))
    n_mut = int(len(annotated_df))

    cov = {
        "proteins_total": n_prot,
        "mutations_total": n_mut,
        "proteins_with_mcsa_curated": int((prot_df["mcsa_curated_count"] > 0).sum()),
        "proteins_with_uniprot_curated": int((prot_df["uniprot_curated_count"] > 0).sum()),
        "proteins_with_uniprot_homology_or_rule": int((prot_df["uniprot_homology_count"] > 0).sum()),
        "proteins_with_any_catalytic_or_uniprot": int(prot_df["has_any_functional_annotation"].sum()),
        "proteins_with_metal_or_cofactor_hetatm": int((prot_df["bio_ligand_entity_count"] > 0).sum()),
        "proteins_with_unclassified_ligand_hetatm": int((prot_df["unclassified_ligand_entity_count"] > 0).sum()),
        "total_water_or_additive_entities_ignored": int(prot_df["ignored_water_additive_count"].sum()),
        "mutations_with_oligomer_interface_flag": int((annotated_df["possible_oligomer_interface_flag"] == True).sum()),  # noqa: E712
        "mutations_with_inter_chain_contacts_8a": int((annotated_df["local_contacts_8a_inter"].fillna(0) > 0).sum()),
        "mutations_near_metal_or_cofactor_lt5a": int((annotated_df["min_dist_metal_or_cofactor_angstrom"] < 5.0).sum()),
        "mutations_near_metal_or_cofactor_5_to_8a": int(
            ((annotated_df["min_dist_metal_or_cofactor_angstrom"] >= 5.0)
             & (annotated_df["min_dist_metal_or_cofactor_angstrom"] <= 8.0)).sum()
        ),
        "distance_band_distribution": {
            str(k): int(v) for k, v in annotated_df["heuristic_distance_band"].value_counts().items()
        },
        "disclaimer": STABILITY_NOT_ACTIVITY_DISCLAIMER,
    }
    return cov


def top_k_risk_audit(
    scan_df: pd.DataFrame,
    sort_col: str,
    ks: tuple[int, ...] = (5, 10, 20),
) -> dict[str, Any]:
    """Compute top-K catalytic/ligand/interface proximity overlap rates on a scan DataFrame."""
    ordered = scan_df.dropna(subset=[sort_col]).sort_values(sort_col, ascending=True).reset_index(drop=True)
    out: dict[str, Any] = {
        "total_candidates": int(len(ordered)),
        "sort_col": sort_col,
        "disclaimer": STABILITY_NOT_ACTIVITY_DISCLAIMER,
        "top_k": {},
    }
    for k in ks:
        top = ordered.head(k)
        n_k = max(1, len(top))
        catalytic_direct_or_lt5 = top["heuristic_distance_band"].isin(["Direct overlap", "< 5 Å"])
        catalytic_within_8 = top["heuristic_distance_band"].isin(["Direct overlap", "< 5 Å", "5–8 Å"])
        lig_lt5 = top["min_dist_metal_or_cofactor_angstrom"].fillna(999.0) < 5.0
        lig_lt8 = top["min_dist_metal_or_cofactor_angstrom"].fillna(999.0) <= 8.0
        iface = (top["possible_oligomer_interface_flag"] == True)  # noqa: E712
        any_hazard_5a = catalytic_direct_or_lt5 | lig_lt5 | iface
        any_hazard_8a = catalytic_within_8 | lig_lt8 | iface
        out["top_k"][str(k)] = {
            "k_evaluated": int(len(top)),
            "catalytic_direct_or_lt5a_count": int(catalytic_direct_or_lt5.sum()),
            "catalytic_direct_or_lt5a_rate": round(float(catalytic_direct_or_lt5.sum()) / n_k, 4),
            "catalytic_within_8a_count": int(catalytic_within_8.sum()),
            "catalytic_within_8a_rate": round(float(catalytic_within_8.sum()) / n_k, 4),
            "metal_cofactor_lt5a_count": int(lig_lt5.sum()),
            "oligomer_interface_count": int(iface.sum()),
            "any_risk_flag_lt5a_or_interface_rate": round(float(any_hazard_5a.sum()) / n_k, 4),
            "any_risk_flag_within_8a_or_interface_rate": round(float(any_hazard_8a.sum()) / n_k, 4),
        }
    return out
