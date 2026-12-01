"""Auditable Biotite structural descriptors and non-polymer entity classification.

Follows PRD §7.3–7.4, §7.5 (HETATM classification) & FR-08.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

import biotite
import biotite.structure as struc
import numpy as np

from ml.structure.mapping import ResolvedMutation
from ml.structure.resolver import ResolvedStructure, load_structure_atoms

# Tien et al. (2013) theoretical MaxASA (Å²) for 1-letter amino acids
MAX_ASA_TIEN_2013: dict[str, float] = {
    "A": 129.0, "R": 274.0, "N": 195.0, "D": 193.0, "C": 167.0,
    "Q": 225.0, "E": 223.0, "G": 104.0, "H": 224.0, "I": 197.0,
    "L": 201.0, "K": 236.0, "M": 224.0, "F": 240.0, "P": 159.0,
    "S": 155.0, "T": 172.0, "W": 285.0, "Y": 263.0, "V": 174.0,
}

# Kyte-Doolittle hydropathy, Zamyatnin residue volume (Å³), approximate charge at pH 7
KYTE_DOOLITTLE: dict[str, float] = {
    "I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5, "M": 1.9, "A": 1.8,
    "G": -0.4, "T": -0.7, "S": -0.8, "W": -0.9, "Y": -1.3, "P": -1.6,
    "H": -3.2, "E": -3.5, "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5,
}
RESIDUE_VOLUME_A3: dict[str, float] = {
    "G": 60.1, "A": 88.6, "S": 89.0, "C": 108.5, "D": 111.1, "P": 112.7,
    "N": 114.1, "T": 116.1, "E": 138.4, "V": 140.0, "Q": 143.8, "H": 153.2,
    "M": 162.9, "I": 166.7, "L": 166.7, "K": 168.6, "R": 173.4, "F": 189.9,
    "Y": 193.6, "W": 227.8,
}
CHARGE_PH7: dict[str, float] = {
    "K": 1.0, "R": 1.0, "D": -1.0, "E": -1.0, "H": 0.0,
}

WATER_RESNAMES = {"HOH", "DOD", "WAT", "H2O"}
ADDITIVE_OR_BUFFER_RESNAMES = {
    "SO4", "PO4", "GOL", "EDO", "PEG", "PGE", "PG4", "1PE", "P6G", "MPD",
    "ACT", "ACY", "TRS", "MES", "EPE", "DMS", "FMT", "CIT", "TAR", "CL",
    "BR", "IOD", "NA", "K", "CS", "NH4", "NO3", "SCN", "URE", "BME", "DTT",
    "IPA", "EOH", "MOH", "IMD", "ACE", "NH2", "PEO", "TLA", "MLI", "BTB",
}
METAL_ION_RESNAMES = {
    "ZN", "MG", "FE", "FE2", "MN", "CA", "CU", "CU1", "CO", "NI", "MO", "W",
    "CD", "HG", "FES", "SF4", "F3S",
}
COFACTOR_OR_NUCLEOTIDE_RESNAMES = {
    "NAD", "NAI", "NAP", "NDP", "FAD", "FMN", "ATP", "ADP", "AMP", "ANP",
    "GTP", "GDP", "GMP", "HEM", "HEC", "HEA", "PLP", "PMP", "COA", "ACO",
    "SAM", "SAH", "GSH", "TPP", "BTN", "B12", "RET", "THF", "HEC",
}


def classify_non_polymer_resname(res_name: str) -> str:
    """Classify a PDB/mmCIF non-polymer chemical component per PRD §7.5."""
    rn = res_name.strip().upper()
    if rn in WATER_RESNAMES:
        return "water"
    if rn in ADDITIVE_OR_BUFFER_RESNAMES:
        return "crystallization_additive_or_buffer"
    if rn in METAL_ION_RESNAMES:
        return "metal_ion"
    if rn in COFACTOR_OR_NUCLEOTIDE_RESNAMES:
        return "cofactor_or_nucleotide"
    return "unclassified_ligand"


@dataclass
class NonPolymerContact:
    res_name: str
    chain_id: str
    auth_seq_id: int
    category: str
    min_heavy_atom_distance_angstrom: float


@dataclass
class StructuralDescriptors:
    descriptor_version: str
    biotite_version: str
    structure_source: str
    rsasa_chain: float | None
    rsasa_assembly: float | None
    delta_rsasa_interface: float | None
    possible_oligomer_interface_flag: bool | None
    interface_threshold_used: float
    local_contacts_8a_intra: int | None
    local_contacts_8a_inter: int | None
    secondary_structure: str | None
    local_plddt: float | None
    low_plddt_warning: bool | None
    plddt_threshold_used: float
    min_dist_metal_or_cofactor_angstrom: float | None
    min_dist_unclassified_ligand_angstrom: float | None
    nearby_non_polymer_entities: list[dict[str, Any]] = field(default_factory=list)
    ignored_water_additive_count: int = 0
    delta_volume_a3: float | None = None
    delta_hydropathy: float | None = None
    delta_charge_ph7: float | None = None
    notes: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def _residue_heavy_atoms(
    atoms: struc.AtomArray, chain_id: str, auth_seq_id: int, ins_code: str
) -> struc.AtomArray:
    mask = (
        (atoms.chain_id == chain_id)
        & (atoms.res_id == auth_seq_id)
        & (np.char.strip(atoms.ins_code.astype(str)) == ins_code.strip())
        & (atoms.element != "H")
    )
    return atoms[mask]


def _compute_residue_rsasa(
    aa_atoms: struc.AtomArray, chain_id: str, auth_seq_id: int, ins_code: str, wt_aa: str
) -> float | None:
    if len(aa_atoms) == 0:
        return None
    # Strip hydrogens for standard ProtOr SASA
    heavy = aa_atoms[aa_atoms.element != "H"]
    if len(heavy) == 0:
        return None
    atom_sasa = struc.sasa(heavy, vdw_radii="ProtOr")
    res_mask = (
        (heavy.chain_id == chain_id)
        & (heavy.res_id == auth_seq_id)
        & (np.char.strip(heavy.ins_code.astype(str)) == ins_code.strip())
    )
    if not res_mask.any():
        return None
    res_asa = float(np.nansum(atom_sasa[res_mask]))
    max_asa = MAX_ASA_TIEN_2013.get(wt_aa.upper())
    if not max_asa:
        return None
    return round(min(max(res_asa / max_asa, 0.0), 1.5), 4)


def _compute_cb_contacts(
    aa_atoms: struc.AtomArray,
    target_chain: str,
    target_auth_id: int,
    target_ins: str,
    cutoff: float = 8.0,
) -> tuple[int, int]:
    """Count intra-chain and inter-chain Cβ (or Cα for Gly) contacts within `cutoff` Å."""
    cb_mask = (aa_atoms.atom_name == "CB") | (
        (aa_atoms.res_name == "GLY") & (aa_atoms.atom_name == "CA")
    )
    rep_atoms = aa_atoms[cb_mask]
    if len(rep_atoms) == 0:
        return 0, 0
    tgt_mask = (
        (rep_atoms.chain_id == target_chain)
        & (rep_atoms.res_id == target_auth_id)
        & (np.char.strip(rep_atoms.ins_code.astype(str)) == target_ins.strip())
    )
    if not tgt_mask.any():
        return 0, 0
    tgt_idx = int(np.where(tgt_mask)[0][0])
    tgt_coord = rep_atoms.coord[tgt_idx]

    cl = struc.CellList(rep_atoms, cell_size=cutoff)
    nbr_indices = cl.get_atoms(tgt_coord, radius=cutoff)

    intra = 0
    inter = 0
    for idx in nbr_indices:
        if int(idx) == tgt_idx:
            continue
        if str(rep_atoms.chain_id[idx]) == target_chain:
            intra += 1
        else:
            inter += 1
    return intra, inter


def compute_structural_descriptors(
    structure: ResolvedStructure,
    mutation: ResolvedMutation,
    interface_threshold: float = 0.10,
    plddt_warning_threshold: float = 70.0,
    contact_cutoff_angstrom: float = 8.0,
) -> StructuralDescriptors:
    """Compute contextual structural & physicochemical descriptors for a mapped mutation."""
    d_vol = (
        round(RESIDUE_VOLUME_A3[mutation.mut_aa] - RESIDUE_VOLUME_A3[mutation.wt_aa], 2)
        if mutation.wt_aa in RESIDUE_VOLUME_A3 and mutation.mut_aa in RESIDUE_VOLUME_A3
        else None
    )
    d_hyd = (
        round(KYTE_DOOLITTLE[mutation.mut_aa] - KYTE_DOOLITTLE[mutation.wt_aa], 2)
        if mutation.wt_aa in KYTE_DOOLITTLE and mutation.mut_aa in KYTE_DOOLITTLE
        else None
    )
    d_chg = round(
        CHARGE_PH7.get(mutation.mut_aa, 0.0) - CHARGE_PH7.get(mutation.wt_aa, 0.0), 2
    )

    if (
        structure.structure_source == "none"
        or not structure.file_path
        or not mutation.has_coordinates
        or mutation.chain_id is None
        or mutation.auth_seq_id is None
    ):
        return StructuralDescriptors(
            descriptor_version="v1.0",
            biotite_version=biotite.__version__,
            structure_source=structure.structure_source,
            rsasa_chain=None,
            rsasa_assembly=None,
            delta_rsasa_interface=None,
            possible_oligomer_interface_flag=None,
            interface_threshold_used=interface_threshold,
            local_contacts_8a_intra=None,
            local_contacts_8a_inter=None,
            secondary_structure=None,
            local_plddt=mutation.plddt,
            low_plddt_warning=(mutation.plddt < plddt_warning_threshold) if mutation.plddt is not None else None,
            plddt_threshold_used=plddt_warning_threshold,
            min_dist_metal_or_cofactor_angstrom=None,
            min_dist_unclassified_ligand_angstrom=None,
            delta_volume_a3=d_vol,
            delta_hydropathy=d_hyd,
            delta_charge_ph7=d_chg,
            notes=["3D structural descriptors unavailable (missing coordinates or structure)."],
        )

    atoms, _ = load_structure_atoms(Path(structure.file_path), use_author_fields=True)
    aa_all = atoms[struc.filter_amino_acids(atoms)]
    aa_chain = aa_all[aa_all.chain_id == mutation.chain_id]

    rsasa_chain = _compute_residue_rsasa(
        aa_chain, mutation.chain_id, mutation.auth_seq_id, mutation.ins_code, mutation.wt_aa
    )

    # Assembly-level SASA and inter-chain contacts
    asm_atoms = atoms
    if structure.assembly_file_path and Path(structure.assembly_file_path).exists():
        asm_atoms, _ = load_structure_atoms(Path(structure.assembly_file_path), use_author_fields=True)
    aa_asm = asm_atoms[struc.filter_amino_acids(asm_atoms)]
    asm_chains = sorted({str(c) for c in aa_asm.chain_id})

    notes: list[str] = []
    if len(asm_chains) > 1:
        rsasa_assembly = _compute_residue_rsasa(
            aa_asm, mutation.chain_id, mutation.auth_seq_id, mutation.ins_code, mutation.wt_aa
        )
        delta_rsasa = (
            round(rsasa_chain - rsasa_assembly, 4)
            if (rsasa_chain is not None and rsasa_assembly is not None)
            else None
        )
        iface_flag = (delta_rsasa > interface_threshold) if delta_rsasa is not None else None
        intra_c, inter_c = _compute_cb_contacts(
            aa_asm, mutation.chain_id, mutation.auth_seq_id, mutation.ins_code, cutoff=contact_cutoff_angstrom
        )
    else:
        rsasa_assembly = rsasa_chain
        delta_rsasa = 0.0 if rsasa_chain is not None else None
        iface_flag = False if delta_rsasa is not None else None
        intra_c, inter_c = _compute_cb_contacts(
            aa_chain, mutation.chain_id, mutation.auth_seq_id, mutation.ins_code, cutoff=contact_cutoff_angstrom
        )
        if structure.assembly_type == "predicted_monomer":
            notes.append("Monomeric AlphaFold prediction; oligomeric interface descriptors are not evaluated.")
        else:
            notes.append("Single-chain structure/assembly; inter-chain interface contacts = 0.")

    # Secondary structure via Biotite annotate_sse
    sse_val: str | None = None
    try:
        sse_arr = struc.annotate_sse(aa_chain)
        res_starts = struc.get_residue_starts(aa_chain)
        for r_idx, start_atom in enumerate(res_starts):
            if (
                int(aa_chain.res_id[start_atom]) == mutation.auth_seq_id
                and str(aa_chain.ins_code[start_atom]).strip() == mutation.ins_code.strip()
            ):
                sse_code = str(sse_arr[r_idx])
                sse_val = {"a": "helix", "b": "sheet", "c": "coil"}.get(sse_code, sse_code)
                break
    except Exception:
        sse_val = None

    # Non-polymer / HETATM classification & minimum heavy-atom distances
    tgt_heavy = _residue_heavy_atoms(
        asm_atoms, mutation.chain_id, mutation.auth_seq_id, mutation.ins_code
    )
    non_poly = asm_atoms[~struc.filter_amino_acids(asm_atoms) & (asm_atoms.element != "H")]
    nearby_entities: list[dict[str, Any]] = []
    ignored_water_add = 0
    min_metal_cof: float | None = None
    min_unclass: float | None = None

    if len(tgt_heavy) > 0 and len(non_poly) > 0:
        for res_start, res_end in zip(
            struc.get_residue_starts(non_poly),
            list(struc.get_residue_starts(non_poly)[1:]) + [len(non_poly)],
        ):
            rname = str(non_poly.res_name[res_start]).strip().upper()
            cat = classify_non_polymer_resname(rname)
            if cat in {"water", "crystallization_additive_or_buffer"}:
                ignored_water_add += 1
                continue
            lig_coords = non_poly.coord[res_start:res_end]
            dists = np.linalg.norm(
                tgt_heavy.coord[:, None, :] - lig_coords[None, :, :], axis=-1
            )
            min_d = round(float(dists.min()), 2)
            if cat in {"metal_ion", "cofactor_or_nucleotide"}:
                min_metal_cof = min_d if min_metal_cof is None else min(min_metal_cof, min_d)
            elif cat == "unclassified_ligand":
                min_unclass = min_d if min_unclass is None else min(min_unclass, min_d)
            if min_d <= 12.0:
                nearby_entities.append(
                    asdict(
                        NonPolymerContact(
                            res_name=rname,
                            chain_id=str(non_poly.chain_id[res_start]),
                            auth_seq_id=int(non_poly.res_id[res_start]),
                            category=cat,
                            min_heavy_atom_distance_angstrom=min_d,
                        )
                    )
                )
        nearby_entities.sort(key=lambda x: x["min_heavy_atom_distance_angstrom"])

    low_plddt = (
        (mutation.plddt < plddt_warning_threshold)
        if (structure.structure_source == "alphafold_db" and mutation.plddt is not None)
        else None
    )

    return StructuralDescriptors(
        descriptor_version="v1.0",
        biotite_version=biotite.__version__,
        structure_source=structure.structure_source,
        rsasa_chain=rsasa_chain,
        rsasa_assembly=rsasa_assembly,
        delta_rsasa_interface=delta_rsasa,
        possible_oligomer_interface_flag=iface_flag,
        interface_threshold_used=interface_threshold,
        local_contacts_8a_intra=intra_c,
        local_contacts_8a_inter=inter_c,
        secondary_structure=sse_val,
        local_plddt=mutation.plddt if structure.structure_source == "alphafold_db" else None,
        low_plddt_warning=low_plddt,
        plddt_threshold_used=plddt_warning_threshold,
        min_dist_metal_or_cofactor_angstrom=min_metal_cof,
        min_dist_unclassified_ligand_angstrom=min_unclass,
        nearby_non_polymer_entities=nearby_entities,
        ignored_water_additive_count=ignored_water_add,
        delta_volume_a3=d_vol,
        delta_hydropathy=d_hyd,
        delta_charge_ph7=d_chg,
        notes=notes,
    )


def compute_descriptors_batch(
    structure: ResolvedStructure,
    mutations: list[ResolvedMutation],
    interface_threshold: float = 0.10,
    plddt_warning_threshold: float = 70.0,
    contact_cutoff_angstrom: float = 8.0,
) -> list[StructuralDescriptors]:
    """Compute structural descriptors for many mutations on one structure (SASA/SSE once)."""
    if not mutations:
        return []
    if structure.structure_source == "none" or not structure.file_path:
        return [
            compute_structural_descriptors(
                structure, m, interface_threshold, plddt_warning_threshold, contact_cutoff_angstrom
            )
            for m in mutations
        ]

    atoms, _ = load_structure_atoms(Path(structure.file_path), use_author_fields=True)
    aa_all = atoms[struc.filter_amino_acids(atoms)]
    target_chain = structure.selected_chain
    aa_chain = aa_all[aa_all.chain_id == target_chain]
    heavy_chain = aa_chain[aa_chain.element != "H"]

    # Precompute chain SASA once
    chain_sasa_arr = struc.sasa(heavy_chain, vdw_radii="ProtOr") if len(heavy_chain) > 0 else np.array([])
    chain_sasa_by_res: dict[tuple[int, str], float] = {}
    if len(heavy_chain) > 0:
        for i in range(len(heavy_chain)):
            k = (int(heavy_chain.res_id[i]), str(heavy_chain.ins_code[i]).strip())
            val = float(chain_sasa_arr[i])
            if np.isfinite(val):
                chain_sasa_by_res[k] = chain_sasa_by_res.get(k, 0.0) + val

    # Precompute assembly SASA once (if multi-chain)
    asm_atoms = atoms
    if structure.assembly_file_path and Path(structure.assembly_file_path).exists():
        asm_atoms, _ = load_structure_atoms(Path(structure.assembly_file_path), use_author_fields=True)
    aa_asm = asm_atoms[struc.filter_amino_acids(asm_atoms)]
    asm_chains = sorted({str(c) for c in aa_asm.chain_id})
    multi_chain = len(asm_chains) > 1
    asm_sasa_by_res: dict[tuple[str, int, str], float] = {}
    if multi_chain:
        heavy_asm = aa_asm[aa_asm.element != "H"]
        if len(heavy_asm) > 0:
            asm_sasa_arr = struc.sasa(heavy_asm, vdw_radii="ProtOr")
            for i in range(len(heavy_asm)):
                k = (str(heavy_asm.chain_id[i]), int(heavy_asm.res_id[i]), str(heavy_asm.ins_code[i]).strip())
                val = float(asm_sasa_arr[i])
                if np.isfinite(val):
                    asm_sasa_by_res[k] = asm_sasa_by_res.get(k, 0.0) + val

    # Precompute Cβ CellList once
    use_aa = aa_asm if multi_chain else aa_chain
    cb_mask = (use_aa.atom_name == "CB") | ((use_aa.res_name == "GLY") & (use_aa.atom_name == "CA"))
    rep_atoms = use_aa[cb_mask]
    rep_cell_list = struc.CellList(rep_atoms, cell_size=contact_cutoff_angstrom) if len(rep_atoms) > 0 else None
    rep_index: dict[tuple[str, int, str], int] = {}
    for idx in range(len(rep_atoms)):
        k = (str(rep_atoms.chain_id[idx]), int(rep_atoms.res_id[idx]), str(rep_atoms.ins_code[idx]).strip())
        if k not in rep_index:
            rep_index[k] = idx

    # Precompute SSE once
    sse_by_res: dict[tuple[int, str], str] = {}
    try:
        sse_arr = struc.annotate_sse(aa_chain)
        for r_idx, start_atom in enumerate(struc.get_residue_starts(aa_chain)):
            k = (int(aa_chain.res_id[start_atom]), str(aa_chain.ins_code[start_atom]).strip())
            code = str(sse_arr[r_idx])
            sse_by_res[k] = {"a": "helix", "b": "sheet", "c": "coil"}.get(code, code)
    except Exception:
        pass

    results: list[StructuralDescriptors] = []
    for mut in mutations:
        d_vol = (
            round(RESIDUE_VOLUME_A3[mut.mut_aa] - RESIDUE_VOLUME_A3[mut.wt_aa], 2)
            if mut.wt_aa in RESIDUE_VOLUME_A3 and mut.mut_aa in RESIDUE_VOLUME_A3
            else None
        )
        d_hyd = (
            round(KYTE_DOOLITTLE[mut.mut_aa] - KYTE_DOOLITTLE[mut.wt_aa], 2)
            if mut.wt_aa in KYTE_DOOLITTLE and mut.mut_aa in KYTE_DOOLITTLE
            else None
        )
        d_chg = round(CHARGE_PH7.get(mut.mut_aa, 0.0) - CHARGE_PH7.get(mut.wt_aa, 0.0), 2)

        if not mut.has_coordinates or mut.chain_id is None or mut.auth_seq_id is None:
            results.append(
                StructuralDescriptors(
                    descriptor_version="v1.0",
                    biotite_version=biotite.__version__,
                    structure_source=structure.structure_source,
                    rsasa_chain=None,
                    rsasa_assembly=None,
                    delta_rsasa_interface=None,
                    possible_oligomer_interface_flag=None,
                    interface_threshold_used=interface_threshold,
                    local_contacts_8a_intra=None,
                    local_contacts_8a_inter=None,
                    secondary_structure=None,
                    local_plddt=mut.plddt,
                    low_plddt_warning=(mut.plddt < plddt_warning_threshold) if mut.plddt is not None else None,
                    plddt_threshold_used=plddt_warning_threshold,
                    min_dist_metal_or_cofactor_angstrom=None,
                    min_dist_unclassified_ligand_angstrom=None,
                    delta_volume_a3=d_vol,
                    delta_hydropathy=d_hyd,
                    delta_charge_ph7=d_chg,
                    notes=["3D structural descriptors unavailable (missing coordinates)."],
                )
            )
            continue

        ins = mut.ins_code.strip()
        max_asa = MAX_ASA_TIEN_2013.get(mut.wt_aa.upper())
        raw_c = chain_sasa_by_res.get((mut.auth_seq_id, ins))
        rsasa_c = round(min(max(raw_c / max_asa, 0.0), 1.5), 4) if (raw_c is not None and max_asa) else None

        if multi_chain:
            raw_a = asm_sasa_by_res.get((mut.chain_id, mut.auth_seq_id, ins))
            rsasa_a = round(min(max(raw_a / max_asa, 0.0), 1.5), 4) if (raw_a is not None and max_asa) else None
            delta_r = round(rsasa_c - rsasa_a, 4) if (rsasa_c is not None and rsasa_a is not None) else None
            iface_flag = (delta_r > interface_threshold) if delta_r is not None else None
        else:
            rsasa_a = rsasa_c
            delta_r = 0.0 if rsasa_c is not None else None
            iface_flag = False if delta_r is not None else None

        intra_c, inter_c = 0, 0
        rep_key = (mut.chain_id, mut.auth_seq_id, ins)
        if rep_cell_list is not None and rep_key in rep_index:
            t_idx = rep_index[rep_key]
            nbrs = rep_cell_list.get_atoms(rep_atoms.coord[t_idx], radius=contact_cutoff_angstrom)
            for idx in nbrs:
                if int(idx) == t_idx:
                    continue
                if str(rep_atoms.chain_id[idx]) == mut.chain_id:
                    intra_c += 1
                else:
                    inter_c += 1

        results.append(
            StructuralDescriptors(
                descriptor_version="v1.0",
                biotite_version=biotite.__version__,
                structure_source=structure.structure_source,
                rsasa_chain=rsasa_c,
                rsasa_assembly=rsasa_a,
                delta_rsasa_interface=delta_r,
                possible_oligomer_interface_flag=iface_flag,
                interface_threshold_used=interface_threshold,
                local_contacts_8a_intra=intra_c,
                local_contacts_8a_inter=inter_c,
                secondary_structure=sse_by_res.get((mut.auth_seq_id, ins)),
                local_plddt=mut.plddt if structure.structure_source == "alphafold_db" else None,
                low_plddt_warning=(
                    (mut.plddt < plddt_warning_threshold)
                    if (structure.structure_source == "alphafold_db" and mut.plddt is not None)
                    else None
                ),
                plddt_threshold_used=plddt_warning_threshold,
                min_dist_metal_or_cofactor_angstrom=None,
                min_dist_unclassified_ligand_angstrom=None,
                delta_volume_a3=d_vol,
                delta_hydropathy=d_hyd,
                delta_charge_ph7=d_chg,
            )
        )
    return results
