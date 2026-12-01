"""Sequence-to-structure residue mapping and explicit numbering selector.

Follows PRD §5.1, §7.2 & FR-03:
  - Tracks input_pos, canonical_pos, chain_id, auth_seq_id, label_seq_id, ins_code
  - Uses Biotite alignment (and SIFTS UniProt mapping metadata when available)
  - Supports numbering_reference in {"input_sequence", "canonical_uniprot", "pdb_author"}
  - Blocks mismatched wild-type residues, missing coordinates, or ambiguous mappings
"""

from __future__ import annotations

import re
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

import biotite.sequence as seq
import biotite.sequence.align as align
import biotite.structure as struc
import biotite.structure.io.pdb as pdb_io
import biotite.structure.io.pdbx as pdbx
import httpx

from ml.structure.resolver import InputProtein, ResolvedStructure

AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M", "SEC": "C",
}

MUT_SIMPLE_RE = re.compile(r"^([ACDEFGHIKLMNPQRSTVWY])(\d+)([ACDEFGHIKLMNPQRSTVWY])$")
MUT_PDB_RE = re.compile(r"^([ACDEFGHIKLMNPQRSTVWY])(-?\d+)([A-Za-z]?)([ACDEFGHIKLMNPQRSTVWY])$")


@dataclass
class StructureResidue:
    chain_id: str
    auth_seq_id: int
    ins_code: str
    label_seq_id: int | None
    res_name_3: str
    aa_1: str
    coord_0idx: int
    plddt: float | None = None


@dataclass
class ResidueMappingRow:
    input_pos: int | None
    input_aa: str | None
    canonical_pos: int | None
    canonical_aa: str | None
    chain_id: str | None
    auth_seq_id: int | None
    label_seq_id: int | None
    ins_code: str
    struct_aa: str | None
    coord_0idx: int | None
    has_coordinates: bool
    plddt: float | None = None


@dataclass
class SequenceStructureMapping:
    protein_seq_hash: str
    structure_id: str | None
    chain_id: str | None
    alignment_identity: float
    alignment_coverage: float
    mapping_status: str  # "OK", "AMBIGUOUS_OR_LOW_COVERAGE", "NO_STRUCTURE"
    sifts_uniprot_range: str | None
    missing_coordinate_positions: list[int]
    residues: list[ResidueMappingRow]
    warnings: list[str] = field(default_factory=list)

    def to_summary_dict(self) -> dict[str, Any]:
        return {
            "protein_seq_hash": self.protein_seq_hash,
            "structure_id": self.structure_id,
            "chain_id": self.chain_id,
            "alignment_identity": round(self.alignment_identity, 4),
            "alignment_coverage": round(self.alignment_coverage, 4),
            "mapping_status": self.mapping_status,
            "sifts_uniprot_range": self.sifts_uniprot_range,
            "mapped_coordinate_residues": sum(1 for r in self.residues if r.has_coordinates),
            "total_input_residues": sum(1 for r in self.residues if r.input_pos is not None),
            "missing_coordinate_positions": self.missing_coordinate_positions,
            "warnings": self.warnings,
        }


@dataclass
class ResolvedMutation:
    submitted_notation: str
    numbering_reference: str
    wt_aa: str
    mut_aa: str
    input_pos: int | None
    canonical_pos: int | None
    chain_id: str | None
    auth_seq_id: int | None
    label_seq_id: int | None
    ins_code: str
    coord_0idx: int | None
    has_coordinates: bool
    plddt: float | None
    mapping_status: str

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def extract_chain_structure_residues(structure_path: Path, chain_id: str) -> list[StructureResidue]:
    """Extract ordered amino-acid residues with coordinates, auth_seq_id, label_seq_id, and ins_code."""
    suffix = structure_path.suffix.lower()
    is_cif = suffix in {".cif", ".mmcif"}

    if is_cif:
        cif_file = pdbx.CIFFile.read(structure_path)
        atoms_auth = pdbx.get_structure(
            cif_file, model=1, extra_fields=["b_factor"], use_author_fields=True
        )
        atoms_label = pdbx.get_structure(
            cif_file, model=1, extra_fields=["b_factor"], use_author_fields=False
        )
        mask = (atoms_auth.chain_id == chain_id) & struc.filter_amino_acids(atoms_auth)
        aa_auth = atoms_auth[mask]
        aa_label = atoms_label[mask]
    else:
        pdb_file = pdb_io.PDBFile.read(structure_path)
        atoms_auth = pdb_io.get_structure(pdb_file, model=1, extra_fields=["b_factor"])
        mask = (atoms_auth.chain_id == chain_id) & struc.filter_amino_acids(atoms_auth)
        aa_auth = atoms_auth[mask]
        aa_label = None

    if len(aa_auth) == 0:
        return []

    residues: list[StructureResidue] = []
    # Group preserving residue boundaries using (res_id, ins_code, res_name)
    seen_keys: dict[tuple[int, str, str], int] = {}
    b_sums: list[float] = []
    b_counts: list[int] = []

    for i in range(len(aa_auth)):
        auth_id = int(aa_auth.res_id[i])
        ins = str(aa_auth.ins_code[i]).strip()
        rname = str(aa_auth.res_name[i]).strip().upper()
        key = (auth_id, ins, rname)
        if key not in seen_keys:
            lbl_id = int(aa_label.res_id[i]) if aa_label is not None else None
            idx = len(residues)
            seen_keys[key] = idx
            residues.append(
                StructureResidue(
                    chain_id=chain_id,
                    auth_seq_id=auth_id,
                    ins_code=ins,
                    label_seq_id=lbl_id,
                    res_name_3=rname,
                    aa_1=AA3_TO_1.get(rname, "X"),
                    coord_0idx=idx,
                    plddt=None,
                )
            )
            b_sums.append(0.0)
            b_counts.append(0)
        idx = seen_keys[key]
        bf = float(aa_auth.b_factor[i])
        b_sums[idx] += bf
        b_counts[idx] += 1

    for idx, res in enumerate(residues):
        if b_counts[idx] > 0:
            res.plddt = round(b_sums[idx] / b_counts[idx], 2)

    return residues


def _fetch_sifts_range(
    pdb_id: str,
    uniprot_acc: str | None,
    chain_id: str,
    cache_dir: Path,
    offline_only: bool = False,
) -> str | None:
    if not pdb_id or not uniprot_acc:
        return None
    pid = pdb_id.lower()
    cache_file = cache_dir / "sifts" / f"{pid}.json"
    try:
        if cache_file.exists():
            import json
            data = json.loads(cache_file.read_text(encoding="utf-8"))
        elif offline_only:
            return None
        else:
            url = f"https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/{pid}"
            with httpx.Client(timeout=15.0, headers={"User-Agent": "EnzyStab-Phase2"}) as client:
                resp = client.get(url)
                if resp.status_code != 200:
                    return None
                data = resp.json()
            cache_file.parent.mkdir(parents=True, exist_ok=True)
            cache_file.write_text(resp.text, encoding="utf-8")
        u_map = ((data.get(pid) or {}).get("UniProt") or {}).get(uniprot_acc.upper())
        if not u_map:
            return None
        for seg in u_map.get("mappings") or []:
            if str(seg.get("chain_id")) == chain_id:
                return f"unp:{seg.get('unp_start')}-{seg.get('unp_end')} -> auth:{seg.get('start', {}).get('author_residue_number')}-{seg.get('end', {}).get('author_residue_number')}"
    except Exception:
        return None
    return None


def _align_sequences(seq_a: str, seq_b: str) -> list[tuple[int | None, int | None]]:
    """Global alignment using Biotite BLOSUM62; returns 0-based index pairs."""
    s1 = seq.ProteinSequence(seq_a.replace("X", "A"))
    s2 = seq.ProteinSequence(seq_b.replace("X", "A"))
    matrix = align.SubstitutionMatrix.std_protein_matrix()
    alignments = align.align_optimal(s1, s2, matrix, gap_penalty=(-10, -1), terminal_penalty=False)
    aln = alignments[0]
    trace = aln.trace
    pairs: list[tuple[int | None, int | None]] = []
    for a_idx, b_idx in trace:
        pairs.append((None if a_idx == -1 else int(a_idx), None if b_idx == -1 else int(b_idx)))
    return pairs


def build_sequence_structure_mapping(
    protein: InputProtein,
    structure: ResolvedStructure,
    cache_dir: Path,
    min_identity: float = 0.80,
    min_coverage: float = 0.50,
    offline_only: bool = False,
) -> SequenceStructureMapping:
    """Align input & canonical sequences to resolved structure chain residues."""
    input_seq = protein.normalized_sequence
    canon_seq = protein.canonical_sequence

    # Map input_pos -> canonical_pos
    input_to_canon: dict[int, int] = {}
    if canon_seq:
        if canon_seq == input_seq:
            input_to_canon = {i + 1: i + 1 for i in range(len(input_seq))}
        else:
            for a_i, b_i in _align_sequences(input_seq, canon_seq):
                if a_i is not None and b_i is not None and input_seq[a_i] == canon_seq[b_i]:
                    input_to_canon[a_i + 1] = b_i + 1

    if structure.structure_source == "none" or not structure.file_path or not structure.selected_chain:
        rows = [
            ResidueMappingRow(
                input_pos=i + 1,
                input_aa=aa,
                canonical_pos=input_to_canon.get(i + 1),
                canonical_aa=canon_seq[input_to_canon[i + 1] - 1] if (i + 1) in input_to_canon and canon_seq else None,
                chain_id=None,
                auth_seq_id=None,
                label_seq_id=None,
                ins_code="",
                struct_aa=None,
                coord_0idx=None,
                has_coordinates=False,
            )
            for i, aa in enumerate(input_seq)
        ]
        return SequenceStructureMapping(
            protein_seq_hash=protein.sequence_hash,
            structure_id=None,
            chain_id=None,
            alignment_identity=0.0,
            alignment_coverage=0.0,
            mapping_status="NO_STRUCTURE",
            sifts_uniprot_range=None,
            missing_coordinate_positions=list(range(1, len(input_seq) + 1)),
            residues=rows,
            warnings=["No structure available; coordinate mapping unavailable."],
        )

    struct_residues = extract_chain_structure_residues(
        Path(structure.file_path), structure.selected_chain
    )
    if not struct_residues:
        raise ValueError(f"Selected chain {structure.selected_chain!r} has zero amino-acid coordinates.")

    struct_seq = "".join(r.aa_1 for r in struct_residues)
    pairs = _align_sequences(input_seq, struct_seq)

    input_to_struct: dict[int, StructureResidue] = {}
    extra_struct_indices: list[int] = []
    aligned_matches = 0
    aligned_len = 0

    for a_i, b_i in pairs:
        if a_i is not None and b_i is not None:
            aligned_len += 1
            if input_seq[a_i] == struct_seq[b_i]:
                aligned_matches += 1
            input_to_struct[a_i + 1] = struct_residues[b_i]
        elif a_i is None and b_i is not None:
            extra_struct_indices.append(b_i)

    identity = (aligned_matches / aligned_len) if aligned_len else 0.0
    coverage = (len(input_to_struct) / len(input_seq)) if input_seq else 0.0

    rows: list[ResidueMappingRow] = []
    missing_positions: list[int] = []
    for i, aa in enumerate(input_seq):
        ipos = i + 1
        cpos = input_to_canon.get(ipos)
        caa = canon_seq[cpos - 1] if (cpos is not None and canon_seq) else None
        sr = input_to_struct.get(ipos)
        if sr is None:
            missing_positions.append(ipos)
        rows.append(
            ResidueMappingRow(
                input_pos=ipos,
                input_aa=aa,
                canonical_pos=cpos,
                canonical_aa=caa,
                chain_id=sr.chain_id if sr else structure.selected_chain,
                auth_seq_id=sr.auth_seq_id if sr else None,
                label_seq_id=sr.label_seq_id if sr else None,
                ins_code=sr.ins_code if sr else "",
                struct_aa=sr.aa_1 if sr else None,
                coord_0idx=sr.coord_0idx if sr else None,
                has_coordinates=sr is not None,
                plddt=sr.plddt if (sr and structure.structure_source == "alphafold_db") else None,
            )
        )

    # Also retain structure residues outside the input sequence (e.g. tags) so pdb_author lookup works cleanly
    for b_i in extra_struct_indices:
        sr = struct_residues[b_i]
        rows.append(
            ResidueMappingRow(
                input_pos=None,
                input_aa=None,
                canonical_pos=None,
                canonical_aa=None,
                chain_id=sr.chain_id,
                auth_seq_id=sr.auth_seq_id,
                label_seq_id=sr.label_seq_id,
                ins_code=sr.ins_code,
                struct_aa=sr.aa_1,
                coord_0idx=sr.coord_0idx,
                has_coordinates=True,
                plddt=sr.plddt if structure.structure_source == "alphafold_db" else None,
            )
        )

    warnings: list[str] = []
    status = "OK"
    if identity < min_identity or coverage < min_coverage:
        status = "AMBIGUOUS_OR_LOW_COVERAGE"
        warnings.append(
            f"Sequence-to-structure alignment identity={identity:.2%}, coverage={coverage:.2%} below threshold; "
            "structure-dependent predictions blocked."
        )
    if missing_positions:
        warnings.append(
            f"{len(missing_positions)} input residue(s) lack 3D coordinates in chain {structure.selected_chain}."
        )

    sifts_range = _fetch_sifts_range(
        structure.pdb_id or "",
        protein.uniprot_accession,
        structure.selected_chain,
        cache_dir,
        offline_only=offline_only,
    )

    return SequenceStructureMapping(
        protein_seq_hash=protein.sequence_hash,
        structure_id=structure.structure_id,
        chain_id=structure.selected_chain,
        alignment_identity=identity,
        alignment_coverage=coverage,
        mapping_status=status,
        sifts_uniprot_range=sifts_range,
        missing_coordinate_positions=missing_positions,
        residues=rows,
        warnings=warnings,
    )


def resolve_mutation(
    mapping: SequenceStructureMapping,
    mutation: str,
    numbering_reference: str = "input_sequence",
    chain_id: str | None = None,
    auth_seq_id: int | None = None,
    ins_code: str = "",
) -> ResolvedMutation:
    """Resolve and validate a single amino-acid substitution under an explicit numbering reference."""
    ref = numbering_reference.strip().lower()
    mut_clean = mutation.strip()

    if ref in {"input_sequence", "canonical_uniprot"}:
        m = MUT_SIMPLE_RE.match(mut_clean.upper())
        if not m:
            raise ValueError(
                f"Invalid mutation notation {mutation!r}. Expected format like 'A50V' (single substitution)."
            )
        wt_aa, pos, mut_aa = m.group(1), int(m.group(2)), m.group(3)
        if wt_aa == mut_aa:
            raise ValueError(f"Synonymous mutation {mutation!r} is not a substitution.")

        if ref == "input_sequence":
            matches = [r for r in mapping.residues if r.input_pos == pos]
            if not matches:
                raise ValueError(f"Position {pos} is out of bounds for input sequence.")
            row = matches[0]
            if row.input_aa != wt_aa:
                raise ValueError(
                    f"Wild-type mismatch at input position {pos}: sequence has {row.input_aa!r}, submitted {wt_aa!r}."
                )
        else:
            matches = [r for r in mapping.residues if r.canonical_pos == pos]
            if not matches:
                raise ValueError(
                    f"Canonical UniProt position {pos} could not be mapped in this protein."
                )
            row = matches[0]
            if row.canonical_aa != wt_aa:
                raise ValueError(
                    f"Wild-type mismatch at canonical position {pos}: canonical sequence has {row.canonical_aa!r}, submitted {wt_aa!r}."
                )

        if row.has_coordinates and row.struct_aa and row.struct_aa != wt_aa:
            raise ValueError(
                f"Structure residue mismatch at mapped {row.chain_id}:{row.auth_seq_id}{row.ins_code}: "
                f"structure has {row.struct_aa!r}, submitted {wt_aa!r}."
            )

        return ResolvedMutation(
            submitted_notation=mut_clean.upper(),
            numbering_reference=ref,
            wt_aa=wt_aa,
            mut_aa=mut_aa,
            input_pos=row.input_pos,
            canonical_pos=row.canonical_pos,
            chain_id=row.chain_id,
            auth_seq_id=row.auth_seq_id,
            label_seq_id=row.label_seq_id,
            ins_code=row.ins_code,
            coord_0idx=row.coord_0idx,
            has_coordinates=row.has_coordinates,
            plddt=row.plddt,
            mapping_status=mapping.mapping_status,
        )

    if ref == "pdb_author":
        m = MUT_PDB_RE.match(mut_clean)
        if not m:
            raise ValueError(
                f"Invalid PDB-author mutation {mutation!r}. Expected e.g. 'A50V' or 'A50AV' (with insertion code)."
            )
        wt_aa = m.group(1).upper()
        parsed_auth = int(m.group(2))
        parsed_ins = m.group(3).upper()
        mut_aa = m.group(4).upper()
        if wt_aa == mut_aa:
            raise ValueError(f"Synonymous mutation {mutation!r} is not a substitution.")

        target_chain = chain_id or mapping.chain_id
        target_auth = auth_seq_id if auth_seq_id is not None else parsed_auth
        target_ins = (ins_code if ins_code else parsed_ins).strip().upper()
        if not target_chain:
            raise ValueError("PDB author numbering requires an explicit chain_id.")

        matches = [
            r
            for r in mapping.residues
            if r.chain_id == target_chain
            and r.auth_seq_id == target_auth
            and r.ins_code.upper() == target_ins
            and r.has_coordinates
        ]
        if not matches:
            raise ValueError(
                f"PDB author residue {target_chain}:{target_auth}{target_ins} not found with coordinates."
            )
        row = matches[0]
        if row.struct_aa != wt_aa:
            raise ValueError(
                f"Wild-type mismatch at PDB {target_chain}:{target_auth}{target_ins}: "
                f"structure has {row.struct_aa!r}, submitted {wt_aa!r}."
            )
        return ResolvedMutation(
            submitted_notation=f"{target_chain}:{wt_aa}{target_auth}{target_ins}{mut_aa}",
            numbering_reference=ref,
            wt_aa=wt_aa,
            mut_aa=mut_aa,
            input_pos=row.input_pos,
            canonical_pos=row.canonical_pos,
            chain_id=row.chain_id,
            auth_seq_id=row.auth_seq_id,
            label_seq_id=row.label_seq_id,
            ins_code=row.ins_code,
            coord_0idx=row.coord_0idx,
            has_coordinates=True,
            plddt=row.plddt,
            mapping_status=mapping.mapping_status,
        )

    raise ValueError(
        f"Unsupported numbering_reference={numbering_reference!r}. "
        "Expected 'input_sequence', 'canonical_uniprot', or 'pdb_author'."
    )
