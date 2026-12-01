"""Phase 2 unit tests for structure mapping, insertion codes, assembly rSASA,
non-polymer HETATM classification, and catalytic-context provenance.
"""

from __future__ import annotations

from pathlib import Path
import json
import pytest

from ml.structure.annotations import (
    STABILITY_NOT_ACTIVITY_DISCLAIMER,
    assign_distance_band,
    build_catalytic_context,
)
from ml.structure.descriptors import (
    classify_non_polymer_resname,
    compute_structural_descriptors,
)
from ml.structure.mapping import (
    build_sequence_structure_mapping,
    resolve_mutation,
)
from ml.structure.resolver import (
    InputProtein,
    ResolvedStructure,
    parse_fasta_sequence,
    resolve_structure,
)


def _write_synthetic_dimer_pdb(path: Path) -> Path:
    """Create a 2-chain PDB with offset auth_seq_id (100..104), an insertion code (101A),
    missing input residue at pos 3, an interface between chain A and B, plus HOH, SO4, ZN, XYZ.
    """
    # Chain A: Ala100, Val101, Leu101A (ins='A'), [gap for input pos 4? No, let's put Gly103], Ser104
    # Input seq: A V L G S  -> pos 1=A(100), pos 2=V(101), pos 3=L(101A), pos 4=G(missing), pos 5=S(104)
    lines = [
        # Chain A
        "ATOM      1  N   ALA A 100       0.000   0.000   0.000  1.00 20.00           N",
        "ATOM      2  CA  ALA A 100       1.458   0.000   0.000  1.00 20.00           C",
        "ATOM      3  C   ALA A 100       2.009   1.420   0.000  1.00 20.00           C",
        "ATOM      4  O   ALA A 100       1.251   2.390   0.000  1.00 20.00           O",
        "ATOM      5  CB  ALA A 100       1.986  -0.760  -1.210  1.00 20.00           C",

        "ATOM      6  N   VAL A 101       3.330   1.520   0.000  1.00 20.00           N",
        "ATOM      7  CA  VAL A 101       4.000   2.810   0.000  1.00 20.00           C",
        "ATOM      8  C   VAL A 101       5.510   2.650   0.000  1.00 20.00           C",
        "ATOM      9  O   VAL A 101       6.050   1.540   0.000  1.00 20.00           O",
        "ATOM     10  CB  VAL A 101       3.550   3.650   1.200  1.00 20.00           C",

        "ATOM     11  N   LEU A 101A      6.180   3.800   0.000  1.00 20.00           N",
        "ATOM     12  CA  LEU A 101A      7.630   3.850   0.000  1.00 20.00           C",
        "ATOM     13  C   LEU A 101A      8.150   5.270   0.000  1.00 20.00           C",
        "ATOM     14  O   LEU A 101A      7.390   6.240   0.000  1.00 20.00           O",
        "ATOM     15  CB  LEU A 101A      8.180   3.050  -1.180  1.00 20.00           C",

        "ATOM     16  N   SER A 104      11.000   5.350   0.000  1.00 20.00           N",
        "ATOM     17  CA  SER A 104      11.700   6.630   0.000  1.00 20.00           C",
        "ATOM     18  C   SER A 104      13.200   6.450   0.000  1.00 20.00           C",
        "ATOM     19  O   SER A 104      13.750   5.350   0.000  1.00 20.00           O",
        "ATOM     20  CB  SER A 104      11.300   7.450   1.220  1.00 20.00           C",

        "ATOM     21  N   TRP A 105      14.000   7.500   0.000  1.00 20.00           N",
        "ATOM     22  CA  TRP A 105      15.400   7.550   0.000  1.00 20.00           C",
        "ATOM     23  C   TRP A 105      15.900   8.900   0.000  1.00 20.00           C",
        "ATOM     24  O   TRP A 105      15.100   9.800   0.000  1.00 20.00           O",

        "ATOM     25  N   LYS A 106      17.200   9.000   0.000  1.00 20.00           N",
        "ATOM     26  CA  LYS A 106      17.900  10.250   0.000  1.00 20.00           C",
        "ATOM     27  C   LYS A 106      19.400  10.100   0.000  1.00 20.00           C",
        "ATOM     28  O   LYS A 106      19.900   9.000   0.000  1.00 20.00           O",
        # Chain B packed tightly right against A:101 (within 4 Å of Val101 CB at 3.55, 3.65, 1.20)
        "ATOM     29  N   ALA B 200       3.550   3.650   4.500  1.00 20.00           N",
        "ATOM     30  CA  ALA B 200       4.200   4.500   3.500  1.00 20.00           C",
        "ATOM     31  C   ALA B 200       5.600   4.200   3.800  1.00 20.00           C",
        "ATOM     32  O   ALA B 200       6.100   3.100   3.600  1.00 20.00           O",
        "ATOM     33  CB  ALA B 200       3.600   4.200   2.800  1.00 20.00           C",
        # Non-polymer entities: water (HOH), crystallization additive (SO4), metal (ZN), unknown (XYZ)
        "HETATM   34  O   HOH A 501       3.500   3.600   2.000  1.00 20.00           O",
        "HETATM   35  S   SO4 A 502       3.600   3.700   2.500  1.00 20.00           S",
        "HETATM   36 ZN    ZN A 503       4.000   4.000   2.900  1.00 20.00          ZN",
        "HETATM   37  C1  XYZ A 504       9.000   3.000   0.000  1.00 20.00           C",
        "END",
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def test_fasta_validation_rejects_invalid_and_empty():
    with pytest.raises(ValueError):
        parse_fasta_sequence("")
    with pytest.raises(ValueError):
        parse_fasta_sequence(">hdr\nACDE123")
    hdr, seq = parse_fasta_sequence(">enz1\nmk tv\nACDE")
    assert hdr == "enz1"
    assert seq == "MKTVACDE"


def test_non_polymer_classification():
    assert classify_non_polymer_resname("HOH") == "water"
    assert classify_non_polymer_resname("SO4") == "crystallization_additive_or_buffer"
    assert classify_non_polymer_resname("GOL") == "crystallization_additive_or_buffer"
    assert classify_non_polymer_resname("ZN") == "metal_ion"
    assert classify_non_polymer_resname("NAD") == "cofactor_or_nucleotide"
    assert classify_non_polymer_resname("XYZ") == "unclassified_ligand"


def test_mapping_offsets_insertion_codes_missing_coords_and_assembly_descriptors(tmp_path: Path):
    pdb_file = _write_synthetic_dimer_pdb(tmp_path / "dimer.pdb")
    cache_dir = tmp_path / "cache"

    protein = InputProtein(
        input_type="fasta",
        raw_input="AVLGSWK",
        normalized_sequence="AVLGSWK",
        sequence_hash="hash_avlgswk",
        canonical_sequence="AVLGSWK",
    )
    structure = resolve_structure(
        protein=protein,
        cache_dir=cache_dir,
        preferred_chain="A",
        uploaded_structure_path=pdb_file,
    )
    assert structure.structure_source == "user_uploaded"
    assert structure.available_chains == ["A", "B"]

    mapping = build_sequence_structure_mapping(
        protein=protein,
        structure=structure,
        cache_dir=cache_dir,
        min_identity=0.75,
        min_coverage=0.50,
    )
    assert mapping.mapping_status == "OK"
    assert mapping.missing_coordinate_positions == [4]  # Gly at pos 4 has no coordinates

    # Input sequence numbering for pos 3 (Leu -> Ala), mapped to auth 101A
    m_inp = resolve_mutation(mapping, "L3A", numbering_reference="input_sequence")
    assert m_inp.auth_seq_id == 101
    assert m_inp.ins_code == "A"
    assert m_inp.coord_0idx == 2
    assert m_inp.has_coordinates is True

    # PDB author numbering with insertion code 101A
    m_pdb = resolve_mutation(
        mapping, "L101AA", numbering_reference="pdb_author", chain_id="A", auth_seq_id=101, ins_code="A"
    )
    assert m_pdb.input_pos == 3
    assert m_pdb.coord_0idx == 2

    # Missing coordinate residue at input pos 4 (G4A) is tracked with has_coordinates=False
    m_miss = resolve_mutation(mapping, "G4A", numbering_reference="input_sequence")
    assert m_miss.has_coordinates is False
    assert m_miss.coord_0idx is None

    # Wildtype mismatch must fail loudly
    with pytest.raises(ValueError, match="Wild-type mismatch"):
        resolve_mutation(mapping, "A3V", numbering_reference="input_sequence")

    # Check assembly vs chain rSASA and non-polymer filtering at V2I (auth A:101 packed against B:200 + ZN)
    m_iface = resolve_mutation(mapping, "V2I", numbering_reference="input_sequence")
    desc = compute_structural_descriptors(structure, m_iface)
    assert desc.rsasa_chain is not None and desc.rsasa_assembly is not None
    assert desc.rsasa_chain > desc.rsasa_assembly
    assert desc.delta_rsasa_interface > 0.05
    assert desc.local_contacts_8a_inter >= 1
    assert desc.ignored_water_additive_count == 2  # HOH + SO4 ignored!
    assert desc.min_dist_metal_or_cofactor_angstrom is not None and desc.min_dist_metal_or_cofactor_angstrom < 5.0
    assert desc.min_dist_unclassified_ligand_angstrom is not None


def test_catalytic_annotations_provenance_and_no_annotation_distinction(tmp_path: Path):
    pdb_file = _write_synthetic_dimer_pdb(tmp_path / "dimer.pdb")
    cache_dir = tmp_path / "cache"
    # Seed cached UniProt & M-CSA entries for test accession P99999
    (cache_dir / "uniprot_entries").mkdir(parents=True)
    (cache_dir / "uniprot_entries" / "P99999.json").write_text(
        json.dumps(
            {
                "features": [
                    {
                        "type": "Active site",
                        "location": {"start": {"value": 2}, "end": {"value": 2}},
                        "description": "Proton donor",
                    }
                ]
            }
        ),
        encoding="utf-8",
    )
    (cache_dir / "mcsa").mkdir(parents=True)
    (cache_dir / "mcsa" / "P99999.json").write_text(
        json.dumps(
            [
                {
                    "roles_summary": "nucleophile",
                    "roles": [{"role_type": "electrophile"}],
                    "residue_sequences": [{"uniprot_id": "P99999", "resid": 1}],
                    "residue_chains": [{"resid": 1}],
                },
                {
                    "roles_summary": "unrelated_enzyme",
                    "roles": [],
                    "residue_sequences": [{"uniprot_id": "P00000", "resid": 2}],
                    "residue_chains": [{"resid": 2}],
                },
            ]
        ),
        encoding="utf-8",
    )

    protein = InputProtein(
        input_type="uniprot",
        raw_input="P99999",
        normalized_sequence="AVLGSWK",
        sequence_hash="hash_avlgswk",
        uniprot_accession="P99999",
        canonical_sequence="AVLGSWK",
    )
    structure = resolve_structure(protein, cache_dir, preferred_chain="A", uploaded_structure_path=pdb_file)
    mapping = build_sequence_structure_mapping(protein, structure, cache_dir, min_identity=0.75, min_coverage=0.50)

    mut = resolve_mutation(mapping, "V2I", numbering_reference="input_sequence")
    desc = compute_structural_descriptors(structure, mut)
    cat = build_catalytic_context(protein, structure, mapping, mut, desc, cache_dir, offline_only=True)

    assert cat.curated_mcsa_count == 1
    assert cat.uniprot_feature_count == 1
    assert cat.direct_catalytic_or_functional_overlap is True
    assert cat.heuristic_distance_band == "Direct overlap"
    assert cat.disclaimer == STABILITY_NOT_ACTIVITY_DISCLAIMER

    # When no UniProt accession is present -> explicit "No mapped annotation" and no_annotation_note
    protein_no_acc = InputProtein("fasta", "AVLGSWK", "AVLGSWK", "hash_avlgswk", canonical_sequence="AVLGSWK")
    cat_none = build_catalytic_context(protein_no_acc, structure, mapping, mut, desc, cache_dir, offline_only=True)
    assert cat_none.annotations_found_count == 0
    assert cat_none.heuristic_distance_band == "No mapped annotation"
    assert "does NOT indicate confirmed absence" in (cat_none.no_annotation_note or "")
    assert assign_distance_band(4.2, False) == "< 5 Å"
    assert assign_distance_band(6.5, False) == "5–8 Å"
    assert assign_distance_band(11.0, False) == "> 8 Å"
