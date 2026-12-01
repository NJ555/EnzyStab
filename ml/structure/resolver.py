"""Input validation and structure resolution with biological assembly provenance.

Follows PRD §7.1 & FR-01 / FR-02:
  1. User-uploaded PDB / mmCIF (when provided)
  2. Experimental PDB from RCSB (including biological assembly context)
  3. AlphaFold DB predicted monomer fallback (never treated as oligomer evidence)
  4. Explicit sequence-only mode (structure-dependent predictors skipped)
"""

from __future__ import annotations

import datetime as dt
import hashlib
import json
import re
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

import biotite.structure as struc
import biotite.structure.io.pdb as pdb_io
import biotite.structure.io.pdbx as pdbx
import httpx

VALID_AA_20 = set("ACDEFGHIKLMNPQRSTVWY")
VALID_FASTA_EXT = VALID_AA_20 | set("XUBZ*")
UNIPROT_RE = re.compile(r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})$")
PDB_ID_RE = re.compile(r"^[0-9][A-Za-z0-9]{3}$")
MAX_UPLOAD_BYTES = 50 * 1024 * 1024  # 50 MB safety cap


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


@dataclass
class InputProtein:
    input_type: str  # "fasta", "uniprot", "pdb", "upload"
    raw_input: str
    normalized_sequence: str
    sequence_hash: str
    uniprot_accession: str | None = None
    canonical_sequence: str | None = None
    protein_name: str | None = None
    organism: str | None = None
    ec_numbers: list[str] = field(default_factory=list)
    pdb_id_hint: str | None = None
    warnings: list[str] = field(default_factory=list)


@dataclass
class ResolvedStructure:
    structure_source: str  # "user_uploaded", "experimental_pdb", "alphafold_db", "none"
    structure_id: str | None
    pdb_id: str | None
    selected_chain: str | None
    available_chains: list[str]
    assembly_id: str | None
    assembly_type: str  # "biological_assembly", "asymmetric_unit", "predicted_monomer", "user_uploaded", "none"
    oligomeric_state: str | None
    method: str | None
    resolution_angstrom: float | None
    plddt_mean: float | None
    retrieval_date: str
    source_url: str | None
    file_path: str | None
    assembly_file_path: str | None
    chain_pdb_path: str | None
    file_sha256: str | None
    warnings: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def parse_fasta_sequence(raw_text: str) -> tuple[str | None, str]:
    """Parse raw sequence or FASTA text without silently stripping internal residues."""
    lines = [ln.strip() for ln in raw_text.strip().splitlines() if ln.strip()]
    if not lines:
        raise ValueError("Empty sequence input.")
    header = None
    seq_lines: list[str] = []
    for ln in lines:
        if ln.startswith(">"):
            if seq_lines:
                raise ValueError("Multiple FASTA entries detected; submit one enzyme sequence at a time.")
            header = ln[1:].strip()
        else:
            seq_lines.append(ln.replace(" ", ""))
    seq = "".join(seq_lines).upper()
    if not seq:
        raise ValueError("FASTA header provided without amino acid sequence.")
    invalid = sorted({c for c in seq if c not in VALID_AA_20})
    if invalid:
        raise ValueError(
            f"Unsupported amino-acid residue character(s) in sequence: {invalid}. "
            "Standard 20 amino acids (ACDEFGHIKLMNPQRSTVWY) are required."
        )
    return header, seq


def _fetch_uniprot_entry(accession: str, cache_dir: Path, offline_only: bool = False) -> dict[str, Any]:
    acc = accession.strip().upper()
    if not UNIPROT_RE.match(acc):
        raise ValueError(f"Malformed UniProt accession: {accession!r}")
    cache_file = cache_dir / "uniprot_entries" / f"{acc}.json"
    if cache_file.exists():
        return json.loads(cache_file.read_text(encoding="utf-8"))
    if offline_only:
        raise FileNotFoundError(f"Offline mode enabled and UniProt entry {acc!r} not in local cache.")

    url = f"https://rest.uniprot.org/uniprotkb/{acc}.json"
    with httpx.Client(timeout=20.0, headers={"User-Agent": "EnzyStab-Phase2"}) as client:
        resp = client.get(url)
        if resp.status_code == 404:
            raise ValueError(f"UniProt accession {acc!r} not found.")
        resp.raise_for_status()
        data = resp.json()

    cache_file.parent.mkdir(parents=True, exist_ok=True)
    cache_file.write_text(json.dumps(data), encoding="utf-8")
    return data


def _extract_uniprot_summary(entry: dict[str, Any]) -> dict[str, Any]:
    desc = entry.get("proteinDescription") or {}
    rec = desc.get("recommendedName") or {}
    pname = (rec.get("fullName") or {}).get("value")
    ecs: list[str] = []
    for ec in rec.get("ecNumbers") or []:
        if ec.get("value"):
            ecs.append(ec["value"])
    for c in entry.get("comments") or []:
        if c.get("commentType") == "CATALYTIC ACTIVITY":
            ecv = (c.get("reaction") or {}).get("ecNumber")
            if ecv and ecv not in ecs:
                ecs.append(ecv)

    pdb_xrefs = []
    for xr in entry.get("uniProtKBCrossReferences") or []:
        if xr.get("database") == "PDB":
            props = {p.get("key"): p.get("value") for p in (xr.get("properties") or [])}
            res_str = props.get("Resolution", "")
            try:
                res_val = float(res_str.split()[0]) if res_str and res_str != "-" else 99.0
            except ValueError:
                res_val = 99.0
            chains_str = props.get("Chains") or ""
            # Compute covered UniProt residue span (take max span across segments, penalize split constructs)
            span_total = 0
            for seg in re.findall(r"(\d+)-(\d+)", chains_str):
                span_total += max(0, int(seg[1]) - int(seg[0]) + 1)
            # Prefer X-ray/Cryo-EM over NMR, highest coverage first, then lowest resolution
            pdb_xrefs.append(
                {
                    "pdb_id": xr.get("id"),
                    "method": props.get("Method"),
                    "resolution": res_val if res_val < 99.0 else None,
                    "chains": chains_str,
                    "coverage_span": span_total,
                }
            )
    pdb_xrefs.sort(
        key=lambda x: (
            -int(x["coverage_span"]),
            x["resolution"] is None,
            x["resolution"] or 99.0,
        )
    )
    return {
        "primary_accession": entry.get("primaryAccession"),
        "protein_name": pname,
        "organism": (entry.get("organism") or {}).get("scientificName"),
        "ec_numbers": sorted(set(ecs)),
        "sequence": (entry.get("sequence") or {}).get("value"),
        "pdb_xrefs": pdb_xrefs,
    }


def _fetch_rcsb_entry_meta(pdb_id: str, cache_dir: Path, offline_only: bool = False) -> dict[str, Any]:
    pid = pdb_id.upper()
    cache_file = cache_dir / "rcsb_meta" / f"{pid}.json"
    if cache_file.exists():
        return json.loads(cache_file.read_text(encoding="utf-8"))
    if offline_only:
        raise FileNotFoundError(f"Offline mode enabled and RCSB metadata for {pid!r} not in local cache.")
    url = f"https://data.rcsb.org/rest/v1/core/entry/{pid}"
    with httpx.Client(timeout=20.0, headers={"User-Agent": "EnzyStab-Phase2"}) as client:
        resp = client.get(url)
        if resp.status_code == 404:
            raise ValueError(f"RCSB PDB ID {pid!r} not found.")
        resp.raise_for_status()
        data = resp.json()
    cache_file.parent.mkdir(parents=True, exist_ok=True)
    cache_file.write_text(json.dumps(data), encoding="utf-8")
    return data


def _fetch_rcsb_fasta_chains(pdb_id: str, cache_dir: Path, offline_only: bool = False) -> dict[str, str]:
    """Return chain_id -> polymer sequence from RCSB FASTA."""
    pid = pdb_id.upper()
    cache_file = cache_dir / "rcsb_fasta" / f"{pid}.fasta"
    if not cache_file.exists():
        if offline_only:
            raise FileNotFoundError(f"Offline mode enabled and RCSB FASTA for {pid!r} not in local cache.")
        url = f"https://www.rcsb.org/fasta/entry/{pid}"
        with httpx.Client(timeout=20.0, headers={"User-Agent": "EnzyStab-Phase2"}) as client:
            resp = client.get(url)
            resp.raise_for_status()
            cache_file.parent.mkdir(parents=True, exist_ok=True)
            cache_file.write_text(resp.text, encoding="utf-8")
    chains: dict[str, str] = {}
    cur_chains: list[str] = []
    cur_seq: list[str] = []
    for line in cache_file.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            if cur_chains and cur_seq:
                seq = "".join(cur_seq)
                for ch in cur_chains:
                    chains[ch] = seq
            cur_seq = []
            parts = line.split("|")
            chain_part = parts[1] if len(parts) > 1 else ""
            # e.g. "Chains A, B" or "Chain A" or "Chains A[auth H]"
            raw_chs = chain_part.replace("Chains ", "").replace("Chain ", "").split(",")
            cur_chains = []
            for rc in raw_chs:
                rc = rc.strip()
                if "[auth " in rc:
                    rc = rc.split("[auth ", 1)[1].rstrip("]")
                if rc:
                    cur_chains.append(rc.strip())
        else:
            cur_seq.append(line.strip())
    if cur_chains and cur_seq:
        seq = "".join(cur_seq)
        for ch in cur_chains:
            chains[ch] = seq
    return chains


def resolve_input_protein(
    input_type: str,
    value: str,
    cache_dir: Path,
    pdb_chain_hint: str | None = None,
    offline_only: bool = False,
) -> InputProtein:
    """Resolve FASTA, UniProt accession, or PDB ID into a validated InputProtein."""
    itype = input_type.strip().lower()
    if itype == "fasta":
        header, seq = parse_fasta_sequence(value)
        return InputProtein(
            input_type="fasta",
            raw_input=value,
            normalized_sequence=seq,
            sequence_hash=sha256_text(seq),
            protein_name=header,
        )

    if itype == "uniprot":
        entry = _fetch_uniprot_entry(value, cache_dir, offline_only=offline_only)
        info = _extract_uniprot_summary(entry)
        seq = info["sequence"]
        if not seq:
            raise ValueError(f"UniProt entry {value!r} has no protein sequence.")
        # Validate standard alphabet cleanly without silent stripping
        invalid = sorted({c for c in seq if c not in VALID_AA_20})
        warnings = []
        if invalid:
            warnings.append(f"Canonical sequence contains non-standard residue(s): {invalid}")
        top_pdb = info["pdb_xrefs"][0]["pdb_id"] if info["pdb_xrefs"] else None
        if offline_only and info["pdb_xrefs"]:
            sdir = cache_dir / "structures"
            cached_hit = next(
                (xr["pdb_id"] for xr in info["pdb_xrefs"] if (sdir / f"{xr['pdb_id'].upper()}.cif").exists()),
                None,
            )
            if cached_hit is not None:
                top_pdb = cached_hit
        return InputProtein(
            input_type="uniprot",
            raw_input=value.strip(),
            normalized_sequence=seq,
            sequence_hash=sha256_text(seq),
            uniprot_accession=info["primary_accession"],
            canonical_sequence=seq,
            protein_name=info["protein_name"],
            organism=info["organism"],
            ec_numbers=info["ec_numbers"],
            pdb_id_hint=top_pdb,
            warnings=warnings,
        )

    if itype == "pdb":
        pid = value.strip().upper()
        if not PDB_ID_RE.match(pid):
            raise ValueError(f"Malformed PDB ID: {value!r} (expected 4-character alphanumeric ID like '2OCJ').")
        chains = _fetch_rcsb_fasta_chains(pid, cache_dir, offline_only=offline_only)
        if not chains:
            raise ValueError(f"No polymer sequences returned for PDB ID {pid!r}.")
        chosen_chain = pdb_chain_hint if (pdb_chain_hint and pdb_chain_hint in chains) else sorted(chains)[0]
        seq = chains[chosen_chain]
        meta = _fetch_rcsb_entry_meta(pid, cache_dir, offline_only=offline_only)
        title = (meta.get("struct") or {}).get("title")
        return InputProtein(
            input_type="pdb",
            raw_input=pid,
            normalized_sequence=seq,
            sequence_hash=sha256_text(seq),
            protein_name=title,
            pdb_id_hint=pid,
        )

    raise ValueError(f"Unsupported input_type={input_type!r}; expected 'fasta', 'uniprot', or 'pdb'.")


def _download_cached(url: str, dest: Path) -> bool:
    if dest.exists() and dest.stat().st_size > 0:
        return True
    dest.parent.mkdir(parents=True, exist_ok=True)
    with httpx.Client(timeout=30.0, follow_redirects=True, headers={"User-Agent": "EnzyStab-Phase2"}) as client:
        resp = client.get(url)
        if resp.status_code == 404:
            return False
        resp.raise_for_status()
        dest.write_bytes(resp.content)
    return True


def _export_single_chain_pdb(atom_array: struc.AtomArray, chain_id: str, out_pdb: Path) -> Path:
    """Export clean monomer amino-acid coordinates of one chain for PDB-only tools."""
    chain_atoms = atom_array[(atom_array.chain_id == chain_id) & struc.filter_amino_acids(atom_array)]
    if len(chain_atoms) == 0:
        raise ValueError(f"Chain {chain_id!r} contains no amino-acid coordinates to export.")
    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    f = pdb_io.PDBFile()
    pdb_io.set_structure(f, chain_atoms)
    f.write(out_pdb)
    return out_pdb


def load_structure_atoms(file_path: Path, use_author_fields: bool = True) -> tuple[struc.AtomArray, bool]:
    """Load PDB or mmCIF into a Biotite AtomArray; returns (atoms, is_cif)."""
    suffix = file_path.suffix.lower()
    if suffix in {".cif", ".mmcif"}:
        cif_file = pdbx.CIFFile.read(file_path)
        atoms = pdbx.get_structure(
            cif_file,
            model=1,
            extra_fields=["b_factor"],
            use_author_fields=use_author_fields,
        )
        return atoms, True
    if suffix in {".pdb", ".ent"}:
        pdb_file = pdb_io.PDBFile.read(file_path)
        atoms = pdb_io.get_structure(pdb_file, model=1, extra_fields=["b_factor"])
        return atoms, False
    raise ValueError(f"Unsupported structure file extension {suffix!r}; expected .cif, .mmcif, or .pdb.")


def resolve_structure(
    protein: InputProtein,
    cache_dir: Path,
    preferred_chain: str | None = None,
    uploaded_structure_path: Path | None = None,
    prefer_biological_assembly: bool = True,
    offline_only: bool = False,
) -> ResolvedStructure:
    """Resolve structure following PRD §7.1 priority order with full provenance."""
    now_iso = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    struct_cache = cache_dir / "structures"
    struct_cache.mkdir(parents=True, exist_ok=True)

    # 1. User-uploaded structure
    if uploaded_structure_path is not None:
        up = Path(uploaded_structure_path)
        if not up.exists():
            raise FileNotFoundError(f"Uploaded structure file not found: {up}")
        if up.stat().st_size > MAX_UPLOAD_BYTES:
            raise ValueError(f"Uploaded structure exceeds {MAX_UPLOAD_BYTES // (1024*1024)} MB safety limit.")
        raw_bytes = up.read_bytes()
        f_hash = sha256_bytes(raw_bytes)
        atoms, is_cif = load_structure_atoms(up, use_author_fields=True)
        aa = atoms[struc.filter_amino_acids(atoms)]
        chains = sorted({str(c) for c in aa.chain_id})
        if not chains:
            raise ValueError("Uploaded structure contains no amino-acid chains.")
        sel_chain = preferred_chain if (preferred_chain and preferred_chain in chains) else chains[0]
        chain_pdb = _export_single_chain_pdb(atoms, sel_chain, struct_cache / f"upload_{f_hash[:12]}_{sel_chain}.pdb")
        return ResolvedStructure(
            structure_source="user_uploaded",
            structure_id=up.name,
            pdb_id=None,
            selected_chain=sel_chain,
            available_chains=chains,
            assembly_id=None,
            assembly_type="user_uploaded",
            oligomeric_state=f"{len(chains)}_chains_in_file",
            method="user_uploaded",
            resolution_angstrom=None,
            plddt_mean=None,
            retrieval_date=now_iso,
            source_url=None,
            file_path=str(up),
            assembly_file_path=str(up) if len(chains) > 1 else None,
            chain_pdb_path=str(chain_pdb),
            file_sha256=f_hash,
        )

    # 2. Experimental RCSB PDB (use local cache cleanly in offline_only mode too)
    pdb_id = protein.pdb_id_hint.upper() if protein.pdb_id_hint else None
    if pdb_id:
        asym_path = struct_cache / f"{pdb_id}.cif"
        asym_url = f"https://files.rcsb.org/download/{pdb_id}.cif"
        asym_ok = asym_path.exists() if offline_only else _download_cached(asym_url, asym_path)
        if asym_ok:
            meta_file = cache_dir / "rcsb_meta" / f"{pdb_id}.json"
            meta = _fetch_rcsb_entry_meta(pdb_id, cache_dir, offline_only=offline_only) if (meta_file.exists() or not offline_only) else {}
            exptl = (meta.get("exptl") or [{}])[0]
            method = exptl.get("method")
            res_list = (meta.get("rcsb_entry_info") or {}).get("resolution_combined") or []
            resolution = float(res_list[0]) if res_list else None

            atoms_asym, _ = load_structure_atoms(asym_path, use_author_fields=True)
            aa_asym = atoms_asym[struc.filter_amino_acids(atoms_asym)]
            chains = sorted({str(c) for c in aa_asym.chain_id})
            sel_chain = preferred_chain if (preferred_chain and preferred_chain in chains) else (chains[0] if chains else None)

            # Biological assembly retrieval / construction
            asm_path = struct_cache / f"{pdb_id}-assembly1.cif"
            asm_url = f"https://files.rcsb.org/download/{pdb_id}-assembly1.cif"
            asm_id = None
            asm_type = "asymmetric_unit"
            oligo_state = None
            warnings: list[str] = []

            asm_ok = asm_path.exists() if offline_only else _download_cached(asm_url, asm_path)
            if prefer_biological_assembly and asm_ok:
                asm_id = "1"
                asm_type = "biological_assembly"
                asm_atoms, _ = load_structure_atoms(asm_path, use_author_fields=True)
                asm_aa_chains = sorted({str(c) for c in asm_atoms[struc.filter_amino_acids(asm_atoms)].chain_id})
                oligo_state = f"{len(asm_aa_chains)}_chain_biological_assembly"
            else:
                asm_path_str = None
                warnings.append("Biological assembly 1 file unavailable from RCSB; using asymmetric unit.")

            chain_pdb = (
                _export_single_chain_pdb(
                    atoms_asym, sel_chain, struct_cache / f"{pdb_id}_{sel_chain}_monomer.pdb"
                )
                if sel_chain
                else None
            )
            f_hash = sha256_bytes(asym_path.read_bytes())
            return ResolvedStructure(
                structure_source="experimental_pdb",
                structure_id=pdb_id,
                pdb_id=pdb_id,
                selected_chain=sel_chain,
                available_chains=chains,
                assembly_id=asm_id,
                assembly_type=asm_type,
                oligomeric_state=oligo_state or f"{len(chains)}_chains_in_asu",
                method=method,
                resolution_angstrom=resolution,
                plddt_mean=None,
                retrieval_date=now_iso,
                source_url=asym_url,
                file_path=str(asym_path),
                assembly_file_path=str(asm_path) if asm_id else None,
                chain_pdb_path=str(chain_pdb) if chain_pdb else None,
                file_sha256=f_hash,
                warnings=warnings,
            )

    # 3. AlphaFold DB fallback (if UniProt accession known; check cached AF-*.cif in offline_only mode)
    if protein.uniprot_accession:
        acc = protein.uniprot_accession.upper()
        af_path: Path | None = None
        entry_id = f"AF-{acc}-F1"
        cif_url: str | None = None

        cached_af = sorted(struct_cache.glob(f"AF-{acc}-*.cif"))
        if cached_af:
            af_path = cached_af[0]
            entry_id = af_path.stem
            cif_url = f"https://alphafold.ebi.ac.uk/files/{af_path.name}"
        elif not offline_only:
            api_url = f"https://alphafold.ebi.ac.uk/api/prediction/{acc}"
            try:
                with httpx.Client(timeout=20.0, headers={"User-Agent": "EnzyStab-Phase2"}) as client:
                    resp = client.get(api_url)
                    if resp.status_code == 200:
                        entries = resp.json()
                        if isinstance(entries, list) and entries:
                            cif_url = entries[0].get("cifUrl")
                            entry_id = entries[0].get("entryId") or entry_id
                            if cif_url:
                                cand = struct_cache / f"{entry_id}.cif"
                                if _download_cached(cif_url, cand):
                                    af_path = cand
            except Exception:
                af_path = None

        if af_path is not None and af_path.exists():
            atoms, _ = load_structure_atoms(af_path, use_author_fields=True)
            aa = atoms[struc.filter_amino_acids(atoms)]
            chains = sorted({str(c) for c in aa.chain_id})
            sel_chain = chains[0] if chains else "A"
            plddt_ca = aa[aa.atom_name == "CA"].b_factor
            plddt_mean = float(plddt_ca.mean()) if len(plddt_ca) else None
            chain_pdb = _export_single_chain_pdb(
                atoms, sel_chain, struct_cache / f"{entry_id}_{sel_chain}.pdb"
            )
            return ResolvedStructure(
                structure_source="alphafold_db",
                structure_id=entry_id,
                pdb_id=None,
                selected_chain=sel_chain,
                available_chains=chains,
                assembly_id=None,
                assembly_type="predicted_monomer",
                oligomeric_state="predicted_monomer_only",
                method="AlphaFold2",
                resolution_angstrom=None,
                plddt_mean=round(plddt_mean, 2) if plddt_mean is not None else None,
                retrieval_date=now_iso,
                source_url=cif_url,
                file_path=str(af_path),
                assembly_file_path=None,
                chain_pdb_path=str(chain_pdb),
                file_sha256=sha256_bytes(af_path.read_bytes()),
                warnings=[
                    "AlphaFold DB predicted monomer structure; not experimental coordinates or oligomeric assembly evidence."
                ],
            )

    # 4. Sequence-only fallback
    return ResolvedStructure(
        structure_source="none",
        structure_id=None,
        pdb_id=None,
        selected_chain=None,
        available_chains=[],
        assembly_id=None,
        assembly_type="none",
        oligomeric_state=None,
        method=None,
        resolution_angstrom=None,
        plddt_mean=None,
        retrieval_date=now_iso,
        source_url=None,
        file_path=None,
        assembly_file_path=None,
        chain_pdb_path=None,
        file_sha256=None,
        warnings=["No suitable structure resolved; structure-dependent predictors (ThermoMPNN/SPURS) cannot run."],
    )
