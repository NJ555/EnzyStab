"""End-to-end enzyme structure resolution, dual-predictor inference, uncertainty & annotation service."""

from __future__ import annotations

import datetime as dt
import hashlib
import json
import shutil
import uuid
from dataclasses import asdict
from pathlib import Path
from typing import Any

from sqlalchemy.orm import Session

from backend.app.core.config import Settings
from backend.app.core.database import PredictionRunRecord
from backend.app.services.cache import (
    build_prediction_cache_key,
    get_cached_prediction,
    put_cached_prediction,
)
from backend.app.services.calibration_service import (
    build_uncertainty_bundle,
    lookup_sequence_ood_signals,
)
from ml.adapters.spurs_adapter import SPURSConfig, run_spurs_batch
from ml.adapters.thermompnn_adapter import ThermoMPNNConfig, run_thermompnn
from ml.structure.annotations import (
    STABILITY_NOT_ACTIVITY_DISCLAIMER,
    _extract_uniprot_functional_features,
    _fetch_mcsa_residues,
    build_catalytic_context,
)
from ml.structure.descriptors import StructuralDescriptors, classify_non_polymer_resname, compute_structural_descriptors
from ml.structure.mapping import build_sequence_structure_mapping, resolve_mutation
from ml.structure.resolver import load_structure_atoms, resolve_input_protein, resolve_structure


def _file_short_sha256(path: Path) -> str:
    if not path.exists():
        return "unavailable"
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()[:12]


def _thermompnn_model_version(settings: Settings) -> str:
    h = _file_short_sha256(settings.thermompnn_checkpoint)
    return f"370f76ec2bd:ckpt_{h}" if h != "unavailable" else "370f76ec2bd:unavailable"


def _spurs_model_version(settings: Settings) -> str:
    return f"70cbb99af5c:{settings.spurs_hf_repo_id}"


def resolve_uploaded_path(
    settings: Settings,
    uploaded_structure_path: str | None = None,
    upload_id: str | None = None,
) -> Path | None:
    """Resolve and validate safe structure file path from upload_id or explicit path."""
    if upload_id:
        safe_id = "".join(c for c in upload_id if c.isalnum() or c in {"_", "-"})
        for ext in (".cif", ".mmcif", ".pdb"):
            cand = settings.uploads_dir / f"{safe_id}{ext}"
            if cand.exists():
                return cand
        raise FileNotFoundError(f"Uploaded structure {upload_id!r} not found.")
    if uploaded_structure_path:
        p = Path(uploaded_structure_path)
        if not p.exists():
            raise FileNotFoundError(f"Structure file not found: {uploaded_structure_path}")
        if p.suffix.lower() not in {".pdb", ".cif", ".mmcif", ".ent"}:
            raise ValueError("Unsupported structure file format; use .pdb, .cif, or .mmcif.")
        if p.stat().st_size > settings.max_upload_bytes:
            raise ValueError(f"Structure file exceeds {settings.max_upload_bytes // (1024 * 1024)} MB safety limit.")
        return p
    return None


def seed_offline_cache_from_demo(settings: Settings) -> None:
    """When offline_demo=True, ensure demo fixture UniProt/M-CSA/structure assets are available in cache_dir."""
    if not settings.offline_demo:
        return
    demo_cache = settings.demo_fixtures_dir / "cache"
    if not demo_cache.exists():
        return
    for sub in ("uniprot_entries", "mcsa", "rcsb_meta", "sifts", "structures"):
        src_dir = demo_cache / sub
        if not src_dir.exists():
            continue
        dst_dir = settings.cache_dir / sub
        dst_dir.mkdir(parents=True, exist_ok=True)
        for item in src_dir.iterdir():
            if item.is_file():
                target = dst_dir / item.name
                if not target.exists():
                    shutil.copy2(item, target)


def _summarize_structure_ligands(structure: Any) -> dict[str, Any]:
    if structure.structure_source == "none" or not structure.file_path or not Path(structure.file_path).exists():
        return {"counts": {}, "functional_hetatms": [], "ignored_water_or_additives": 0}
    atoms, _ = load_structure_atoms(Path(structure.file_path), use_author_fields=True)
    het = atoms[atoms.hetero == True]  # noqa: E712
    counts: dict[str, int] = {}
    functional: list[dict[str, Any]] = []
    seen = set()
    for i in range(len(het)):
        resn = str(het.res_name[i]).strip().upper()
        ch = str(het.chain_id[i])
        rid = int(het.res_id[i])
        if (resn, ch, rid) in seen:
            continue
        seen.add((resn, ch, rid))
        cat = classify_non_polymer_resname(resn)
        counts[cat] = counts.get(cat, 0) + 1
        if cat in {"metal_ion", "cofactor_or_nucleotide", "unclassified_ligand"}:
            functional.append({"res_name": resn, "chain_id": ch, "auth_seq_id": rid, "category": cat})
    return {
        "counts": counts,
        "functional_hetatms": functional[:25],
        "ignored_water_or_additives": counts.get("water", 0) + counts.get("crystallization_additive_or_buffer", 0),
    }


def _structure_license_note(source: str) -> str:
    if source == "experimental_pdb":
        return "RCSB PDB / wwPDB coordinates (CC0 1.0 Public Domain)."
    if source == "alphafold_db":
        return "AlphaFold DB predicted coordinates (CC BY 4.0)."
    if source == "user_uploaded":
        return "User-uploaded structure (private local analysis session)."
    return "No 3D coordinates resolved (sequence-only validation)."


def resolve_protein_and_structure(
    settings: Settings,
    input_type: str,
    value: str,
    preferred_chain: str | None = None,
    uploaded_structure_path: str | None = None,
    upload_id: str | None = None,
) -> dict[str, Any]:
    seed_offline_cache_from_demo(settings)
    up_path = resolve_uploaded_path(settings, uploaded_structure_path, upload_id)
    protein = resolve_input_protein(
        input_type=input_type,
        value=value,
        cache_dir=settings.cache_dir,
        pdb_chain_hint=preferred_chain,
        offline_only=settings.offline_demo,
    )
    structure = resolve_structure(
        protein=protein,
        cache_dir=settings.cache_dir,
        preferred_chain=preferred_chain,
        uploaded_structure_path=up_path,
        offline_only=settings.offline_demo,
    )
    mapping = build_sequence_structure_mapping(
        protein=protein,
        structure=structure,
        cache_dir=settings.cache_dir,
        offline_only=settings.offline_demo,
    )
    lig_summary = _summarize_structure_ligands(structure)
    mcsa_cnt = (
        len(_fetch_mcsa_residues(protein.uniprot_accession, settings.cache_dir, offline_only=True))
        if protein.uniprot_accession
        else 0
    )
    unp_cnt = (
        len(_extract_uniprot_functional_features(protein.uniprot_accession, settings.cache_dir))
        if protein.uniprot_accession
        else 0
    )

    return {
        "protein": asdict(protein),
        "structure": structure.to_dict(),
        "mapping": mapping.to_summary_dict(),
        "mapping_residues": [asdict(r) for r in mapping.residues],
        "ligand_context": lig_summary,
        "annotation_counts": {
            "mcsa_curated_residues": mcsa_cnt,
            "uniprot_functional_positions": unp_cnt,
        },
        "provenance": {
            "structure_license": _structure_license_note(structure.structure_source),
            "uniprot_license": "UniProtKB (CC BY 4.0)" if protein.uniprot_accession else None,
        },
        "disclaimer": STABILITY_NOT_ACTIVITY_DISCLAIMER,
    }


def _run_thermompnn_single(
    settings: Settings,
    db: Session,
    protein: Any,
    structure: Any,
    resolved_mut: Any,
) -> tuple[dict[str, Any], bool]:
    model_version = _thermompnn_model_version(settings)
    mut_key = f"{resolved_mut.chain_id}:{resolved_mut.coord_0idx}:{resolved_mut.wt_aa}->{resolved_mut.mut_aa}"
    cache_key = build_prediction_cache_key(
        normalized_sequence=protein.normalized_sequence,
        selected_structure_hash=structure.file_sha256 or "",
        model_name="thermompnn",
        model_version=model_version,
        preprocessing_version=settings.preprocessing_version,
        mutation_key=mut_key,
    )
    cached = get_cached_prediction(db, cache_key)
    if cached is not None:
        return cached, True

    tm_cfg = ThermoMPNNConfig(
        python_executable=settings.thermompnn_python,
        repo_dir=settings.thermompnn_repo_dir,
        checkpoint_path=settings.thermompnn_checkpoint,
    )
    raw_res = run_thermompnn(
        config=tm_cfg,
        pdb_path=Path(structure.chain_pdb_path),
        chain_id=structure.selected_chain or "A",
        mode="list",
        mutations=[
            {
                "position_0idx": resolved_mut.coord_0idx,
                "auth_seq_id": resolved_mut.auth_seq_id,
                "ins_code": resolved_mut.ins_code,
                "wildtype": resolved_mut.wt_aa,
                "mutation": resolved_mut.mut_aa,
            }
        ],
    )
    pred_row = raw_res["predictions"][0]
    payload = {
        "model_name": "ThermoMPNN",
        "repo_commit": raw_res["repo_commit"],
        "checkpoint_sha256": raw_res["checkpoint_sha256"],
        "model_version": model_version,
        "input_mode": "monomer_chain_pdb_exported_from_" + structure.structure_source,
        "ddg_raw": pred_row["ddg_raw"],
        "source_sign_multiplier": pred_row["source_sign_multiplier"],
        "ddg_enzystab_kcal_mol": pred_row["ddg_enzystab_kcal_mol"],
        "unit": "kcal/mol",
        "sign_convention": "negative_is_stabilizing (< -0.5 Stabilizing; [-0.5, +0.5] Neutral; > +0.5 Destabilizing)",
        "stability_class": pred_row["stability_class"],
        "device": raw_res["device"],
        "timings": raw_res["timings"],
    }
    put_cached_prediction(
        db=db,
        cache_key=cache_key,
        model_name="thermompnn",
        model_version=model_version,
        preprocessing_version=settings.preprocessing_version,
        payload=payload,
    )
    return payload, False


def _run_spurs_single(
    settings: Settings,
    db: Session,
    protein: Any,
    structure: Any,
    resolved_mut: Any,
) -> tuple[dict[str, Any], bool]:
    model_version = _spurs_model_version(settings)
    mut_key = f"{resolved_mut.chain_id}:{resolved_mut.coord_0idx}:{resolved_mut.wt_aa}->{resolved_mut.mut_aa}"
    cache_key = build_prediction_cache_key(
        normalized_sequence=protein.normalized_sequence,
        selected_structure_hash=structure.file_sha256 or "",
        model_name="spurs",
        model_version=model_version,
        preprocessing_version=settings.preprocessing_version,
        mutation_key=mut_key,
    )
    cached = get_cached_prediction(db, cache_key)
    if cached is not None:
        return cached, True

    sp_cfg = SPURSConfig(
        python_executable=settings.spurs_python,
        repo_dir=settings.spurs_repo_dir,
        hf_repo_id=settings.spurs_hf_repo_id,
    )
    raw_res = run_spurs_batch(
        config=sp_cfg,
        jobs=[
            {
                "job_id": "single",
                "pdb_path": str(structure.chain_pdb_path),
                "chain_id": structure.selected_chain or "A",
                "mode": "list",
                "mutations": [
                    {
                        "position_0idx": resolved_mut.coord_0idx,
                        "auth_seq_id": resolved_mut.auth_seq_id,
                        "ins_code": resolved_mut.ins_code,
                        "wildtype": resolved_mut.wt_aa,
                        "mutation": resolved_mut.mut_aa,
                    }
                ],
            }
        ],
    )
    job = raw_res["jobs"][0]
    if job.get("status") != "ok" or not job.get("predictions"):
        raise RuntimeError(f"SPURS inference failed: {job.get('error')}")
    pred_row = job["predictions"][0]
    payload = {
        "model_name": "SPURS",
        "repo_commit": raw_res["repo_commit"],
        "checkpoint_sha256": raw_res["checkpoint_sha256"],
        "model_version": model_version,
        "input_mode": "monomer_chain_pdb_exported_from_" + structure.structure_source,
        "ddg_raw": pred_row["ddg_raw"],
        "source_sign_multiplier": pred_row["source_sign_multiplier"],
        "ddg_enzystab_kcal_mol": pred_row["ddg_enzystab_kcal_mol"],
        "unit": "kcal/mol",
        "sign_convention": "negative_is_stabilizing (< -0.5 Stabilizing; [-0.5, +0.5] Neutral; > +0.5 Destabilizing)",
        "stability_class": pred_row["stability_class"],
        "device": raw_res["device"],
        "timings": raw_res["timings"],
    }
    put_cached_prediction(
        db=db,
        cache_key=cache_key,
        model_name="spurs",
        model_version=model_version,
        preprocessing_version=settings.preprocessing_version,
        payload=payload,
    )
    return payload, False


def _lookup_demo_single_row(
    settings: Settings,
    uniprot_accession: str | None,
    sequence_hash: str,
    mutation_code: str,
) -> dict[str, Any] | None:
    """In offline_demo mode, inspect precomputed fixture scan JSONs before calling subprocesses."""
    manifest_p = settings.demo_fixtures_dir / "manifest.json"
    if not manifest_p.exists():
        return None
    manifest = json.loads(manifest_p.read_text(encoding="utf-8"))
    for fx in manifest.get("fixtures", []):
        if fx.get("sequence_hash") == sequence_hash or (
            uniprot_accession and str(fx.get("uniprot_accession") or "").upper() == uniprot_accession.upper()
        ):
            scan_p = settings.demo_fixtures_dir / fx["scan_results_file"]
            if not scan_p.exists():
                continue
            scan_data = json.loads(scan_p.read_text(encoding="utf-8"))
            for row in scan_data.get("results", []):
                if str(row.get("mutation")).upper() == mutation_code.upper():
                    return row
    return None


def run_single_mutation_pipeline(
    settings: Settings,
    db: Session,
    input_type: str,
    value: str,
    mutation: str,
    numbering_reference: str = "input_sequence",
    chain_id: str | None = None,
    auth_seq_id: int | None = None,
    ins_code: str = "",
    uploaded_structure_path: str | None = None,
    upload_id: str | None = None,
    model_name: str = "both",
) -> dict[str, Any]:
    seed_offline_cache_from_demo(settings)
    up_path = resolve_uploaded_path(settings, uploaded_structure_path, upload_id)
    run_id = f"run_{uuid.uuid4().hex[:12]}"
    created_at = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    protein = resolve_input_protein(
        input_type=input_type,
        value=value,
        cache_dir=settings.cache_dir,
        pdb_chain_hint=chain_id,
        offline_only=settings.offline_demo,
    )
    structure = resolve_structure(
        protein=protein,
        cache_dir=settings.cache_dir,
        preferred_chain=chain_id,
        uploaded_structure_path=up_path,
        offline_only=settings.offline_demo,
    )
    mapping = build_sequence_structure_mapping(
        protein=protein,
        structure=structure,
        cache_dir=settings.cache_dir,
        offline_only=settings.offline_demo,
    )
    resolved_mut = resolve_mutation(
        mapping=mapping,
        mutation=mutation,
        numbering_reference=numbering_reference,
        chain_id=chain_id,
        auth_seq_id=auth_seq_id,
        ins_code=ins_code,
    )

    descriptors = compute_structural_descriptors(structure=structure, mutation=resolved_mut)
    catalytic = build_catalytic_context(
        protein=protein,
        structure=structure,
        mapping=mapping,
        mutation=resolved_mut,
        descriptors=descriptors,
        cache_dir=settings.cache_dir,
        offline_only=settings.offline_demo,
    )

    predictions_by_model: dict[str, Any] = {}
    primary_prediction: dict[str, Any] | None = None
    status = "completed"
    cache_hit = False
    limitations: list[str] = [
        STABILITY_NOT_ACTIVITY_DISCLAIMER,
        "Predicted ΔΔG is a computational hypothesis; experimental validation is required.",
    ]

    if structure.structure_source == "none" or not structure.chain_pdb_path:
        status = "blocked_no_structure"
        limitations.append(
            "No 3D coordinates available. Structure-dependent predictors (SPURS, ThermoMPNN) were skipped rather than silently run without coordinates."
        )
    elif mapping.mapping_status != "OK":
        status = "blocked_ambiguous_mapping"
        limitations.append(
            "Sequence-to-structure alignment failed identity/coverage threshold; structure-dependent predictions blocked."
        )
    elif not resolved_mut.has_coordinates or resolved_mut.coord_0idx is None:
        status = "blocked_missing_site_coordinates"
        limitations.append(
            f"Target mutation site {resolved_mut.submitted_notation} lacks coordinates in the selected structure."
        )
    else:
        want_th = model_name in {"both", "thermompnn"}
        want_sp = model_name in {"both", "spurs"}

        # Check offline demo precomputed row first when in offline_demo mode
        demo_row = (
            _lookup_demo_single_row(
                settings,
                protein.uniprot_accession,
                protein.sequence_hash,
                f"{resolved_mut.wt_aa}{resolved_mut.input_pos}{resolved_mut.mut_aa}",
            )
            if settings.offline_demo
            else None
        )

        th_hit = False
        sp_hit = False
        if want_th:
            if demo_row and demo_row.get("pred_thermompnn") is not None:
                predictions_by_model["thermompnn"] = {
                    "model_name": "ThermoMPNN",
                    "repo_commit": "370f76ec2bd929f7425e311d8df04a0d094990f",
                    "model_version": _thermompnn_model_version(settings),
                    "ddg_raw": demo_row["pred_thermompnn"],
                    "source_sign_multiplier": 1.0,
                    "ddg_enzystab_kcal_mol": float(demo_row["pred_thermompnn"]),
                    "unit": "kcal/mol",
                    "stability_class": demo_row["thermompnn_class"],
                    "from_offline_demo_fixture": True,
                }
                th_hit = True
            elif settings.thermompnn_python.exists() and settings.thermompnn_checkpoint.exists():
                p_th, th_hit = _run_thermompnn_single(settings, db, protein, structure, resolved_mut)
                predictions_by_model["thermompnn"] = p_th

        if want_sp:
            if demo_row and demo_row.get("pred_spurs") is not None:
                predictions_by_model["spurs"] = {
                    "model_name": "SPURS",
                    "repo_commit": "70cbb99af5cdf1f6da392389aaf93fd245610efb",
                    "model_version": _spurs_model_version(settings),
                    "ddg_raw": demo_row["pred_spurs"],
                    "source_sign_multiplier": 1.0,
                    "ddg_enzystab_kcal_mol": float(demo_row["pred_spurs"]),
                    "unit": "kcal/mol",
                    "stability_class": demo_row["spurs_class"],
                    "from_offline_demo_fixture": True,
                }
                sp_hit = True
            elif settings.spurs_python.exists() and settings.spurs_repo_dir.exists():
                try:
                    p_sp, sp_hit = _run_spurs_single(settings, db, protein, structure, resolved_mut)
                    predictions_by_model["spurs"] = p_sp
                except Exception as exc:
                    limitations.append(f"SPURS execution skipped/unavailable: {exc}")

        cache_hit = bool((want_th and th_hit) or (want_sp and sp_hit))
        if "thermompnn" in predictions_by_model:
            primary_prediction = predictions_by_model["thermompnn"]
        elif "spurs" in predictions_by_model:
            primary_prediction = predictions_by_model["spurs"]

    sp_val = (predictions_by_model.get("spurs") or {}).get("ddg_enzystab_kcal_mol")
    th_val = (predictions_by_model.get("thermompnn") or {}).get("ddg_enzystab_kcal_mol")
    nearest_id, esm_dist = lookup_sequence_ood_signals(settings, protein.uniprot_accession, protein.sequence_hash)
    uncertainty_bundle = build_uncertainty_bundle(
        settings=settings,
        spurs_ddg=float(sp_val) if sp_val is not None else None,
        thermompnn_ddg=float(th_val) if th_val is not None else None,
        has_coordinates=bool(resolved_mut.has_coordinates),
        mapping_status=mapping.mapping_status,
        structure_source=structure.structure_source,
        local_plddt=descriptors.local_plddt,
        nearest_train_seq_id=nearest_id,
        esm2_cosine_dist=esm_dist,
        catalytic_summary=catalytic.to_dict(),
    )

    if structure.structure_source == "alphafold_db":
        limitations.append(
            "Prediction uses an AlphaFold DB predicted monomer structure; inspect local pLDDT confidence."
        )

    result = {
        "run_id": run_id,
        "created_at": created_at,
        "status": status,
        "cache_hit": cache_hit,
        "preprocessing_version": settings.preprocessing_version,
        "protein": {
            "input_type": protein.input_type,
            "raw_input": protein.raw_input,
            "uniprot_accession": protein.uniprot_accession,
            "protein_name": protein.protein_name,
            "organism": protein.organism,
            "ec_numbers": protein.ec_numbers,
            "sequence_length": len(protein.normalized_sequence),
            "sequence_hash": protein.sequence_hash,
        },
        "structure": structure.to_dict(),
        "mapping": mapping.to_summary_dict(),
        "mutation": resolved_mut.to_dict(),
        "prediction": primary_prediction,
        "predictions_by_model": predictions_by_model,
        "uncertainty": uncertainty_bundle,
        "structural_descriptors": descriptors.to_dict(),
        "catalytic_context": catalytic.to_dict(),
        "scientific_limitations": limitations,
        "citations": [
            "SPURS: Lu et al. / luo-group/SPURS (MIT License)",
            "ThermoMPNN: Dieckhaus et al., PNAS 2024 (10.1073/pnas.2314853121, MIT License)",
            "Biotite: Kunzmann et al., BMC Bioinformatics 2018",
            "M-CSA: Ribeiro et al., Nucleic Acids Research (EMBL-EBI)",
            "UniProtKB: The UniProt Consortium (CC BY 4.0)",
        ],
    }

    db.add(
        PredictionRunRecord(
            run_id=run_id,
            input_type=protein.input_type,
            raw_input=protein.raw_input[:500],
            uniprot_accession=protein.uniprot_accession,
            sequence_hash=protein.sequence_hash,
            structure_source=structure.structure_source,
            structure_id=structure.structure_id,
            chain_id=structure.selected_chain,
            assembly_type=structure.assembly_type,
            submitted_mutation=resolved_mut.submitted_notation,
            numbering_reference=numbering_reference,
            model_name=model_name,
            model_version=_thermompnn_model_version(settings),
            ddg_enzystab_kcal_mol=primary_prediction["ddg_enzystab_kcal_mol"] if primary_prediction else None,
            stability_class=primary_prediction["stability_class"] if primary_prediction else None,
            status=status,
            cache_hit=1 if cache_hit else 0,
            result_json=json.dumps(result),
        )
    )
    db.commit()
    return result
