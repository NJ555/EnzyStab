"""End-to-end single-enzyme, single-mutation orchestration service (Phase 2 vertical slice)."""

from __future__ import annotations

import datetime as dt
import hashlib
import json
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
from ml.adapters.thermompnn_adapter import ThermoMPNNConfig, run_thermompnn
from ml.structure.annotations import STABILITY_NOT_ACTIVITY_DISCLAIMER, build_catalytic_context
from ml.structure.descriptors import compute_structural_descriptors
from ml.structure.mapping import build_sequence_structure_mapping, resolve_mutation
from ml.structure.resolver import resolve_input_protein, resolve_structure


def _thermompnn_model_version(settings: Settings) -> str:
    ckpt = settings.thermompnn_checkpoint
    if ckpt.exists():
        h = hashlib.sha256(ckpt.read_bytes()).hexdigest()[:12]
        return f"370f76ec2bd:ckpt_{h}"
    return "370f76ec2bd:unavailable"


def resolve_protein_and_structure(
    settings: Settings,
    input_type: str,
    value: str,
    preferred_chain: str | None = None,
    uploaded_structure_path: str | None = None,
) -> dict[str, Any]:
    protein = resolve_input_protein(
        input_type=input_type,
        value=value,
        cache_dir=settings.cache_dir,
        pdb_chain_hint=preferred_chain,
    )
    structure = resolve_structure(
        protein=protein,
        cache_dir=settings.cache_dir,
        preferred_chain=preferred_chain,
        uploaded_structure_path=Path(uploaded_structure_path) if uploaded_structure_path else None,
        offline_only=settings.offline_demo,
    )
    mapping = build_sequence_structure_mapping(
        protein=protein,
        structure=structure,
        cache_dir=settings.cache_dir,
    )
    return {
        "protein": asdict(protein),
        "structure": structure.to_dict(),
        "mapping": mapping.to_summary_dict(),
        "disclaimer": STABILITY_NOT_ACTIVITY_DISCLAIMER,
    }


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
    model_name: str = "thermompnn",
) -> dict[str, Any]:
    run_id = f"run_{uuid.uuid4().hex[:12]}"
    created_at = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    protein = resolve_input_protein(
        input_type=input_type,
        value=value,
        cache_dir=settings.cache_dir,
        pdb_chain_hint=chain_id,
    )
    structure = resolve_structure(
        protein=protein,
        cache_dir=settings.cache_dir,
        preferred_chain=chain_id,
        uploaded_structure_path=Path(uploaded_structure_path) if uploaded_structure_path else None,
        offline_only=settings.offline_demo,
    )
    mapping = build_sequence_structure_mapping(
        protein=protein,
        structure=structure,
        cache_dir=settings.cache_dir,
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

    model_version = _thermompnn_model_version(settings)
    prediction_payload: dict[str, Any] | None = None
    status = "completed"
    cache_hit = False
    limitations: list[str] = [
        STABILITY_NOT_ACTIVITY_DISCLAIMER,
        "Predicted ΔΔG is a computational hypothesis; experimental validation is required.",
    ]

    if structure.structure_source == "none" or not structure.chain_pdb_path:
        status = "blocked_no_structure"
        limitations.append(
            "No 3D coordinates available. Structure-dependent model (ThermoMPNN) was skipped rather than silently run without coordinates."
        )
    elif mapping.mapping_status != "OK":
        status = "blocked_ambiguous_mapping"
        limitations.append(
            "Sequence-to-structure alignment failed identity/coverage threshold; structure-dependent prediction blocked."
        )
    elif not resolved_mut.has_coordinates or resolved_mut.coord_0idx is None:
        status = "blocked_missing_site_coordinates"
        limitations.append(
            f"Target mutation site {resolved_mut.submitted_notation} lacks coordinates in the selected structure."
        )
    else:
        mut_key = f"{resolved_mut.chain_id}:{resolved_mut.coord_0idx}:{resolved_mut.wt_aa}->{resolved_mut.mut_aa}"
        cache_key = build_prediction_cache_key(
            normalized_sequence=protein.normalized_sequence,
            selected_structure_hash=structure.file_sha256 or "",
            model_name=model_name,
            model_version=model_version,
            preprocessing_version=settings.preprocessing_version,
            mutation_key=mut_key,
        )
        cached = get_cached_prediction(db, cache_key)
        if cached is not None:
            prediction_payload = cached
            cache_hit = True
        else:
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
            prediction_payload = {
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
                model_name=model_name,
                model_version=model_version,
                preprocessing_version=settings.preprocessing_version,
                payload=prediction_payload,
            )

    if structure.structure_source == "alphafold_db":
        limitations.append(
            "Prediction uses an AlphaFold DB predicted monomer structure; local pLDDT confidence should be inspected."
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
        "prediction": prediction_payload,
        "structural_descriptors": descriptors.to_dict(),
        "catalytic_context": catalytic.to_dict(),
        "scientific_limitations": limitations,
        "citations": [
            "ThermoMPNN: Dieckhaus et al., PNAS 2024 (10.1073/pnas.2314853121)",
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
            numbering_reference=resolved_mut.numbering_reference,
            model_name=model_name,
            model_version=model_version,
            ddg_enzystab_kcal_mol=prediction_payload["ddg_enzystab_kcal_mol"] if prediction_payload else None,
            stability_class=prediction_payload["stability_class"] if prediction_payload else None,
            status=status,
            cache_hit=1 if cache_hit else 0,
            result_json=json.dumps(result),
        )
    )
    db.commit()
    return result
