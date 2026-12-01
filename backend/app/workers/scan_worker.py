"""Persistent SQLite WAL background worker & orchestration for EnzyStab scan jobs (PRD §13.2).

Designed to run as a separate lightweight process (`python -m backend.app.workers.scan_worker`)
polling the `scan_jobs` SQLite table in WAL mode so heavy scans survive API restarts.
Also exposes `enqueue_scan_job` and `process_one_queued_job` for API and integration testing.
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import sys
import time
import uuid
from dataclasses import asdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from sqlalchemy import select
from sqlalchemy.orm import Session

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from backend.app.core.config import Settings, get_settings
from backend.app.core.database import ScanJobRecord, get_session_factory
from backend.app.schemas.api import ScanPredictionRequest
from backend.app.services.calibration_service import (
    get_calibrators,
    lookup_sequence_ood_signals,
)
from backend.app.services.pipeline_service import (
    _spurs_model_version,
    _thermompnn_model_version,
    resolve_uploaded_path,
    seed_offline_cache_from_demo,
)
from ml.adapters.spurs_adapter import SPURSConfig, run_spurs_batch
from ml.adapters.thermompnn_adapter import ThermoMPNNConfig, run_thermompnn_batch
from ml.calibration.uncertainty import assess_ood_and_abstention, compute_disagreement_summary
from ml.evaluation.catalytic_audit import enrich_dataframe_with_catalytic_context
from ml.evaluation.prioritization import build_triage_tags, pareto_frontier_view
from ml.models.sign_conventions import classify_ddg
from ml.structure.annotations import STABILITY_NOT_ACTIVITY_DISCLAIMER
from ml.structure.descriptors import compute_descriptors_batch
from ml.structure.mapping import build_sequence_structure_mapping, resolve_mutation
from ml.structure.resolver import resolve_input_protein, resolve_structure


STANDARD_AAS = list("ACDEFGHIKLMNPQRSTVWY")


def _select_target_positions(
    req: ScanPredictionRequest,
    mapping: Any,
    seq_len: int,
) -> list[int]:
    if req.scan_mode == "site_saturation":
        if req.numbering_reference == "pdb_author":
            if req.auth_seq_id is None or not req.chain_id:
                raise ValueError("pdb_author site_saturation requires chain_id and auth_seq_id.")
            matches = [
                r.input_pos
                for r in mapping.residues
                if r.chain_id == req.chain_id
                and r.auth_seq_id == req.auth_seq_id
                and r.ins_code.strip() == req.ins_code.strip()
                and r.input_pos is not None
            ]
            if not matches:
                raise ValueError(f"PDB residue {req.chain_id}:{req.auth_seq_id}{req.ins_code} not found in mapping.")
            return [int(matches[0])]
        if req.position is None or req.position < 1 or req.position > seq_len:
            raise ValueError(f"position must be between 1 and {seq_len} for site_saturation.")
        if req.numbering_reference == "canonical_uniprot":
            matches = [r.input_pos for r in mapping.residues if r.canonical_pos == req.position and r.input_pos is not None]
            if not matches:
                raise ValueError(f"Canonical position {req.position} does not map to input sequence.")
            return [int(matches[0])]
        return [int(req.position)]

    if req.scan_mode == "range":
        s = req.start_pos or 1
        e = req.end_pos or seq_len
        if s < 1 or e > seq_len or s > e:
            raise ValueError(f"Invalid range [{s}, {e}] for sequence length {seq_len}.")
        return list(range(s, e + 1))

    if req.scan_mode == "full_chain":
        return list(range(1, seq_len + 1))

    raise ValueError(f"Unsupported scan_mode: {req.scan_mode!r}")


def enqueue_scan_job(
    settings: Settings,
    db: Session,
    req: ScanPredictionRequest,
) -> dict[str, Any]:
    """Validate inputs, pre-count target variants, and insert a durable queued job in SQLite WAL."""
    seed_offline_cache_from_demo(settings)
    up_path = resolve_uploaded_path(settings, req.uploaded_structure_path, req.upload_id)
    protein = resolve_input_protein(
        input_type=req.input_type,
        value=req.value,
        cache_dir=settings.cache_dir,
        pdb_chain_hint=req.chain_id,
        offline_only=settings.offline_demo,
    )
    structure = resolve_structure(
        protein=protein,
        cache_dir=settings.cache_dir,
        preferred_chain=req.chain_id,
        uploaded_structure_path=up_path,
        offline_only=settings.offline_demo,
    )
    mapping = build_sequence_structure_mapping(
        protein=protein,
        structure=structure,
        cache_dir=settings.cache_dir,
        offline_only=settings.offline_demo,
    )
    positions = _select_target_positions(req, mapping, len(protein.normalized_sequence))
    total_variants = len(positions) * 19
    est_seconds = round(1.0 + (8.0 if req.model_mode in {"both", "spurs"} else 0.0) + 0.002 * total_variants, 1)

    job_id = f"job_{uuid.uuid4().hex[:12]}"
    now = dt.datetime.now(dt.timezone.utc)
    req_payload = req.model_dump()
    req_payload["_resolved_positions"] = positions
    req_payload["_resolved_upload_path"] = str(up_path) if up_path else None

    queue_status = "queued"
    error_code = None
    error_msg = None
    if structure.structure_source == "none" or not structure.chain_pdb_path:
        queue_status = "blocked"
        error_code = "NO_3D_STRUCTURE"
        error_msg = "No 3D coordinates resolved; structure-dependent scan predictors cannot run without coordinates."
    elif mapping.mapping_status != "OK":
        queue_status = "blocked"
        error_code = "AMBIGUOUS_MAPPING"
        error_msg = f"Mapping status {mapping.mapping_status}; scan blocked rather than shifting indices silently."

    rec = ScanJobRecord(
        job_id=job_id,
        job_type=req.scan_mode,
        queue_status=queue_status,
        created_at=now,
        updated_at=now,
        progress_pct=0.0 if queue_status == "queued" else 100.0,
        total_variants=total_variants,
        completed_variants=0,
        failed_variants=total_variants if queue_status == "blocked" else 0,
        uniprot_accession=protein.uniprot_accession,
        protein_name=protein.protein_name,
        sequence_hash=protein.sequence_hash,
        structure_source=structure.structure_source,
        structure_id=structure.structure_id,
        chain_id=structure.selected_chain,
        error_code=error_code,
        error_message=error_msg,
        request_json=json.dumps(req_payload),
        summary_json=json.dumps(
            {
                "protein": asdict(protein),
                "structure": structure.to_dict(),
                "mapping": mapping.to_summary_dict(),
                "estimated_cpu_seconds": est_seconds,
                "disclaimer": STABILITY_NOT_ACTIVITY_DISCLAIMER,
            }
        ),
    )
    db.add(rec)
    db.commit()

    return {
        "job_id": job_id,
        "queue_status": queue_status,
        "scan_mode": req.scan_mode,
        "model_mode": req.model_mode,
        "total_variants": total_variants,
        "estimated_cpu_seconds": est_seconds,
        "status_url": f"/api/v1/jobs/{job_id}",
        "results_url": f"/api/v1/jobs/{job_id}/results",
        "error_message": error_msg,
        "disclaimer": STABILITY_NOT_ACTIVITY_DISCLAIMER,
    }


def _find_demo_scan_results(
    settings: Settings,
    uniprot_accession: str | None,
    sequence_hash: str,
) -> dict[str, Any] | None:
    manifest_p = settings.demo_fixtures_dir / "manifest.json"
    if not manifest_p.exists():
        return None
    manifest = json.loads(manifest_p.read_text(encoding="utf-8"))
    for fx in manifest.get("fixtures", []):
        if fx.get("sequence_hash") == sequence_hash or (
            uniprot_accession and str(fx.get("uniprot_accession") or "").upper() == uniprot_accession.upper()
        ):
            p = settings.demo_fixtures_dir / fx["scan_results_file"]
            if p.exists():
                return json.loads(p.read_text(encoding="utf-8"))
    return None


def _execute_scan_job(settings: Settings, db: Session, job: ScanJobRecord) -> None:
    req_data = json.loads(job.request_json)
    positions: list[int] = [int(x) for x in req_data.get("_resolved_positions", [])]
    up_raw = req_data.get("_resolved_upload_path")
    up_path = Path(up_raw) if up_raw else None
    model_mode = str(req_data.get("model_mode", "both"))

    seed_offline_cache_from_demo(settings)
    protein = resolve_input_protein(
        input_type=req_data["input_type"],
        value=req_data["value"],
        cache_dir=settings.cache_dir,
        pdb_chain_hint=req_data.get("chain_id"),
        offline_only=settings.offline_demo,
    )
    structure = resolve_structure(
        protein=protein,
        cache_dir=settings.cache_dir,
        preferred_chain=req_data.get("chain_id"),
        uploaded_structure_path=up_path,
        offline_only=settings.offline_demo,
    )
    mapping = build_sequence_structure_mapping(
        protein=protein,
        structure=structure,
        cache_dir=settings.cache_dir,
        offline_only=settings.offline_demo,
    )
    pos_to_row = {r.input_pos: r for r in mapping.residues if r.input_pos is not None}

    # Pre-screen variants cleanly, tracking failed/unmapped variants explicitly!
    mut_objs = []
    mut_reqs = []
    failed_variants_detail: list[dict[str, str]] = []

    for pos in positions:
        mrow = pos_to_row.get(pos)
        wt = protein.normalized_sequence[pos - 1]
        if wt not in STANDARD_AAS:
            for mt in STANDARD_AAS:
                if mt != wt:
                    failed_variants_detail.append({"mutation": f"{wt}{pos}{mt}", "reason": f"non_standard_wt_{wt}"})
            continue
        if mrow is None or not mrow.has_coordinates or mrow.auth_seq_id is None:
            for mt in STANDARD_AAS:
                if mt != wt:
                    failed_variants_detail.append({"mutation": f"{wt}{pos}{mt}", "reason": "missing_structure_coordinates"})
            continue
        if mrow.struct_aa and mrow.struct_aa != wt:
            for mt in STANDARD_AAS:
                if mt != wt:
                    failed_variants_detail.append(
                        {"mutation": f"{wt}{pos}{mt}", "reason": f"structure_residue_mismatch:{mrow.struct_aa}!={wt}"}
                    )
            continue

        for mt in STANDARD_AAS:
            if mt == wt:
                continue
            mcode = f"{wt}{pos}{mt}"
            try:
                rmut = resolve_mutation(mapping, mcode, numbering_reference="input_sequence")
                mut_objs.append(rmut)
                mut_reqs.append(
                    {
                        "position_0idx": rmut.coord_0idx,
                        "auth_seq_id": int(rmut.auth_seq_id),
                        "ins_code": rmut.ins_code.strip(),
                        "wildtype": wt,
                        "mutation": mt,
                        "record_id": mcode,
                    }
                )
            except Exception as exc:
                failed_variants_detail.append({"mutation": mcode, "reason": str(exc)})

    job.progress_pct = 20.0
    job.updated_at = dt.datetime.now(dt.timezone.utc)
    db.commit()

    # Check offline demo precomputed fixture slice
    demo_payload = (
        _find_demo_scan_results(settings, protein.uniprot_accession, protein.sequence_hash)
        if settings.offline_demo
        else None
    )

    if demo_payload is not None and mut_reqs:
        pos_set = set(positions)
        sliced = [r for r in demo_payload.get("results", []) if int(r["position_1idx"]) in pos_set]
        if sliced:
            final_df = pd.DataFrame(sliced)
            # Recompute Pareto frontier cleanly over the sliced subset
            if "pareto_rank" in final_df.columns:
                final_df = pareto_frontier_view(final_df)
            results_list = final_df.replace({np.nan: None}).to_dict(orient="records")
            out_dir = settings.reports_dir / "jobs"
            out_dir.mkdir(parents=True, exist_ok=True)
            res_path = out_dir / f"{job.job_id}_results.json"
            payload = {
                "job_id": job.job_id,
                "preprocessing_version": settings.preprocessing_version,
                "from_offline_demo_fixture": True,
                "protein": {
                    "input_type": protein.input_type,
                    "uniprot_accession": protein.uniprot_accession,
                    "protein_name": protein.protein_name,
                    "organism": protein.organism,
                    "ec_numbers": protein.ec_numbers,
                    "sequence_length": len(protein.normalized_sequence),
                    "sequence_hash": protein.sequence_hash,
                },
                "structure": structure.to_dict(),
                "mapping": mapping.to_summary_dict(),
                "model_versions": {
                    "spurs": _spurs_model_version(settings),
                    "thermompnn": _thermompnn_model_version(settings),
                },
                "total_variants": job.total_variants,
                "completed_variants": len(results_list),
                "failed_variants": len(failed_variants_detail),
                "failed_variants_detail": failed_variants_detail,
                "results": results_list,
                "disclaimer": STABILITY_NOT_ACTIVITY_DISCLAIMER,
            }
            res_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
            job.queue_status = "completed"
            job.progress_pct = 100.0
            job.completed_variants = len(results_list)
            job.failed_variants = len(failed_variants_detail)
            job.results_path = str(res_path)
            job.updated_at = dt.datetime.now(dt.timezone.utc)
            db.commit()
            return

    sp_lookup: dict[tuple[int, str, str], float] = {}
    th_lookup: dict[tuple[int, str, str], float] = {}

    if mut_reqs:
        want_th = model_mode in {"both", "thermompnn"} and settings.thermompnn_python.exists()
        want_sp = model_mode in {"both", "spurs"} and settings.spurs_python.exists()

        if want_th:
            th_res = run_thermompnn_batch(
                ThermoMPNNConfig(
                    python_executable=settings.thermompnn_python,
                    repo_dir=settings.thermompnn_repo_dir,
                    checkpoint_path=settings.thermompnn_checkpoint,
                ),
                [
                    {
                        "job_id": job.job_id,
                        "pdb_path": str(structure.chain_pdb_path),
                        "chain_id": structure.selected_chain or "A",
                        "mode": "list",
                        "mutations": mut_reqs,
                    }
                ],
            )["jobs"][0]
            if th_res.get("status") != "ok":
                raise RuntimeError(f"ThermoMPNN scan failed: {th_res.get('error')}")
            for p in th_res["predictions"]:
                th_lookup[(int(p["auth_seq_id"]), str(p.get("ins_code") or "").strip(), str(p["mutation"]))] = float(
                    p["ddg_enzystab_kcal_mol"]
                )

        job.progress_pct = 55.0
        job.updated_at = dt.datetime.now(dt.timezone.utc)
        db.commit()

        if want_sp:
            sp_res = run_spurs_batch(
                SPURSConfig(
                    python_executable=settings.spurs_python,
                    repo_dir=settings.spurs_repo_dir,
                    hf_repo_id=settings.spurs_hf_repo_id,
                ),
                [
                    {
                        "job_id": job.job_id,
                        "pdb_path": str(structure.chain_pdb_path),
                        "chain_id": structure.selected_chain or "A",
                        "mode": "list",
                        "mutations": mut_reqs,
                    }
                ],
            )["jobs"][0]
            if sp_res.get("status") != "ok":
                raise RuntimeError(f"SPURS scan failed: {sp_res.get('error')}")
            for p in sp_res["predictions"]:
                sp_lookup[(int(p["auth_seq_id"]), str(p.get("ins_code") or "").strip(), str(p["mutation"]))] = float(
                    p["ddg_enzystab_kcal_mol"]
                )

    job.progress_pct = 80.0
    job.updated_at = dt.datetime.now(dt.timezone.utc)
    db.commit()

    # Compute descriptors & E3 catalytic/ligand/interface enrichment
    descs = compute_descriptors_batch(structure, mut_objs) if mut_objs else []
    scan_rows: list[dict[str, Any]] = []
    for rmut, d in zip(mut_objs, descs):
        key = (int(rmut.auth_seq_id), rmut.ins_code.strip(), rmut.mut_aa)
        sp_val = sp_lookup.get(key)
        th_val = th_lookup.get(key)
        if sp_val is None and th_val is None:
            failed_variants_detail.append(
                {"mutation": f"{rmut.wt_aa}{rmut.input_pos}{rmut.mut_aa}", "reason": "no_predictor_output"}
            )
            continue
        scan_rows.append(
            {
                "uniprot_kb": protein.uniprot_accession,
                "seq_sha256": protein.sequence_hash,
                "wt_sequence": protein.normalized_sequence,
                "mutation": f"{rmut.wt_aa}{rmut.input_pos}{rmut.mut_aa}",
                "position_1idx": int(rmut.input_pos),
                "canonical_pos": rmut.canonical_pos,
                "wt_aa": rmut.wt_aa,
                "mut_aa": rmut.mut_aa,
                "structure_source": structure.structure_source,
                "structure_id": structure.structure_id,
                "selected_chain": structure.selected_chain,
                "assembly_type": structure.assembly_type,
                "chain_pdb_path": structure.chain_pdb_path,
                "auth_seq_id": int(rmut.auth_seq_id),
                "ins_code": rmut.ins_code,
                "has_coordinates": True,
                "mapping_status": mapping.mapping_status,
                "resolution_angstrom": structure.resolution_angstrom,
                "plddt_mean": structure.plddt_mean,
                "pred_spurs": sp_val if sp_val is not None else np.nan,
                "pred_thermompnn": th_val if th_val is not None else np.nan,
                "spurs_class": classify_ddg(sp_val).value if sp_val is not None else None,
                "thermompnn_class": classify_ddg(th_val).value if th_val is not None else None,
                "rsasa_chain": d.rsasa_chain,
                "rsasa_assembly": d.rsasa_assembly,
                "delta_rsasa_interface": d.delta_rsasa_interface,
                "possible_oligomer_interface_flag": d.possible_oligomer_interface_flag,
                "local_contacts_8a_intra": d.local_contacts_8a_intra,
                "local_contacts_8a_inter": d.local_contacts_8a_inter,
                "secondary_structure": d.secondary_structure,
                "local_plddt": d.local_plddt,
            }
        )

    results_list: list[dict[str, Any]] = []
    if scan_rows:
        df_scan = pd.DataFrame(scan_rows)
        df_scan = enrich_dataframe_with_catalytic_context(df_scan, settings.cache_dir)
        cals = get_calibrators(settings)
        nearest_id, esm_dist = lookup_sequence_ood_signals(settings, protein.uniprot_accession, protein.sequence_hash)

        enriched_rows = []
        for row in df_scan.to_dict(orient="records"):
            sp = row["pred_spurs"] if pd.notna(row["pred_spurs"]) else None
            th = row["pred_thermompnn"] if pd.notna(row["pred_thermompnn"]) else None
            dis = compute_disagreement_summary(sp, th)
            ood = assess_ood_and_abstention(
                has_coordinates=True,
                mapping_status="OK",
                structure_source=structure.structure_source,
                local_plddt=row.get("local_plddt") if pd.notna(row.get("local_plddt")) else None,
                nearest_train_seq_id=nearest_id,
                esm2_cosine_dist=esm_dist,
                abs_disagreement=dis["abs_disagreement_kcal_mol"],
                directional_agreement=dis["directional_agreement"],
            )
            sp_lo, sp_hi, _ = cals["spurs"].predict_interval(sp, "cluster_single_rep_90") if sp is not None else (None, None, None)
            th_lo, th_hi, _ = cals["thermompnn"].predict_interval(th, "cluster_single_rep_90") if th is not None else (None, None, None)
            merged = {
                **row,
                **dis,
                **ood,
                "spurs_ci90_lower": sp_lo,
                "spurs_ci90_upper": sp_hi,
                "thermompnn_ci90_lower": th_lo,
                "thermompnn_ci90_upper": th_hi,
            }
            merged["triage_tags"] = "; ".join(build_triage_tags(merged))
            enriched_rows.append(merged)

        df_full = pareto_frontier_view(pd.DataFrame(enriched_rows))
        results_list = df_full.replace({np.nan: None}).to_dict(orient="records")

    out_dir = settings.reports_dir / "jobs"
    out_dir.mkdir(parents=True, exist_ok=True)
    res_path = out_dir / f"{job.job_id}_results.json"
    payload = {
        "job_id": job.job_id,
        "preprocessing_version": settings.preprocessing_version,
        "from_offline_demo_fixture": False,
        "protein": {
            "input_type": protein.input_type,
            "uniprot_accession": protein.uniprot_accession,
            "protein_name": protein.protein_name,
            "organism": protein.organism,
            "ec_numbers": protein.ec_numbers,
            "sequence_length": len(protein.normalized_sequence),
            "sequence_hash": protein.sequence_hash,
        },
        "structure": structure.to_dict(),
        "mapping": mapping.to_summary_dict(),
        "model_versions": {
            "spurs": _spurs_model_version(settings),
            "thermompnn": _thermompnn_model_version(settings),
        },
        "total_variants": job.total_variants,
        "completed_variants": len(results_list),
        "failed_variants": len(failed_variants_detail),
        "failed_variants_detail": failed_variants_detail,
        "results": results_list,
        "disclaimer": STABILITY_NOT_ACTIVITY_DISCLAIMER,
    }
    res_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")

    job.queue_status = "completed"
    job.progress_pct = 100.0
    job.completed_variants = len(results_list)
    job.failed_variants = len(failed_variants_detail)
    job.results_path = str(res_path)
    job.updated_at = dt.datetime.now(dt.timezone.utc)
    db.commit()


def recover_stale_running_jobs(db: Session) -> int:
    """Re-queue any scan jobs left in 'running' state after an unclean worker exit."""
    stale = db.scalars(select(ScanJobRecord).where(ScanJobRecord.queue_status == "running")).all()
    for job in stale:
        job.queue_status = "queued"
        job.worker_lease = None
        job.updated_at = dt.datetime.now(dt.timezone.utc)
    if stale:
        db.commit()
    return len(stale)


def process_one_queued_job(settings: Settings, db: Session, worker_id: str = "worker-local") -> str | None:
    """Claim and process one queued scan job; returns processed job_id or None."""
    job = db.scalars(
        select(ScanJobRecord)
        .where(ScanJobRecord.queue_status == "queued")
        .order_by(ScanJobRecord.created_at.asc())
        .limit(1)
    ).first()
    if job is None:
        return None

    job.queue_status = "running"
    job.worker_lease = worker_id
    job.progress_pct = 5.0
    job.updated_at = dt.datetime.now(dt.timezone.utc)
    db.commit()

    try:
        _execute_scan_job(settings, db, job)
    except Exception as exc:
        job.queue_status = "failed"
        job.error_code = type(exc).__name__
        job.error_message = str(exc)
        job.updated_at = dt.datetime.now(dt.timezone.utc)
        db.commit()
    return job.job_id


def run_worker_loop(settings: Settings, poll_interval: float = 1.0, once: bool = False) -> None:
    SessionFactory = get_session_factory(settings.db_path)
    worker_id = f"worker_{os.getpid()}_{uuid.uuid4().hex[:6]}"
    with SessionFactory() as db:
        recovered = recover_stale_running_jobs(db)
        if recovered:
            print(f"[{worker_id}] Recovered {recovered} stale running job(s).", flush=True)

    print(f"[{worker_id}] Polling SQLite WAL queue at {settings.db_path}...", flush=True)
    while True:
        with SessionFactory() as db:
            processed = process_one_queued_job(settings, db, worker_id=worker_id)
        if once:
            break
        if not processed:
            time.sleep(poll_interval)


def main() -> None:
    parser = argparse.ArgumentParser(description="EnzyStab persistent SQLite WAL background worker")
    parser.add_argument("--db-path", type=Path, default=None)
    parser.add_argument("--poll-interval", type=float, default=1.0)
    parser.add_argument("--once", action="store_true")
    args = parser.parse_args()

    settings = get_settings()
    if args.db_path:
        settings.db_path = args.db_path
    run_worker_loop(settings, poll_interval=args.poll_interval, once=args.once)


if __name__ == "__main__":
    main()
