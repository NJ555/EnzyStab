"""Versioned /api/v1 FastAPI routes for EnzyStab V1 (PRD §13.5)."""

from __future__ import annotations

import datetime as dt
import hashlib
import json
import uuid
from pathlib import Path
from typing import Any

import pandas as pd
from fastapi import APIRouter, Depends, File, HTTPException, Query, Response, UploadFile, status
from sqlalchemy import desc, func, select, text
from sqlalchemy.orm import Session

from backend.app.core.config import Settings, get_settings
from backend.app.core.database import PredictionRunRecord, ScanJobRecord, get_session_factory
from backend.app.schemas.api import (
    HealthResponse,
    ModelInfoResponse,
    ProteinResolveRequest,
    ScanPredictionRequest,
    SinglePredictionRequest,
)
from backend.app.services.pipeline_service import (
    resolve_protein_and_structure,
    run_single_mutation_pipeline,
    seed_offline_cache_from_demo,
)
from backend.app.services.reporting import export_html_report, export_scan_csv, export_single_run_csv
from backend.app.workers.scan_worker import enqueue_scan_job
from ml.evaluation.prioritization import evidence_first_view, pareto_frontier_view, stability_first_view
from ml.structure.annotations import STABILITY_NOT_ACTIVITY_DISCLAIMER

router = APIRouter(prefix="/api/v1", tags=["enzystab-v1"])

_SESSION_FACTORIES: dict[str, Any] = {}


def get_db(settings: Settings = Depends(get_settings)):
    key = str(settings.db_path.resolve())
    if key not in _SESSION_FACTORIES:
        _SESSION_FACTORIES[key] = get_session_factory(settings.db_path)
    session = _SESSION_FACTORIES[key]()
    try:
        yield session
    finally:
        session.close()


@router.get("/health", response_model=HealthResponse)
def health(settings: Settings = Depends(get_settings), db: Session = Depends(get_db)) -> HealthResponse:
    mode = db.execute(text("PRAGMA journal_mode;")).scalar()
    thermompnn_ok = (
        settings.thermompnn_python.exists()
        and settings.thermompnn_repo_dir.exists()
        and settings.thermompnn_checkpoint.exists()
    )
    spurs_ok = settings.spurs_python.exists() and settings.spurs_repo_dir.exists()
    queued = db.scalar(select(func.count()).select_from(ScanJobRecord).where(ScanJobRecord.queue_status == "queued")) or 0
    running = db.scalar(select(func.count()).select_from(ScanJobRecord).where(ScanJobRecord.queue_status == "running")) or 0
    return HealthResponse(
        status="ok",
        thermompnn_available=thermompnn_ok,
        spurs_available=spurs_ok,
        sqlite_wal_enabled=str(mode).lower() == "wal",
        offline_demo=settings.offline_demo,
        queued_jobs=int(queued),
        running_jobs=int(running),
        disclaimer=STABILITY_NOT_ACTIVITY_DISCLAIMER,
    )


@router.get("/models", response_model=list[ModelInfoResponse])
def list_models(settings: Settings = Depends(get_settings)) -> list[ModelInfoResponse]:
    thermompnn_ok = (
        settings.thermompnn_python.exists()
        and settings.thermompnn_repo_dir.exists()
        and settings.thermompnn_checkpoint.exists()
    )
    spurs_ok = settings.spurs_python.exists() and settings.spurs_repo_dir.exists()
    return [
        ModelInfoResponse(
            name="thermompnn",
            version="370f76ec2bd (thermoMPNN_default.pt)",
            license="MIT",
            requires_structure=True,
            sign_convention="negative_is_stabilizing",
            unit="kcal/mol",
            available=thermompnn_ok,
            role="primary",
            exposure_note="Trained on MegaScale; audited against FireProt train+val.",
        ),
        ModelInfoResponse(
            name="spurs",
            version="70cbb99af5c (cyclization9/SPURS best.ckpt)",
            license="MIT",
            requires_structure=True,
            sign_convention="negative_is_stabilizing",
            unit="kcal/mol",
            available=spurs_ok,
            role="primary",
            exposure_note="Trained on MegaScale; zero supervised FireProt overlap.",
        ),
    ]


@router.get("/demos")
def list_demo_fixtures(settings: Settings = Depends(get_settings)) -> dict[str, Any]:
    manifest_p = settings.demo_fixtures_dir / "manifest.json"
    if not manifest_p.exists():
        return {"fixtures": [], "offline_demo_ready": False, "disclaimer": STABILITY_NOT_ACTIVITY_DISCLAIMER}
    data = json.loads(manifest_p.read_text(encoding="utf-8"))
    return {
        "offline_demo_ready": True,
        "offline_mode_env": settings.offline_demo,
        "disclaimer": STABILITY_NOT_ACTIVITY_DISCLAIMER,
        **data,
    }


@router.post("/demos/{accession}/load")
def load_demo_fixture(
    accession: str,
    settings: Settings = Depends(get_settings),
    db: Session = Depends(get_db),
) -> dict[str, Any]:
    manifest_p = settings.demo_fixtures_dir / "manifest.json"
    if not manifest_p.exists():
        raise HTTPException(status_code=404, detail="Offline demo fixture pack not built yet.")
    manifest = json.loads(manifest_p.read_text(encoding="utf-8"))
    acc_up = accession.strip().upper()
    match = next(
        (fx for fx in manifest.get("fixtures", []) if str(fx.get("uniprot_accession") or "").upper() == acc_up),
        None,
    )
    if match is None:
        raise HTTPException(status_code=404, detail=f"Demo fixture {accession!r} not found.")

    scan_src = settings.demo_fixtures_dir / match["scan_results_file"]
    if not scan_src.exists():
        raise HTTPException(status_code=404, detail=f"Demo scan results missing for {acc_up}.")

    seed_offline_cache_from_demo(settings)
    payload = json.loads(scan_src.read_text(encoding="utf-8"))

    job_id = f"demo_{acc_up.lower()}_{uuid.uuid4().hex[:8]}"
    payload["job_id"] = job_id
    out_dir = settings.reports_dir / "jobs"
    out_dir.mkdir(parents=True, exist_ok=True)
    res_path = out_dir / f"{job_id}_results.json"
    res_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")

    now = dt.datetime.now(dt.timezone.utc)
    prot = payload.get("protein") or {}
    struct = payload.get("structure") or {}
    rec = ScanJobRecord(
        job_id=job_id,
        job_type="offline_demo",
        queue_status="completed",
        created_at=now,
        updated_at=now,
        worker_lease="offline-demo-pack",
        progress_pct=100.0,
        total_variants=int(payload.get("total_variants") or len(payload.get("results") or [])),
        completed_variants=int(payload.get("completed_variants") or len(payload.get("results") or [])),
        failed_variants=int(payload.get("failed_variants") or 0),
        uniprot_accession=prot.get("uniprot_accession"),
        protein_name=prot.get("protein_name"),
        sequence_hash=str(prot.get("sequence_hash") or ""),
        structure_source=str(struct.get("structure_source") or "experimental_pdb"),
        structure_id=struct.get("structure_id"),
        chain_id=struct.get("selected_chain"),
        request_json=json.dumps({"input_type": "uniprot", "value": acc_up, "scan_mode": "offline_demo"}),
        summary_json=json.dumps({"protein": prot, "structure": struct, "mapping": payload.get("mapping") or {}}),
        results_path=str(res_path),
    )
    db.add(rec)
    db.commit()
    return {
        "job_id": job_id,
        "queue_status": "completed",
        "from_offline_demo_fixture": True,
        "accession": acc_up,
        "status_url": f"/api/v1/jobs/{job_id}",
        "results_url": f"/api/v1/jobs/{job_id}/results",
    }


@router.post("/proteins/upload")
async def upload_structure_file(
    file: UploadFile = File(...),
    settings: Settings = Depends(get_settings),
) -> dict[str, Any]:
    fname = Path(file.filename or "upload.pdb").name
    ext = Path(fname).suffix.lower()
    if ext not in {".pdb", ".cif", ".mmcif"}:
        raise HTTPException(status_code=400, detail="Unsupported upload extension; use .pdb, .cif, or .mmcif.")
    raw = await file.read()
    if not raw:
        raise HTTPException(status_code=400, detail="Uploaded file is empty.")
    if len(raw) > settings.max_upload_bytes:
        raise HTTPException(status_code=413, detail="Uploaded structure exceeds 50 MB size limit.")

    sha = hashlib.sha256(raw).hexdigest()
    upload_id = f"up_{sha[:16]}"
    settings.uploads_dir.mkdir(parents=True, exist_ok=True)
    dest = settings.uploads_dir / f"{upload_id}{ext}"
    dest.write_bytes(raw)
    return {
        "upload_id": upload_id,
        "filename": fname,
        "format": ext.lstrip("."),
        "size_bytes": len(raw),
        "file_sha256": sha,
    }


@router.post("/proteins/resolve")
def resolve_protein_endpoint(
    req: ProteinResolveRequest,
    settings: Settings = Depends(get_settings),
) -> dict[str, Any]:
    try:
        return resolve_protein_and_structure(
            settings=settings,
            input_type=req.input_type,
            value=req.value,
            preferred_chain=req.preferred_chain,
            uploaded_structure_path=req.uploaded_structure_path,
            upload_id=req.upload_id,
        )
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except FileNotFoundError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc


@router.get("/structures/{structure_key}")
def get_structure_file(
    structure_key: str,
    settings: Settings = Depends(get_settings),
) -> Response:
    """Serve cached PDB/mmCIF coordinate files safely for the Mol* 3D viewer."""
    safe = "".join(c for c in structure_key if c.isalnum() or c in {"-", "_", "."})
    if not safe or safe != structure_key or ".." in safe:
        raise HTTPException(status_code=400, detail="Invalid structure identifier.")

    seed_offline_cache_from_demo(settings)
    search_dirs = [
        settings.cache_dir / "structures",
        settings.demo_fixtures_dir / "cache" / "structures",
        settings.uploads_dir,
    ]
    candidates: list[Path] = []
    for d in search_dirs:
        if not d.exists():
            continue
        for pat in (
            f"{safe}-assembly1.cif",
            f"{safe}.cif",
            f"{safe}.mmcif",
            f"{safe}.pdb",
            f"{safe}*.cif",
            f"{safe}*.pdb",
        ):
            candidates.extend(sorted(d.glob(pat)))

    target = next((p for p in candidates if p.is_file()), None)
    if target is None:
        raise HTTPException(status_code=404, detail=f"Cached structure not found for {safe!r}.")
    media = "chemical/x-cif" if target.suffix.lower() in {".cif", ".mmcif"} else "chemical/x-pdb"
    return Response(content=target.read_bytes(), media_type=media)


@router.post("/predictions/single")
def predict_single_endpoint(
    req: SinglePredictionRequest,
    settings: Settings = Depends(get_settings),
    db: Session = Depends(get_db),
) -> dict[str, Any]:
    try:
        return run_single_mutation_pipeline(
            settings=settings,
            db=db,
            input_type=req.input_type,
            value=req.value,
            mutation=req.mutation,
            numbering_reference=req.numbering_reference,
            chain_id=req.chain_id,
            auth_seq_id=req.auth_seq_id,
            ins_code=req.ins_code,
            uploaded_structure_path=req.uploaded_structure_path,
            upload_id=req.upload_id,
            model_name=req.model_name,
        )
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except FileNotFoundError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc


@router.post("/predictions/scan", status_code=status.HTTP_202_ACCEPTED)
def submit_scan_endpoint(
    req: ScanPredictionRequest,
    settings: Settings = Depends(get_settings),
    db: Session = Depends(get_db),
) -> dict[str, Any]:
    try:
        return enqueue_scan_job(settings=settings, db=db, req=req)
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except FileNotFoundError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc


@router.get("/jobs")
def list_history(
    limit: int = Query(default=30, ge=1, le=200),
    db: Session = Depends(get_db),
) -> dict[str, Any]:
    scan_rows = db.scalars(select(ScanJobRecord).order_by(desc(ScanJobRecord.created_at)).limit(limit)).all()
    single_rows = db.scalars(select(PredictionRunRecord).order_by(desc(PredictionRunRecord.created_at)).limit(limit)).all()
    return {
        "scan_jobs": [
            {
                "job_id": j.job_id,
                "job_type": j.job_type,
                "queue_status": j.queue_status,
                "progress_pct": j.progress_pct,
                "total_variants": j.total_variants,
                "completed_variants": j.completed_variants,
                "failed_variants": j.failed_variants,
                "uniprot_accession": j.uniprot_accession,
                "protein_name": j.protein_name,
                "structure_source": j.structure_source,
                "structure_id": j.structure_id,
                "chain_id": j.chain_id,
                "created_at": j.created_at.isoformat() if j.created_at else None,
                "error_message": j.error_message,
            }
            for j in scan_rows
        ],
        "single_runs": [
            {
                "run_id": r.run_id,
                "uniprot_accession": r.uniprot_accession,
                "submitted_mutation": r.submitted_mutation,
                "numbering_reference": r.numbering_reference,
                "structure_source": r.structure_source,
                "structure_id": r.structure_id,
                "model_name": r.model_name,
                "ddg_enzystab_kcal_mol": r.ddg_enzystab_kcal_mol,
                "stability_class": r.stability_class,
                "status": r.status,
                "cache_hit": bool(r.cache_hit),
                "created_at": r.created_at.isoformat() if r.created_at else None,
            }
            for r in single_rows
        ],
    }


@router.get("/jobs/{job_id}")
def get_job_status(job_id: str, db: Session = Depends(get_db)) -> dict[str, Any]:
    job = db.get(ScanJobRecord, job_id)
    if job is not None:
        return {
            "job_id": job.job_id,
            "job_type": job.job_type,
            "queue_status": job.queue_status,
            "progress_pct": job.progress_pct,
            "total_variants": job.total_variants,
            "completed_variants": job.completed_variants,
            "failed_variants": job.failed_variants,
            "uniprot_accession": job.uniprot_accession,
            "protein_name": job.protein_name,
            "structure_source": job.structure_source,
            "structure_id": job.structure_id,
            "chain_id": job.chain_id,
            "worker_lease": job.worker_lease,
            "error_code": job.error_code,
            "error_message": job.error_message,
            "summary": json.loads(job.summary_json or "{}"),
            "created_at": job.created_at.isoformat() if job.created_at else None,
            "updated_at": job.updated_at.isoformat() if job.updated_at else None,
        }
    run = db.get(PredictionRunRecord, job_id)
    if run is not None:
        return {
            "job_id": run.run_id,
            "job_type": "single",
            "queue_status": "completed" if run.status == "completed" else run.status,
            "progress_pct": 100.0,
            "result": json.loads(run.result_json),
        }
    raise HTTPException(status_code=404, detail=f"Job or run {job_id!r} not found.")


@router.get("/jobs/{job_id}/results")
def get_job_results(
    job_id: str,
    view: str = Query(default="pareto_frontier", pattern="^(stability_first|evidence_first|pareto_frontier)$"),
    limit: int = Query(default=200, ge=1, le=5000),
    offset: int = Query(default=0, ge=0),
    db: Session = Depends(get_db),
) -> dict[str, Any]:
    job = db.get(ScanJobRecord, job_id)
    if job is None:
        raise HTTPException(status_code=404, detail=f"Scan job {job_id!r} not found.")
    if job.queue_status != "completed" or not job.results_path or not Path(job.results_path).exists():
        return {
            "job_id": job.job_id,
            "queue_status": job.queue_status,
            "progress_pct": job.progress_pct,
            "error_message": job.error_message,
            "results": [],
        }

    payload = json.loads(Path(job.results_path).read_text(encoding="utf-8"))
    rows = payload.get("results") or []
    if rows:
        df = pd.DataFrame(rows)
        if view == "stability_first":
            df = stability_first_view(df)
        elif view == "evidence_first":
            df = evidence_first_view(df)
        elif "pareto_rank" in df.columns and "conservative_ddg_kcal_mol" in df.columns:
            df = df.sort_values(["pareto_rank", "conservative_ddg_kcal_mol"], ascending=[True, True])
        else:
            df = pareto_frontier_view(df)
        sub_df = df.iloc[offset : offset + limit]
        sliced_rows = sub_df.where(pd.notna(sub_df), None).to_dict(orient="records")
    else:
        sliced_rows = []

    return {
        **{k: v for k, v in payload.items() if k != "results"},
        "view": view,
        "total_results_returned": len(sliced_rows),
        "total_results_available": len(rows),
        "offset": offset,
        "results": sliced_rows,
    }


@router.get("/reports/{report_id}")
def export_report(
    report_id: str,
    format: str = Query(default="json"),
    db: Session = Depends(get_db),
) -> Response:
    fmt = format.lower().strip()
    if fmt not in {"json", "csv", "html"}:
        raise HTTPException(status_code=400, detail="Supported report formats are csv, json, and html (PDF is P1).")

    job = db.get(ScanJobRecord, report_id)
    if job is not None:
        if job.queue_status != "completed" or not job.results_path or not Path(job.results_path).exists():
            raise HTTPException(status_code=409, detail=f"Scan job {report_id!r} is not completed (status={job.queue_status}).")
        payload = json.loads(Path(job.results_path).read_text(encoding="utf-8"))
        is_scan = True
    else:
        row = db.get(PredictionRunRecord, report_id)
        if row is None:
            raise HTTPException(status_code=404, detail=f"Prediction run or scan job {report_id!r} not found.")
        payload = json.loads(row.result_json)
        is_scan = False

    if fmt == "json":
        return Response(
            content=json.dumps(payload, indent=2),
            media_type="application/json",
            headers={"Content-Disposition": f'attachment; filename="enzystab_{report_id}.json"'},
        )
    if fmt == "csv":
        csv_text = export_scan_csv(payload) if is_scan else export_single_run_csv(payload)
        return Response(
            content=csv_text,
            media_type="text/csv; charset=utf-8",
            headers={"Content-Disposition": f'attachment; filename="enzystab_{report_id}.csv"'},
        )
    html_text = export_html_report(payload, is_scan=is_scan)
    return Response(
        content=html_text,
        media_type="text/html; charset=utf-8",
        headers={"Content-Disposition": f'attachment; filename="enzystab_{report_id}.html"'},
    )
