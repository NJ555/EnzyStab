"""Versioned /api/v1 FastAPI routes for EnzyStab."""

from __future__ import annotations

import json
from typing import Any

from fastapi import APIRouter, Depends, HTTPException, Response
from sqlalchemy import text
from sqlalchemy.orm import Session

from backend.app.core.config import Settings, get_settings
from backend.app.core.database import PredictionRunRecord, get_session_factory
from backend.app.schemas.api import (
    HealthResponse,
    ModelInfoResponse,
    ProteinResolveRequest,
    SinglePredictionRequest,
)
from backend.app.services.pipeline_service import (
    resolve_protein_and_structure,
    run_single_mutation_pipeline,
)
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
    return HealthResponse(
        status="ok",
        thermompnn_available=thermompnn_ok,
        sqlite_wal_enabled=str(mode).lower() == "wal",
        offline_demo=settings.offline_demo,
        disclaimer=STABILITY_NOT_ACTIVITY_DISCLAIMER,
    )


@router.get("/models", response_model=list[ModelInfoResponse])
def list_models(settings: Settings = Depends(get_settings)) -> list[ModelInfoResponse]:
    thermompnn_ok = (
        settings.thermompnn_python.exists()
        and settings.thermompnn_repo_dir.exists()
        and settings.thermompnn_checkpoint.exists()
    )
    return [
        ModelInfoResponse(
            name="thermompnn",
            version="370f76ec2bd (thermoMPNN_default.pt)",
            license="MIT",
            requires_structure=True,
            sign_convention="negative_is_stabilizing",
            unit="kcal/mol",
            available=thermompnn_ok,
        )
    ]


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
        )
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except FileNotFoundError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc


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
            model_name=req.model_name,
        )
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    except FileNotFoundError as exc:
        raise HTTPException(status_code=404, detail=str(exc)) from exc


@router.get("/reports/{run_id}")
def export_report(
    run_id: str,
    format: str = "json",
    db: Session = Depends(get_db),
):
    row = db.get(PredictionRunRecord, run_id)
    if row is None:
        raise HTTPException(status_code=404, detail=f"Prediction run {run_id!r} not found.")
    if format.lower() != "json":
        raise HTTPException(status_code=400, detail="Only format=json is enabled in the Phase 2 vertical slice.")
    payload = json.loads(row.result_json)
    return Response(
        content=json.dumps(payload, indent=2),
        media_type="application/json",
        headers={"Content-Disposition": f'attachment; filename="enzystab_{run_id}.json"'},
    )
