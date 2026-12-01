"""Pydantic schemas for EnzyStab /api/v1 endpoints (PRD §13.5)."""

from __future__ import annotations

from typing import Any, Literal
from pydantic import BaseModel, Field


class ProteinResolveRequest(BaseModel):
    input_type: Literal["fasta", "uniprot", "pdb"]
    value: str = Field(..., min_length=1)
    preferred_chain: str | None = None
    uploaded_structure_path: str | None = None
    upload_id: str | None = None


class SinglePredictionRequest(BaseModel):
    input_type: Literal["fasta", "uniprot", "pdb"]
    value: str = Field(..., min_length=1)
    mutation: str = Field(..., min_length=3, description="e.g. A50V or A50AV")
    numbering_reference: Literal["input_sequence", "canonical_uniprot", "pdb_author"] = "input_sequence"
    chain_id: str | None = None
    auth_seq_id: int | None = None
    ins_code: str = ""
    uploaded_structure_path: str | None = None
    upload_id: str | None = None
    model_name: Literal["both", "thermompnn", "spurs"] = "both"


class ScanPredictionRequest(BaseModel):
    input_type: Literal["fasta", "uniprot", "pdb"]
    value: str = Field(..., min_length=1)
    scan_mode: Literal["site_saturation", "range", "full_chain"] = "site_saturation"
    numbering_reference: Literal["input_sequence", "canonical_uniprot", "pdb_author"] = "input_sequence"
    position: int | None = Field(default=None, description="1-based position for site_saturation")
    start_pos: int | None = Field(default=None, description="1-based start position for range scan")
    end_pos: int | None = Field(default=None, description="1-based end position for range scan")
    chain_id: str | None = None
    auth_seq_id: int | None = None
    ins_code: str = ""
    uploaded_structure_path: str | None = None
    upload_id: str | None = None
    model_mode: Literal["both", "thermompnn", "spurs"] = "both"


class HealthResponse(BaseModel):
    status: str
    thermompnn_available: bool
    spurs_available: bool
    sqlite_wal_enabled: bool
    offline_demo: bool
    queued_jobs: int
    running_jobs: int
    disclaimer: str


class ModelInfoResponse(BaseModel):
    name: str
    version: str
    license: str
    requires_structure: bool
    sign_convention: str
    unit: str
    available: bool
    role: str = "primary"
    exposure_note: str = ""
