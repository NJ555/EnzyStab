"""Pydantic schemas for EnzyStab /api/v1 endpoints."""

from __future__ import annotations

from typing import Any, Literal
from pydantic import BaseModel, Field


class ProteinResolveRequest(BaseModel):
    input_type: Literal["fasta", "uniprot", "pdb"]
    value: str = Field(..., min_length=1)
    preferred_chain: str | None = None
    uploaded_structure_path: str | None = None


class SinglePredictionRequest(BaseModel):
    input_type: Literal["fasta", "uniprot", "pdb"]
    value: str = Field(..., min_length=1)
    mutation: str = Field(..., min_length=3, description="e.g. A50V or A50AV")
    numbering_reference: Literal["input_sequence", "canonical_uniprot", "pdb_author"] = "input_sequence"
    chain_id: str | None = None
    auth_seq_id: int | None = None
    ins_code: str = ""
    uploaded_structure_path: str | None = None
    model_name: Literal["thermompnn"] = "thermompnn"


class HealthResponse(BaseModel):
    status: str
    thermompnn_available: bool
    sqlite_wal_enabled: bool
    offline_demo: bool
    disclaimer: str


class ModelInfoResponse(BaseModel):
    name: str
    version: str
    license: str
    requires_structure: bool
    sign_convention: str
    unit: str
    available: bool
