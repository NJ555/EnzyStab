"""Content-addressed SHA256 cache for predictions (PRD §13.7)."""

from __future__ import annotations

import hashlib
import json
from typing import Any

from sqlalchemy.orm import Session

from backend.app.core.database import ContentCacheRecord


def build_prediction_cache_key(
    normalized_sequence: str,
    selected_structure_hash: str,
    model_name: str,
    model_version: str,
    preprocessing_version: str,
    mutation_key: str,
) -> str:
    material = "|".join(
        [
            normalized_sequence.strip().upper(),
            selected_structure_hash or "no_structure",
            model_name,
            model_version,
            preprocessing_version,
            mutation_key,
        ]
    )
    return hashlib.sha256(material.encode("utf-8")).hexdigest()


def get_cached_prediction(db: Session, cache_key: str) -> dict[str, Any] | None:
    row = db.get(ContentCacheRecord, cache_key)
    if row is None:
        return None
    return json.loads(row.payload_json)


def put_cached_prediction(
    db: Session,
    cache_key: str,
    model_name: str,
    model_version: str,
    preprocessing_version: str,
    payload: dict[str, Any],
) -> None:
    existing = db.get(ContentCacheRecord, cache_key)
    serialized = json.dumps(payload)
    if existing is not None:
        existing.payload_json = serialized
        existing.model_version = model_version
        existing.preprocessing_version = preprocessing_version
    else:
        db.add(
            ContentCacheRecord(
                cache_key=cache_key,
                model_name=model_name,
                model_version=model_version,
                preprocessing_version=preprocessing_version,
                payload_json=serialized,
            )
        )
    db.commit()
