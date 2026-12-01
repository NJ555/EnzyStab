"""SQLite database initialization (WAL mode) and ORM models for EnzyStab V1."""

from __future__ import annotations

import datetime as dt
from pathlib import Path
from typing import Generator

from sqlalchemy import DateTime, Float, Integer, String, Text, create_engine, event
from sqlalchemy.orm import DeclarativeBase, Mapped, Session, mapped_column, sessionmaker


class Base(DeclarativeBase):
    pass


class PredictionRunRecord(Base):
    __tablename__ = "prediction_runs"

    run_id: Mapped[str] = mapped_column(String(64), primary_key=True)
    created_at: Mapped[dt.datetime] = mapped_column(
        DateTime(timezone=True), default=lambda: dt.datetime.now(dt.timezone.utc)
    )
    input_type: Mapped[str] = mapped_column(String(32))
    raw_input: Mapped[str] = mapped_column(Text)
    uniprot_accession: Mapped[str | None] = mapped_column(String(32), nullable=True)
    sequence_hash: Mapped[str] = mapped_column(String(64), index=True)
    structure_source: Mapped[str] = mapped_column(String(32))
    structure_id: Mapped[str | None] = mapped_column(String(64), nullable=True)
    chain_id: Mapped[str | None] = mapped_column(String(16), nullable=True)
    assembly_type: Mapped[str] = mapped_column(String(32))
    submitted_mutation: Mapped[str] = mapped_column(String(32))
    numbering_reference: Mapped[str] = mapped_column(String(32))
    model_name: Mapped[str] = mapped_column(String(64))
    model_version: Mapped[str] = mapped_column(String(128))
    ddg_enzystab_kcal_mol: Mapped[float | None] = mapped_column(Float, nullable=True)
    stability_class: Mapped[str | None] = mapped_column(String(32), nullable=True)
    status: Mapped[str] = mapped_column(String(32))  # "completed", "blocked_no_structure", "failed"
    cache_hit: Mapped[int] = mapped_column(Integer, default=0)
    result_json: Mapped[str] = mapped_column(Text)


class ContentCacheRecord(Base):
    __tablename__ = "content_cache"

    cache_key: Mapped[str] = mapped_column(String(64), primary_key=True)
    created_at: Mapped[dt.datetime] = mapped_column(
        DateTime(timezone=True), default=lambda: dt.datetime.now(dt.timezone.utc)
    )
    model_name: Mapped[str] = mapped_column(String(64))
    model_version: Mapped[str] = mapped_column(String(128))
    preprocessing_version: Mapped[str] = mapped_column(String(64))
    payload_json: Mapped[str] = mapped_column(Text)


def create_sqlite_engine(db_path: Path):
    db_path.parent.mkdir(parents=True, exist_ok=True)
    engine = create_engine(
        f"sqlite:///{db_path.as_posix()}",
        connect_args={"check_same_thread": False},
        future=True,
    )

    @event.listens_for(engine, "connect")
    def _set_sqlite_pragmas(dbapi_connection, _connection_record):
        cursor = dbapi_connection.cursor()
        cursor.execute("PRAGMA journal_mode=WAL;")
        cursor.execute("PRAGMA synchronous=NORMAL;")
        cursor.execute("PRAGMA foreign_keys=ON;")
        cursor.close()

    Base.metadata.create_all(engine)
    return engine


def get_session_factory(db_path: Path):
    engine = create_sqlite_engine(db_path)
    return sessionmaker(bind=engine, autoflush=False, autocommit=False, expire_on_commit=False)
