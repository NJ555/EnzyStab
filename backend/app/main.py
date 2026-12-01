"""FastAPI application entry point for EnzyStab."""

from __future__ import annotations

from fastapi import FastAPI
from backend.app.api.v1 import router as v1_router


def create_app() -> FastAPI:
    app = FastAPI(
        title="EnzyStab API",
        version="0.2.0",
        description="Enzyme-Aware Mutation Prioritization & Stability Intelligence Platform (V1 Vertical Slice)",
    )
    app.include_router(v1_router)
    return app


app = create_app()
