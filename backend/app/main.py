"""FastAPI application entry point for EnzyStab."""

from __future__ import annotations

from fastapi import FastAPI
from fastapi.middleware.cors import CORSMiddleware

from backend.app.api.v1 import router as v1_router


def create_app() -> FastAPI:
    app = FastAPI(
        title="EnzyStab API",
        version="1.0.0",
        description="Enzyme-Aware Mutation Prioritization & Stability Intelligence Platform (V1)",
    )
    app.add_middleware(
        CORSMiddleware,
        allow_origins=["http://localhost:3000", "http://127.0.0.1:3000"],
        allow_credentials=True,
        allow_methods=["*"],
        allow_headers=["*"],
    )
    app.include_router(v1_router)
    return app


app = create_app()
