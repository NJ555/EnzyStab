"""Configuration settings for EnzyStab backend."""

from __future__ import annotations

from pathlib import Path
from pydantic_settings import BaseSettings


PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent.parent


class Settings(BaseSettings):
    env: str = "development"
    artifacts_dir: Path = PROJECT_ROOT / "artifacts"
    db_path: Path = PROJECT_ROOT / "artifacts" / "enzystab.sqlite3"
    cache_dir: Path = PROJECT_ROOT / "artifacts" / "cache"
    reports_dir: Path = PROJECT_ROOT / "artifacts" / "reports"
    preprocessing_version: str = "phase2_v1.0"
    thermompnn_python: Path = PROJECT_ROOT / "artifacts" / "envs" / "thermompnn" / "Scripts" / "python.exe"
    thermompnn_repo_dir: Path = PROJECT_ROOT / "artifacts" / "baselines" / "ThermoMPNN"
    thermompnn_checkpoint: Path = (
        PROJECT_ROOT / "artifacts" / "baselines" / "ThermoMPNN" / "models" / "thermoMPNN_default.pt"
    )
    offline_demo: bool = False


def get_settings() -> Settings:
    return Settings()
