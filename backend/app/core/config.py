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
    uploads_dir: Path = PROJECT_ROOT / "artifacts" / "uploads"
    demo_fixtures_dir: Path = PROJECT_ROOT / "artifacts" / "demo_fixtures"
    e1_predictions_parquet: Path = PROJECT_ROOT / "artifacts" / "processed" / "e1_predictions.parquet"
    e3_e4_results_json: Path = PROJECT_ROOT / "docs" / "experiments" / "E3_E4_results.json"
    preprocessing_version: str = "phase6_v1.0"
    thermompnn_python: Path = PROJECT_ROOT / "artifacts" / "envs" / "thermompnn" / "Scripts" / "python.exe"
    thermompnn_repo_dir: Path = PROJECT_ROOT / "artifacts" / "baselines" / "ThermoMPNN"
    thermompnn_checkpoint: Path = (
        PROJECT_ROOT / "artifacts" / "baselines" / "ThermoMPNN" / "models" / "thermoMPNN_default.pt"
    )
    spurs_python: Path = PROJECT_ROOT / "artifacts" / "envs" / "spurs" / "Scripts" / "python.exe"
    spurs_repo_dir: Path = PROJECT_ROOT / "artifacts" / "baselines" / "SPURS"
    spurs_hf_repo_id: str = "cyclization9/SPURS"
    max_upload_bytes: int = 50 * 1024 * 1024
    offline_demo: bool = False

    model_config = {"env_prefix": "ENZYSTAB_"}


def get_settings() -> Settings:
    return Settings()
