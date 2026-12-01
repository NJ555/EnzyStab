"""Core EnzyStab subprocess adapter for ThermoMPNN."""

from __future__ import annotations

import json
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from ml.models.sign_conventions import NormalizedDDG, normalize_ddg


@dataclass(frozen=True)
class ThermoMPNNConfig:
    python_executable: Path
    repo_dir: Path
    checkpoint_path: Path


def default_thermompnn_config(project_root: Path) -> ThermoMPNNConfig:
    return ThermoMPNNConfig(
        python_executable=project_root / "artifacts" / "envs" / "thermompnn" / "Scripts" / "python.exe",
        repo_dir=project_root / "artifacts" / "baselines" / "ThermoMPNN",
        checkpoint_path=project_root / "artifacts" / "baselines" / "ThermoMPNN" / "models" / "thermoMPNN_default.pt",
    )


def run_thermompnn(
    config: ThermoMPNNConfig,
    pdb_path: Path,
    chain_id: str = "A",
    mode: str = "ssm",
    mutations: list[dict[str, Any]] | None = None,
    work_dir: Path | None = None,
) -> dict[str, Any]:
    """Execute ThermoMPNN in its isolated virtualenv and return normalized predictions."""
    if not config.python_executable.exists():
        raise FileNotFoundError(f"ThermoMPNN python not found: {config.python_executable}")
    if not config.repo_dir.exists():
        raise FileNotFoundError(f"ThermoMPNN repo not found: {config.repo_dir}")
    if not config.checkpoint_path.exists():
        raise FileNotFoundError(f"ThermoMPNN checkpoint not found: {config.checkpoint_path}")
    if not pdb_path.exists():
        raise FileNotFoundError(f"PDB file not found: {pdb_path}")

    runner_path = Path(__file__).resolve().parent / "thermompnn_runner.py"

    with tempfile.TemporaryDirectory(dir=work_dir) as tmp:
        tmp_path = Path(tmp)
        req_path = tmp_path / "request.json"
        res_path = tmp_path / "result.json"

        manifest = {
            "repo_dir": str(config.repo_dir),
            "checkpoint_path": str(config.checkpoint_path),
            "pdb_path": str(pdb_path),
            "chain_id": chain_id,
            "mode": mode,
            "mutations": mutations or [],
        }
        req_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")

        proc = subprocess.run(
            [str(config.python_executable), str(runner_path), "--manifest", str(req_path), "--out", str(res_path)],
            capture_output=True,
            text=True,
            check=False,
        )
        if proc.returncode != 0:
            raise RuntimeError(
                f"ThermoMPNN runner failed (code {proc.returncode}).\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
            )

        raw_result = json.loads(res_path.read_text(encoding="utf-8"))

    normalized_preds = []
    for row in raw_result["predictions"]:
        norm: NormalizedDDG = normalize_ddg(row["ddg_raw"], "thermompnn")
        normalized_preds.append(
            {
                **row,
                "ddg_enzystab_kcal_mol": norm.ddg_enzystab_kcal_mol,
                "stability_class": norm.stability_class.value,
                "source_sign_multiplier": norm.source_sign_multiplier,
                "source_unit": norm.source_unit,
            }
        )
    raw_result["predictions"] = normalized_preds
    return raw_result


def run_thermompnn_batch(
    config: ThermoMPNNConfig,
    jobs: list[dict[str, Any]],
    work_dir: Path | None = None,
) -> dict[str, Any]:
    """Execute ThermoMPNN over multiple PDB/chain jobs in one subprocess."""
    if not config.python_executable.exists():
        raise FileNotFoundError(f"ThermoMPNN python not found: {config.python_executable}")
    if not config.repo_dir.exists():
        raise FileNotFoundError(f"ThermoMPNN repo not found: {config.repo_dir}")
    if not config.checkpoint_path.exists():
        raise FileNotFoundError(f"ThermoMPNN checkpoint not found: {config.checkpoint_path}")

    runner_path = Path(__file__).resolve().parent / "thermompnn_runner.py"
    with tempfile.TemporaryDirectory(dir=work_dir) as tmp:
        tmp_path = Path(tmp)
        req_path = tmp_path / "request.json"
        res_path = tmp_path / "result.json"
        manifest = {
            "repo_dir": str(config.repo_dir),
            "checkpoint_path": str(config.checkpoint_path),
            "jobs": jobs,
        }
        req_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
        proc = subprocess.run(
            [str(config.python_executable), str(runner_path), "--manifest", str(req_path), "--out", str(res_path)],
            capture_output=True,
            text=True,
            check=False,
        )
        if proc.returncode != 0:
            raise RuntimeError(
                f"ThermoMPNN batch runner failed (code {proc.returncode}).\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
            )
        raw_result = json.loads(res_path.read_text(encoding="utf-8"))

    for job in raw_result.get("jobs", []):
        norm_preds = []
        for row in job.get("predictions", []):
            norm: NormalizedDDG = normalize_ddg(row["ddg_raw"], "thermompnn")
            norm_preds.append(
                {
                    **row,
                    "ddg_enzystab_kcal_mol": norm.ddg_enzystab_kcal_mol,
                    "stability_class": norm.stability_class.value,
                    "source_sign_multiplier": norm.source_sign_multiplier,
                    "source_unit": norm.source_unit,
                }
            )
        job["predictions"] = norm_preds
    return raw_result
