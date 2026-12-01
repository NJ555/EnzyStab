"""Core EnzyStab subprocess adapter for SPURS (luo-group/SPURS)."""

from __future__ import annotations

import json
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from ml.models.sign_conventions import normalize_ddg


@dataclass(frozen=True)
class SPURSConfig:
    python_executable: Path
    repo_dir: Path
    hf_repo_id: str = "cyclization9/SPURS"


def default_spurs_config(project_root: Path) -> SPURSConfig:
    return SPURSConfig(
        python_executable=project_root / "artifacts" / "envs" / "spurs" / "Scripts" / "python.exe",
        repo_dir=project_root / "artifacts" / "baselines" / "SPURS",
        hf_repo_id="cyclization9/SPURS",
    )


def run_spurs_batch(
    config: SPURSConfig,
    jobs: list[dict[str, Any]],
    work_dir: Path | None = None,
) -> dict[str, Any]:
    """Run SPURS on a batch of PDB/chain jobs in its isolated virtualenv."""
    if not config.python_executable.exists():
        raise FileNotFoundError(f"SPURS python not found: {config.python_executable}")
    if not config.repo_dir.exists():
        raise FileNotFoundError(f"SPURS repo not found: {config.repo_dir}")

    runner_path = Path(__file__).resolve().parent / "spurs_runner.py"
    with tempfile.TemporaryDirectory(dir=work_dir) as tmp:
        tmp_path = Path(tmp)
        req_path = tmp_path / "request.json"
        res_path = tmp_path / "result.json"
        req_path.write_text(
            json.dumps({"repo_dir": str(config.repo_dir), "hf_repo_id": config.hf_repo_id, "jobs": jobs}, indent=2),
            encoding="utf-8",
        )
        proc = subprocess.run(
            [str(config.python_executable), str(runner_path), "--manifest", str(req_path), "--out", str(res_path)],
            capture_output=True,
            text=True,
            check=False,
        )
        if proc.returncode != 0:
            raise RuntimeError(
                f"SPURS runner failed (code {proc.returncode}).\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
            )
        raw_result = json.loads(res_path.read_text(encoding="utf-8"))

    for job in raw_result.get("jobs", []):
        norm_preds = []
        for row in job.get("predictions", []):
            norm = normalize_ddg(row["ddg_raw"], "spurs")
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
