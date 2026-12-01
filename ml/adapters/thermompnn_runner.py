"""Isolated ThermoMPNN inference runner executed inside the thermompnn venv.

Supports both single-protein manifests (Phase 0/2) and multi-protein batch
manifests (`jobs` list) for efficient Phase 3 benchmarking without reloading
the checkpoint per protein.
"""

from __future__ import annotations

import argparse
import ctypes
import hashlib
import json
import subprocess
import sys
import time
from pathlib import Path


def _peak_rss_mb() -> float | None:
    try:
        class PROCESS_MEMORY_COUNTERS(ctypes.Structure):
            _fields_ = [
                ("cb", ctypes.c_ulong),
                ("PageFaultCount", ctypes.c_ulong),
                ("PeakWorkingSetSize", ctypes.c_size_t),
                ("WorkingSetSize", ctypes.c_size_t),
                ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
                ("QuotaPagedPoolUsage", ctypes.c_size_t),
                ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
                ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
                ("PagefileUsage", ctypes.c_size_t),
                ("PeakPagefileUsage", ctypes.c_size_t),
            ]

        pmc = PROCESS_MEMORY_COUNTERS()
        pmc.cb = ctypes.sizeof(pmc)
        k32 = ctypes.windll.kernel32
        k32.GetCurrentProcess.restype = ctypes.c_void_p
        k32.K32GetProcessMemoryInfo.argtypes = [
            ctypes.c_void_p,
            ctypes.POINTER(PROCESS_MEMORY_COUNTERS),
            ctypes.c_ulong,
        ]
        k32.K32GetProcessMemoryInfo.restype = ctypes.c_int
        h = k32.GetCurrentProcess()
        if k32.K32GetProcessMemoryInfo(h, ctypes.byref(pmc), pmc.cb):
            return round(pmc.PeakWorkingSetSize / (1024 * 1024), 2)
    except Exception:
        return None
    return None


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def git_commit_sha(repo_dir: Path) -> str:
    try:
        out = subprocess.check_output(
            ["git", "-C", str(repo_dir), "rev-parse", "HEAD"],
            stderr=subprocess.DEVNULL,
            text=True,
        )
        return out.strip()
    except Exception:
        return "unknown"


def _build_alt_parse_pdb_auth_index_map(pdb_path: Path, chain_id: str) -> dict[tuple[int, str], int]:
    """Replicate ThermoMPNN alt_parse_PDB_biounits indexing to map (auth_seq_id, ins_code) -> 0-idx."""
    seq_dict: dict[int, set[str]] = {}
    min_resn, max_resn = 10**6, -(10**6)
    with pdb_path.open("rb") as f:
        for raw in f:
            line = raw.decode("utf-8", "ignore").rstrip()
            if line[:6] == "HETATM" and line[17:20] == "MSE":
                line = line.replace("HETATM", "ATOM  ", 1)
            if line[:4] == "ATOM":
                ch = line[21:22]
                if ch == chain_id or chain_id is None:
                    resn_raw = line[22:27].strip()
                    if resn_raw[-1].isalpha():
                        resa, resn = resn_raw[-1], int(resn_raw[:-1]) - 1
                    else:
                        resa, resn = "", int(resn_raw) - 1
                    min_resn = min(min_resn, resn)
                    max_resn = max(max_resn, resn)
                    seq_dict.setdefault(resn, set()).add(resa)
    mapping: dict[tuple[int, str], int] = {}
    idx = 0
    for resn in range(min_resn, max_resn + 1):
        if resn in seq_dict:
            for k in sorted(seq_dict[resn]):
                mapping[(resn + 1, k)] = idx
                idx += 1
        else:
            idx += 1
    return mapping


def _run_one_job(job: dict, model, device, Mutation, alt_parse_PDB, get_ssm_mutations, PDBParser, ALPHABET: str) -> dict:
    pdb_path = Path(job["pdb_path"]).resolve()
    chain_id = job.get("chain_id") or ""
    mode = job.get("mode", "ssm")
    requested_mutations = job.get("mutations", [])

    if not chain_id:
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure("", str(pdb_path))
        chain_id = next(c.id for c in structure.get_chains())

    mut_pdb = alt_parse_PDB(str(pdb_path), chain_id)
    chain_seq = mut_pdb[0]["seq"]

    mutation_objs = []
    req_meta = []
    if mode == "ssm":
        raw_muts = get_ssm_mutations(mut_pdb[0])
        for m in raw_muts:
            if m is None:
                mutation_objs.append(None)
                req_meta.append({})
                continue
            m = m.strip()
            wt_aa, pos, mut_aa = str(m[0]), int(str(m[1:-1])), str(m[-1])
            assert wt_aa in ALPHABET and mut_aa in ALPHABET
            mutation_objs.append(
                Mutation(position=pos, wildtype=wt_aa, mutation=mut_aa, ddG=None, pdb=mut_pdb[0]["name"])
            )
            req_meta.append({})
    elif mode == "list":
        auth_map = _build_alt_parse_pdb_auth_index_map(pdb_path, chain_id)
        for item in requested_mutations:
            if item.get("auth_seq_id") is not None:
                key = (int(item["auth_seq_id"]), str(item.get("ins_code") or "").strip())
                if key not in auth_map:
                    raise ValueError(f"PDB residue {chain_id}:{key[0]}{key[1]} not found in ThermoMPNN PDB map.")
                pos = auth_map[key]
            else:
                pos = int(item["position_0idx"])
            wt_aa = str(item["wildtype"])
            mut_aa = str(item["mutation"])
            if pos < 0 or pos >= len(chain_seq):
                raise ValueError(f"position_0idx={pos} out of range for chain {chain_id} length {len(chain_seq)}")
            if chain_seq[pos] != wt_aa:
                raise ValueError(f"Wildtype mismatch at 0-idx {pos}: PDB has {chain_seq[pos]!r}, got {wt_aa!r}")
            mutation_objs.append(
                Mutation(position=pos, wildtype=wt_aa, mutation=mut_aa, ddG=None, pdb=mut_pdb[0]["name"])
            )
            req_meta.append(item)
    else:
        raise ValueError(f"Unsupported mode: {mode!r}")

    import torch

    t_inf = time.perf_counter()
    with torch.no_grad():
        preds, _ = model(mut_pdb, mutation_objs)
    infer_seconds = time.perf_counter() - t_inf

    rows = []
    for mut, out, meta in zip(mutation_objs, preds, req_meta):
        if mut is None or out is None:
            continue
        rows.append(
            {
                "position_0idx": int(mut.position),
                "auth_seq_id": meta.get("auth_seq_id"),
                "ins_code": meta.get("ins_code", ""),
                "wildtype": mut.wildtype,
                "mutation": mut.mutation,
                "chain": chain_id,
                "ddg_raw": float(out["ddG"].cpu().item()),
                "record_id": meta.get("record_id"),
            }
        )

    return {
        "job_id": job.get("job_id", pdb_path.stem),
        "pdb_path": str(pdb_path),
        "chain_id": chain_id,
        "chain_sequence_length": len(chain_seq),
        "mode": mode,
        "status": "ok",
        "inference_seconds": round(infer_seconds, 4),
        "prediction_count": len(rows),
        "predictions": rows,
    }


def run_inference(manifest_path: Path, output_path: Path) -> None:
    t_start = time.perf_counter()
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))

    repo_dir = Path(manifest["repo_dir"]).resolve()
    ckpt_path = Path(manifest["checkpoint_path"]).resolve()

    if str(repo_dir) not in sys.path:
        sys.path.insert(0, str(repo_dir))
    analysis_dir = repo_dir / "analysis"
    if str(analysis_dir) not in sys.path:
        sys.path.insert(0, str(analysis_dir))

    import torch
    from Bio.PDB import PDBParser
    from omegaconf import OmegaConf
    from datasets import Mutation
    from protein_mpnn_utils import alt_parse_PDB
    from train_thermompnn import TransferModelPL
    from SSM import get_ssm_mutations

    ALPHABET = "ACDEFGHIKLMNPQRSTVWYX"
    torch.manual_seed(0)

    cfg = OmegaConf.create(
        {
            "platform": {"accel": "cpu", "thermompnn_dir": str(repo_dir)},
            "training": {"num_workers": 0, "learn_rate": 0.001, "epochs": 100, "lr_schedule": True},
            "model": {
                "hidden_dims": [64, 32],
                "subtract_mut": True,
                "num_final_layers": 2,
                "freeze_weights": True,
                "load_pretrained": True,
                "lightattn": True,
                "lr_schedule": True,
            },
        }
    )

    device = torch.device("cpu")
    t_load_start = time.perf_counter()
    pl_model = TransferModelPL.load_from_checkpoint(str(ckpt_path), cfg=cfg, map_location=device)
    model = pl_model.model.eval().to(device)
    load_seconds = time.perf_counter() - t_load_start

    # Batch mode vs single-job mode
    if "jobs" in manifest:
        job_outputs = []
        for job in manifest["jobs"]:
            try:
                job_outputs.append(
                    _run_one_job(job, model, device, Mutation, alt_parse_PDB, get_ssm_mutations, PDBParser, ALPHABET)
                )
            except Exception as exc:
                job_outputs.append(
                    {
                        "job_id": job.get("job_id", ""),
                        "pdb_path": job.get("pdb_path", ""),
                        "chain_id": job.get("chain_id", ""),
                        "status": "failed",
                        "error": str(exc),
                        "predictions": [],
                    }
                )
        result = {
            "adapter_name": "thermompnn",
            "repo_commit": git_commit_sha(repo_dir),
            "checkpoint_path": str(ckpt_path),
            "checkpoint_sha256": sha256_file(ckpt_path),
            "device": str(device),
            "torch_version": torch.__version__,
            "raw_unit": "kcal/mol",
            "raw_sign_convention": "negative_is_stabilizing",
            "timings": {
                "model_load_seconds": round(load_seconds, 4),
                "total_seconds": round(time.perf_counter() - t_start, 4),
            },
            "peak_rss_mb": _peak_rss_mb(),
            "jobs": job_outputs,
        }
    else:
        job_res = _run_one_job(
            manifest, model, device, Mutation, alt_parse_PDB, get_ssm_mutations, PDBParser, ALPHABET
        )
        result = {
            "adapter_name": "thermompnn",
            "repo_commit": git_commit_sha(repo_dir),
            "checkpoint_path": str(ckpt_path),
            "checkpoint_sha256": sha256_file(ckpt_path),
            "pdb_path": job_res["pdb_path"],
            "chain_id": job_res["chain_id"],
            "chain_sequence_length": job_res["chain_sequence_length"],
            "mode": job_res["mode"],
            "device": str(device),
            "torch_version": torch.__version__,
            "raw_unit": "kcal/mol",
            "raw_sign_convention": "negative_is_stabilizing",
            "timings": {
                "model_load_seconds": round(load_seconds, 4),
                "inference_seconds": job_res["inference_seconds"],
                "total_seconds": round(time.perf_counter() - t_start, 4),
            },
            "peak_rss_mb": _peak_rss_mb(),
            "prediction_count": job_res["prediction_count"],
            "predictions": job_res["predictions"],
        }

    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(result, indent=2), encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description="Isolated ThermoMPNN runner")
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    run_inference(args.manifest, args.out)


if __name__ == "__main__":
    main()
