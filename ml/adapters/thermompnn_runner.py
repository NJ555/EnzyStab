"""Isolated ThermoMPNN inference runner executed inside the thermompnn venv.

Communicates strictly via JSON manifest files so the main EnzyStab API/worker
never needs to import ThermoMPNN, PyTorch Lightning, or BioPython.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path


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


def run_inference(manifest_path: Path, output_path: Path) -> None:
    t_start = time.perf_counter()
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))

    repo_dir = Path(manifest["repo_dir"]).resolve()
    ckpt_path = Path(manifest["checkpoint_path"]).resolve()
    pdb_path = Path(manifest["pdb_path"]).resolve()
    chain_id = manifest.get("chain_id") or ""
    mode = manifest.get("mode", "ssm")  # "ssm" or "list"
    requested_mutations = manifest.get("mutations", [])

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

    if not chain_id:
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure("", str(pdb_path))
        chain_id = next(c.id for c in structure.get_chains())

    cfg = OmegaConf.create(
        {
            "platform": {
                "accel": "cpu",
                "thermompnn_dir": str(repo_dir),
            },
            "training": {
                "num_workers": 0,
                "learn_rate": 0.001,
                "epochs": 100,
                "lr_schedule": True,
            },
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
    pl_model = TransferModelPL.load_from_checkpoint(
        str(ckpt_path), cfg=cfg, map_location=device
    )
    model = pl_model.model.eval().to(device)
    load_seconds = time.perf_counter() - t_load_start

    mut_pdb = alt_parse_PDB(str(pdb_path), chain_id)
    chain_seq = mut_pdb[0]["seq"]

    mutation_objs = []
    if mode == "ssm":
        raw_muts = get_ssm_mutations(mut_pdb[0])
        for m in raw_muts:
            if m is None:
                mutation_objs.append(None)
                continue
            m = m.strip()
            wt_aa, pos, mut_aa = str(m[0]), int(str(m[1:-1])), str(m[-1])
            assert wt_aa in ALPHABET and mut_aa in ALPHABET
            mutation_objs.append(
                Mutation(
                    position=pos,
                    wildtype=wt_aa,
                    mutation=mut_aa,
                    ddG=None,
                    pdb=mut_pdb[0]["name"],
                )
            )
    elif mode == "list":
        auth_map = _build_alt_parse_pdb_auth_index_map(pdb_path, chain_id)
        for item in requested_mutations:
            if item.get("auth_seq_id") is not None:
                key = (int(item["auth_seq_id"]), str(item.get("ins_code") or "").strip())
                if key not in auth_map:
                    raise ValueError(
                        f"PDB residue {chain_id}:{key[0]}{key[1]} not found in ThermoMPNN PDB index map."
                    )
                pos = auth_map[key]
            else:
                pos = int(item["position_0idx"])
            wt_aa = str(item["wildtype"])
            mut_aa = str(item["mutation"])
            if pos < 0 or pos >= len(chain_seq):
                raise ValueError(
                    f"position_0idx={pos} out of range for chain {chain_id} length {len(chain_seq)}"
                )
            if chain_seq[pos] != wt_aa:
                raise ValueError(
                    f"Wildtype mismatch at 0-idx {pos}: PDB has {chain_seq[pos]!r}, got {wt_aa!r}"
                )
            mutation_objs.append(
                Mutation(
                    position=pos,
                    wildtype=wt_aa,
                    mutation=mut_aa,
                    ddG=None,
                    pdb=mut_pdb[0]["name"],
                )
            )
    else:
        raise ValueError(f"Unsupported mode: {mode!r}")

    t_inf_start = time.perf_counter()
    with torch.no_grad():
        preds, _ = model(mut_pdb, mutation_objs)
    infer_seconds = time.perf_counter() - t_inf_start

    rows = []
    for mut, out in zip(mutation_objs, preds):
        if mut is None or out is None:
            continue
        rows.append(
            {
                "position_0idx": int(mut.position),
                "wildtype": mut.wildtype,
                "mutation": mut.mutation,
                "chain": chain_id,
                "ddg_raw": float(out["ddG"].cpu().item()),
            }
        )

    total_seconds = time.perf_counter() - t_start
    result = {
        "adapter_name": "thermompnn",
        "repo_commit": git_commit_sha(repo_dir),
        "checkpoint_path": str(ckpt_path),
        "checkpoint_sha256": sha256_file(ckpt_path),
        "pdb_path": str(pdb_path),
        "chain_id": chain_id,
        "chain_sequence_length": len(chain_seq),
        "mode": mode,
        "device": str(device),
        "torch_version": torch.__version__,
        "raw_unit": "kcal/mol",
        "raw_sign_convention": "negative_is_stabilizing",
        "timings": {
            "model_load_seconds": round(load_seconds, 4),
            "inference_seconds": round(infer_seconds, 4),
            "total_seconds": round(total_seconds, 4),
        },
        "prediction_count": len(rows),
        "predictions": rows,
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
