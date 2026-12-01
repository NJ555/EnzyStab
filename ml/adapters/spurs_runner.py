"""Isolated SPURS inference runner executed inside the spurs venv.

Communicates strictly via JSON manifest files so EnzyStab's core API/worker
never imports SPURS, fair-esm, e3nn, or fairscale.
"""

from __future__ import annotations

import argparse
import ctypes
import hashlib
import json
import subprocess
import sys
import time
import types
from pathlib import Path


def _install_unused_training_stubs() -> None:
    """spurs.datamodules.datasets.utils imports lmdb/atom3d at module top-level
    even though PDB inference never touches LMDB datasets. Provide lightweight
    stubs so inference-only environments avoid legacy training dependencies.
    """
    for mod_name in ("lmdb", "atom3d", "atom3d.datasets"):
        if mod_name not in sys.modules:
            m = types.ModuleType(mod_name)
            if mod_name == "atom3d.datasets":
                m.LMDBDataset = object
            sys.modules[mod_name] = m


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
        k32.K32GetProcessMemoryInfo.argtypes = [ctypes.c_void_p, ctypes.POINTER(PROCESS_MEMORY_COUNTERS), ctypes.c_ulong]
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
    hf_repo_id = manifest.get("hf_repo_id", "cyclization9/SPURS")
    jobs = manifest.get("jobs", [])  # list of {pdb_path, chain_id, mode, mutations}

    if str(repo_dir) not in sys.path:
        sys.path.insert(0, str(repo_dir))
    _install_unused_training_stubs()

    import torch
    from huggingface_hub import hf_hub_download
    from spurs.inference import get_SPURS_from_hub, parse_pdb

    ALPHABET = "ACDEFGHIKLMNPQRSTVWY"
    torch.manual_seed(0)
    device = "cpu"

    t_load_start = time.perf_counter()
    ckpt_file = Path(hf_hub_download(repo_id=hf_repo_id, filename="spurs/checkpoints/best.ckpt"))
    model, cfg = get_SPURS_from_hub(repo_id=hf_repo_id, device=device)
    model.eval()
    load_seconds = time.perf_counter() - t_load_start

    job_outputs = []
    for j_idx, job in enumerate(jobs, 1):
        pdb_path = Path(job["pdb_path"]).resolve()
        chain_id = job["chain_id"]
        mode = job.get("mode", "list")
        req_muts = job.get("mutations", [])
        pdb_name = pdb_path.stem

        t_job = time.perf_counter()
        try:
            pdb = parse_pdb(str(pdb_path), pdb_name, chain_id, cfg, device=device)
            chain_seq = pdb["seq"]

            # Notice: SPURS return_logist=True indexes ALPHABET='ACDEFGHIKLMNPQRSTVWY' on pdb['seq'].
            # If PDB chain has '-' or 'X', temporarily substitute 'A' ONLY in non-queried gap slots so
            # forward(return_logist=True) executes, while blocking any queried gap/X position!
            safe_seq = "".join(c if c in ALPHABET else "A" for c in chain_seq)
            pdb["seq"] = safe_seq

            with torch.no_grad():
                ddg_mat = model(pdb, return_logist=True)  # [L, 20]

            auth_map = _build_alt_parse_pdb_auth_index_map(pdb_path, chain_id)
            preds = []
            if mode == "ssm":
                for pos in range(len(chain_seq)):
                    wt_aa = chain_seq[pos]
                    if wt_aa not in ALPHABET:
                        continue
                    for mt_aa in ALPHABET:
                        if mt_aa == wt_aa:
                            continue
                        preds.append(
                            {
                                "position_0idx": pos,
                                "wildtype": wt_aa,
                                "mutation": mt_aa,
                                "chain": chain_id,
                                "ddg_raw": float(ddg_mat[pos, ALPHABET.index(mt_aa)].cpu().item()),
                            }
                        )
            else:
                for item in req_muts:
                    if item.get("auth_seq_id") is not None:
                        key = (int(item["auth_seq_id"]), str(item.get("ins_code") or "").strip())
                        if key not in auth_map:
                            raise ValueError(f"PDB residue {chain_id}:{key[0]}{key[1]} not found in SPURS map.")
                        pos = auth_map[key]
                    else:
                        pos = int(item["position_0idx"])
                    wt_aa = str(item["wildtype"])
                    mt_aa = str(item["mutation"])
                    if pos < 0 or pos >= len(chain_seq):
                        raise ValueError(f"position_0idx={pos} out of range for length {len(chain_seq)}")
                    if chain_seq[pos] != wt_aa:
                        raise ValueError(
                            f"Wildtype mismatch at 0-idx {pos}: PDB has {chain_seq[pos]!r}, got {wt_aa!r}"
                        )
                    if mt_aa not in ALPHABET:
                        raise ValueError(f"Invalid mutant residue {mt_aa!r}")
                    preds.append(
                        {
                            "position_0idx": pos,
                            "auth_seq_id": item.get("auth_seq_id"),
                            "ins_code": item.get("ins_code", ""),
                            "wildtype": wt_aa,
                            "mutation": mt_aa,
                            "chain": chain_id,
                            "ddg_raw": float(ddg_mat[pos, ALPHABET.index(mt_aa)].cpu().item()),
                            "ddg_wt_control": float(ddg_mat[pos, ALPHABET.index(wt_aa)].cpu().item()),
                            "record_id": item.get("record_id"),
                        }
                    )
            job_outputs.append(
                {
                    "job_id": job.get("job_id", pdb_name),
                    "pdb_path": str(pdb_path),
                    "chain_id": chain_id,
                    "status": "ok",
                    "elapsed_seconds": round(time.perf_counter() - t_job, 4),
                    "predictions": preds,
                }
            )
        except Exception as exc:
            job_outputs.append(
                {
                    "job_id": job.get("job_id", pdb_name),
                    "pdb_path": str(pdb_path),
                    "chain_id": chain_id,
                    "status": "failed",
                    "error": str(exc),
                    "elapsed_seconds": round(time.perf_counter() - t_job, 4),
                    "predictions": [],
                }
            )
        if j_idx % 10 == 0 or j_idx == len(jobs):
            print(f"[SPURS runner] {j_idx}/{len(jobs)} jobs complete.", flush=True)

    result = {
        "adapter_name": "spurs",
        "repo_commit": git_commit_sha(repo_dir),
        "hf_repo_id": hf_repo_id,
        "checkpoint_path": str(ckpt_file),
        "checkpoint_sha256": sha256_file(ckpt_file),
        "device": device,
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
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(result, indent=2), encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description="Isolated SPURS runner")
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    run_inference(args.manifest, args.out)


if __name__ == "__main__":
    main()
