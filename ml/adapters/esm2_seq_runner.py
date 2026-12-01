"""Isolated ESM-2 sequence-only embedding extractor (esm2_t6_8M_UR50D).

Runs inside the spurs venv (which already has fair-esm + torch CPU) and caches
frozen residue representations per unique enzyme sequence for sequence-only
baseline regression in Experiment E1 (strictly separated from 3D predictors).
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np


def extract_embeddings(manifest_path: Path, output_path: Path) -> None:
    t_start = time.perf_counter()
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    items = manifest["items"]  # list of {seq_sha256, wt_sequence, positions_1idx}
    model_name = manifest.get("model_name", "esm2_t6_8M_UR50D")
    cache_dir = Path(manifest["embedding_cache_dir"])
    cache_dir.mkdir(parents=True, exist_ok=True)

    import torch
    import esm

    torch.manual_seed(0)
    model, alphabet = esm.pretrained.esm2_t6_8M_UR50D()
    model.eval()
    batch_converter = alphabet.get_batch_converter()
    repr_layer = model.num_layers  # layer 6 for 8M model

    outputs = {}
    t_inf = time.perf_counter()
    for it in items:
        s_hash = it["seq_sha256"]
        seq_str = str(it["wt_sequence"]).strip().upper()
        npz_path = cache_dir / f"{s_hash}.npz"
        if npz_path.exists():
            arr = np.load(npz_path)["embeddings"]
        else:
            # ESM-2 max positional embedding length is 1022 aa; check length explicitly
            if len(seq_str) > 1022:
                outputs[s_hash] = {"status": "skipped_over_1022aa", "length": len(seq_str)}
                continue
            _, _, tokens = batch_converter([(s_hash, seq_str)])
            with torch.no_grad():
                res = model(tokens, repr_layers=[repr_layer], return_contacts=False)
            # Strip BOS (0) and EOS (-1)
            arr = res["representations"][repr_layer][0, 1 : len(seq_str) + 1].cpu().numpy().astype(np.float32)
            np.savez_compressed(npz_path, embeddings=arr)

        outputs[s_hash] = {
            "status": "ok",
            "npz_path": str(npz_path),
            "shape": list(arr.shape),
        }

    result = {
        "model_name": model_name,
        "torch_version": torch.__version__,
        "elapsed_seconds": round(time.perf_counter() - t_start, 4),
        "inference_seconds": round(time.perf_counter() - t_inf, 4),
        "sequences": outputs,
    }
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(json.dumps(result, indent=2), encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description="Isolated ESM-2 8M sequence embedding extractor")
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    extract_embeddings(args.manifest, args.out)


if __name__ == "__main__":
    main()
