"""Sequence-only ESM-2 (8M) frozen-embedding Ridge baseline for Experiment E1.

Strictly separated from structure-based models (SPURS, ThermoMPNN).
Fitted ONLY on the `train` split using:
  - Frozen per-residue ESM-2 8M embedding (320-d) at the mutated position
  - Mean-pooled sequence embedding (320-d)
  - Wild-type and mutant amino-acid one-hot indicators (40-d)
"""

from __future__ import annotations

import json
import subprocess
import tempfile
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler


AA_LIST = list("ACDEFGHIKLMNPQRSTVWY")
AA_IDX = {a: i for i, a in enumerate(AA_LIST)}


def ensure_esm2_embeddings(
    df: pd.DataFrame,
    spurs_python: Path,
    embedding_cache_dir: Path,
) -> dict[str, str]:
    """Extract/load cached ESM-2 8M residue embeddings for all unique sequences in `df`."""
    unique_seqs = df[["seq_sha256", "wt_sequence"]].drop_duplicates()
    items = [
        {"seq_sha256": row.seq_sha256, "wt_sequence": row.wt_sequence}
        for row in unique_seqs.itertuples()
    ]
    runner = Path(__file__).resolve().parent.parent / "adapters" / "esm2_seq_runner.py"
    with tempfile.TemporaryDirectory() as tmp:
        tmp_p = Path(tmp)
        req_p = tmp_p / "req.json"
        out_p = tmp_p / "out.json"
        req_p.write_text(
            json.dumps(
                {
                    "model_name": "esm2_t6_8M_UR50D",
                    "embedding_cache_dir": str(embedding_cache_dir),
                    "items": items,
                },
                indent=2,
            ),
            encoding="utf-8",
        )
        proc = subprocess.run(
            [str(spurs_python), str(runner), "--manifest", str(req_p), "--out", str(out_p)],
            capture_output=True,
            text=True,
            check=False,
        )
        if proc.returncode != 0:
            raise RuntimeError(f"ESM-2 embedding runner failed:\n{proc.stderr}")
        res = json.loads(out_p.read_text(encoding="utf-8"))
    return {
        k: v["npz_path"]
        for k, v in res.get("sequences", {}).items()
        if v.get("status") == "ok"
    }


def _build_feature_matrix(df: pd.DataFrame, npz_map: dict[str, str]) -> tuple[np.ndarray, np.ndarray]:
    """Return (X_features, valid_mask)."""
    loaded: dict[str, np.ndarray] = {}
    mean_pooled: dict[str, np.ndarray] = {}
    feats = []
    valid = []
    for row in df.to_dict(orient="records"):
        s_hash = row["seq_sha256"]
        pos = int(row["position_1idx"]) - 1
        wt = str(row["wt_aa"]).upper()
        mt = str(row["mut_aa"]).upper()
        if s_hash not in npz_map or wt not in AA_IDX or mt not in AA_IDX:
            feats.append(np.zeros(320 + 320 + 40, dtype=np.float32))
            valid.append(False)
            continue
        if s_hash not in loaded:
            arr = np.load(npz_map[s_hash])["embeddings"]
            loaded[s_hash] = arr
            mean_pooled[s_hash] = arr.mean(axis=0)
        arr = loaded[s_hash]
        if pos < 0 or pos >= len(arr):
            feats.append(np.zeros(320 + 320 + 40, dtype=np.float32))
            valid.append(False)
            continue
        aa_vec = np.zeros(40, dtype=np.float32)
        aa_vec[AA_IDX[wt]] = 1.0
        aa_vec[20 + AA_IDX[mt]] = 1.0
        feats.append(np.concatenate([arr[pos], mean_pooled[s_hash], aa_vec]))
        valid.append(True)
    return np.vstack(feats), np.array(valid, dtype=bool)


def fit_and_predict_esm2_seq_baseline(
    train_df: pd.DataFrame,
    eval_df: pd.DataFrame,
    spurs_python: Path,
    embedding_cache_dir: Path,
    seed: int = 42,
) -> np.ndarray:
    if not set(train_df["proposed_split"].unique()).issubset({"train"}):
        raise ValueError("ESM-2 sequence-only baseline must be fitted strictly on the 'train' split!")

    combined = pd.concat([train_df, eval_df], ignore_index=True)
    npz_map = ensure_esm2_embeddings(combined, spurs_python, embedding_cache_dir)

    X_tr, m_tr = _build_feature_matrix(train_df, npz_map)
    y_tr = train_df["ddg_enzystab_kcal_mol"].to_numpy(dtype=float)[m_tr]
    X_ev, m_ev = _build_feature_matrix(eval_df, npz_map)

    scaler = StandardScaler()
    X_tr_sc = scaler.fit_transform(X_tr[m_tr])
    model = Ridge(alpha=500.0, random_state=seed)
    model.fit(X_tr_sc, y_tr)

    preds = np.full(len(eval_df), np.nan, dtype=float)
    if m_ev.any():
        preds[m_ev] = model.predict(scaler.transform(X_ev[m_ev]))
    return preds
