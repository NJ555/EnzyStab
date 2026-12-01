"""Freeze immutable Phase 1 split manifest before Phase 3 benchmark evaluation."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent


def freeze_split_manifest() -> dict:
    clean_path = PROJECT_ROOT / "artifacts" / "processed" / "enzyme_clean_ddg.parquet"
    df = pd.read_parquet(clean_path)

    # Verify strict cluster disjointness
    cluster_splits = df.groupby("cluster_id")["proposed_split"].nunique()
    if not (cluster_splits == 1).all():
        raise AssertionError("Cluster leakage detected across proposed splits!")

    # Write full local manifest (gitignored in artifacts/)
    local_cols = [
        "source_db",
        "source_record_id",
        "uniprot_kb",
        "ec_numbers",
        "seq_sha256",
        "cluster_id",
        "mutation",
        "ddg_enzystab_kcal_mol",
        "stability_class",
        "spurs_exposure",
        "thermompnn_exposure",
        "joint_zero_overlap",
        "proposed_split",
    ]
    local_manifest_csv = PROJECT_ROOT / "artifacts" / "processed" / "split_manifest_v1.csv"
    df[local_cols].to_csv(local_manifest_csv, index=False)
    manifest_sha256 = hashlib.sha256(local_manifest_csv.read_bytes()).hexdigest()

    # Write non-restricted git-tracked summary manifest (cluster IDs, UniProt IDs, split, counts, exposure)
    clusters_summary = []
    for cid, grp in df.groupby("cluster_id", sort=True):
        clusters_summary.append(
            {
                "cluster_id": cid,
                "split": str(grp["proposed_split"].iloc[0]),
                "uniprot_accessions": sorted({str(u) for u in grp["uniprot_kb"].dropna()}),
                "ec_top_classes": sorted({ec for sub in grp["ec_top_classes"] for ec in sub}),
                "n_sequences": int(grp["seq_sha256"].nunique()),
                "n_mutations": int(len(grp)),
                "n_stabilizing": int((grp["stability_class"] == "Stabilizing").sum()),
                "spurs_exposure": str(grp["spurs_exposure"].iloc[0]),
                "thermompnn_exposure": str(grp["thermompnn_exposure"].iloc[0]),
                "joint_zero_overlap": bool(grp["joint_zero_overlap"].all()),
            }
        )

    summary = {
        "manifest_version": "enzystab_split_v1",
        "dataset_release": "enzystab_phase1_v1",
        "clustering_criteria": "mmseqs2 --min-seq-id 0.3 -c 0.8 --cov-mode 0",
        "local_manifest_sha256": manifest_sha256,
        "total_clusters": len(clusters_summary),
        "total_mutations": int(len(df)),
        "split_totals": {
            sp: {
                "clusters": int(g["cluster_id"].nunique()),
                "mutations": int(len(g)),
                "stabilizing": int((g["stability_class"] == "Stabilizing").sum()),
            }
            for sp, g in df.groupby("proposed_split")
        },
        "foundation_pretraining_note": (
            "no_known_supervised_overlap reflects audit against retrievable supervised stability-training "
            "corpora (MegaScale and ThermoMPNN fireprot_splits train+val); ESM-2 / ProteinMPNN pretraining "
            "corpora cannot be exhaustively audited."
        ),
        "clusters": clusters_summary,
    }
    summary_path = PROJECT_ROOT / "docs" / "experiments" / "E1_split_manifest_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


if __name__ == "__main__":
    out = freeze_split_manifest()
    print("Frozen manifest SHA256:", out["local_manifest_sha256"])
    print("Split totals:", json.dumps(out["split_totals"], indent=2))
