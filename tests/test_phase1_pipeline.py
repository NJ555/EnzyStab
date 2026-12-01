"""Phase 1 unit and data-integrity tests for ingestion, EC filtering,
deduplication/conflict handling, and cluster-disjoint split invariants.
"""

import json
from pathlib import Path
import pandas as pd
import pytest

from ml.data_pipeline.harmonize_and_audit import extract_top_ec_classes
from ml.data_pipeline.thermomutdb_ingest import ingest_thermomutdb


PROJECT_ROOT = Path(__file__).resolve().parent.parent


def test_ec_extraction_requires_explicit_ec_format():
    assert extract_top_ec_classes(["3.2.1.17", "1.1.1.1"]) == ["EC 1", "EC 3"]
    assert extract_top_ec_classes(["3.4.-.-"]) == ["EC 3"]
    # Protein names or invalid strings must never be inferred as enzymes
    assert extract_top_ec_classes(["Lysozyme", "Hydrolase", "9.1.1.1", ""]) == []


def test_thermomutdb_ingest_separates_verified_conflicts_and_unverified(tmp_path: Path):
    sample = {
        "rows": [
            {
                "id": 1,
                "protein": "Lysozyme",
                "uniprot": "P00720",
                "mutation_type": "Single",
                "mutation_code": "A50V",
                "ddg": 1.2,
                "dtm": None,
                "effect": "stabilizing",
                "PMID": 1001,
            },
            {
                "id": 2,
                "protein": "Lysozyme",
                "uniprot": "P00720",
                "mutation_type": "Single",
                "mutation_code": "A50G",
                "ddg": -1.8,
                "dtm": -4.0,
                "effect": "destabilizing",
                "PMID": 1001,
            },
            {
                "id": 3,
                "protein": "Lysozyme",
                "uniprot": "P00720",
                "mutation_type": "Single",
                "mutation_code": "A50D",
                "ddg": 1.5,
                "dtm": None,
                "effect": "destabilizing",  # sign-effect conflict!
                "PMID": 1002,
            },
            {
                "id": 4,
                "protein": "Lysozyme",
                "uniprot": "P00720",
                "mutation_type": "single",
                "mutation_code": "A50E",
                "ddg": 0.9,
                "dtm": None,
                "effect": None,  # unverified 2026 sign
                "PMID": 1003,
            },
            {
                "id": 5,
                "protein": "Lysozyme",
                "uniprot": "P00720",
                "mutation_type": "Multiple",
                "mutation_code": "A50V,G51A",
                "ddg": 2.0,
                "dtm": None,
                "effect": "stabilizing",
                "PMID": 1004,
            },
        ]
    }
    in_json = tmp_path / "tm.json"
    in_json.write_text(json.dumps(sample), encoding="utf-8")
    out_dir = tmp_path / "out"

    audit = ingest_thermomutdb(in_json, out_dir)
    assert audit["total_raw_rows"] == 5
    assert audit["sign_status_counts"]["VERIFIED_LEGACY"] == 2
    assert audit["sign_status_counts"]["EFFECT_SIGN_CONFLICT"] == 1
    assert audit["sign_status_counts"]["UNVERIFIED_2026"] == 1
    assert audit["single_dtm_rows_total"] == 1

    df = pd.read_parquet(out_dir / "thermomutdb_single_ddg.parquet")
    row1 = df.loc[df["thermomut_id"] == 1].iloc[0]
    assert row1["ddg_enzystab_kcal_mol"] == pytest.approx(-1.2)
    assert row1["stability_class"] == "Stabilizing"

    row2 = df.loc[df["thermomut_id"] == 2].iloc[0]
    assert row2["ddg_enzystab_kcal_mol"] == pytest.approx(+1.8)
    assert row2["stability_class"] == "Destabilizing"

    row3 = df.loc[df["thermomut_id"] == 3].iloc[0]
    assert pd.isna(row3["ddg_enzystab_kcal_mol"])

    row4 = df.loc[df["thermomut_id"] == 4].iloc[0]
    assert pd.isna(row4["ddg_enzystab_kcal_mol"])


CLEAN_PARQUET = PROJECT_ROOT / "artifacts" / "processed" / "enzyme_clean_ddg.parquet"


@pytest.mark.skipif(
    not CLEAN_PARQUET.exists(),
    reason="Phase 1 clean dataset has not been generated yet",
)
def test_phase1_clean_dataset_invariants_and_cluster_disjointness():
    df = pd.read_parquet(CLEAN_PARQUET)
    assert len(df) > 0
    assert df["ddg_enzystab_kcal_mol"].notna().all()
    assert df["ec_top_classes"].apply(len).gt(0).all()

    # Every cluster_id must appear in strictly one split
    cluster_splits = df.groupby("cluster_id")["proposed_split"].nunique()
    assert (cluster_splits == 1).all(), "Cluster leakage across proposed_split!"

    # Every (seq_sha256, mutation) must be unique in the clean table
    assert not df.duplicated(subset=["seq_sha256", "mutation"]).any()
