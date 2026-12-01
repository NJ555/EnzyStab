"""Phase 3 unit and scientific regression tests (PRD §17.3)."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from ml.adapters.spurs_adapter import default_spurs_config, run_spurs_batch
from ml.evaluation.metrics import (
    cluster_macro_mae,
    compute_slice_metrics,
    paired_cluster_bootstrap_diff,
)
from ml.models.physicochemical_baseline import fit_and_predict_physicochemical_baselines


PROJECT_ROOT = Path(__file__).resolve().parent.parent


def test_cluster_macro_mae_weights_clusters_equally():
    # Cluster A has 9 rows with err=0.0; Cluster B has 1 row with err=2.0
    # Row MAE = 0.2, but Cluster-macro MAE = (0.0 + 2.0) / 2 = 1.0
    df = pd.DataFrame(
        {
            "cluster_id": ["cA"] * 9 + ["cB"],
            "seq_sha256": ["sA"] * 9 + ["sB"],
            "ddg_enzystab_kcal_mol": [0.0] * 10,
            "pred": [0.0] * 9 + [2.0],
        }
    )
    macro, per_cl = cluster_macro_mae(df, "pred")
    assert macro == pytest.approx(1.0)
    assert len(per_cl) == 2

    m = compute_slice_metrics(df, "pred", n_boot=200, seed=42)
    assert m["cluster_macro_mae"] == pytest.approx(1.0)
    assert m["row_mae"] == pytest.approx(0.2)

    boot = paired_cluster_bootstrap_diff(df, "pred", "ddg_enzystab_kcal_mol", n_boot=200, seed=42)
    assert boot["diff_a_minus_b"] == pytest.approx(1.0)


def test_untouched_test_set_guard_rejects_test_in_train_df():
    bad_train = pd.DataFrame(
        {
            "proposed_split": ["train", "test"],
            "wt_aa": ["A", "V"],
            "mut_aa": ["V", "A"],
            "position_1idx": [10, 20],
            "sequence_length": [100, 100],
            "ddg_enzystab_kcal_mol": [1.0, -0.5],
        }
    )
    with pytest.raises(ValueError, match="strictly on the 'train' split"):
        fit_and_predict_physicochemical_baselines(bad_train, bad_train)


def test_frozen_split_manifest_is_disjoint_and_tracks_exposure():
    summary_path = PROJECT_ROOT / "docs" / "experiments" / "E1_split_manifest_summary.json"
    assert summary_path.exists()
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    clusters = summary["clusters"]
    splits_seen = {}
    for c in clusters:
        cid = c["cluster_id"]
        assert cid not in splits_seen
        splits_seen[cid] = c["split"]
        assert c["spurs_exposure"] in {"known_supervised_overlap", "no_known_supervised_overlap", "exposure_unknown"}
        assert c["thermompnn_exposure"] in {"known_supervised_overlap", "no_known_supervised_overlap", "exposure_unknown"}
        if c["split"] == "test":
            assert c["joint_zero_overlap"] is True


SPURS_PY = PROJECT_ROOT / "artifacts" / "envs" / "spurs" / "Scripts" / "python.exe"
SPURS_DOCK1 = PROJECT_ROOT / "artifacts" / "baselines" / "SPURS" / "data" / "inference_example" / "DOCK1_MOUSE.pdb"


@pytest.mark.skipif(
    not (SPURS_PY.exists() and SPURS_DOCK1.exists()),
    reason="SPURS isolated environment or example PDB not present",
)
def test_spurs_sign_orientation_and_wt_zero_control():
    cfg = default_spurs_config(PROJECT_ROOT)
    res = run_spurs_batch(
        cfg,
        jobs=[
            {
                "job_id": "dock1_sign_check",
                "pdb_path": str(SPURS_DOCK1),
                "chain_id": "A",
                "mode": "list",
                "mutations": [{"position_0idx": 0, "wildtype": "W", "mutation": "A"}],
            }
        ],
    )
    assert res["raw_sign_convention"] == "negative_is_stabilizing"
    job = res["jobs"][0]
    assert job["status"] == "ok"
    pred = job["predictions"][0]
    assert pred["ddg_wt_control"] == pytest.approx(0.0, abs=1e-5)
    assert pred["ddg_enzystab_kcal_mol"] > 0.0
    assert pred["stability_class"] == "Destabilizing"


E1_RESULTS_PATH = PROJECT_ROOT / "docs" / "experiments" / "E1_results.json"


@pytest.mark.skipif(
    not E1_RESULTS_PATH.exists(),
    reason="E1 benchmark results not generated yet",
)
def test_e1_results_schema_and_bootstrap_bounds():
    res = json.loads(E1_RESULTS_PATH.read_text(encoding="utf-8"))
    assert res["experiment_id"] == "E1"
    p = res["primary_comparison_common_test"]
    assert p["n_clusters"] >= 10
    assert p["n_mutations"] >= 100
    lo, hi = p["diff_ci95"]
    assert lo <= p["diff_a_minus_b"] <= hi

    for slice_name in (
        "test_megascale_zero_overlap",
        "test_joint_zero_overlap",
        "nontest_megascale_known_overlap_contrast",
        "nontest_fireprot_or_mega_overlap_contrast",
    ):
        assert slice_name in res["exposure_stratified_slices"]
