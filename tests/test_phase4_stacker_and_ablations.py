"""Phase 4 unit and scientific regression tests (PRD §8.4, §14.3, §17.3)."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from ml.models.esm2_seq_baseline import fit_and_predict_path_b_esm2_struct
from ml.models.stacker import (
    StackerCandidate,
    compute_sample_weights,
    evaluate_candidate_group_cv,
    fit_and_predict_stacker,
    select_exposure_train_rows,
)

PROJECT_ROOT = Path(__file__).resolve().parent.parent


def _synthetic_df(splits: list[str] | None = None) -> pd.DataFrame:
    n = 24
    if splits is None:
        splits = ["train"] * n
    clusters = [f"c{i // 4}" for i in range(n)]
    rng = np.random.default_rng(7)
    sp = rng.normal(1.0, 1.0, size=n)
    th = sp + rng.normal(0.0, 0.3, size=n)
    return pd.DataFrame(
        {
            "proposed_split": splits,
            "cluster_id": clusters,
            "spurs_exposure": ["no_known_supervised_overlap"] * n,
            "thermompnn_exposure": ["no_known_supervised_overlap"] * 12 + ["known_supervised_overlap"] * 12,
            "joint_zero_overlap": [True] * 12 + [False] * 12,
            "pred_spurs": sp,
            "pred_thermompnn": th,
            "ddg_enzystab_kcal_mol": 0.6 * sp + 0.4 * th + rng.normal(0.0, 0.1, size=n),
            "wt_aa": ["A"] * n,
            "mut_aa": ["V"] * n,
            "position_1idx": np.arange(1, n + 1),
            "sequence_length": [200] * n,
            "rsasa_chain": np.linspace(0.0, 0.8, n),
            "rsasa_assembly": np.linspace(0.0, 0.7, n),
            "delta_rsasa_interface": np.zeros(n),
            "local_contacts_8a_intra": [8.0] * n,
            "local_contacts_8a_inter": [0.0] * n,
            "secondary_structure": ["helix"] * n,
            "structure_source": ["experimental_pdb"] * n,
            "resolution_angstrom": [1.8] * n,
            "local_plddt": [np.nan] * n,
        }
    )


@pytest.mark.parametrize("bad_split", ["calibration", "test"])
def test_stacker_and_path_b_reject_calibration_or_test_leakage(bad_split: str):
    splits = ["train"] * 23 + [bad_split]
    bad_df = _synthetic_df(splits=splits)
    cand = StackerCandidate(name="ridge_test", family="ridge", params={"alpha": 10.0})

    with pytest.raises(ValueError, match="never calibration/test"):
        select_exposure_train_rows(bad_df, "strict_zero_overlap")

    with pytest.raises(ValueError, match="never calibration/test"):
        fit_and_predict_stacker(bad_df, bad_df.iloc[:2], cand)

    with pytest.raises(ValueError, match="never calibration/test"):
        fit_and_predict_path_b_esm2_struct(
            train_df=bad_df,
            eval_df=bad_df.iloc[:2],
            spurs_python=PROJECT_ROOT / "nonexistent",
            embedding_cache_dir=PROJECT_ROOT / "nonexistent",
        )


def test_exposure_stratification_and_cluster_balanced_weights():
    df = _synthetic_df()
    # Mark cluster c5 as MegaScale overlapping
    df.loc[df["cluster_id"] == "c5", "spurs_exposure"] = "known_supervised_overlap"

    strict = select_exposure_train_rows(df, "strict_zero_overlap")
    assert strict["joint_zero_overlap"].all()
    assert len(strict) == 12
    assert strict["cluster_id"].nunique() == 3

    mega_unexp = select_exposure_train_rows(df, "megascale_unexposed")
    assert (mega_unexp["spurs_exposure"] == "no_known_supervised_overlap").all()
    assert "c5" not in set(mega_unexp["cluster_id"])
    assert len(mega_unexp) == 20

    # Unbalanced clusters should receive equal total cluster mass under cluster_balanced
    unbal = df.iloc[[0, 1, 2, 3, 4]].copy()  # c0 has 4 rows, c1 has 1 row
    sw = compute_sample_weights(unbal, "cluster_balanced")
    assert sw.sum() == pytest.approx(len(unbal))
    c0_mass = sw[:4].sum()
    c1_mass = sw[4:].sum()
    assert c0_mass == pytest.approx(c1_mass)


def test_group_cv_and_deterministic_stacker_inference():
    df = _synthetic_df()
    cand_enet = StackerCandidate(
        name="enet_det",
        family="elastic_net",
        params={"alpha": 0.2, "l1_ratio": 0.5},
        weight_mode="uniform",
        feature_mode="full",
    )
    cv_res = evaluate_candidate_group_cv(df, cand_enet, n_splits=3)
    assert cv_res["n_clusters"] == 6
    assert cv_res["n_folds"] == 3
    assert np.isfinite(cv_res["cv_cluster_macro_mae"])

    tr = df.iloc[:16].copy()
    ev = df.iloc[16:].copy()
    p1, _ = fit_and_predict_stacker(tr, ev, cand_enet, seeds=(42,))
    p2, _ = fit_and_predict_stacker(tr, ev, cand_enet, seeds=(42,))
    assert np.allclose(p1, p2, atol=1e-12)

    cand_gbdt = StackerCandidate(
        name="gbdt_det",
        family="gbdt_shallow",
        params={"max_depth": 1, "max_iter": 20, "max_bins": 32, "min_samples_leaf": 3},
        weight_mode="uniform",
        feature_mode="full",
    )
    g1, _ = fit_and_predict_stacker(tr, ev, cand_gbdt, seeds=(42, 43, 44))
    g2, _ = fit_and_predict_stacker(tr, ev, cand_gbdt, seeds=(42, 43, 44))
    assert np.allclose(g1, g2, atol=1e-12)


E2_E5_RESULTS_PATH = PROJECT_ROOT / "docs" / "experiments" / "E2_E5_results.json"


@pytest.mark.skipif(not E2_E5_RESULTS_PATH.exists(), reason="E2/E5 results JSON not generated")
def test_e2_e5_results_and_gate_e_verdict_consistency():
    res = json.loads(E2_E5_RESULTS_PATH.read_text(encoding="utf-8"))
    assert res["calibration_split_status"] == "untouched_reserved_for_phase5"
    assert res["common_test_summary"]["n_clusters"] == 10
    assert res["common_test_summary"]["n_mutations"] == 117
    assert res["common_test_excluding_p03958_outlier"]["n_clusters"] == 9
    assert res["common_test_excluding_p03958_outlier"]["n_mutations"] == 116

    gd = res["gate_e_decision"]
    assert gd["verdict"] in {"GO", "NO-GO"}
    # Primary path A failed to improve over SPURS in E2, so verdict must match rule
    if not (gd["checks"]["beats_both_point_mae"] and gd["checks"]["credible_bootstrap_ci_vs_both"]):
        assert gd["verdict"] == "NO-GO"
