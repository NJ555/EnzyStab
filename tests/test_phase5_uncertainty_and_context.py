"""Phase 5 unit and scientific regression tests (PRD §5.4–5.5, §7.4–7.5, §8.8, §9, §17)."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from ml.calibration.uncertainty import (
    assess_ood_and_abstention,
    compute_disagreement_summary,
    fit_cluster_conformal,
)
from ml.evaluation.prioritization import (
    build_triage_tags,
    evidence_first_view,
    pareto_frontier_view,
    stability_first_view,
    validate_recommendation_text,
)
from ml.structure.annotations import _extract_uniprot_functional_features

PROJECT_ROOT = Path(__file__).resolve().parent.parent


def _synthetic_calib_df(n_clusters: int = 19, bloat_cluster_rows: int = 200) -> pd.DataFrame:
    rows = []
    # Cluster 0 has a bloated DMS scan with tiny error 0.1; clusters 1..n-1 have 2 rows each with escalating error
    for i in range(bloat_cluster_rows):
        rows.append(
            {
                "proposed_split": "calibration",
                "cluster_id": "c_00",
                "pred_spurs": 1.0,
                "ddg_enzystab_kcal_mol": 1.1,
            }
        )
    for c in range(1, n_clusters):
        err = float(c) * 0.25
        rows.append(
            {
                "proposed_split": "calibration",
                "cluster_id": f"c_{c:02d}",
                "pred_spurs": 0.0,
                "ddg_enzystab_kcal_mol": err,
            }
        )
        rows.append(
            {
                "proposed_split": "calibration",
                "cluster_id": f"c_{c:02d}",
                "pred_spurs": 0.0,
                "ddg_enzystab_kcal_mol": 0.05,
            }
        )
    return pd.DataFrame(rows)


@pytest.mark.parametrize("bad_split", ["train", "test"])
def test_conformal_calibrator_rejects_train_or_test_leakage(bad_split: str):
    df = _synthetic_calib_df(n_clusters=5, bloat_cluster_rows=2)
    df.loc[0, "proposed_split"] = bad_split
    with pytest.raises(ValueError, match="strictly the 'calibration' split"):
        fit_cluster_conformal(df, "pred_spurs", model_name="SPURS")


def test_cluster_exchangeability_prevents_bloated_cluster_dominance_and_flags_lt20():
    df_19 = _synthetic_calib_df(n_clusters=19, bloat_cluster_rows=300)
    cal_19 = fit_cluster_conformal(df_19, "pred_spurs", model_name="SPURS", n_rep_draws=200)
    assert cal_19.calibration_clusters == 19
    assert cal_19.exploratory_coarse is True
    # Even though 300/336 rows have error 0.1, cluster_max conformal reflects cluster-level tail (not 0.1!)
    assert cal_19.q_cluster_max_90 >= 4.0
    assert cal_19.q_cluster_single_rep_90 >= 2.0

    df_20 = _synthetic_calib_df(n_clusters=20, bloat_cluster_rows=10)
    cal_20 = fit_cluster_conformal(df_20, "pred_spurs", model_name="SPURS", n_rep_draws=200)
    assert cal_20.calibration_clusters == 20
    assert cal_20.exploratory_coarse is False


def test_disagreement_ood_and_insufficient_evidence_triggers():
    d_agree = compute_disagreement_summary(-1.2, -0.9)
    assert d_agree["directional_agreement"] == "both_stabilizing"
    assert d_agree["high_disagreement_flag"] is False

    d_mix = compute_disagreement_summary(-1.1, 0.8)
    assert d_mix["directional_agreement"] == "mixed_disagreement"
    assert d_mix["high_disagreement_flag"] is True
    assert d_mix["abs_disagreement_kcal_mol"] == pytest.approx(1.9)

    # Missing coordinates -> insufficient_evidence abstain
    o_missing = assess_ood_and_abstention(
        has_coordinates=False,
        mapping_status="OK",
        structure_source="none",
        local_plddt=None,
        nearest_train_seq_id=0.95,
        esm2_cosine_dist=0.01,
        abs_disagreement=0.1,
        directional_agreement="both_stabilizing",
    )
    assert o_missing["abstain_insufficient_evidence"] is True
    assert o_missing["evidence_status"] == "insufficient_evidence"

    # Very low pLDDT (<50) -> abstain; moderate low pLDDT (<70) + novel cluster -> caution
    o_very_low = assess_ood_and_abstention(
        has_coordinates=True,
        mapping_status="OK",
        structure_source="alphafold_db",
        local_plddt=42.0,
        nearest_train_seq_id=0.50,
        esm2_cosine_dist=0.02,
        abs_disagreement=0.1,
        directional_agreement="both_stabilizing",
    )
    assert o_very_low["abstain_insufficient_evidence"] is True

    o_caution = assess_ood_and_abstention(
        has_coordinates=True,
        mapping_status="OK",
        structure_source="alphafold_db",
        local_plddt=65.0,
        nearest_train_seq_id=0.15,
        esm2_cosine_dist=0.05,
        abs_disagreement=0.2,
        directional_agreement="both_stabilizing",
    )
    assert o_caution["abstain_insufficient_evidence"] is False
    assert o_caution["evidence_status"] == "caution"
    assert o_caution["ood_novel_cluster_warning"] is True
    assert o_caution["low_structure_confidence_warning"] is True


def test_uniprot_homology_vs_curated_evidence_separation(tmp_path: Path):
    (tmp_path / "uniprot_entries").mkdir(parents=True)
    (tmp_path / "uniprot_entries" / "P12345.json").write_text(
        json.dumps(
            {
                "features": [
                    {
                        "type": "Active site",
                        "location": {"start": {"value": 10}, "end": {"value": 10}},
                        "description": "Experimentally validated nucleophile",
                        "evidences": [{"evidenceCode": "ECO:0000269"}],
                    },
                    {
                        "type": "Binding site",
                        "location": {"start": {"value": 25}, "end": {"value": 25}},
                        "description": "By similarity motif",
                        "evidences": [{"evidenceCode": "ECO:0000250"}],
                    },
                ]
            }
        ),
        encoding="utf-8",
    )
    feats = _extract_uniprot_functional_features("P12345", tmp_path)
    by_pos = {f["pos"]: f for f in feats}
    assert by_pos[10]["evidence_tier"] == "curated_or_experimental"
    assert by_pos[25]["evidence_tier"] == "homology_or_rule_inferred"


def test_prioritization_pareto_frontier_and_prohibited_language():
    df = pd.DataFrame(
        [
            {
                "mutation": "M1A",
                "pred_spurs": -1.5,
                "pred_thermompnn": -1.4,
                "abs_disagreement_kcal_mol": 0.1,
                "directional_agreement": "both_stabilizing",
                "evidence_status": "sufficient",
                "abstain_insufficient_evidence": False,
                "structure_source": "experimental_pdb",
                "heuristic_distance_band": "Direct overlap",
                "direct_functional_overlap": True,
                "min_dist_curated_mcsa_angstrom": 0.0,
                "min_dist_uniprot_curated_angstrom": 0.0,
                "min_dist_metal_or_cofactor_angstrom": np.nan,
                "possible_oligomer_interface_flag": False,
                "high_disagreement_warning": False,
                "ood_novel_cluster_warning": False,
            },
            {
                "mutation": "M2V",
                "pred_spurs": -1.0,
                "pred_thermompnn": -1.0,
                "abs_disagreement_kcal_mol": 0.0,
                "directional_agreement": "both_stabilizing",
                "evidence_status": "sufficient",
                "abstain_insufficient_evidence": False,
                "structure_source": "experimental_pdb",
                "heuristic_distance_band": "> 8 Å",
                "direct_functional_overlap": False,
                "min_dist_curated_mcsa_angstrom": 18.0,
                "min_dist_uniprot_curated_angstrom": 18.0,
                "min_dist_metal_or_cofactor_angstrom": np.nan,
                "possible_oligomer_interface_flag": False,
                "high_disagreement_warning": False,
                "ood_novel_cluster_warning": False,
            },
            {
                "mutation": "M3L",
                # Strictly dominated by M2V (less stabilizing, higher disagreement, closer to site)
                "pred_spurs": -0.7,
                "pred_thermompnn": -0.6,
                "abs_disagreement_kcal_mol": 0.1,
                "directional_agreement": "both_stabilizing",
                "evidence_status": "sufficient",
                "abstain_insufficient_evidence": False,
                "structure_source": "experimental_pdb",
                "heuristic_distance_band": "5–8 Å",
                "direct_functional_overlap": False,
                "min_dist_curated_mcsa_angstrom": 6.0,
                "min_dist_uniprot_curated_angstrom": 6.0,
                "min_dist_metal_or_cofactor_angstrom": np.nan,
                "possible_oligomer_interface_flag": False,
                "high_disagreement_warning": False,
                "ood_novel_cluster_warning": False,
            },
        ]
    )

    stab = stability_first_view(df)
    assert stab.iloc[0]["mutation"] == "M1A"

    ev = evidence_first_view(df)
    assert ev.iloc[0]["mutation"] == "M2V"

    par = pareto_frontier_view(df)
    opt_muts = set(par[par["pareto_optimal"]]["mutation"])
    assert opt_muts == {"M1A", "M2V"}
    assert "M3L" not in opt_muts

    for row in df.to_dict(orient="records"):
        tags = build_triage_tags(row)
        assert any("Consider experimental validation" in t for t in tags)

    with pytest.raises(ValueError, match="Prohibited PRD §9.3"):
        validate_recommendation_text("This is a safe mutation and activity will be preserved.")


E3_E4_PATH = PROJECT_ROOT / "docs" / "experiments" / "E3_E4_results.json"


@pytest.mark.skipif(not E3_E4_PATH.exists(), reason="E3_E4_results.json not generated yet")
def test_e3_e4_results_schema_and_case_studies():
    data = json.loads(E3_E4_PATH.read_text(encoding="utf-8"))
    e4 = data["e4_uncertainty_and_ood"]
    assert e4["calibrators"]["spurs"]["calibration_clusters"] == 19
    assert e4["calibrators"]["spurs"]["exploratory_coarse"] is True
    assert e4["test_conformal_coverage"]["spurs_cluster_single_rep_90"]["n_clusters"] == 10
    assert e4["test_conformal_coverage"]["spurs_cluster_single_rep_90"]["n_mutations"] == 117
    assert data["e3_benchmark_catalytic_audit"]["proteins_total"] == 97
    assert set(data["case_studies"].keys()) == {"P00720", "P9WGE7", "P00918"}
