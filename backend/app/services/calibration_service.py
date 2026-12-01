"""Phase 5 conformal & OOD helper service for backend single/scan inference."""

from __future__ import annotations

import json
from functools import lru_cache
from pathlib import Path
from typing import Any

from backend.app.core.config import Settings
from ml.calibration.uncertainty import (
    ConformalCalibrator,
    assess_ood_and_abstention,
    compute_disagreement_summary,
)
from ml.evaluation.prioritization import build_triage_tags


@lru_cache(maxsize=4)
def _load_conformal_from_json(json_path_str: str) -> dict[str, ConformalCalibrator]:
    p = Path(json_path_str)
    if p.exists():
        data = json.loads(p.read_text(encoding="utf-8"))
        cals = (data.get("e4_uncertainty_and_ood") or {}).get("calibrators") or {}
        out: dict[str, ConformalCalibrator] = {}
        for key in ("spurs", "thermompnn"):
            if key in cals:
                c = cals[key]
                out[key] = ConformalCalibrator(
                    model_name=c["model_name"],
                    calibration_clusters=int(c["calibration_clusters"]),
                    calibration_mutations=int(c["calibration_mutations"]),
                    coverage_unit=c["coverage_unit"],
                    exploratory_coarse=bool(c["exploratory_coarse"]),
                    q_cluster_max_90=float(c["q_cluster_max_90"]),
                    q_cluster_single_rep_90=float(c["q_cluster_single_rep_90"]),
                    q_cluster_max_80=float(c["q_cluster_max_80"]),
                    cluster_max_scores=list(c.get("cluster_max_scores") or []),
                    notes=c["notes"],
                )
        if len(out) == 2:
            return out

    # Fallback matching locked Phase 5 calibration constants (M=19 eligible clusters)
    note = (
        "Calibrated on M=19 independent 30%-identity clusters (255 mutations). "
        "Labeled EXPLORATORY/COARSE per PRD §8.8 because eligible M < 20 clusters."
    )
    return {
        "spurs": ConformalCalibrator(
            model_name="SPURS",
            calibration_clusters=19,
            calibration_mutations=255,
            coverage_unit="protein_cluster_30pct_id",
            exploratory_coarse=True,
            q_cluster_max_90=15.8758,
            q_cluster_single_rep_90=5.3131,
            q_cluster_max_80=5.5458,
            cluster_max_scores=[],
            notes=note,
        ),
        "thermompnn": ConformalCalibrator(
            model_name="ThermoMPNN",
            calibration_clusters=19,
            calibration_mutations=255,
            coverage_unit="protein_cluster_30pct_id",
            exploratory_coarse=True,
            q_cluster_max_90=16.7439,
            q_cluster_single_rep_90=5.3643,
            q_cluster_max_80=5.4417,
            cluster_max_scores=[],
            notes=note,
        ),
    }


def get_calibrators(settings: Settings) -> dict[str, ConformalCalibrator]:
    return _load_conformal_from_json(str(settings.e3_e4_results_json.resolve()))


@lru_cache(maxsize=4)
def _load_seq_ood_lookup(e3_json_path: str) -> dict[str, dict[str, Any]]:
    p = Path(e3_json_path)
    out: dict[str, dict[str, Any]] = {}
    if p.exists():
        data = json.loads(p.read_text(encoding="utf-8"))
        for acc, cs in (data.get("case_studies") or {}).items():
            out[acc.upper()] = {
                "nearest_train_seq_id": cs.get("nearest_train_seq_id"),
                "esm2_cosine_dist": cs.get("esm2_cosine_dist"),
            }
    return out


def lookup_sequence_ood_signals(
    settings: Settings,
    uniprot_accession: str | None,
    sequence_hash: str,
) -> tuple[float | None, float | None]:
    # Check demo manifest first, then E3_E4 case study lookup
    demo_idx = settings.demo_fixtures_dir / "manifest.json"
    if demo_idx.exists():
        manifest = json.loads(demo_idx.read_text(encoding="utf-8"))
        for item in manifest.get("fixtures", []):
            if item.get("sequence_hash") == sequence_hash or (
                uniprot_accession and str(item.get("uniprot_accession") or "").upper() == uniprot_accession.upper()
            ):
                return item.get("nearest_train_seq_id"), item.get("esm2_cosine_dist")

    if uniprot_accession:
        lu = _load_seq_ood_lookup(str(settings.e3_e4_results_json.resolve()))
        if uniprot_accession.upper() in lu:
            hit = lu[uniprot_accession.upper()]
            return hit.get("nearest_train_seq_id"), hit.get("esm2_cosine_dist")
    return None, None


def build_uncertainty_bundle(
    *,
    settings: Settings,
    spurs_ddg: float | None,
    thermompnn_ddg: float | None,
    has_coordinates: bool,
    mapping_status: str,
    structure_source: str,
    local_plddt: float | None,
    nearest_train_seq_id: float | None,
    esm2_cosine_dist: float | None,
    catalytic_summary: dict[str, Any] | None = None,
) -> dict[str, Any]:
    cals = get_calibrators(settings)
    dis = compute_disagreement_summary(spurs_ddg, thermompnn_ddg)
    ood = assess_ood_and_abstention(
        has_coordinates=has_coordinates,
        mapping_status=mapping_status,
        structure_source=structure_source,
        local_plddt=local_plddt,
        nearest_train_seq_id=nearest_train_seq_id,
        esm2_cosine_dist=esm2_cosine_dist,
        abs_disagreement=dis["abs_disagreement_kcal_mol"],
        directional_agreement=dis["directional_agreement"],
    )

    intervals: dict[str, Any] = {}
    if spurs_ddg is not None:
        lo, hi, hw = cals["spurs"].predict_interval(spurs_ddg, "cluster_single_rep_90")
        intervals["spurs"] = {
            "method": "cluster_single_rep_90",
            "lower_kcal_mol": lo,
            "upper_kcal_mol": hi,
            "half_width_kcal_mol": hw,
            "calibration_clusters": cals["spurs"].calibration_clusters,
            "exploratory_coarse": cals["spurs"].exploratory_coarse,
            "coverage_target": cals["spurs"].coverage_target_description("cluster_single_rep_90"),
        }
    if thermompnn_ddg is not None:
        lo, hi, hw = cals["thermompnn"].predict_interval(thermompnn_ddg, "cluster_single_rep_90")
        intervals["thermompnn"] = {
            "method": "cluster_single_rep_90",
            "lower_kcal_mol": lo,
            "upper_kcal_mol": hi,
            "half_width_kcal_mol": hw,
            "calibration_clusters": cals["thermompnn"].calibration_clusters,
            "exploratory_coarse": cals["thermompnn"].exploratory_coarse,
            "coverage_target": cals["thermompnn"].coverage_target_description("cluster_single_rep_90"),
        }

    cat = catalytic_summary or {}
    tag_row = {
        "pred_spurs": spurs_ddg,
        "pred_thermompnn": thermompnn_ddg,
        "abs_disagreement_kcal_mol": dis["abs_disagreement_kcal_mol"],
        "directional_agreement": dis["directional_agreement"],
        "high_disagreement_warning": dis["high_disagreement_flag"],
        "abstain_insufficient_evidence": ood["abstain_insufficient_evidence"],
        "ood_novel_cluster_warning": ood["ood_novel_cluster_warning"],
        "heuristic_distance_band": cat.get("heuristic_distance_band"),
        "min_dist_metal_or_cofactor_angstrom": cat.get("min_distance_to_ligand_or_metal_angstrom"),
        "possible_oligomer_interface_flag": cat.get("possible_oligomer_interface_risk"),
    }
    triage_tags = build_triage_tags(tag_row)

    return {
        "disagreement": dis,
        "ood": ood,
        "conformal_intervals": intervals,
        "triage_tags": triage_tags,
    }
