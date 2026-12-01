"""Phase 5 transparent candidate prioritization and Pareto views (PRD §9, FR-11).

Exposes separate stability, uncertainty/disagreement, OOD/evidence, catalytic/
ligand/interface risk, and structure quality dimensions without collapsing them
into an undocumented single composite score, and enforces PRD §9.3 wording rules.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd


PROHIBITED_RECOMMENDATION_PHRASES = (
    "safe mutation",
    "activity preserved",
    "activity will be preserved",
    "guaranteed to stabilize",
    "catalytic mechanism is unchanged",
)


def validate_recommendation_text(text: str) -> None:
    """Reject any candidate wording violating PRD §9.3 / FR-11 safety guardrails."""
    low = text.lower()
    for phrase in PROHIBITED_RECOMMENDATION_PHRASES:
        if phrase in low:
            raise ValueError(f"Prohibited PRD §9.3 phrasing detected: {phrase!r}")


def build_triage_tags(row: dict[str, Any]) -> list[str]:
    """Generate auditable, compliant PRD §9.3 triage notes for a mutation row."""
    tags: list[str] = []
    sp = row.get("pred_spurs")
    th = row.get("pred_thermompnn")
    if sp is not None and np.isfinite(sp) and float(sp) < -0.5:
        tags.append("Predicted stabilizing by SPURS.")
    if th is not None and np.isfinite(th) and float(th) < -0.5:
        tags.append("Predicted stabilizing by ThermoMPNN.")

    if row.get("abstain_insufficient_evidence"):
        tags.append("Insufficient evidence / abstained — review uncertainty or OOD warnings.")
    elif row.get("high_disagreement_warning") or row.get("directional_agreement") == "mixed_disagreement":
        tags.append("High model disagreement.")

    band = str(row.get("heuristic_distance_band") or "")
    if band in {"Direct overlap", "< 5 Å"}:
        tags.append("Near curated or annotated catalytic/functional residue.")
    elif band == "5–8 Å":
        tags.append("Moderate proximity (5–8 Å) to annotated functional residue.")

    lig_d = row.get("min_dist_metal_or_cofactor_angstrom")
    if lig_d is not None and np.isfinite(lig_d) and float(lig_d) < 5.0:
        tags.append("Near bound metal/cofactor entity (< 5 Å).")

    if row.get("possible_oligomer_interface_flag") is True:
        tags.append("Possible oligomer-interface burial (assembly ΔrSASA > 0.1).")

    if row.get("ood_novel_cluster_warning"):
        tags.append("Novel enzyme cluster (< 30% sequence identity to train).")

    tags.append("Consider experimental validation before prioritization.")
    validate_recommendation_text(" ".join(tags))
    return tags


def _conservative_ddg(df: pd.DataFrame) -> np.ndarray:
    """Conservative (less-optimistic) upper bound of SPURS and ThermoMPNN point estimates."""
    sp = df["pred_spurs"].to_numpy(dtype=float)
    th = df["pred_thermompnn"].to_numpy(dtype=float)
    return np.fmax(sp, th)


def _functional_clearance_score(df: pd.DataFrame) -> np.ndarray:
    """Compute functional distance proxy (Å) strictly for Pareto visualization; higher = farther from flagged sites."""
    n = len(df)
    clearance = np.full(n, 20.0, dtype=float)
    for col in (
        "min_dist_curated_mcsa_angstrom",
        "min_dist_uniprot_curated_angstrom",
        "min_dist_metal_or_cofactor_angstrom",
    ):
        if col in df.columns:
            vals = df[col].fillna(20.0).to_numpy(dtype=float)
            clearance = np.minimum(clearance, vals)
    if "direct_functional_overlap" in df.columns:
        clearance = np.where(df["direct_functional_overlap"].fillna(False).to_numpy(dtype=bool), 0.0, clearance)
    if "possible_oligomer_interface_flag" in df.columns:
        clearance = np.where(
            df["possible_oligomer_interface_flag"].fillna(False).to_numpy(dtype=bool),
            np.minimum(clearance, 2.0),
            clearance,
        )
    return clearance


def stability_first_view(df: pd.DataFrame) -> pd.DataFrame:
    """PRD §9.2 Stability-first view: sort by predicted stabilizing ΔΔG (non-abstained first)."""
    out = df.copy()
    out["_abstain_rank"] = out["abstain_insufficient_evidence"].fillna(False).astype(int)
    out["conservative_ddg_kcal_mol"] = _conservative_ddg(out)
    out = out.sort_values(
        ["_abstain_rank", "conservative_ddg_kcal_mol", "pred_spurs"],
        ascending=[True, True, True],
    ).drop(columns=["_abstain_rank"])
    return out.reset_index(drop=True)


def evidence_first_view(df: pd.DataFrame) -> pd.DataFrame:
    """PRD §9.2 Evidence-first view: prioritize sufficient evidence, agreement & experimental structure."""
    out = df.copy()
    status_order = {"sufficient": 0, "caution": 1, "insufficient_evidence": 2}
    out["_status_rank"] = out["evidence_status"].map(status_order).fillna(2)
    out["_dir_rank"] = (out["directional_agreement"] != "both_stabilizing").astype(int)
    out["_src_rank"] = (out["structure_source"] != "experimental_pdb").astype(int)
    out["_dis"] = out["abs_disagreement_kcal_mol"].fillna(99.0)
    out["conservative_ddg_kcal_mol"] = _conservative_ddg(out)
    out = out.sort_values(
        ["_status_rank", "_dir_rank", "_src_rank", "_dis", "conservative_ddg_kcal_mol"],
        ascending=[True, True, True, True, True],
    ).drop(columns=["_status_rank", "_dir_rank", "_src_rank", "_dis"])
    return out.reset_index(drop=True)


def pareto_frontier_view(df: pd.DataFrame, max_ranks: int = 10) -> pd.DataFrame:
    """PRD §9.2 Risk-aware Pareto frontier view across stability, disagreement, and functional distance.

    Objectives minimized simultaneously (over non-abstained rows):
      1. `conservative_ddg_kcal_mol` = max(SPURS, ThermoMPNN)  (lower = more stabilizing)
      2. `abs_disagreement_kcal_mol`                           (lower = stronger consensus)
      3. `-functional_clearance_angstrom`                      (larger clearance = lower catalytic proximity risk)
    """
    out = df.copy()
    out["conservative_ddg_kcal_mol"] = _conservative_ddg(out)
    out["functional_clearance_angstrom"] = _functional_clearance_score(out)

    obj = np.column_stack(
        [
            out["conservative_ddg_kcal_mol"].to_numpy(dtype=float),
            out["abs_disagreement_kcal_mol"].fillna(99.0).to_numpy(dtype=float),
            -out["functional_clearance_angstrom"].to_numpy(dtype=float),
        ]
    )
    abstain_mask = out["abstain_insufficient_evidence"].fillna(False).to_numpy(dtype=bool)
    n = len(out)
    ranks = np.full(n, 999, dtype=int)

    active = np.array([not abstain_mask[i] and bool(np.all(np.isfinite(obj[i]))) for i in range(n)], dtype=bool)
    current_rank = 1
    while active.any() and current_rank <= max_ranks:
        act_idx = np.flatnonzero(active)
        sub_obj = obj[act_idx]
        # Vectorized non-domination check per active point
        is_front = np.ones(len(act_idx), dtype=bool)
        for k in range(len(act_idx)):
            le = np.all(sub_obj <= sub_obj[k] + 1e-12, axis=1)
            lt = np.any(sub_obj < sub_obj[k] - 1e-12, axis=1)
            if np.any(le & lt):
                is_front[k] = False
        front_idx = act_idx[is_front]
        if len(front_idx) == 0:
            break
        ranks[front_idx] = current_rank
        active[front_idx] = False
        current_rank += 1

    if active.any():
        ranks[active] = current_rank

    out["pareto_rank"] = ranks
    out["pareto_optimal"] = out["pareto_rank"] == 1
    out = out.sort_values(
        ["pareto_rank", "conservative_ddg_kcal_mol"],
        ascending=[True, True],
    )
    return out.reset_index(drop=True)
