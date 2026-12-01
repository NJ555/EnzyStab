"""Canonical ΔΔG sign-convention and unit normalization for EnzyStab V1.

Internal EnzyStab convention (PRD §5.2):
  - ΔΔG_EnzyStab < 0 : Stabilizing
  - ΔΔG_EnzyStab ≈ 0 : Neutral / near-neutral
  - ΔΔG_EnzyStab > 0 : Destabilizing
  - Unit: kcal/mol

Three-class derivation (FireProtDB 2.0 threshold rule):
  - < -0.5 kcal/mol          -> "Stabilizing"
  - [-0.5, +0.5] inclusive   -> "Neutral"
  - > +0.5 kcal/mol          -> "Destabilizing"
"""

from __future__ import annotations

from dataclasses import dataclass
from enum import Enum
import math


class StabilityClass(str, Enum):
    STABILIZING = "Stabilizing"
    NEUTRAL = "Neutral"
    DESTABILIZING = "Destabilizing"


@dataclass(frozen=True)
class SignAdapterSpec:
    """Explicit specification for converting a source's stability score into EnzyStab ΔΔG."""

    source_id: str
    adapter_version: str
    source_formula: str
    source_unit: str
    source_sign_multiplier: float
    unit_to_kcal_mol: float
    is_experimental_ddg: bool
    notes: str


# Registered adapters verified from primary documentation / source code
SIGN_ADAPTERS: dict[str, SignAdapterSpec] = {
    "fireprotdb_ddg": SignAdapterSpec(
        source_id="fireprotdb_ddg",
        adapter_version="v1.0",
        source_formula="ddG = dG_mutant - dG_wildtype (negative = stabilizing)",
        source_unit="kcal/mol",
        source_sign_multiplier=1.0,
        unit_to_kcal_mol=1.0,
        is_experimental_ddg=True,
        notes="Matches FireProtDB 2.0 experimental ΔΔG rule (<-0.5 stabilizing, >+0.5 destabilizing).",
    ),
    "thermomutdb_ddg": SignAdapterSpec(
        source_id="thermomutdb_ddg",
        adapter_version="v1.0",
        source_formula="ddG = dG_wildtype - dG_mutant (positive = stabilizing)",
        source_unit="kcal/mol",
        source_sign_multiplier=-1.0,
        unit_to_kcal_mol=1.0,
        is_experimental_ddg=True,
        notes="ThermoMutDB published sign is inverted relative to EnzyStab; multiply by -1.0.",
    ),
    "megascale_ddg_ml": SignAdapterSpec(
        source_id="megascale_ddg_ml",
        adapter_version="v1.0",
        source_formula="ddG_ML = dG_mutant - dG_wildtype with positive = stabilizing in Tsuboyama et al. 2023",
        source_unit="kcal/mol",
        source_sign_multiplier=-1.0,
        unit_to_kcal_mol=1.0,
        is_experimental_ddg=False,
        notes="High-throughput proteolysis stability proxy; ThermoMPNN/SPURS negate ddG_ML during training.",
    ),
    "thermompnn": SignAdapterSpec(
        source_id="thermompnn",
        adapter_version="v1.0",
        source_formula="ddG_pred = dG_mutant - dG_wildtype (negative = stabilizing)",
        source_unit="kcal/mol",
        source_sign_multiplier=1.0,
        unit_to_kcal_mol=1.0,
        is_experimental_ddg=False,
        notes="Verified in Kuhlman-Lab/ThermoMPNN datasets.py (negates MegaScale ddG_ML, keeps FireProt ddG).",
    ),
    "spurs": SignAdapterSpec(
        source_id="spurs",
        adapter_version="v1.0",
        source_formula="ddG_pred (negative = stabilizing)",
        source_unit="kcal/mol",
        source_sign_multiplier=1.0,
        unit_to_kcal_mol=1.0,
        is_experimental_ddg=False,
        notes="Verified in luo-group/SPURS megascale.py & fireport.py (negates MegaScale ddG_ML, keeps FireProt ddG).",
    ),
}


@dataclass(frozen=True)
class NormalizedDDG:
    """Normalized prediction/measurement record preserving full raw provenance."""

    ddg_raw: float
    source_id: str
    source_formula: str
    source_unit: str
    source_sign_multiplier: float
    ddg_enzystab_kcal_mol: float
    stability_class: StabilityClass
    adapter_version: str


def classify_ddg(ddg_kcal_mol: float, threshold_kcal_mol: float = 0.5) -> StabilityClass:
    """Map EnzyStab-normalized ΔΔG (kcal/mol) to three discrete classes."""
    if not math.isfinite(ddg_kcal_mol):
        raise ValueError(f"ddG must be finite, got {ddg_kcal_mol!r}")
    if threshold_kcal_mol <= 0:
        raise ValueError(f"threshold_kcal_mol must be positive, got {threshold_kcal_mol}")

    if ddg_kcal_mol < -threshold_kcal_mol:
        return StabilityClass.STABILIZING
    if ddg_kcal_mol > threshold_kcal_mol:
        return StabilityClass.DESTABILIZING
    return StabilityClass.NEUTRAL


def normalize_ddg(raw_value: float, source_id: str) -> NormalizedDDG:
    """Convert a raw stability value from a registered source into EnzyStab kcal/mol."""
    if source_id not in SIGN_ADAPTERS:
        raise KeyError(
            f"Unknown source_id={source_id!r}. Registered sources: {sorted(SIGN_ADAPTERS)}"
        )
    if not math.isfinite(raw_value):
        raise ValueError(f"raw_value must be finite, got {raw_value!r}")

    spec = SIGN_ADAPTERS[source_id]
    normalized = float(raw_value) * spec.source_sign_multiplier * spec.unit_to_kcal_mol
    # Avoid -0.0 representation
    if normalized == 0.0:
        normalized = 0.0

    return NormalizedDDG(
        ddg_raw=float(raw_value),
        source_id=spec.source_id,
        source_formula=spec.source_formula,
        source_unit=spec.source_unit,
        source_sign_multiplier=spec.source_sign_multiplier,
        ddg_enzystab_kcal_mol=normalized,
        stability_class=classify_ddg(normalized),
        adapter_version=spec.adapter_version,
    )
