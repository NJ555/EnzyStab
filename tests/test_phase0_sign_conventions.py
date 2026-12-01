"""Phase 0 unit tests for ΔΔG sign conventions, unit metadata, and classification."""

import math
import pytest

from ml.models.sign_conventions import (
    SIGN_ADAPTERS,
    StabilityClass,
    classify_ddg,
    normalize_ddg,
)


def test_registered_adapters_preserve_sign_rules():
    assert SIGN_ADAPTERS["fireprotdb_ddg"].source_sign_multiplier == 1.0
    assert SIGN_ADAPTERS["thermomutdb_ddg"].source_sign_multiplier == -1.0
    assert SIGN_ADAPTERS["megascale_ddg_ml"].source_sign_multiplier == -1.0
    assert SIGN_ADAPTERS["thermompnn"].source_sign_multiplier == 1.0
    assert SIGN_ADAPTERS["spurs"].source_sign_multiplier == 1.0

    # Proxy/model datasets must not be marked experimental ΔΔG
    assert SIGN_ADAPTERS["fireprotdb_ddg"].is_experimental_ddg is True
    assert SIGN_ADAPTERS["thermomutdb_ddg"].is_experimental_ddg is True
    assert SIGN_ADAPTERS["megascale_ddg_ml"].is_experimental_ddg is False
    assert SIGN_ADAPTERS["thermompnn"].is_experimental_ddg is False


def test_classification_boundaries_inclusive():
    assert classify_ddg(-0.51) == StabilityClass.STABILIZING
    assert classify_ddg(-0.5) == StabilityClass.NEUTRAL
    assert classify_ddg(0.0) == StabilityClass.NEUTRAL
    assert classify_ddg(0.5) == StabilityClass.NEUTRAL
    assert classify_ddg(0.51) == StabilityClass.DESTABILIZING


def test_thermomutdb_sign_inversion_controls():
    # In ThermoMutDB, positive ΔΔG = ΔG_WT - ΔG_mut indicates stabilization.
    stabilizing_control = normalize_ddg(+1.40, "thermomutdb_ddg")
    assert stabilizing_control.ddg_raw == pytest.approx(1.40)
    assert stabilizing_control.ddg_enzystab_kcal_mol == pytest.approx(-1.40)
    assert stabilizing_control.stability_class == StabilityClass.STABILIZING

    destabilizing_control = normalize_ddg(-2.10, "thermomutdb_ddg")
    assert destabilizing_control.ddg_enzystab_kcal_mol == pytest.approx(+2.10)
    assert destabilizing_control.stability_class == StabilityClass.DESTABILIZING


def test_fireprotdb_and_thermompnn_known_reference_controls():
    # FireProtDB negative ΔΔG = stabilizing; positive ΔΔG = destabilizing
    fp_stab = normalize_ddg(-1.20, "fireprotdb_ddg")
    assert fp_stab.ddg_enzystab_kcal_mol == pytest.approx(-1.20)
    assert fp_stab.stability_class == StabilityClass.STABILIZING

    # ThermoMPNN 2OCJ published example controls:
    # Q4P (idx 4, Q->P) = +1.431482 (destabilizing proline substitution)
    # K5E (idx 5, K->E) = -0.450684 (mildly stabilizing / near-neutral)
    tm_destab = normalize_ddg(1.431482195854187, "thermompnn")
    assert tm_destab.ddg_enzystab_kcal_mol == pytest.approx(1.431482195854187)
    assert tm_destab.stability_class == StabilityClass.DESTABILIZING

    tm_neutral = normalize_ddg(-0.45068442821502686, "thermompnn")
    assert tm_neutral.ddg_enzystab_kcal_mol == pytest.approx(-0.45068442821502686)
    assert tm_neutral.stability_class == StabilityClass.NEUTRAL

    # Zero wild-type self-mutation must stay 0.0 (not -0.0)
    tm_wt = normalize_ddg(0.0, "thermomutdb_ddg")
    assert math.copysign(1.0, tm_wt.ddg_enzystab_kcal_mol) == 1.0
    assert tm_wt.stability_class == StabilityClass.NEUTRAL


def test_rejects_unknown_source_and_non_finite_values():
    with pytest.raises(KeyError):
        normalize_ddg(1.0, "unknown_predictor")
    with pytest.raises(ValueError):
        normalize_ddg(float("nan"), "thermompnn")
    with pytest.raises(ValueError):
        classify_ddg(float("inf"))
