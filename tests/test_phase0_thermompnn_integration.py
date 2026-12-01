"""Phase 0 integration tests for isolated ThermoMPNN inference & 2OCJ reproduction."""

from pathlib import Path
import pandas as pd
import pytest

from ml.adapters.thermompnn_adapter import default_thermompnn_config, run_thermompnn


PROJECT_ROOT = Path(__file__).resolve().parent.parent
CFG = default_thermompnn_config(PROJECT_ROOT)
REF_PDB = CFG.repo_dir / "examples" / "2OCJ.pdb"
REF_CSV = CFG.repo_dir / "examples" / "ThermoMPNN_inference_2OCJ.csv"


@pytest.mark.skipif(
    not (CFG.python_executable.exists() and CFG.checkpoint_path.exists() and REF_PDB.exists()),
    reason="ThermoMPNN isolated env or baseline repo not installed in artifacts/",
)
def test_thermompnn_reproduces_published_2ocj_reference():
    result = run_thermompnn(CFG, pdb_path=REF_PDB, chain_id="A", mode="ssm")
    assert result["adapter_name"] == "thermompnn"
    assert result["raw_unit"] == "kcal/mol"
    assert result["raw_sign_convention"] == "negative_is_stabilizing"
    assert result["prediction_count"] > 0

    pred_df = pd.DataFrame(result["predictions"])
    ref_df = pd.read_csv(REF_CSV)

    merged = pred_df.merge(
        ref_df,
        left_on=["position_0idx", "wildtype", "mutation", "chain"],
        right_on=["position", "wildtype", "mutation", "chain"],
        how="inner",
    )
    assert len(merged) == len(ref_df)
    max_abs_diff = (merged["ddg_enzystab_kcal_mol"] - merged["ddG_pred"]).abs().max()
    # CPU vs upstream CUDA float32 reference differs by <= ~6e-4 kcal/mol
    assert max_abs_diff < 1e-3, f"Max diff vs published 2OCJ reference too large: {max_abs_diff}"


@pytest.mark.skipif(
    not (CFG.python_executable.exists() and CFG.checkpoint_path.exists() and REF_PDB.exists()),
    reason="ThermoMPNN isolated env or baseline repo not installed in artifacts/",
)
def test_thermompnn_single_mutation_list_and_wt_validation():
    # Known 2OCJ positions from reference CSV: pos 4 Q->P (+1.4315), pos 5 K->E (-0.4507)
    result = run_thermompnn(
        CFG,
        pdb_path=REF_PDB,
        chain_id="A",
        mode="list",
        mutations=[
            {"position_0idx": 4, "wildtype": "Q", "mutation": "P"},
            {"position_0idx": 5, "wildtype": "K", "mutation": "E"},
        ],
    )
    assert result["prediction_count"] == 2
    by_mut = {(r["position_0idx"], r["mutation"]): r for r in result["predictions"]}
    assert by_mut[(4, "P")]["stability_class"] == "Destabilizing"
    assert by_mut[(4, "P")]["ddg_enzystab_kcal_mol"] == pytest.approx(1.4314822, abs=1e-3)
    assert by_mut[(5, "E")]["ddg_enzystab_kcal_mol"] == pytest.approx(-0.4506844, abs=1e-3)

    # Mismatched wild-type residue must fail loudly
    with pytest.raises(RuntimeError, match="Wildtype mismatch"):
        run_thermompnn(
            CFG,
            pdb_path=REF_PDB,
            chain_id="A",
            mode="list",
            mutations=[{"position_0idx": 4, "wildtype": "A", "mutation": "P"}],
        )
