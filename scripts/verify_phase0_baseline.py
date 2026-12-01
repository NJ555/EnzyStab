"""Phase 0 baseline verification script.

Runs isolated ThermoMPNN inference on the published 2OCJ example, compares against
ThermoMPNN's published reference CSV, verifies sign conventions, and writes an
auditable JSON verification record to artifacts/phase0_baseline_check.json.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from ml.adapters.thermompnn_adapter import default_thermompnn_config, run_thermompnn


def main() -> None:
    cfg = default_thermompnn_config(PROJECT_ROOT)
    ref_pdb = cfg.repo_dir / "examples" / "2OCJ.pdb"
    ref_csv = cfg.repo_dir / "examples" / "ThermoMPNN_inference_2OCJ.csv"

    result = run_thermompnn(cfg, pdb_path=ref_pdb, chain_id="A", mode="ssm")
    pred_df = pd.DataFrame(result["predictions"])
    ref_df = pd.read_csv(ref_csv)

    merged = pred_df.merge(
        ref_df,
        left_on=["position_0idx", "wildtype", "mutation", "chain"],
        right_on=["position", "wildtype", "mutation", "chain"],
        how="inner",
    )
    abs_diff = (merged["ddg_enzystab_kcal_mol"] - merged["ddG_pred"]).abs()

    summary = {
        "adapter_name": result["adapter_name"],
        "repo_commit": result["repo_commit"],
        "checkpoint_sha256": result["checkpoint_sha256"],
        "device": result["device"],
        "torch_version": result["torch_version"],
        "timings": result["timings"],
        "reference_rows": int(len(ref_df)),
        "matched_rows": int(len(merged)),
        "max_abs_diff_kcal_mol": float(abs_diff.max()),
        "mean_abs_diff_kcal_mol": float(abs_diff.mean()),
        "sample_controls": [
            {
                "label": "pos4_Q_to_P_destabilizing",
                "pred": float(
                    merged.loc[
                        (merged["position_0idx"] == 4) & (merged["mutation"] == "P"),
                        "ddg_enzystab_kcal_mol",
                    ].iloc[0]
                ),
                "ref": float(
                    merged.loc[
                        (merged["position_0idx"] == 4) & (merged["mutation"] == "P"),
                        "ddG_pred",
                    ].iloc[0]
                ),
            },
            {
                "label": "pos5_K_to_E_stabilizing_mild",
                "pred": float(
                    merged.loc[
                        (merged["position_0idx"] == 5) & (merged["mutation"] == "E"),
                        "ddg_enzystab_kcal_mol",
                    ].iloc[0]
                ),
                "ref": float(
                    merged.loc[
                        (merged["position_0idx"] == 5) & (merged["mutation"] == "E"),
                        "ddG_pred",
                    ].iloc[0]
                ),
            },
            {
                "label": "pos0_S_to_S_wildtype_zero",
                "pred": float(
                    merged.loc[
                        (merged["position_0idx"] == 0) & (merged["mutation"] == "S"),
                        "ddg_enzystab_kcal_mol",
                    ].iloc[0]
                ),
                "ref": float(
                    merged.loc[
                        (merged["position_0idx"] == 0) & (merged["mutation"] == "S"),
                        "ddG_pred",
                    ].iloc[0]
                ),
            },
        ],
    }

    out_path = PROJECT_ROOT / "artifacts" / "phase0_baseline_check.json"
    out_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
