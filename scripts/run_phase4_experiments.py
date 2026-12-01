"""Frozen Phase 4 runner for Experiments E2 (Path A Stacker) & E5 (Ablations + Path B).

Strictly fits all custom candidates on exposure-audited subsets of the `train`
partition ONLY (never touching `calibration`), then evaluates frozen predictions
once on the untouched `test` partition (`common_test` and `full_test`).
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from ml.evaluation.metrics import compute_slice_metrics, paired_cluster_bootstrap_diff
from ml.models.esm2_seq_baseline import fit_and_predict_path_b_esm2_struct
from ml.models.stacker import (
    StackerCandidate,
    fit_and_predict_stacker,
    select_exposure_train_rows,
)


def _cand_from_cfg(cfg: dict[str, Any]) -> StackerCandidate:
    return StackerCandidate(
        name=cfg["name"],
        family=cfg["family"],
        params=cfg["params"],
        weight_mode=cfg["weight_mode"],
        feature_mode=cfg["feature_mode"],
    )


def _extract_linear_weights(models: list[Any]) -> dict[str, Any]:
    if not models:
        return {}
    pipe = models[0]
    prep = pipe.named_steps["prep"]
    est = pipe.named_steps["model"]
    if not hasattr(est, "coef_"):
        return {"family": type(est).__name__, "note": "tree-based estimator (no linear weights)"}
    names = list(prep.get_feature_names_out())
    coefs = [round(float(c), 5) for c in est.coef_]
    weights = {n: c for n, c in sorted(zip(names, coefs), key=lambda x: -abs(x[1])) if abs(c) > 1e-6}
    return {
        "intercept": round(float(est.intercept_), 5),
        "non_zero_standardized_weights": weights,
    }


def _per_cluster_diagnostics(df: pd.DataFrame, model_cols: list[str]) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for cid, grp in df.groupby("cluster_id", sort=True):
        item: dict[str, Any] = {
            "cluster_id": str(cid),
            "n_mutations": int(len(grp)),
            "uniprot_kbs": sorted({str(u) for u in grp["uniprot_kb"].dropna()}),
            "structure_sources": sorted({str(s) for s in grp["structure_source"].dropna()}),
            "ec_top_classes": sorted({str(e) for e in grp["ec_top_classes"].dropna()}),
            "mean_abs_ddg": round(float(grp["ddg_enzystab_kcal_mol"].abs().mean()), 4),
        }
        for col in model_cols:
            sub = grp[col].dropna()
            if len(sub) > 0:
                err = (grp.loc[sub.index, col] - grp.loc[sub.index, "ddg_enzystab_kcal_mol"]).abs()
                item[col] = round(float(err.mean()), 4)
            else:
                item[col] = None
        rows.append(item)
    return rows


def main() -> None:
    t0 = time.perf_counter()
    cfg = json.loads((PROJECT_ROOT / "ml" / "configs" / "e2_e5_config.json").read_text(encoding="utf-8"))
    n_boot = int(cfg["bootstrap_resamples"])
    seed = int(cfg["seed"])
    gbdt_seeds = tuple(int(s) for s in cfg["gbdt_seeds"])

    df = pd.read_parquet(PROJECT_ROOT / cfg["e1_predictions_parquet"])
    train_df = df[df["proposed_split"] == "train"].copy()
    test_df = df[df["proposed_split"] == "test"].copy()
    # Explicitly ensure calibration split is never touched here
    assert len(train_df) == 1697
    assert len(test_df) == 126

    col_map = {
        "path_a_primary": "pred_path_a_primary",
        "e5_base_only_stacker": "pred_stacker_base_only",
        "strict_zero_overlap_full": "pred_stacker_strict_full",
        "strict_zero_overlap_base": "pred_stacker_strict_base",
    }

    trained_meta: dict[str, Any] = {}
    for key, out_col in col_map.items():
        c_cfg = cfg["frozen_candidates"][key]
        tr_sub = select_exposure_train_rows(train_df, regime=c_cfg["regime"])
        cand = _cand_from_cfg(c_cfg)
        preds_test, models = fit_and_predict_stacker(tr_sub, test_df, cand, seeds=gbdt_seeds)

        # Mask test predictions where base predictors are ineligible (common-input rule)
        elig_mask = test_df["pred_spurs"].notna() & test_df["pred_thermompnn"].notna()
        test_df[out_col] = np.where(elig_mask, preds_test, np.nan)
        trained_meta[key] = {
            "output_col": out_col,
            "regime": c_cfg["regime"],
            "train_clusters": int(tr_sub["cluster_id"].nunique()),
            "train_mutations": int(len(tr_sub)),
            "candidate": c_cfg,
            "weights_summary": _extract_linear_weights(models),
        }

    # Path B: Frozen ESM-2 (8M) + Biotite structural + physicochemical Ridge tuned strictly inside `train`
    path_b_preds, path_b_meta = fit_and_predict_path_b_esm2_struct(
        train_df=train_df,
        eval_df=test_df,
        spurs_python=PROJECT_ROOT / "artifacts" / "envs" / "spurs" / "Scripts" / "python.exe",
        embedding_cache_dir=PROJECT_ROOT / "artifacts" / "cache" / "esm2_8m",
        seed=seed,
    )
    test_df["pred_path_b_esm2_struct"] = path_b_preds

    # Save test predictions parquet cleanly (leaving calibration untouched)
    out_parquet = PROJECT_ROOT / "artifacts" / "processed" / "e2_e5_test_predictions.parquet"
    test_df.to_parquet(out_parquet, index=False)

    common_test = test_df[test_df["pred_spurs"].notna() & test_df["pred_thermompnn"].notna()].copy()
    assert len(common_test) == 117
    assert common_test["cluster_id"].nunique() == 10

    model_cols = [
        "pred_esm2_8m_seq",
        "pred_phys_ridge",
        "pred_phys_gbdt",
        "pred_path_b_esm2_struct",
        "pred_thermompnn",
        "pred_spurs",
        "pred_stacker_base_only",
        "pred_path_a_primary",
        "pred_stacker_strict_full",
        "pred_stacker_strict_base",
    ]

    common_metrics = {
        col: compute_slice_metrics(common_test, col, n_boot=n_boot, seed=seed)
        for col in model_cols
    }
    full_metrics = {
        col: compute_slice_metrics(test_df, col, n_boot=n_boot, seed=seed)
        for col in model_cols
    }
    common_no_outlier = common_test[~common_test["cluster_id"].str.startswith("ae372e92c280")].copy()
    no_outlier_metrics = {
        col: compute_slice_metrics(common_no_outlier, col, n_boot=n_boot, seed=seed)
        for col in [
            "pred_thermompnn",
            "pred_spurs",
            "pred_stacker_base_only",
            "pred_path_a_primary",
            "pred_stacker_strict_full",
            "pred_stacker_strict_base",
        ]
    }

    paired_comparisons = {
        "path_a_primary_vs_spurs": paired_cluster_bootstrap_diff(
            common_test, "pred_path_a_primary", "pred_spurs", n_boot=n_boot, seed=seed
        ),
        "path_a_primary_vs_thermompnn": paired_cluster_bootstrap_diff(
            common_test, "pred_path_a_primary", "pred_thermompnn", n_boot=n_boot, seed=seed
        ),
        "path_a_primary_vs_base_only_stacker": paired_cluster_bootstrap_diff(
            common_test, "pred_path_a_primary", "pred_stacker_base_only", n_boot=n_boot, seed=seed
        ),
        "base_only_stacker_vs_spurs": paired_cluster_bootstrap_diff(
            common_test, "pred_stacker_base_only", "pred_spurs", n_boot=n_boot, seed=seed
        ),
        "base_only_stacker_vs_thermompnn": paired_cluster_bootstrap_diff(
            common_test, "pred_stacker_base_only", "pred_thermompnn", n_boot=n_boot, seed=seed
        ),
        "strict_full_vs_spurs": paired_cluster_bootstrap_diff(
            common_test, "pred_stacker_strict_full", "pred_spurs", n_boot=n_boot, seed=seed
        ),
        "strict_base_vs_spurs": paired_cluster_bootstrap_diff(
            common_test, "pred_stacker_strict_base", "pred_spurs", n_boot=n_boot, seed=seed
        ),
        "path_b_esm2_struct_vs_esm2_seq": paired_cluster_bootstrap_diff(
            common_test.dropna(subset=["pred_esm2_8m_seq", "pred_path_b_esm2_struct"]),
            "pred_path_b_esm2_struct",
            "pred_esm2_8m_seq",
            n_boot=n_boot,
            seed=seed,
        ),
        "path_b_esm2_struct_vs_phys_ridge": paired_cluster_bootstrap_diff(
            common_test.dropna(subset=["pred_path_b_esm2_struct"]),
            "pred_path_b_esm2_struct",
            "pred_phys_ridge",
            n_boot=n_boot,
            seed=seed,
        ),
    }

    # Evaluate pre-registered GO / NO-GO rule on untouched common_test
    pa_mae = common_metrics["pred_path_a_primary"]["cluster_macro_mae"]
    sp_mae = common_metrics["pred_spurs"]["cluster_macro_mae"]
    th_mae = common_metrics["pred_thermompnn"]["cluster_macro_mae"]
    pa_rho = common_metrics["pred_path_a_primary"]["spearman_rho"]
    sp_rho = common_metrics["pred_spurs"]["spearman_rho"]
    th_rho = common_metrics["pred_thermompnn"]["spearman_rho"]
    ci_sp = paired_comparisons["path_a_primary_vs_spurs"]["diff_ci95"]
    ci_th = paired_comparisons["path_a_primary_vs_thermompnn"]["diff_ci95"]

    beats_both_point = (pa_mae < sp_mae) and (pa_mae < th_mae)
    credible_ci_both = (ci_sp[1] < 0.0) and (ci_th[1] < 0.0)
    no_rho_degradation = (pa_rho >= sp_rho - 0.03) and (pa_rho >= th_rho - 0.03)
    gate_e_verdict = "GO" if (beats_both_point and credible_ci_both and no_rho_degradation) else "NO-GO"

    per_cluster = _per_cluster_diagnostics(
        common_test,
        [
            "pred_spurs",
            "pred_thermompnn",
            "pred_path_a_primary",
            "pred_stacker_base_only",
            "pred_stacker_strict_full",
            "pred_stacker_strict_base",
        ],
    )

    results = {
        "experiment_id": "E2_E5",
        "elapsed_seconds": round(time.perf_counter() - t0, 3),
        "calibration_split_status": "untouched_reserved_for_phase5",
        "trained_models": trained_meta,
        "path_b_esm2_struct_cv": path_b_meta,
        "common_test_summary": {
            "n_clusters": int(common_test["cluster_id"].nunique()),
            "n_mutations": int(len(common_test)),
            "metrics": common_metrics,
        },
        "full_test_summary": {
            "n_clusters": int(test_df["cluster_id"].nunique()),
            "n_mutations": int(len(test_df)),
            "metrics": full_metrics,
        },
        "common_test_excluding_p03958_outlier": {
            "n_clusters": int(common_no_outlier["cluster_id"].nunique()),
            "n_mutations": int(len(common_no_outlier)),
            "metrics": no_outlier_metrics,
        },
        "paired_cluster_bootstrap": paired_comparisons,
        "per_cluster_common_test": per_cluster,
        "gate_e_decision": {
            "verdict": gate_e_verdict,
            "checks": {
                "beats_both_point_mae": beats_both_point,
                "credible_bootstrap_ci_vs_both": credible_ci_both,
                "no_spearman_rho_degradation": no_rho_degradation,
            },
            "path_a_primary_mae": pa_mae,
            "spurs_mae": sp_mae,
            "thermompnn_mae": th_mae,
            "diff_vs_spurs_ci95": ci_sp,
            "diff_vs_thermompnn_ci95": ci_th,
        },
    }

    out_json = PROJECT_ROOT / "docs" / "experiments" / "E2_E5_results.json"
    out_json.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"Saved {out_json} in {results['elapsed_seconds']}s | Verdict: {gate_e_verdict}")
    print("\n--- Common Untouched Test Summary (10 clusters / 117 muts) ---")
    for col in model_cols:
        m = common_metrics[col]
        pr_auc = m["classification"]["threshold_0.5"]["pr_auc_stabilizing"]
        print(
            f"{col:28s} cov={m['evaluated_rows']:3d} "
            f"macro_MAE={m['cluster_macro_mae']:.4f} {m['cluster_macro_mae_ci95']} "
            f"row_MAE={m['row_mae']:.4f} rho={m['spearman_rho']:.4f} PR-AUC={pr_auc:.4f}"
        )


if __name__ == "__main__":
    main()
