"""Statistical evaluation and paired cluster-bootstrap metrics (PRD §14.1–14.4).

Primary endpoint:
  - Cluster-macro MAE in EnzyStab-normalized kcal/mol
  - Paired cluster bootstrap 95% confidence intervals (cluster as resampling unit)

Secondary & exploratory metrics:
  - RMSE, Pearson r, Spearman rho
  - 3-class (±0.5 and ±1.0 kcal/mol): balanced accuracy, macro-F1, MCC, per-class P/R
  - Stabilizing vs non-stabilizing: PR-AUC
  - Exploratory Precision@K / Enrichment@K (with Gate 3 low-N warning)
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr
from sklearn.metrics import (
    average_precision_score,
    balanced_accuracy_score,
    f1_score,
    matthews_corrcoef,
    precision_recall_fscore_support,
)


def classify_array(vals: np.ndarray, threshold: float = 0.5) -> np.ndarray:
    labels = np.full(len(vals), "Neutral", dtype=object)
    labels[vals < -threshold] = "Stabilizing"
    labels[vals > threshold] = "Destabilizing"
    return labels


def cluster_macro_mae(df: pd.DataFrame, pred_col: str, target_col: str = "ddg_enzystab_kcal_mol") -> tuple[float, pd.DataFrame]:
    sub = df.dropna(subset=[pred_col, target_col]).copy()
    if len(sub) == 0:
        return float("nan"), pd.DataFrame(columns=["cluster_id", "n", "mae"])
    sub["abs_err"] = (sub[pred_col] - sub[target_col]).abs()
    per_cl = (
        sub.groupby("cluster_id", sort=True)
        .agg(n=("abs_err", "count"), mae=("abs_err", "mean"))
        .reset_index()
    )
    return float(per_cl["mae"].mean()), per_cl


def paired_cluster_bootstrap_diff(
    df: pd.DataFrame,
    model_a_col: str,
    model_b_col: str,
    target_col: str = "ddg_enzystab_kcal_mol",
    n_boot: int = 10_000,
    seed: int = 42,
) -> dict[str, Any]:
    """Bootstrap 95% CI for (cluster_macro_MAE(A) - cluster_macro_MAE(B)) resampling clusters."""
    sub = df.dropna(subset=[model_a_col, model_b_col, target_col]).copy()
    if len(sub) == 0:
        return {"n_clusters": 0, "n_mutations": 0, "error": "no common rows"}

    sub["err_a"] = (sub[model_a_col] - sub[target_col]).abs()
    sub["err_b"] = (sub[model_b_col] - sub[target_col]).abs()
    cl_df = (
        sub.groupby("cluster_id", sort=True)
        .agg(mae_a=("err_a", "mean"), mae_b=("err_b", "mean"))
        .reset_index()
    )
    n_cl = len(cl_df)
    mae_a_arr = cl_df["mae_a"].to_numpy()
    mae_b_arr = cl_df["mae_b"].to_numpy()

    obs_a = float(mae_a_arr.mean())
    obs_b = float(mae_b_arr.mean())
    obs_diff = obs_a - obs_b

    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n_cl, size=(n_boot, n_cl))
    boot_a = mae_a_arr[idx].mean(axis=1)
    boot_b = mae_b_arr[idx].mean(axis=1)
    boot_diff = boot_a - boot_b

    return {
        "model_a": model_a_col,
        "model_b": model_b_col,
        "n_clusters": int(n_cl),
        "n_mutations": int(len(sub)),
        "cluster_macro_mae_a": round(obs_a, 4),
        "cluster_macro_mae_a_ci95": [round(float(np.percentile(boot_a, 2.5)), 4), round(float(np.percentile(boot_a, 97.5)), 4)],
        "cluster_macro_mae_b": round(obs_b, 4),
        "cluster_macro_mae_b_ci95": [round(float(np.percentile(boot_b, 2.5)), 4), round(float(np.percentile(boot_b, 97.5)), 4)],
        "diff_a_minus_b": round(obs_diff, 4),
        "diff_ci95": [round(float(np.percentile(boot_diff, 2.5)), 4), round(float(np.percentile(boot_diff, 97.5)), 4)],
        "n_bootstrap": n_boot,
        "seed": seed,
    }


def compute_slice_metrics(
    df: pd.DataFrame,
    pred_col: str,
    target_col: str = "ddg_enzystab_kcal_mol",
    n_boot: int = 2000,
    seed: int = 42,
) -> dict[str, Any]:
    """Compute full E1 regression, classification (±0.5 & ±1.0), and exploratory ranking metrics."""
    total_rows = int(len(df))
    sub = df.dropna(subset=[pred_col, target_col]).copy()
    n_eval = int(len(sub))
    if n_eval == 0:
        return {"total_rows": total_rows, "evaluated_rows": 0, "coverage": 0.0}

    y_true = sub[target_col].to_numpy(dtype=float)
    y_pred = sub[pred_col].to_numpy(dtype=float)
    n_clusters = int(sub["cluster_id"].nunique())
    n_proteins = int(sub["seq_sha256"].nunique()) if "seq_sha256" in sub else 0

    macro_mae, cl_table = cluster_macro_mae(sub, pred_col, target_col)
    cl_maes = cl_table["mae"].to_numpy()
    rng = np.random.default_rng(seed)
    if len(cl_maes) > 0:
        b_idx = rng.integers(0, len(cl_maes), size=(n_boot, len(cl_maes)))
        b_macro = cl_maes[b_idx].mean(axis=1)
        macro_ci = [round(float(np.percentile(b_macro, 2.5)), 4), round(float(np.percentile(b_macro, 97.5)), 4)]
    else:
        macro_ci = [float("nan"), float("nan")]

    row_mae = float(np.mean(np.abs(y_pred - y_true)))
    rmse = float(np.sqrt(np.mean((y_pred - y_true) ** 2)))
    pr = float(pearsonr(y_true, y_pred).statistic) if np.std(y_pred) > 1e-12 and np.std(y_true) > 1e-12 else float("nan")
    sr = float(spearmanr(y_true, y_pred).statistic) if np.std(y_pred) > 1e-12 and np.std(y_true) > 1e-12 else float("nan")

    # Threshold evaluations (±0.5 primary and ±1.0 sensitivity)
    cls_metrics: dict[str, Any] = {}
    for thr in (0.5, 1.0):
        yt_cls = classify_array(y_true, thr)
        yp_cls = classify_array(y_pred, thr)
        classes = ["Stabilizing", "Neutral", "Destabilizing"]
        p, r, f1, sup = precision_recall_fscore_support(yt_cls, yp_cls, labels=classes, zero_division=0)
        y_bin = (y_true < -thr).astype(int)
        # Higher (-y_pred) means more stabilizing
        pr_auc = float(average_precision_score(y_bin, -y_pred)) if y_bin.sum() > 0 else float("nan")
        cls_metrics[f"threshold_{thr}"] = {
            "pr_auc_stabilizing": round(pr_auc, 4) if np.isfinite(pr_auc) else None,
            "mcc": round(float(matthews_corrcoef(yt_cls, yp_cls)), 4),
            "macro_f1": round(float(f1_score(yt_cls, yp_cls, labels=classes, average="macro", zero_division=0)), 4),
            "balanced_accuracy": round(float(balanced_accuracy_score(yt_cls, yp_cls)), 4),
            "per_class": {
                c: {
                    "precision": round(float(p[i]), 4),
                    "recall": round(float(r[i]), 4),
                    "f1": round(float(f1[i]), 4),
                    "support": int(sup[i]),
                }
                for i, c in enumerate(classes)
            },
        }

    # Exploratory Precision@K & Enrichment@K (lower predicted ddG = top stabilizing candidates)
    order = np.argsort(y_pred)
    y_bin_05 = (y_true < -0.5).astype(int)
    base_rate = float(y_bin_05.mean()) if n_eval > 0 else 0.0
    ranking_expl: dict[str, Any] = {
        "exploratory_warning": "Gate 3 positive-class count may be <50; interpret Precision@K as descriptive/exploratory.",
        "stabilizing_positives_count": int(y_bin_05.sum()),
        "base_rate": round(base_rate, 4),
    }
    for k in (5, 10, 20):
        k_eff = min(k, n_eval)
        prec_k = float(y_bin_05[order[:k_eff]].mean()) if k_eff > 0 else float("nan")
        enr_k = (prec_k / base_rate) if base_rate > 0 else float("nan")
        ranking_expl[f"precision_at_{k}"] = round(prec_k, 4) if np.isfinite(prec_k) else None
        ranking_expl[f"enrichment_at_{k}"] = round(enr_k, 4) if np.isfinite(enr_k) else None

    return {
        "total_rows": total_rows,
        "evaluated_rows": n_eval,
        "coverage": round(n_eval / total_rows, 4) if total_rows else 0.0,
        "n_clusters": n_clusters,
        "n_proteins": n_proteins,
        "cluster_macro_mae": round(macro_mae, 4),
        "cluster_macro_mae_ci95": macro_ci,
        "cluster_mae_median": round(float(np.median(cl_maes)), 4),
        "cluster_mae_iqr": [round(float(np.percentile(cl_maes, 25)), 4), round(float(np.percentile(cl_maes, 75)), 4)],
        "row_mae": round(row_mae, 4),
        "rmse": round(rmse, 4),
        "pearson_r": round(pr, 4) if np.isfinite(pr) else None,
        "spearman_rho": round(sr, 4) if np.isfinite(sr) else None,
        "classification": cls_metrics,
        "exploratory_ranking": ranking_expl,
    }
