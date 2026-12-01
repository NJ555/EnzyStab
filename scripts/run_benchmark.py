"""Experiment E1 — Leakage-Controlled Benchmarking Runner (PRD §14.1–14.4).

Evaluates ThermoMPNN, SPURS, Physicochemical baselines (Ridge/GBDT), and
optional lightweight sequence-only ESM-2 (8M) baseline using frozen splits,
common-structure inputs, and paired cluster bootstrap confidence intervals.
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

from ml.adapters.spurs_adapter import default_spurs_config, run_spurs_batch
from ml.adapters.thermompnn_adapter import default_thermompnn_config, run_thermompnn_batch
from ml.evaluation.metrics import compute_slice_metrics, paired_cluster_bootstrap_diff
from ml.models.esm2_seq_baseline import fit_and_predict_esm2_seq_baseline
from ml.models.physicochemical_baseline import fit_and_predict_physicochemical_baselines


def _build_structure_jobs(df: pd.DataFrame) -> list[dict[str, Any]]:
    eligible = df[(df["mapping_status"] == "OK") & (df["has_coordinates"]) & df["chain_pdb_path"].notna()]
    jobs = []
    for (pdb_path, chain_id), grp in eligible.groupby(["chain_pdb_path", "selected_chain"], sort=True):
        muts = []
        for r in grp.to_dict(orient="records"):
            muts.append(
                {
                    "record_id": r["source_record_id"],
                    "position_0idx": int(r["coord_0idx"]) if pd.notna(r["coord_0idx"]) else None,
                    "auth_seq_id": int(r["auth_seq_id"]) if pd.notna(r["auth_seq_id"]) else None,
                    "ins_code": str(r.get("ins_code") or ""),
                    "wildtype": r["wt_aa"],
                    "mutation": r["mut_aa"],
                }
            )
        jobs.append(
            {
                "job_id": f"{Path(pdb_path).stem}_{chain_id}",
                "pdb_path": str(pdb_path),
                "chain_id": str(chain_id),
                "mode": "list",
                "mutations": muts,
            }
        )
    return jobs


def _collect_job_predictions(batch_res: dict[str, Any]) -> tuple[dict[str, float], list[dict[str, Any]], list[float]]:
    pred_map: dict[str, float] = {}
    failures: list[dict[str, Any]] = []
    latencies: list[float] = []
    for job in batch_res.get("jobs", []):
        if "inference_seconds" in job:
            latencies.append(float(job["inference_seconds"]))
        elif "elapsed_seconds" in job and job.get("status") == "ok":
            latencies.append(float(job["elapsed_seconds"]))
        if job.get("status") != "ok":
            failures.append(
                {
                    "job_id": job.get("job_id"),
                    "pdb_path": job.get("pdb_path"),
                    "n_mutations": len(job.get("predictions", [])),
                    "error": job.get("error", "unknown"),
                }
            )
            continue
        for p in job.get("predictions", []):
            rid = p.get("record_id")
            if rid is not None:
                pred_map[rid] = float(p["ddg_enzystab_kcal_mol"])
    return pred_map, failures, latencies


def run_e1_benchmark(config_path: Path) -> dict[str, Any]:
    cfg = json.loads(config_path.read_text(encoding="utf-8"))
    seed = int(cfg["seed"])
    n_boot = int(cfg["bootstrap_resamples"])

    df = pd.read_parquet(PROJECT_ROOT / cfg["features_parquet"])
    manifest_df = pd.read_csv(PROJECT_ROOT / cfg["split_manifest"])
    # Verify frozen manifest matches features_parquet row-for-row on splits
    merged_check = df[["source_record_id", "proposed_split", "cluster_id"]].merge(
        manifest_df[["source_record_id", "proposed_split", "cluster_id"]],
        on="source_record_id",
        suffixes=("_feat", "_man"),
    )
    assert len(merged_check) == len(df)
    assert (merged_check["proposed_split_feat"] == merged_check["proposed_split_man"]).all()
    assert (merged_check["cluster_id_feat"] == merged_check["cluster_id_man"]).all()

    jobs = _build_structure_jobs(df)
    print(f"[E1] Built {len(jobs)} structure inference jobs across {len(df)} mutations.", flush=True)

    # 1. ThermoMPNN
    print("[E1] Running ThermoMPNN batch...", flush=True)
    tm_cfg = default_thermompnn_config(PROJECT_ROOT)
    tm_res = run_thermompnn_batch(tm_cfg, jobs)
    tm_map, tm_fail, tm_lat = _collect_job_predictions(tm_res)
    df["pred_thermompnn"] = df["source_record_id"].map(tm_map)

    # 2. SPURS
    print("[E1] Running SPURS batch...", flush=True)
    sp_cfg = default_spurs_config(PROJECT_ROOT)
    sp_res = run_spurs_batch(sp_cfg, jobs)
    sp_map, sp_fail, sp_lat = _collect_job_predictions(sp_res)
    df["pred_spurs"] = df["source_record_id"].map(sp_map)

    # 3. Physicochemical + Biotite structural baselines (fitted strictly on train!)
    print("[E1] Fitting Physicochemical baselines strictly on train...", flush=True)
    train_df = df[df["proposed_split"] == "train"].copy()
    t_phys = time.perf_counter()
    phys_preds = fit_and_predict_physicochemical_baselines(train_df, df, seed=seed)
    phys_elapsed = time.perf_counter() - t_phys
    df["pred_phys_ridge"] = phys_preds["physicochemical_ridge"]
    df["pred_phys_gbdt"] = phys_preds["physicochemical_gbdt"]

    # 4. Lightweight sequence-only ESM-2 (8M) baseline (fitted strictly on train; separated!)
    print("[E1] Running ESM-2 (8M) sequence-only baseline strictly fitted on train...", flush=True)
    t_esm = time.perf_counter()
    df["pred_esm2_8m_seq"] = fit_and_predict_esm2_seq_baseline(
        train_df=train_df,
        eval_df=df,
        spurs_python=sp_cfg.python_executable,
        embedding_cache_dir=PROJECT_ROOT / "artifacts" / "cache" / "esm2_8m",
        seed=seed,
    )
    esm_elapsed = time.perf_counter() - t_esm

    # Save full predictions locally (gitignored)
    pred_out = PROJECT_ROOT / "artifacts" / "processed" / "e1_predictions.parquet"
    df.to_parquet(pred_out, index=False)

    # --- Evaluations ---
    test_df = df[df["proposed_split"] == "test"].copy()
    common_test_df = test_df.dropna(subset=["pred_thermompnn", "pred_spurs"]).copy()

    model_cols = {
        "thermompnn": "pred_thermompnn",
        "spurs": "pred_spurs",
        "physicochemical_ridge": "pred_phys_ridge",
        "physicochemical_gbdt": "pred_phys_gbdt",
        "esm2_8m_seq_only": "pred_esm2_8m_seq",
    }

    full_test_metrics = {
        name: compute_slice_metrics(test_df, col, n_boot=n_boot, seed=seed)
        for name, col in model_cols.items()
    }
    common_test_metrics = {
        name: compute_slice_metrics(common_test_df, col, n_boot=n_boot, seed=seed)
        for name, col in model_cols.items()
    }

    primary_head_to_head = paired_cluster_bootstrap_diff(
        common_test_df, "pred_spurs", "pred_thermompnn", n_boot=n_boot, seed=seed
    )
    spurs_vs_phys_gbdt = paired_cluster_bootstrap_diff(
        common_test_df, "pred_spurs", "pred_phys_gbdt", n_boot=n_boot, seed=seed
    )
    thermompnn_vs_phys_gbdt = paired_cluster_bootstrap_diff(
        common_test_df, "pred_thermompnn", "pred_phys_gbdt", n_boot=n_boot, seed=seed
    )

    # Exposure-stratified slices across non-test and full dataset (transparently labeled!)
    mega_zero_test = test_df[test_df["spurs_exposure"] == "no_known_supervised_overlap"]
    joint_zero_test = test_df[test_df["joint_zero_overlap"]]

    # Contrast slices on train+cal (where known-overlap exists)
    nontest_df = df[df["proposed_split"].isin(["train", "calibration"])].copy()
    mega_overlap_nontest = nontest_df[nontest_df["spurs_exposure"] == "known_supervised_overlap"]
    fp_overlap_nontest = nontest_df[nontest_df["thermompnn_exposure"] == "known_supervised_overlap"]
    joint_zero_nontest = nontest_df[nontest_df["joint_zero_overlap"]]

    exposure_slices = {
        "test_megascale_zero_overlap": {
            m: compute_slice_metrics(mega_zero_test, c, n_boot=2000, seed=seed)
            for m, c in [("thermompnn", "pred_thermompnn"), ("spurs", "pred_spurs")]
        },
        "test_joint_zero_overlap": {
            m: compute_slice_metrics(joint_zero_test, c, n_boot=2000, seed=seed)
            for m, c in [("thermompnn", "pred_thermompnn"), ("spurs", "pred_spurs")]
        },
        "nontest_megascale_known_overlap_contrast": {
            m: compute_slice_metrics(mega_overlap_nontest, c, n_boot=2000, seed=seed)
            for m, c in [("thermompnn", "pred_thermompnn"), ("spurs", "pred_spurs")]
        },
        "nontest_fireprot_or_mega_overlap_contrast": {
            m: compute_slice_metrics(fp_overlap_nontest, c, n_boot=2000, seed=seed)
            for m, c in [("thermompnn", "pred_thermompnn"), ("spurs", "pred_spurs")]
        },
        "nontest_joint_zero_overlap_contrast": {
            m: compute_slice_metrics(joint_zero_nontest, c, n_boot=2000, seed=seed)
            for m, c in [("thermompnn", "pred_thermompnn"), ("spurs", "pred_spurs")]
        },
    }

    # Subgroups on common_test_df (structure source & EC classes with >=10 rows)
    subgroups: dict[str, Any] = {"by_structure_source": {}, "by_ec_class": {}}
    for src, grp in common_test_df.groupby("structure_source"):
        subgroups["by_structure_source"][str(src)] = {
            m: compute_slice_metrics(grp, c, n_boot=1000, seed=seed)
            for m, c in [("thermompnn", "pred_thermompnn"), ("spurs", "pred_spurs")]
        }
    for ec_num in range(1, 8):
        label = f"EC {ec_num}"
        grp = common_test_df[common_test_df["ec_top_classes"].apply(lambda xs: label in xs)]
        if len(grp) > 0:
            subgroups["by_ec_class"][label] = {
                m: compute_slice_metrics(grp, c, n_boot=1000, seed=seed)
                for m, c in [("thermompnn", "pred_thermompnn"), ("spurs", "pred_spurs")]
            }

    def _lat_stats(arr: list[float]) -> dict[str, Any]:
        if not arr:
            return {"count": 0}
        return {
            "count": len(arr),
            "p50_seconds": round(float(np.percentile(arr, 50)), 4),
            "p95_seconds": round(float(np.percentile(arr, 95)), 4),
        }

    results = {
        "experiment_id": "E1",
        "config": cfg,
        "provenance": {
            "thermompnn_commit": tm_res.get("repo_commit"),
            "thermompnn_ckpt_sha256": tm_res.get("checkpoint_sha256"),
            "spurs_commit": sp_res.get("repo_commit"),
            "spurs_ckpt_sha256": sp_res.get("checkpoint_sha256"),
        },
        "operational": {
            "thermompnn": {
                "timings": tm_res.get("timings"),
                "peak_rss_mb": tm_res.get("peak_rss_mb"),
                "per_protein_latency": _lat_stats(tm_lat),
                "failed_jobs": tm_fail,
            },
            "spurs": {
                "timings": sp_res.get("timings"),
                "peak_rss_mb": sp_res.get("peak_rss_mb"),
                "per_protein_latency": _lat_stats(sp_lat),
                "failed_jobs": sp_fail,
            },
            "physicochemical_fit_predict_seconds": round(phys_elapsed, 4),
            "esm2_8m_seq_fit_predict_seconds": round(esm_elapsed, 4),
        },
        "primary_comparison_common_test": primary_head_to_head,
        "secondary_comparisons_common_test": {
            "spurs_vs_phys_gbdt": spurs_vs_phys_gbdt,
            "thermompnn_vs_phys_gbdt": thermompnn_vs_phys_gbdt,
        },
        "test_full_eligible_metrics": full_test_metrics,
        "test_common_coverage_metrics": common_test_metrics,
        "exposure_stratified_slices": exposure_slices,
        "test_subgroups": subgroups,
    }

    out_json = PROJECT_ROOT / "docs" / "experiments" / "E1_results.json"
    out_json.write_text(json.dumps(results, indent=2), encoding="utf-8")
    return results


if __name__ == "__main__":
    res = run_e1_benchmark(PROJECT_ROOT / "ml" / "configs" / "e1_benchmark.json")
    print("\n=== PRIMARY HEAD-TO-HEAD (COMMON TEST) ===")
    print(json.dumps(res["primary_comparison_common_test"], indent=2))
    print("\n=== FULL TEST METRICS ===")
    for k, v in res["test_common_coverage_metrics"].items():
        print(
            f"  {k}: n={v.get('evaluated_rows')}/{v.get('total_rows')}, "
            f"cluster_macro_MAE={v.get('cluster_macro_mae')} {v.get('cluster_macro_mae_ci95')}, "
            f"RMSE={v.get('rmse')}, Spearman={v.get('spearman_rho')}, Pearson={v.get('pearson_r')}"
        )
