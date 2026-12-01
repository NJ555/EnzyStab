"""Phase 4 Path A exposure-aware meta-regressor / stacker (PRD §8.4, §8.6).

Combines normalized SPURS and ThermoMPNN predictions, model disagreement,
and auditable Biotite local structural + physicochemical descriptors.

Strict leakage controls:
- Rejects any training DataFrame containing `calibration` or `test` rows.
- Restricts training strictly to exposure-eligible `train` partitions
  (`strict_zero_overlap` or `megascale_unexposed`).
- Selects hyperparameters and sample-weighting strictly via 5-fold
  GroupKFold(groups=cluster_id) inside `train`.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.compose import ColumnTransformer
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.impute import SimpleImputer
from sklearn.linear_model import ElasticNet, HuberRegressor, Ridge
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler

from ml.evaluation.metrics import cluster_macro_mae
from ml.structure.descriptors import (
    CHARGE_PH7,
    KYTE_DOOLITTLE,
    RESIDUE_VOLUME_A3,
)

BASE_NUM_COLS = [
    "pred_spurs",
    "pred_thermompnn",
    "pred_mean",
    "pred_disagreement",
    "pred_signed_diff",
]

STRUCT_PHYS_NUM_COLS = [
    "rsasa_chain",
    "rsasa_assembly",
    "delta_rsasa_interface",
    "local_contacts_8a_intra",
    "local_contacts_8a_inter",
    "sequence_length",
    "rel_seq_pos",
    "struct_confidence",
    "is_alphafold",
    "delta_vol",
    "abs_delta_vol",
    "delta_hyd",
    "delta_chg",
    "wt_to_pro",
    "gly_to_other",
]

FULL_CAT_COLS = ["secondary_structure"]


@dataclass(frozen=True)
class StackerCandidate:
    name: str
    family: str
    params: dict[str, Any]
    weight_mode: str = "cluster_balanced"
    feature_mode: str = "full"


def assert_train_only(df: pd.DataFrame, context: str = "Stacker") -> None:
    """Enforce that only `train` split rows enter training or CV."""
    if "proposed_split" not in df.columns:
        raise ValueError(f"{context} requires `proposed_split` column.")
    splits = set(df["proposed_split"].dropna().unique())
    if not splits or not splits.issubset({"train"}):
        raise ValueError(
            f"{context} must use strictly the 'train' split (never calibration/test); got {sorted(splits)}"
        )


def select_exposure_train_rows(train_df: pd.DataFrame, regime: str) -> pd.DataFrame:
    """Filter common-eligible `train` rows by supervised-training exposure regime."""
    assert_train_only(train_df, context="select_exposure_train_rows")
    elig = train_df[
        train_df["pred_spurs"].notna()
        & train_df["pred_thermompnn"].notna()
        & train_df["ddg_enzystab_kcal_mol"].notna()
    ].copy()

    if regime == "strict_zero_overlap":
        return elig[elig["joint_zero_overlap"].astype(bool)].copy()
    if regime == "megascale_unexposed":
        return elig[elig["spurs_exposure"] == "no_known_supervised_overlap"].copy()
    raise ValueError(f"Unknown exposure training regime: {regime!r}")


def _compute_struct_confidence(row: dict[str, Any]) -> float:
    src = str(row.get("structure_source") or "")
    if src == "alphafold_db":
        plddt = row.get("local_plddt")
        if plddt is None or not np.isfinite(float(plddt)):
            plddt = row.get("plddt_mean")
        if plddt is not None and np.isfinite(float(plddt)):
            return float(np.clip(float(plddt) / 100.0, 0.0, 1.0))
        return np.nan
    res = row.get("resolution_angstrom")
    if res is not None and np.isfinite(float(res)):
        return float(np.clip(1.0 - (float(res) - 1.0) / 4.0, 0.0, 1.0))
    return np.nan


def _to_float_or_nan(val: Any) -> float:
    if val is None:
        return np.nan
    try:
        f = float(val)
        return f if np.isfinite(f) else np.nan
    except (TypeError, ValueError):
        return np.nan


def extract_stacker_features(df: pd.DataFrame, feature_mode: str = "full") -> pd.DataFrame:
    """Extract deterministic meta-features for Path A (`base_only` or `full`)."""
    if feature_mode not in {"base_only", "full"}:
        raise ValueError(f"Unsupported feature_mode: {feature_mode!r}")

    rows: list[dict[str, Any]] = []
    for r in df.to_dict(orient="records"):
        sp = _to_float_or_nan(r.get("pred_spurs"))
        th = _to_float_or_nan(r.get("pred_thermompnn"))
        item: dict[str, Any] = {
            "pred_spurs": sp,
            "pred_thermompnn": th,
            "pred_mean": 0.5 * (sp + th) if np.isfinite(sp) and np.isfinite(th) else np.nan,
            "pred_disagreement": abs(sp - th) if np.isfinite(sp) and np.isfinite(th) else np.nan,
            "pred_signed_diff": (sp - th) if np.isfinite(sp) and np.isfinite(th) else np.nan,
        }
        if feature_mode == "full":
            wt = str(r.get("wt_aa") or "").upper()
            mt = str(r.get("mut_aa") or "").upper()
            wt_vol = RESIDUE_VOLUME_A3.get(wt, np.nan)
            mt_vol = RESIDUE_VOLUME_A3.get(mt, np.nan)
            wt_hyd = KYTE_DOOLITTLE.get(wt, np.nan)
            mt_hyd = KYTE_DOOLITTLE.get(mt, np.nan)
            wt_chg = CHARGE_PH7.get(wt, 0.0)
            mt_chg = CHARGE_PH7.get(mt, 0.0)
            seq_len = max(1.0, _to_float_or_nan(r.get("sequence_length")) or 1.0)
            pos_1idx = _to_float_or_nan(r.get("position_1idx"))

            item.update(
                {
                    "rsasa_chain": _to_float_or_nan(r.get("rsasa_chain")),
                    "rsasa_assembly": _to_float_or_nan(r.get("rsasa_assembly")),
                    "delta_rsasa_interface": _to_float_or_nan(r.get("delta_rsasa_interface")),
                    "local_contacts_8a_intra": _to_float_or_nan(r.get("local_contacts_8a_intra")),
                    "local_contacts_8a_inter": _to_float_or_nan(r.get("local_contacts_8a_inter")),
                    "sequence_length": _to_float_or_nan(r.get("sequence_length")),
                    "rel_seq_pos": (pos_1idx / seq_len) if np.isfinite(pos_1idx) else np.nan,
                    "struct_confidence": _compute_struct_confidence(r),
                    "is_alphafold": 1.0 if str(r.get("structure_source") or "") == "alphafold_db" else 0.0,
                    "delta_vol": (mt_vol - wt_vol) if np.isfinite(wt_vol) and np.isfinite(mt_vol) else np.nan,
                    "abs_delta_vol": abs(mt_vol - wt_vol) if np.isfinite(wt_vol) and np.isfinite(mt_vol) else np.nan,
                    "delta_hyd": (mt_hyd - wt_hyd) if np.isfinite(wt_hyd) and np.isfinite(mt_hyd) else np.nan,
                    "delta_chg": float(mt_chg - wt_chg),
                    "wt_to_pro": 1.0 if mt == "P" else 0.0,
                    "gly_to_other": 1.0 if wt == "G" else 0.0,
                    "secondary_structure": str(r.get("secondary_structure") or "unknown"),
                }
            )
        rows.append(item)
    return pd.DataFrame(rows)


def compute_sample_weights(df: pd.DataFrame, weight_mode: str) -> np.ndarray:
    """Return normalized sample weights (`uniform` or `cluster_balanced`)."""
    if weight_mode == "uniform":
        return np.ones(len(df), dtype=float)
    if weight_mode == "cluster_balanced":
        counts = df.groupby("cluster_id")["cluster_id"].transform("count").to_numpy(dtype=float)
        w = 1.0 / np.maximum(counts, 1.0)
        return w * (len(df) / np.sum(w))
    raise ValueError(f"Unknown weight_mode: {weight_mode!r}")


def _build_estimator(family: str, params: dict[str, Any], seed: int) -> Any:
    if family == "ridge":
        return Ridge(**params, random_state=seed)
    if family == "elastic_net":
        return ElasticNet(max_iter=5000, random_state=seed, **params)
    if family == "huber":
        return HuberRegressor(max_iter=1000, **params)
    if family == "gbdt_shallow":
        return HistGradientBoostingRegressor(random_state=seed, **params)
    raise ValueError(f"Unknown stacker family: {family!r}")


def build_stacker_pipeline(
    family: str,
    params: dict[str, Any],
    feature_mode: str = "full",
    seed: int = 42,
) -> Pipeline:
    """Build deterministic sklearn Pipeline for the given learner family."""
    num_cols = list(BASE_NUM_COLS) + (list(STRUCT_PHYS_NUM_COLS) if feature_mode == "full" else [])
    transformers: list[tuple[str, Any, list[str]]] = []

    if family == "gbdt_shallow":
        transformers.append(("num", SimpleImputer(strategy="median"), num_cols))
        if feature_mode == "full":
            transformers.append(
                ("cat", OneHotEncoder(handle_unknown="ignore", sparse_output=False), FULL_CAT_COLS)
            )
    else:
        transformers.append(
            ("num", Pipeline([("imp", SimpleImputer(strategy="median")), ("sc", StandardScaler())]), num_cols)
        )
        if feature_mode == "full":
            transformers.append(
                ("cat", OneHotEncoder(handle_unknown="ignore", sparse_output=False), FULL_CAT_COLS)
            )

    prep = ColumnTransformer(transformers=transformers)
    est = _build_estimator(family, params, seed=seed)
    return Pipeline([("prep", prep), ("model", est)])


def candidate_grid(feature_mode: str = "full") -> list[StackerCandidate]:
    """Compact regularized candidate grid pre-registered for E2."""
    cands: list[StackerCandidate] = []
    for weight_mode in ("cluster_balanced", "uniform"):
        for alpha in (1.0, 10.0, 50.0, 100.0, 500.0):
            cands.append(
                StackerCandidate(
                    name=f"ridge_a{int(alpha)}_{weight_mode}",
                    family="ridge",
                    params={"alpha": alpha},
                    weight_mode=weight_mode,
                    feature_mode=feature_mode,
                )
            )
        for alpha in (0.05, 0.2, 0.5):
            for l1 in (0.2, 0.5, 0.8):
                cands.append(
                    StackerCandidate(
                        name=f"enet_a{alpha}_l1{l1}_{weight_mode}",
                        family="elastic_net",
                        params={"alpha": alpha, "l1_ratio": l1},
                        weight_mode=weight_mode,
                        feature_mode=feature_mode,
                    )
                )
        for alpha in (1.0, 10.0, 50.0):
            for eps in (1.35, 1.75):
                cands.append(
                    StackerCandidate(
                        name=f"huber_a{int(alpha)}_e{eps}_{weight_mode}",
                        family="huber",
                        params={"alpha": alpha, "epsilon": eps},
                        weight_mode=weight_mode,
                        feature_mode=feature_mode,
                    )
                )
        for max_depth in (1, 2):
            for l2 in (10.0, 50.0):
                cands.append(
                    StackerCandidate(
                        name=f"gbdt_d{max_depth}_l2{int(l2)}_leaf10_{weight_mode}",
                        family="gbdt_shallow",
                        params={
                            "max_depth": max_depth,
                            "max_iter": 60,
                            "max_bins": 64,
                            "learning_rate": 0.05,
                            "l2_regularization": l2,
                            "min_samples_leaf": 10,
                        },
                        weight_mode=weight_mode,
                        feature_mode=feature_mode,
                    )
                )
    return cands


def fit_and_predict_stacker(
    train_df: pd.DataFrame,
    eval_df: pd.DataFrame,
    candidate: StackerCandidate,
    seeds: tuple[int, ...] = (42, 43, 44),
) -> tuple[np.ndarray, list[Pipeline]]:
    """Fit stacker strictly on `train_df` (averaging across seeds when stochastic)."""
    assert_train_only(train_df, context="fit_and_predict_stacker")
    use_seeds = seeds if candidate.family == "gbdt_shallow" else (seeds[0],)

    X_tr = extract_stacker_features(train_df, feature_mode=candidate.feature_mode)
    y_tr = train_df["ddg_enzystab_kcal_mol"].to_numpy(dtype=float)
    sw = compute_sample_weights(train_df, candidate.weight_mode)
    X_ev = extract_stacker_features(eval_df, feature_mode=candidate.feature_mode)

    models: list[Pipeline] = []
    seed_preds: list[np.ndarray] = []
    for sd in use_seeds:
        pipe = build_stacker_pipeline(
            family=candidate.family,
            params=candidate.params,
            feature_mode=candidate.feature_mode,
            seed=sd,
        )
        pipe.fit(X_tr, y_tr, model__sample_weight=sw)
        models.append(pipe)
        seed_preds.append(pipe.predict(X_ev))

    return np.mean(np.vstack(seed_preds), axis=0), models


def evaluate_candidate_group_cv(
    train_df: pd.DataFrame,
    candidate: StackerCandidate,
    n_splits: int = 5,
    seeds: tuple[int, ...] = (42, 43, 44),
    precomputed_X: pd.DataFrame | None = None,
) -> dict[str, Any]:
    """Evaluate a stacker candidate via cluster-grouped GroupKFold inside `train_df`."""
    assert_train_only(train_df, context="evaluate_candidate_group_cv")
    df_cv = train_df.reset_index(drop=True).copy()
    n_clusters = int(df_cv["cluster_id"].nunique())
    eff_splits = min(n_splits, n_clusters)
    if eff_splits < 2:
        raise ValueError(f"Need at least 2 clusters for GroupKFold CV; found {n_clusters}")

    X_all = (
        precomputed_X.reset_index(drop=True)
        if precomputed_X is not None
        else extract_stacker_features(df_cv, feature_mode=candidate.feature_mode)
    )
    y_all = df_cv["ddg_enzystab_kcal_mol"].to_numpy(dtype=float)

    gkf = GroupKFold(n_splits=eff_splits)
    groups = df_cv["cluster_id"].to_numpy()
    folds = list(gkf.split(df_cv, groups=groups))
    use_seeds = seeds if candidate.family == "gbdt_shallow" else (seeds[0],)

    per_seed_macro_mae: list[float] = []
    oof_accum = np.zeros(len(df_cv), dtype=float)

    for sd in use_seeds:
        oof_sd = np.zeros(len(df_cv), dtype=float)
        for tr_idx, va_idx in folds:
            tr_fold = df_cv.iloc[tr_idx]
            va_fold = df_cv.iloc[va_idx]
            if set(tr_fold["cluster_id"]).intersection(set(va_fold["cluster_id"])):
                raise AssertionError("Cluster leakage detected between GroupKFold train/val folds!")
            sw_fold = compute_sample_weights(tr_fold, candidate.weight_mode)
            pipe = build_stacker_pipeline(
                family=candidate.family,
                params=candidate.params,
                feature_mode=candidate.feature_mode,
                seed=sd,
            )
            pipe.fit(X_all.iloc[tr_idx], y_all[tr_idx], model__sample_weight=sw_fold)
            oof_sd[va_idx] = pipe.predict(X_all.iloc[va_idx])

        tmp = df_cv[["cluster_id", "ddg_enzystab_kcal_mol"]].copy()
        tmp["pred"] = oof_sd
        mae_sd, _ = cluster_macro_mae(tmp, "pred")
        per_seed_macro_mae.append(mae_sd)
        oof_accum += oof_sd

    oof_ens = oof_accum / float(len(use_seeds))
    tmp_ens = df_cv[["cluster_id", "ddg_enzystab_kcal_mol"]].copy()
    tmp_ens["pred"] = oof_ens
    ens_macro_mae, _ = cluster_macro_mae(tmp_ens, "pred")
    row_mae = float(np.mean(np.abs(oof_ens - y_all)))
    rho, _ = spearmanr(y_all, oof_ens)

    return {
        "name": candidate.name,
        "family": candidate.family,
        "params": candidate.params,
        "weight_mode": candidate.weight_mode,
        "feature_mode": candidate.feature_mode,
        "n_clusters": n_clusters,
        "n_mutations": int(len(df_cv)),
        "n_folds": eff_splits,
        "seeds": list(use_seeds),
        "cv_cluster_macro_mae": round(ens_macro_mae, 4),
        "cv_seed_macro_mae_std": round(float(np.std(per_seed_macro_mae)), 5),
        "cv_row_mae": round(row_mae, 4),
        "cv_spearman_rho": round(float(rho) if np.isfinite(rho) else 0.0, 4),
        "oof_predictions": oof_ens,
    }


def select_best_stacker_in_train(
    train_df: pd.DataFrame,
    regime: str,
    feature_mode: str = "full",
    n_splits: int = 5,
    seeds: tuple[int, ...] = (42, 43, 44),
) -> tuple[StackerCandidate, list[dict[str, Any]]]:
    """Run GroupKFold CV over candidate grid strictly on `regime` within `train_df`."""
    sub = select_exposure_train_rows(train_df, regime=regime).reset_index(drop=True)
    pre_X = extract_stacker_features(sub, feature_mode=feature_mode)
    results: list[dict[str, Any]] = []
    cands = candidate_grid(feature_mode=feature_mode)

    for cand in cands:
        if cand.family == "gbdt_shallow" and len(sub) < 80:
            if cand.params.get("min_samples_leaf", 10) > 10:
                continue
        res = evaluate_candidate_group_cv(sub, cand, n_splits=n_splits, seeds=seeds, precomputed_X=pre_X)
        summary_row = {k: v for k, v in res.items() if k != "oof_predictions"}
        summary_row["regime"] = regime
        results.append(summary_row)

    results.sort(key=lambda r: (r["cv_cluster_macro_mae"], r["cv_row_mae"], -r["cv_spearman_rho"]))
    best_meta = results[0]
    best_cand = StackerCandidate(
        name=best_meta["name"],
        family=best_meta["family"],
        params=best_meta["params"],
        weight_mode=best_meta["weight_mode"],
        feature_mode=best_meta["feature_mode"],
    )
    return best_cand, results
