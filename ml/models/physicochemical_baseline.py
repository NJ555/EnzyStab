"""Physicochemical and local structural baseline for Experiment E1 (PRD §8.2, §14.3).

Trained strictly on the frozen `train` split (never touching `calibration` or `test`).
Uses zero deep foundation features: only wild-type/mutant amino-acid properties,
one-hot AA transitions, sequence length, and Biotite structural descriptors
(rSASA, local 8 Å Cβ contacts, secondary structure, physicochemical deltas).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd
from sklearn.compose import ColumnTransformer
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.impute import SimpleImputer
from sklearn.linear_model import Ridge
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler

from ml.structure.descriptors import (
    CHARGE_PH7,
    KYTE_DOOLITTLE,
    MAX_ASA_TIEN_2013,
    RESIDUE_VOLUME_A3,
)

HYDROPHOBIC_AAS = set("AILMFWV")
AROMATIC_AAS = set("FWY")
POLAR_AAS = set("STNQCY")


def extract_physicochemical_features(df: pd.DataFrame) -> pd.DataFrame:
    """Build deterministic tabular features for each mutation row."""
    rows = []
    for r in df.to_dict(orient="records"):
        wt = str(r["wt_aa"]).upper()
        mt = str(r["mut_aa"]).upper()
        wt_vol = RESIDUE_VOLUME_A3.get(wt, np.nan)
        mt_vol = RESIDUE_VOLUME_A3.get(mt, np.nan)
        wt_hyd = KYTE_DOOLITTLE.get(wt, np.nan)
        mt_hyd = KYTE_DOOLITTLE.get(mt, np.nan)
        wt_chg = CHARGE_PH7.get(wt, 0.0)
        mt_chg = CHARGE_PH7.get(mt, 0.0)

        rows.append(
            {
                "wt_aa": wt,
                "mut_aa": mt,
                "secondary_structure": str(r.get("secondary_structure") or "unknown"),
                "sequence_length": float(r.get("sequence_length") or np.nan),
                "rel_seq_pos": float(r["position_1idx"]) / max(1.0, float(r.get("sequence_length") or 1.0)),
                "wt_vol": wt_vol,
                "mt_vol": mt_vol,
                "delta_vol": mt_vol - wt_vol if np.isfinite(wt_vol) and np.isfinite(mt_vol) else np.nan,
                "abs_delta_vol": abs(mt_vol - wt_vol) if np.isfinite(wt_vol) and np.isfinite(mt_vol) else np.nan,
                "wt_hyd": wt_hyd,
                "mt_hyd": mt_hyd,
                "delta_hyd": mt_hyd - wt_hyd if np.isfinite(wt_hyd) and np.isfinite(mt_hyd) else np.nan,
                "wt_chg": wt_chg,
                "mt_chg": mt_chg,
                "delta_chg": mt_chg - wt_chg,
                "wt_to_pro": 1.0 if mt == "P" else 0.0,
                "pro_to_other": 1.0 if wt == "P" else 0.0,
                "gly_to_other": 1.0 if wt == "G" else 0.0,
                "other_to_gly": 1.0 if mt == "G" else 0.0,
                "wt_hydrophobic": 1.0 if wt in HYDROPHOBIC_AAS else 0.0,
                "mt_hydrophobic": 1.0 if mt in HYDROPHOBIC_AAS else 0.0,
                "wt_aromatic": 1.0 if wt in AROMATIC_AAS else 0.0,
                "mt_aromatic": 1.0 if mt in AROMATIC_AAS else 0.0,
                "wt_max_asa": MAX_ASA_TIEN_2013.get(wt, np.nan),
                "rsasa_chain": float(r["rsasa_chain"]) if r.get("rsasa_chain") is not None else np.nan,
                "rsasa_assembly": float(r["rsasa_assembly"]) if r.get("rsasa_assembly") is not None else np.nan,
                "delta_rsasa_interface": float(r["delta_rsasa_interface"]) if r.get("delta_rsasa_interface") is not None else np.nan,
                "local_contacts_8a_intra": float(r["local_contacts_8a_intra"]) if r.get("local_contacts_8a_intra") is not None else np.nan,
                "local_contacts_8a_inter": float(r["local_contacts_8a_inter"]) if r.get("local_contacts_8a_inter") is not None else np.nan,
            }
        )
    return pd.DataFrame(rows)


def fit_and_predict_physicochemical_baselines(
    train_df: pd.DataFrame,
    eval_df: pd.DataFrame,
    seed: int = 42,
) -> dict[str, np.ndarray]:
    """Fit Ridge and HistGradientBoostingRegressor strictly on `train_df` and predict on `eval_df`."""
    if not set(train_df["proposed_split"].unique()).issubset({"train"}):
        raise ValueError("Physicochemical baseline must be trained strictly on the 'train' split!")

    X_train = extract_physicochemical_features(train_df)
    y_train = train_df["ddg_enzystab_kcal_mol"].to_numpy(dtype=float)
    X_eval = extract_physicochemical_features(eval_df)

    cat_cols = ["wt_aa", "mut_aa", "secondary_structure"]
    num_cols = [c for c in X_train.columns if c not in cat_cols]

    pre_linear = ColumnTransformer(
        transformers=[
            (
                "num",
                Pipeline([("imp", SimpleImputer(strategy="median")), ("sc", StandardScaler())]),
                num_cols,
            ),
            ("cat", OneHotEncoder(handle_unknown="ignore"), cat_cols),
        ]
    )
    ridge_pipe = Pipeline([("prep", pre_linear), ("model", Ridge(alpha=10.0, random_state=seed))])
    ridge_pipe.fit(X_train, y_train)

    pre_gbdt = ColumnTransformer(
        transformers=[
            ("num", SimpleImputer(strategy="median"), num_cols),
            ("cat", OneHotEncoder(handle_unknown="ignore", sparse_output=False), cat_cols),
        ]
    )
    gbdt_pipe = Pipeline(
        [
            ("prep", pre_gbdt),
            (
                "model",
                HistGradientBoostingRegressor(
                    max_depth=4,
                    learning_rate=0.05,
                    max_iter=150,
                    min_samples_leaf=20,
                    l2_regularization=1.0,
                    random_state=seed,
                ),
            ),
        ]
    )
    gbdt_pipe.fit(X_train, y_train)

    return {
        "physicochemical_ridge": ridge_pipe.predict(X_eval),
        "physicochemical_gbdt": gbdt_pipe.predict(X_eval),
    }
