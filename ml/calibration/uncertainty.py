"""Phase 5 cluster-aware conformal calibration, inter-model disagreement, and OOD module.

Strictly follows PRD §5.5, §8.8, and FR-10:
  - Uses protein sequence cluster (30% identity) as the calibration exchangeability unit.
  - Strictly enforces calibration-only fitting (`calibration` split) and train-only
    OOD reference construction (`train` split), never leaking `test`.
  - Separates inter-model disagreement, group-conformal prediction intervals,
    multi-signal OOD warnings, and an explicit `insufficient_evidence` abstain state.
"""

from __future__ import annotations

import json
import tempfile
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from ml.data_pipeline.harmonize_and_audit import run_wsl_mmseqs_search
from ml.models.esm2_seq_baseline import ensure_esm2_embeddings
from ml.models.sign_conventions import StabilityClass, classify_ddg
from ml.models.stacker import assert_train_only


DEFAULT_DISAGREEMENT_THRESHOLD = 0.80  # ~90th percentile on train (0.767) & calibration (0.794)
DEFAULT_SEQ_ID_OOD_THRESHOLD = 0.30    # MMseqs2 30% cluster-disjoint novelty cutoff
DEFAULT_PLDDT_CAUTION_THRESHOLD = 70.0
DEFAULT_PLDDT_ABSTAIN_THRESHOLD = 50.0


def assert_calibration_only(df: pd.DataFrame, context: str = "Conformal calibration") -> None:
    """Reject any calibration DataFrame containing `train` or `test` rows."""
    if "proposed_split" not in df.columns:
        raise ValueError(f"{context} requires `proposed_split` column.")
    splits = set(df["proposed_split"].dropna().unique())
    if not splits or not splits.issubset({"calibration"}):
        raise ValueError(
            f"{context} must use strictly the 'calibration' split (never train/test); got {sorted(splits)}"
        )


def classify_directional_agreement(
    spurs_pred: float | None,
    thermompnn_pred: float | None,
    threshold: float = 0.5,
) -> str:
    """Categorize directional stability class agreement between normalized SPURS and ThermoMPNN."""
    if spurs_pred is None or thermompnn_pred is None:
        return "single_or_missing"
    if not (np.isfinite(spurs_pred) and np.isfinite(thermompnn_pred)):
        return "single_or_missing"
    c_sp = classify_ddg(float(spurs_pred), threshold_kcal_mol=threshold)
    c_th = classify_ddg(float(thermompnn_pred), threshold_kcal_mol=threshold)
    if c_sp == c_th == StabilityClass.STABILIZING:
        return "both_stabilizing"
    if c_sp == c_th == StabilityClass.DESTABILIZING:
        return "both_destabilizing"
    if c_sp == c_th == StabilityClass.NEUTRAL:
        return "both_neutral"
    return "mixed_disagreement"


def compute_disagreement_summary(
    spurs_pred: float | None,
    thermompnn_pred: float | None,
    high_threshold: float = DEFAULT_DISAGREEMENT_THRESHOLD,
) -> dict[str, Any]:
    """Compute signed/absolute disagreement and directional agreement metadata."""
    valid = (
        spurs_pred is not None
        and thermompnn_pred is not None
        and np.isfinite(spurs_pred)
        and np.isfinite(thermompnn_pred)
    )
    if not valid:
        return {
            "abs_disagreement_kcal_mol": None,
            "signed_diff_spurs_minus_thermompnn": None,
            "directional_agreement": "single_or_missing",
            "high_disagreement_flag": False,
        }
    diff = float(spurs_pred) - float(thermompnn_pred)
    abs_d = abs(diff)
    return {
        "abs_disagreement_kcal_mol": round(abs_d, 4),
        "signed_diff_spurs_minus_thermompnn": round(diff, 4),
        "directional_agreement": classify_directional_agreement(spurs_pred, thermompnn_pred),
        "high_disagreement_flag": bool(abs_d >= high_threshold),
    }


@dataclass(frozen=True)
class ConformalCalibrator:
    model_name: str
    calibration_clusters: int
    calibration_mutations: int
    coverage_unit: str
    exploratory_coarse: bool
    q_cluster_max_90: float
    q_cluster_single_rep_90: float
    q_cluster_max_80: float
    cluster_max_scores: list[float]
    notes: str

    def half_width(self, method: str = "cluster_single_rep_90") -> float:
        if method == "cluster_max_90":
            return self.q_cluster_max_90
        if method == "cluster_single_rep_90":
            return self.q_cluster_single_rep_90
        if method == "cluster_max_80":
            return self.q_cluster_max_80
        raise ValueError(f"Unknown conformal method: {method!r}")

    def coverage_target_description(self, method: str = "cluster_single_rep_90") -> str:
        if method == "cluster_max_90":
            return "Nominal 90% simultaneous coverage across all mutations in a new exchangeable 30%-id cluster"
        if method == "cluster_single_rep_90":
            return (
                "Nominal 90% marginal coverage per single randomly chosen mutation from a new exchangeable "
                "30%-id cluster (Dunn et al. 2022 repeated cluster-representative subsampling)"
            )
        if method == "cluster_max_80":
            return "Nominal 80% simultaneous coverage across all mutations in a new exchangeable 30%-id cluster"
        raise ValueError(f"Unknown conformal method: {method!r}")

    def predict_interval(
        self,
        preds: np.ndarray | float,
        method: str = "cluster_single_rep_90",
    ) -> tuple[np.ndarray | float, np.ndarray | float, float]:
        hw = self.half_width(method=method)
        if np.isscalar(preds):
            val = float(preds)
            if not np.isfinite(val):
                return float("nan"), float("nan"), hw
            return round(val - hw, 4), round(val + hw, 4), round(hw, 4)
        arr = np.asarray(preds, dtype=float)
        return arr - hw, arr + hw, round(hw, 4)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def fit_cluster_conformal(
    calib_df: pd.DataFrame,
    model_col: str,
    model_name: str,
    target_col: str = "ddg_enzystab_kcal_mol",
    seed: int = 42,
    n_rep_draws: int = 1000,
) -> ConformalCalibrator:
    """Fit cluster-exchangeable split conformal quantiles strictly on `calibration`."""
    assert_calibration_only(calib_df, context=f"fit_cluster_conformal({model_name})")
    elig = calib_df.dropna(subset=[model_col, target_col, "cluster_id"]).copy()
    if len(elig) == 0:
        raise ValueError(f"No eligible calibration rows for {model_col}")

    elig["abs_err"] = (elig[model_col].astype(float) - elig[target_col].astype(float)).abs()
    grouped = [grp["abs_err"].to_numpy(dtype=float) for _, grp in elig.groupby("cluster_id", sort=True)]
    M = len(grouped)
    if M < 2:
        raise ValueError(f"Need at least 2 calibration clusters; found {M}")

    cl_max_sorted = np.sort(np.array([float(g.max()) for g in grouped], dtype=float))
    k90 = min(M, int(np.ceil((M + 1) * 0.90)))
    k80 = min(M, int(np.ceil((M + 1) * 0.80)))
    q_max_90 = float(cl_max_sorted[k90 - 1])
    q_max_80 = float(cl_max_sorted[k80 - 1])

    # Cluster-representative subsampling conformal (Dunn, Wasserman, Ramdas 2022)
    rng = np.random.default_rng(seed)
    rep_quantiles = np.empty(n_rep_draws, dtype=float)
    for r in range(n_rep_draws):
        sample_scores = np.sort(np.array([g[int(rng.integers(0, len(g)))] for g in grouped], dtype=float))
        rep_quantiles[r] = sample_scores[k90 - 1]
    q_rep_90 = float(np.mean(rep_quantiles))

    exploratory = M < 20
    notes = (
        f"Calibrated on M={M} independent 30%-identity clusters ({len(elig)} mutations). "
        + (
            "Labeled EXPLORATORY/COARSE per PRD §8.8 because eligible M < 20 clusters. "
            if exploratory
            else "Meets PRD §8.8 >=20-cluster calibration target. "
        )
        + "No universal conditional coverage guarantee is claimed across unseen enzyme families or EC classes."
    )

    return ConformalCalibrator(
        model_name=model_name,
        calibration_clusters=M,
        calibration_mutations=int(len(elig)),
        coverage_unit="protein_cluster_30pct_id",
        exploratory_coarse=exploratory,
        q_cluster_max_90=round(q_max_90, 4),
        q_cluster_single_rep_90=round(q_rep_90, 4),
        q_cluster_max_80=round(q_max_80, 4),
        cluster_max_scores=[round(float(x), 4) for x in cl_max_sorted],
        notes=notes,
    )


def compute_nearest_train_seq_identity(
    query_df: pd.DataFrame,
    train_df: pd.DataFrame,
    work_dir: Path | None = None,
) -> dict[str, dict[str, Any]]:
    """Compute nearest MMseqs2 sequence identity against `train` clusters (strictly train-only ref)."""
    assert_train_only(train_df, context="compute_nearest_train_seq_identity")
    q_seqs = query_df[["seq_sha256", "wt_sequence"]].drop_duplicates("seq_sha256")
    t_seqs = train_df[["seq_sha256", "wt_sequence"]].drop_duplicates("seq_sha256")
    train_set = set(t_seqs["seq_sha256"])

    def _run_in_dir(base_dir: Path) -> dict[str, dict[str, Any]]:
        q_fa = base_dir / "query.fasta"
        t_fa = base_dir / "train.fasta"
        out_m8 = base_dir / "hits.m8"
        q_fa.write_text(
            "".join(f">{r.seq_sha256}\n{str(r.wt_sequence).strip().upper()}\n" for r in q_seqs.itertuples()),
            encoding="utf-8",
            newline="\n",
        )
        t_fa.write_text(
            "".join(f">{r.seq_sha256}\n{str(r.wt_sequence).strip().upper()}\n" for r in t_seqs.itertuples()),
            encoding="utf-8",
            newline="\n",
        )
        hits = run_wsl_mmseqs_search(q_fa, t_fa, out_m8, min_seq_id=0.10, coverage=0.30, cov_mode=1)
        out: dict[str, dict[str, Any]] = {}
        if len(hits) > 0:
            hits["norm_id"] = hits["pident"].astype(float).apply(lambda v: v / 100.0 if v > 1.0 else v)
            best = hits.sort_values("norm_id", ascending=False).drop_duplicates("query")
            for row in best.itertuples():
                out[str(row.query)] = {
                    "nearest_train_seq_id": round(float(row.norm_id), 4),
                    "nearest_train_seq_sha256": str(row.target),
                }
        for r in q_seqs.itertuples():
            sid = str(r.seq_sha256)
            if sid not in out:
                if sid in train_set:
                    out[sid] = {"nearest_train_seq_id": 1.0, "nearest_train_seq_sha256": sid}
                else:
                    out[sid] = {"nearest_train_seq_id": 0.0, "nearest_train_seq_sha256": None}
        return out

    if work_dir is not None:
        work_dir.mkdir(parents=True, exist_ok=True)
        return _run_in_dir(work_dir)
    with tempfile.TemporaryDirectory() as tmp:
        return _run_in_dir(Path(tmp))


def compute_esm2_embedding_ood(
    query_df: pd.DataFrame,
    train_df: pd.DataFrame,
    embedding_cache_dir: Path,
    spurs_python: Path,
) -> dict[str, dict[str, Any]]:
    """Compute nearest L2-normalized mean-pooled ESM-2 (8M) cosine distance to `train` proteins."""
    assert_train_only(train_df, context="compute_esm2_embedding_ood")
    combined = pd.concat(
        [
            train_df[["seq_sha256", "wt_sequence"]],
            query_df[["seq_sha256", "wt_sequence"]],
        ],
        ignore_index=True,
    ).drop_duplicates("seq_sha256")
    npz_map = ensure_esm2_embeddings(combined, spurs_python=spurs_python, embedding_cache_dir=embedding_cache_dir)

    def _mean_norm_vec(s_hash: str) -> np.ndarray | None:
        if s_hash not in npz_map:
            return None
        arr = np.load(npz_map[s_hash])["embeddings"].astype(np.float32)
        v = arr.mean(axis=0)
        norm = float(np.linalg.norm(v))
        return (v / norm) if norm > 1e-12 else None

    train_vecs = []
    for sid in train_df["seq_sha256"].drop_duplicates():
        vec = _mean_norm_vec(str(sid))
        if vec is not None:
            train_vecs.append(vec)
    train_mat = np.vstack(train_vecs) if train_vecs else np.zeros((0, 320), dtype=np.float32)

    out: dict[str, dict[str, Any]] = {}
    for row in query_df[["seq_sha256", "wt_sequence"]].drop_duplicates("seq_sha256").itertuples():
        sid = str(row.seq_sha256)
        vec = _mean_norm_vec(sid)
        if vec is None or len(train_mat) == 0:
            out[sid] = {
                "nearest_train_esm2_cosine_dist": None,
                "embedding_ood_status": (
                    "unavailable_over_1022aa" if len(str(row.wt_sequence).strip()) > 1022 else "unavailable"
                ),
            }
        else:
            sims = train_mat @ vec
            max_sim = float(np.clip(np.max(sims), -1.0, 1.0))
            out[sid] = {
                "nearest_train_esm2_cosine_dist": round(1.0 - max_sim, 5),
                "embedding_ood_status": "ok",
            }
    return out


def assess_ood_and_abstention(
    *,
    has_coordinates: bool,
    mapping_status: str,
    structure_source: str,
    local_plddt: float | None,
    nearest_train_seq_id: float | None,
    esm2_cosine_dist: float | None,
    abs_disagreement: float | None,
    directional_agreement: str,
    disagreement_threshold: float = DEFAULT_DISAGREEMENT_THRESHOLD,
    seq_id_threshold: float = DEFAULT_SEQ_ID_OOD_THRESHOLD,
    plddt_caution: float = DEFAULT_PLDDT_CAUTION_THRESHOLD,
    plddt_abstain: float = DEFAULT_PLDDT_ABSTAIN_THRESHOLD,
) -> dict[str, Any]:
    """Evaluate FR-10 evidence / OOD status (`sufficient`, `caution`, or `insufficient_evidence`)."""
    hard_reasons: list[str] = []
    caution_reasons: list[str] = []

    if not has_coordinates or structure_source == "none":
        hard_reasons.append("missing_3d_coordinates")
    if mapping_status and mapping_status != "OK":
        hard_reasons.append(f"mapping_issue:{mapping_status}")
    if structure_source == "alphafold_db" and local_plddt is not None and np.isfinite(local_plddt):
        if local_plddt < plddt_abstain:
            hard_reasons.append(f"very_low_alphafold_plddt:{local_plddt:.1f}<{plddt_abstain:.0f}")
        elif local_plddt < plddt_caution:
            caution_reasons.append(f"low_alphafold_plddt:{local_plddt:.1f}<{plddt_caution:.0f}")

    if nearest_train_seq_id is not None and np.isfinite(nearest_train_seq_id):
        if nearest_train_seq_id < seq_id_threshold:
            caution_reasons.append(
                f"novel_sequence_cluster:nearest_train_id={nearest_train_seq_id:.2f}<{seq_id_threshold:.2f}"
            )
    if abs_disagreement is not None and np.isfinite(abs_disagreement):
        if abs_disagreement >= disagreement_threshold:
            caution_reasons.append(
                f"high_model_disagreement:{abs_disagreement:.2f}>={disagreement_threshold:.2f}_kcal_mol"
            )
    if directional_agreement == "mixed_disagreement":
        caution_reasons.append("directional_class_disagreement")

    if hard_reasons:
        status = "insufficient_evidence"
        abstain = True
    elif abs_disagreement is not None and np.isfinite(abs_disagreement) and abs_disagreement >= disagreement_threshold:
        # High disagreement on novel sequence OR standalone high disagreement enters abstention triage
        status = "insufficient_evidence"
        abstain = True
    elif caution_reasons:
        status = "caution"
        abstain = False
    else:
        status = "sufficient"
        abstain = False

    return {
        "evidence_status": status,
        "abstain_insufficient_evidence": abstain,
        "ood_novel_cluster_warning": bool(
            nearest_train_seq_id is not None and np.isfinite(nearest_train_seq_id) and nearest_train_seq_id < seq_id_threshold
        ),
        "low_structure_confidence_warning": bool(
            structure_source == "alphafold_db" and local_plddt is not None and np.isfinite(local_plddt) and local_plddt < plddt_caution
        ),
        "high_disagreement_warning": bool(
            abs_disagreement is not None and np.isfinite(abs_disagreement) and abs_disagreement >= disagreement_threshold
        ),
        "nearest_train_seq_id": nearest_train_seq_id,
        "esm2_cosine_dist": esm2_cosine_dist,
        "reasons": hard_reasons + caution_reasons,
    }
