"""Phase 5 runner for Experiments E4 (Conformal + OOD) and E3 (Catalytic/Interface Audit + Scans).

Strictly follows PRD §5.4–5.5, §7.4–7.5, §8.8, §9, §14.3–14.4:
  - Conformal intervals fitted ONLY on `calibration` (`M=19` common-eligible clusters).
  - OOD references built ONLY from `train` clusters.
  - Evaluates coverage, error correlations, and risk-coverage curves once on untouched `test`.
  - Runs E3 annotation audit on all 97 benchmark proteins + 3 live full-chain saturation scans.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from ml.adapters.spurs_adapter import default_spurs_config, run_spurs_batch
from ml.adapters.thermompnn_adapter import default_thermompnn_config, run_thermompnn_batch
from ml.calibration.uncertainty import (
    DEFAULT_DISAGREEMENT_THRESHOLD,
    assess_ood_and_abstention,
    compute_disagreement_summary,
    compute_esm2_embedding_ood,
    compute_nearest_train_seq_identity,
    fit_cluster_conformal,
)
from ml.evaluation.catalytic_audit import (
    build_cached_resolved_structure,
    enrich_dataframe_with_catalytic_context,
    summarize_e3_audit,
    top_k_risk_audit,
)
from ml.evaluation.metrics import cluster_macro_mae
from ml.evaluation.prioritization import (
    build_triage_tags,
    evidence_first_view,
    pareto_frontier_view,
    stability_first_view,
)
from ml.models.sign_conventions import classify_ddg
from ml.structure.descriptors import compute_descriptors_batch
from ml.structure.mapping import build_sequence_structure_mapping, resolve_mutation
from ml.structure.resolver import InputProtein, ResolvedStructure


STANDARD_AAS = list("ACDEFGHIKLMNPQRSTVWY")


def _eval_conformal_coverage(
    df: pd.DataFrame,
    pred_col: str,
    half_width: float,
    target_col: str = "ddg_enzystab_kcal_mol",
) -> dict[str, Any]:
    sub = df.dropna(subset=[pred_col, target_col]).copy()
    sub["abs_err"] = (sub[pred_col].astype(float) - sub[target_col].astype(float)).abs()
    sub["covered"] = sub["abs_err"] <= half_width
    cl_stats = (
        sub.groupby("cluster_id", sort=True)
        .agg(
            n=("covered", "count"),
            n_covered=("covered", "sum"),
            mut_coverage=("covered", "mean"),
            all_covered=("covered", "all"),
            max_err=("abs_err", "max"),
        )
        .reset_index()
    )
    return {
        "n_clusters": int(len(cl_stats)),
        "n_mutations": int(len(sub)),
        "half_width_kcal_mol": round(float(half_width), 4),
        "full_width_kcal_mol": round(float(2.0 * half_width), 4),
        "empirical_mutation_coverage": round(float(sub["covered"].mean()), 4),
        "cluster_macro_coverage": round(float(cl_stats["mut_coverage"].mean()), 4),
        "simultaneous_cluster_coverage": round(float(cl_stats["all_covered"].mean()), 4),
        "clusters_fully_covered": int(cl_stats["all_covered"].sum()),
        "per_cluster": cl_stats.round(4).to_dict(orient="records"),
    }


def _subgroup_conformal_coverage(
    df: pd.DataFrame,
    pred_col: str,
    half_width: float,
    group_col: str,
) -> list[dict[str, Any]]:
    rows = []
    for val, grp in df.groupby(group_col, dropna=False, sort=True):
        res = _eval_conformal_coverage(grp, pred_col, half_width)
        res.pop("per_cluster", None)
        res["subgroup"] = str(val)
        rows.append(res)
    return rows


def _uncertainty_correlations(df: pd.DataFrame) -> dict[str, Any]:
    sub = df.dropna(subset=["pred_spurs", "pred_thermompnn", "ddg_enzystab_kcal_mol"]).copy()
    sub["err_spurs"] = (sub["pred_spurs"] - sub["ddg_enzystab_kcal_mol"]).abs()
    sub["err_th"] = (sub["pred_thermompnn"] - sub["ddg_enzystab_kcal_mol"]).abs()
    sub["err_mean"] = 0.5 * (sub["err_spurs"] + sub["err_th"])

    out: dict[str, Any] = {"n_mutations": int(len(sub)), "n_clusters": int(sub["cluster_id"].nunique())}
    for feat in ("abs_disagreement_kcal_mol", "nearest_train_seq_id", "esm2_cosine_dist"):
        valid = sub.dropna(subset=[feat])
        if len(valid) >= 5 and valid[feat].std() > 1e-12:
            for err_col in ("err_spurs", "err_th", "err_mean"):
                sr = spearmanr(valid[feat], valid[err_col]).statistic
                pr = pearsonr(valid[feat], valid[err_col]).statistic
                out[f"{feat}__vs__{err_col}"] = {
                    "n": int(len(valid)),
                    "spearman_rho": round(float(sr), 4),
                    "pearson_r": round(float(pr), 4),
                }
    return out


def _risk_coverage_curve(df: pd.DataFrame) -> list[dict[str, Any]]:
    sub = df.dropna(subset=["pred_spurs", "pred_thermompnn", "ddg_enzystab_kcal_mol"]).copy()
    # Evaluate uncertainty score = abs_disagreement thresholds & quantile acceptances
    curve = []
    for thr in (0.25, 0.40, 0.60, 0.80, 1.00, 999.0):
        acc = sub[sub["abs_disagreement_kcal_mol"] < thr].copy()
        if len(acc) == 0:
            continue
        sp_mae, _ = cluster_macro_mae(acc, "pred_spurs")
        th_mae, _ = cluster_macro_mae(acc, "pred_thermompnn")
        sp_row = float((acc["pred_spurs"] - acc["ddg_enzystab_kcal_mol"]).abs().mean())
        th_row = float((acc["pred_thermompnn"] - acc["ddg_enzystab_kcal_mol"]).abs().mean())
        curve.append(
            {
                "disagreement_cutoff_kcal_mol": thr if thr < 900 else "none (100%)",
                "accepted_mutations": int(len(acc)),
                "abstained_mutations": int(len(sub) - len(acc)),
                "coverage_fraction": round(len(acc) / len(sub), 4),
                "accepted_clusters": int(acc["cluster_id"].nunique()),
                "spurs_cluster_macro_mae": round(sp_mae, 4),
                "thermompnn_cluster_macro_mae": round(th_mae, 4),
                "spurs_row_mae": round(sp_row, 4),
                "thermompnn_row_mae": round(th_row, 4),
            }
        )
    return curve


def _prepare_case_study_inputs(
    acc: str,
    bench_df: pd.DataFrame,
    cache_dir: Path,
) -> dict[str, Any]:
    sub = bench_df[bench_df["uniprot_kb"] == acc]
    ref = sub.iloc[0]
    seq = str(ref["wt_sequence"]).strip().upper()
    seq_hash = str(ref["seq_sha256"])
    src = str(ref["structure_source"])
    sid = str(ref["structure_id"])
    chain = str(ref["selected_chain"])
    chain_pdb = str(ref["chain_pdb_path"])
    asm_type = str(ref["assembly_type"])
    unp_json = json.loads((cache_dir / "uniprot_entries" / f"{acc}.json").read_text(encoding="utf-8"))
    can_seq = ((unp_json.get("sequence") or {}).get("value")) or seq

    prot = InputProtein(
        input_type="uniprot",
        raw_input=acc,
        normalized_sequence=seq,
        sequence_hash=seq_hash,
        uniprot_accession=acc,
        canonical_sequence=can_seq,
    )
    r_struct = build_cached_resolved_structure(
        structure_source=src,
        structure_id=sid,
        selected_chain=chain,
        assembly_type=asm_type,
        chain_pdb_path=chain_pdb,
        cache_dir=cache_dir,
        resolution_angstrom=float(ref["resolution_angstrom"]) if pd.notna(ref["resolution_angstrom"]) else None,
        plddt_mean=float(ref["plddt_mean"]) if pd.notna(ref["plddt_mean"]) else None,
    )
    mapping = build_sequence_structure_mapping(prot, r_struct, cache_dir, min_identity=0.5, min_coverage=0.5)

    mut_objs = []
    mut_reqs = []
    skipped_mismatches = 0
    for mrow in mapping.residues:
        if mrow.input_pos is None or not mrow.has_coordinates or mrow.auth_seq_id is None:
            continue
        wt = mrow.input_aa
        if wt not in STANDARD_AAS:
            continue
        if mrow.struct_aa and mrow.struct_aa != wt:
            skipped_mismatches += 1
            continue
        for mt in STANDARD_AAS:
            if mt == wt:
                continue
            mut_code = f"{wt}{mrow.input_pos}{mt}"
            rmut = resolve_mutation(mapping, mut_code, numbering_reference="input_sequence")
            mut_objs.append(rmut)
            mut_reqs.append(
                {
                    "auth_seq_id": int(rmut.auth_seq_id),
                    "ins_code": rmut.ins_code.strip(),
                    "wildtype": wt,
                    "mutation": mt,
                    "record_id": mut_code,
                }
            )
    if skipped_mismatches:
        print(f"[{acc}] Skipped {skipped_mismatches} structure-vs-sequence residue mismatch position(s) (strict mapping guard).", flush=True)
    return {
        "acc": acc,
        "ref": ref,
        "seq": seq,
        "seq_hash": seq_hash,
        "src": src,
        "sid": sid,
        "chain": chain,
        "chain_pdb": chain_pdb,
        "asm_type": asm_type,
        "r_struct": r_struct,
        "mapping": mapping,
        "mut_objs": mut_objs,
        "mut_reqs": mut_reqs,
    }


def _finalize_case_study_scan(
    prep: dict[str, Any],
    sp_job: dict[str, Any],
    th_job: dict[str, Any],
    cache_dir: Path,
    train_seq_id_map: dict[str, dict[str, Any]],
    train_esm2_ood_map: dict[str, dict[str, Any]],
    cal_spurs: Any,
    cal_th: Any,
) -> dict[str, Any]:
    acc = prep["acc"]
    ref = prep["ref"]
    seq = prep["seq"]
    seq_hash = prep["seq_hash"]
    src = prep["src"]
    sid = prep["sid"]
    chain = prep["chain"]
    chain_pdb = prep["chain_pdb"]
    asm_type = prep["asm_type"]
    r_struct = prep["r_struct"]
    mapping = prep["mapping"]
    mut_objs = prep["mut_objs"]

    sp_lookup = {
        (int(p["auth_seq_id"]), str(p.get("ins_code") or "").strip(), str(p["mutation"])): float(p["ddg_enzystab_kcal_mol"])
        for p in sp_job["predictions"]
    }
    th_lookup = {
        (int(p["auth_seq_id"]), str(p.get("ins_code") or "").strip(), str(p["mutation"])): float(p["ddg_enzystab_kcal_mol"])
        for p in th_job["predictions"]
    }

    descs = compute_descriptors_batch(r_struct, mut_objs)
    scan_rows = []
    for rmut, d in zip(mut_objs, descs):
        key = (int(rmut.auth_seq_id), rmut.ins_code.strip(), rmut.mut_aa)
        sp_val = sp_lookup.get(key, np.nan)
        th_val = th_lookup.get(key, np.nan)
        if not (np.isfinite(sp_val) and np.isfinite(th_val)):
            continue
        scan_rows.append(
            {
                "uniprot_kb": acc,
                "seq_sha256": seq_hash,
                "wt_sequence": seq,
                "mutation": f"{rmut.wt_aa}{rmut.input_pos}{rmut.mut_aa}",
                "position_1idx": int(rmut.input_pos),
                "canonical_pos": rmut.canonical_pos,
                "wt_aa": rmut.wt_aa,
                "mut_aa": rmut.mut_aa,
                "structure_source": src,
                "structure_id": sid,
                "selected_chain": chain,
                "assembly_type": asm_type,
                "chain_pdb_path": chain_pdb,
                "auth_seq_id": int(rmut.auth_seq_id),
                "ins_code": rmut.ins_code,
                "has_coordinates": True,
                "mapping_status": mapping.mapping_status,
                "resolution_angstrom": r_struct.resolution_angstrom,
                "plddt_mean": r_struct.plddt_mean,
                "pred_spurs": sp_val,
                "pred_thermompnn": th_val,
                "spurs_class": classify_ddg(sp_val).value,
                "thermompnn_class": classify_ddg(th_val).value,
                "rsasa_chain": d.rsasa_chain,
                "rsasa_assembly": d.rsasa_assembly,
                "delta_rsasa_interface": d.delta_rsasa_interface,
                "possible_oligomer_interface_flag": d.possible_oligomer_interface_flag,
                "local_contacts_8a_intra": d.local_contacts_8a_intra,
                "local_contacts_8a_inter": d.local_contacts_8a_inter,
                "secondary_structure": d.secondary_structure,
                "local_plddt": d.local_plddt,
            }
        )

    scan_df = pd.DataFrame(scan_rows)
    scan_df = enrich_dataframe_with_catalytic_context(scan_df, cache_dir)

    # Attach Conformal intervals + OOD + Disagreement + Triage tags
    nearest_id = train_seq_id_map.get(seq_hash, {}).get("nearest_train_seq_id")
    esm_dist = train_esm2_ood_map.get(seq_hash, {}).get("nearest_train_esm2_cosine_dist")

    extra_cols: list[dict[str, Any]] = []
    for row in scan_df.to_dict(orient="records"):
        sp = row["pred_spurs"]
        th = row["pred_thermompnn"]
        dis = compute_disagreement_summary(sp, th)
        ood = assess_ood_and_abstention(
            has_coordinates=True,
            mapping_status="OK",
            structure_source=src,
            local_plddt=row.get("local_plddt"),
            nearest_train_seq_id=nearest_id,
            esm2_cosine_dist=esm_dist,
            abs_disagreement=dis["abs_disagreement_kcal_mol"],
            directional_agreement=dis["directional_agreement"],
        )
        sp_lo, sp_hi, sp_hw = cal_spurs.predict_interval(sp, "cluster_single_rep_90")
        th_lo, th_hi, th_hw = cal_th.predict_interval(th, "cluster_single_rep_90")
        merged = {
            **row,
            **dis,
            **ood,
            "spurs_ci90_lower": sp_lo,
            "spurs_ci90_upper": sp_hi,
            "spurs_half_width": sp_hw,
            "thermompnn_ci90_lower": th_lo,
            "thermompnn_ci90_upper": th_hi,
            "thermompnn_half_width": th_hw,
        }
        merged["triage_tags"] = "; ".join(build_triage_tags(merged))
        extra_cols.append(merged)

    full_scan = pd.DataFrame(extra_cols)
    out_pq = PROJECT_ROOT / "artifacts" / "processed" / f"case_study_{acc}_scan.parquet"
    full_scan.to_parquet(out_pq, index=False)

    # Build top-K risk audits & 3 prioritization views
    stab_view = stability_first_view(full_scan)
    ev_view = evidence_first_view(full_scan)
    par_view = pareto_frontier_view(full_scan)

    # For E3 audit: compare naive top-K by pred_spurs (unfiltered) vs evidence-first top-K
    keep_cols = [
        "mutation", "pred_spurs", "pred_thermompnn", "abs_disagreement_kcal_mol",
        "directional_agreement", "evidence_status", "heuristic_distance_band",
        "min_dist_curated_mcsa_angstrom", "min_dist_uniprot_curated_angstrom",
        "min_dist_metal_or_cofactor_angstrom", "possible_oligomer_interface_flag",
        "delta_rsasa_interface", "local_plddt", "triage_tags",
    ]
    return {
        "uniprot_kb": acc,
        "ec_top_classes": list(ref["ec_top_classes"]) if hasattr(ref["ec_top_classes"], "__iter__") else [str(ref["ec_top_classes"])],
        "split": str(ref["proposed_split"]),
        "structure_source": src,
        "structure_id": sid,
        "assembly_type": asm_type,
        "total_scanned_mutations": int(len(full_scan)),
        "both_stabilizing_count": int((full_scan["directional_agreement"] == "both_stabilizing").sum()),
        "abstained_insufficient_evidence_count": int(full_scan["abstain_insufficient_evidence"].sum()),
        "nearest_train_seq_id": nearest_id,
        "esm2_cosine_dist": esm_dist,
        "scan_catalytic_summary": summarize_e3_audit(full_scan),
        "top_k_risk_by_spurs": top_k_risk_audit(full_scan, sort_col="pred_spurs", ks=(5, 10, 20)),
        "top_k_risk_by_thermompnn": top_k_risk_audit(full_scan, sort_col="pred_thermompnn", ks=(5, 10, 20)),
        "stability_first_top10": stab_view[keep_cols].head(10).to_dict(orient="records"),
        "evidence_first_top10": ev_view[keep_cols].head(10).to_dict(orient="records"),
        "pareto_frontier_top10": par_view[par_view["pareto_optimal"]][keep_cols + ["pareto_rank", "functional_clearance_angstrom"]].head(10).to_dict(orient="records"),
        "pareto_optimal_count": int(par_view["pareto_optimal"].sum()),
    }


def main() -> None:
    t0 = time.perf_counter()
    cache_dir = PROJECT_ROOT / "artifacts" / "cache"
    df = pd.read_parquet(PROJECT_ROOT / "artifacts" / "processed" / "e1_predictions.parquet")

    train_df = df[df["proposed_split"] == "train"].copy()
    cal_df = df[df["proposed_split"] == "calibration"].copy()
    test_df = df[df["proposed_split"] == "test"].copy()

    # 1. Fit cluster-aware split conformal calibrators strictly on `calibration`
    cal_spurs = fit_cluster_conformal(cal_df, "pred_spurs", model_name="SPURS")
    cal_th = fit_cluster_conformal(cal_df, "pred_thermompnn", model_name="ThermoMPNN")

    # 2. Compute OOD references strictly from `train`
    seq_id_map = compute_nearest_train_seq_identity(
        df, train_df, work_dir=PROJECT_ROOT / "artifacts" / "reports" / "phase5_mmseqs_ood"
    )
    esm_ood_map = compute_esm2_embedding_ood(
        df,
        train_df,
        embedding_cache_dir=cache_dir / "esm2_8m",
        spurs_python=PROJECT_ROOT / "artifacts" / "envs" / "spurs" / "Scripts" / "python.exe",
    )

    # 3. Enrich full benchmark with E3 catalytic/ligand/oligomer context + disagreement + OOD + conformal
    enriched = enrich_dataframe_with_catalytic_context(df, cache_dir)
    enriched["nearest_train_seq_id"] = enriched["seq_sha256"].map(
        lambda s: seq_id_map.get(str(s), {}).get("nearest_train_seq_id")
    )
    enriched["esm2_cosine_dist"] = enriched["seq_sha256"].map(
        lambda s: esm_ood_map.get(str(s), {}).get("nearest_train_esm2_cosine_dist")
    )

    dis_rows = []
    ood_rows = []
    for r in enriched.to_dict(orient="records"):
        dis = compute_disagreement_summary(r.get("pred_spurs"), r.get("pred_thermompnn"))
        dis_rows.append(dis)
        ood = assess_ood_and_abstention(
            has_coordinates=bool(r.get("has_coordinates")),
            mapping_status=str(r.get("mapping_status") or ""),
            structure_source=str(r.get("structure_source") or "none"),
            local_plddt=float(r["local_plddt"]) if pd.notna(r.get("local_plddt")) else None,
            nearest_train_seq_id=float(r["nearest_train_seq_id"]) if pd.notna(r.get("nearest_train_seq_id")) else None,
            esm2_cosine_dist=float(r["esm2_cosine_dist"]) if pd.notna(r.get("esm2_cosine_dist")) else None,
            abs_disagreement=dis["abs_disagreement_kcal_mol"],
            directional_agreement=dis["directional_agreement"],
        )
        ood_rows.append(ood)

    dis_df = pd.DataFrame(dis_rows)
    ood_df = pd.DataFrame(ood_rows)
    for col in ("abs_disagreement_kcal_mol", "signed_diff_spurs_minus_thermompnn", "directional_agreement", "high_disagreement_flag"):
        enriched[col] = dis_df[col].values
    for col in ("evidence_status", "abstain_insufficient_evidence", "ood_novel_cluster_warning", "low_structure_confidence_warning"):
        enriched[col] = ood_df[col].values
    enriched["ood_reasons"] = ood_df["reasons"].apply(lambda x: "; ".join(x)).values

    enriched.to_parquet(PROJECT_ROOT / "artifacts" / "processed" / "phase5_benchmark_enriched.parquet", index=False)

    # 4. Experiment E4 evaluations on untouched `test`
    test_enr = enriched[enriched["proposed_split"] == "test"].copy()
    cal_enr = enriched[enriched["proposed_split"] == "calibration"].copy()
    common_test = test_enr[test_enr["pred_spurs"].notna() & test_enr["pred_thermompnn"].notna()].copy()
    common_test["ec_group"] = common_test["ec_top_classes"].apply(
        lambda x: ", ".join(list(x)) if hasattr(x, "__iter__") and not isinstance(x, str) else str(x)
    )

    e4_results = {
        "calibrators": {
            "spurs": cal_spurs.to_dict(),
            "thermompnn": cal_th.to_dict(),
        },
        "test_conformal_coverage": {
            "spurs_cluster_max_90": _eval_conformal_coverage(common_test, "pred_spurs", cal_spurs.q_cluster_max_90),
            "spurs_cluster_single_rep_90": _eval_conformal_coverage(common_test, "pred_spurs", cal_spurs.q_cluster_single_rep_90),
            "spurs_cluster_max_80": _eval_conformal_coverage(common_test, "pred_spurs", cal_spurs.q_cluster_max_80),
            "thermompnn_cluster_max_90": _eval_conformal_coverage(common_test, "pred_thermompnn", cal_th.q_cluster_max_90),
            "thermompnn_cluster_single_rep_90": _eval_conformal_coverage(common_test, "pred_thermompnn", cal_th.q_cluster_single_rep_90),
            "thermompnn_cluster_max_80": _eval_conformal_coverage(common_test, "pred_thermompnn", cal_th.q_cluster_max_80),
        },
        "subgroup_coverage_single_rep_90": {
            "spurs_by_structure_source": _subgroup_conformal_coverage(common_test, "pred_spurs", cal_spurs.q_cluster_single_rep_90, "structure_source"),
            "thermompnn_by_structure_source": _subgroup_conformal_coverage(common_test, "pred_thermompnn", cal_th.q_cluster_single_rep_90, "structure_source"),
            "spurs_by_ec": _subgroup_conformal_coverage(common_test, "pred_spurs", cal_spurs.q_cluster_single_rep_90, "ec_group"),
        },
        "error_correlations_common_test": _uncertainty_correlations(common_test),
        "error_correlations_calibration_ref": _uncertainty_correlations(cal_enr),
        "risk_coverage_curve_common_test": _risk_coverage_curve(common_test),
        "full_test_evidence_status_counts": {
            str(k): int(v) for k, v in test_enr["evidence_status"].value_counts().items()
        },
        "common_test_evidence_status_counts": {
            str(k): int(v) for k, v in common_test["evidence_status"].value_counts().items()
        },
        "full_test_abstain_breakdown": {
            "total_test": int(len(test_enr)),
            "abstained_insufficient_evidence": int(test_enr["abstain_insufficient_evidence"].sum()),
            "caution": int((test_enr["evidence_status"] == "caution").sum()),
            "sufficient": int((test_enr["evidence_status"] == "sufficient").sum()),
        },
    }

    # 5. Experiment E3 benchmark audit + 3 live batched enzyme saturation case studies
    e3_benchmark_summary = summarize_e3_audit(enriched)
    target_accs = ("P00720", "P9WGE7", "P00918")
    preps = {acc: _prepare_case_study_inputs(acc, enriched, cache_dir) for acc in target_accs}
    jobs = [
        {
            "job_id": acc,
            "pdb_path": preps[acc]["chain_pdb"],
            "chain_id": preps[acc]["chain"],
            "mode": "list",
            "mutations": preps[acc]["mut_reqs"],
        }
        for acc in target_accs
    ]
    print("Running batched SPURS saturation scans for 3 case studies...", flush=True)
    sp_batch = {j["job_id"]: j for j in run_spurs_batch(default_spurs_config(PROJECT_ROOT), jobs)["jobs"]}
    print("Running batched ThermoMPNN saturation scans for 3 case studies...", flush=True)
    th_batch = {j["job_id"]: j for j in run_thermompnn_batch(default_thermompnn_config(PROJECT_ROOT), jobs)["jobs"]}

    case_studies = {}
    for acc in target_accs:
        print(f"Finalizing E3 & prioritization audit for {acc}...", flush=True)
        case_studies[acc] = _finalize_case_study_scan(
            preps[acc],
            sp_batch[acc],
            th_batch[acc],
            cache_dir,
            seq_id_map,
            esm_ood_map,
            cal_spurs,
            cal_th,
        )

    final = {
        "experiment_id": "E3_E4",
        "elapsed_seconds": round(time.perf_counter() - t0, 3),
        "e4_uncertainty_and_ood": e4_results,
        "e3_benchmark_catalytic_audit": e3_benchmark_summary,
        "case_studies": case_studies,
    }
    out_json = PROJECT_ROOT / "docs" / "experiments" / "E3_E4_results.json"
    out_json.write_text(json.dumps(final, indent=2), encoding="utf-8")
    print(f"Saved {out_json} in {final['elapsed_seconds']}s", flush=True)


if __name__ == "__main__":
    main()
