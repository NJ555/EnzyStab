"""Phase 1 cross-source harmonization, EC filtering, deduplication,
MMseqs2 30%-identity clustering, baseline exposure audit, and Gate B evaluation.
"""

from __future__ import annotations

import hashlib
import json
import re
import subprocess
import sys
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from ml.data_pipeline.uniprot_ec_resolver import resolve_uniprot_accessions
from ml.models.sign_conventions import classify_ddg


EC_RE = re.compile(r"^([1-7])\.(?:\d+|-)\.(?:\d+|-)\.(?:[\dnB-]+)$")


def extract_top_ec_classes(ec_list: list[str]) -> list[str]:
    classes = set()
    for ec in ec_list:
        s = ec.strip()
        m = EC_RE.match(s)
        if m:
            classes.add(f"EC {m.group(1)}")
        elif len(s) >= 2 and s[0] in "1234567" and s[1] == ".":
            classes.add(f"EC {s[0]}")
    return sorted(classes)


def seq_sha256(seq: str) -> str:
    return hashlib.sha256(seq.strip().upper().encode("utf-8")).hexdigest()


def _to_wsl_path(win_path: Path) -> str:
    p = win_path.resolve()
    drive = p.drive[0].lower()
    rel = p.as_posix().split(":", 1)[1]
    return f"/mnt/{drive}{rel}"


def run_wsl_mmseqs_cluster(
    fasta_path: Path,
    out_prefix: Path,
    min_seq_id: float = 0.3,
    coverage: float = 0.8,
    cov_mode: int = 0,
) -> dict[str, str]:
    """Run mmseqs easy-cluster inside WSL2 Ubuntu and return seq_id -> cluster_rep_id."""
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    tmp_dir = out_prefix.parent / f"tmp_{out_prefix.name}"
    tmp_dir.mkdir(parents=True, exist_ok=True)

    wsl_fa = _to_wsl_path(fasta_path)
    wsl_out = _to_wsl_path(out_prefix)
    wsl_tmp = _to_wsl_path(tmp_dir)

    cmd = (
        f"rm -rf '{wsl_tmp}'/* && "
        f"mmseqs easy-cluster '{wsl_fa}' '{wsl_out}' '{wsl_tmp}' "
        f"--min-seq-id {min_seq_id} -c {coverage} --cov-mode {cov_mode} -v 1"
    )
    proc = subprocess.run(
        ["wsl", "-d", "Ubuntu", "-u", "root", "--", "bash", "-c", cmd],
        capture_output=True,
        text=True,
        check=False,
    )
    cluster_tsv = Path(f"{out_prefix}_cluster.tsv")
    if not cluster_tsv.exists():
        raise RuntimeError(
            f"MMseqs2 clustering failed: {cluster_tsv} missing.\nSTDOUT:{proc.stdout}\nSTDERR:{proc.stderr}"
        )

    mapping: dict[str, str] = {}
    for line in cluster_tsv.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        rep, member = line.split("\t")[:2]
        mapping[member.strip()] = rep.strip()
    return mapping


def run_wsl_mmseqs_search(
    query_fasta: Path,
    target_fasta: Path,
    out_m8: Path,
    min_seq_id: float = 0.3,
    coverage: float = 0.5,
    cov_mode: int = 1,
) -> pd.DataFrame:
    """Run mmseqs easy-search inside WSL2 Ubuntu and return hits DataFrame."""
    out_m8.parent.mkdir(parents=True, exist_ok=True)
    tmp_dir = out_m8.parent / f"tmp_{out_m8.stem}"
    tmp_dir.mkdir(parents=True, exist_ok=True)

    cmd = (
        f"rm -rf '{_to_wsl_path(tmp_dir)}'/* && "
        f"mmseqs easy-search '{_to_wsl_path(query_fasta)}' '{_to_wsl_path(target_fasta)}' "
        f"'{_to_wsl_path(out_m8)}' '{_to_wsl_path(tmp_dir)}' "
        f"--min-seq-id {min_seq_id} -c {coverage} --cov-mode {cov_mode} -v 1"
    )
    proc = subprocess.run(
        ["wsl", "-d", "Ubuntu", "-u", "root", "--", "bash", "-c", cmd],
        capture_output=True,
        text=True,
        check=False,
    )
    if not out_m8.exists():
        raise RuntimeError(f"MMseqs2 search failed.\nSTDOUT:{proc.stdout}\nSTDERR:{proc.stderr}")

    cols = ["query", "target", "pident", "alnlen", "mismatch", "gapopen", "qstart", "qend", "tstart", "tend", "evalue", "bits"]
    if out_m8.stat().st_size == 0:
        return pd.DataFrame(columns=cols)
    return pd.read_csv(out_m8, sep="\t", names=cols)


def fetch_rcsb_fasta_for_pdbs(pdb_ids: list[str], cache_fasta: Path) -> Path:
    """Fetch FASTA sequences for a list of PDB IDs (cached) for baseline exposure checks."""
    if cache_fasta.exists() and cache_fasta.stat().st_size > 0:
        return cache_fasta
    import httpx

    cache_fasta.parent.mkdir(parents=True, exist_ok=True)
    chunks: list[str] = []
    with httpx.Client(timeout=15.0, headers={"User-Agent": "EnzyStab-Phase1-Audit"}) as client:
        for pdb in sorted({p.strip().upper()[:4] for p in pdb_ids if p and len(p.strip()) >= 4}):
            url = f"https://www.rcsb.org/fasta/entry/{pdb}"
            try:
                resp = client.get(url)
                if resp.status_code == 200 and resp.text.startswith(">"):
                    chunks.append(resp.text.strip() + "\n")
            except Exception:
                continue
    if not chunks:
        raise RuntimeError("Failed to fetch any FASTA sequences from RCSB PDB for exposure audit.")
    cache_fasta.write_text("".join(chunks).replace("\r\n", "\n"), encoding="utf-8", newline="\n")
    return cache_fasta


def _ec_distribution(df: pd.DataFrame) -> dict[str, dict[str, int]]:
    """Compute record and unique-protein counts per top-level EC class (EC 1..7)."""
    out: dict[str, dict[str, int]] = {}
    for ec_num in range(1, 8):
        label = f"EC {ec_num}"
        mask = df["ec_top_classes"].apply(lambda xs: label in xs)
        sub = df.loc[mask]
        out[label] = {
            "records": int(len(sub)),
            "unique_sequences": int(sub["seq_sha256"].nunique()) if "seq_sha256" in sub else 0,
            "clusters": int(sub["cluster_id"].nunique()) if "cluster_id" in sub else 0,
        }
    return out


def run_harmonization_and_audit(processed_dir: Path, cache_dir: Path, baseline_dir: Path) -> dict[str, Any]:
    fp_df = pd.read_parquet(processed_dir / "fireprot_direct_ddg_single.parquet")
    tm_df = pd.read_parquet(processed_dir / "thermomutdb_single_ddg.parquet")
    fp_audit = json.loads((processed_dir / "fireprot_audit_counts.json").read_text(encoding="utf-8"))
    tm_audit = json.loads((processed_dir / "thermomutdb_audit_counts.json").read_text(encoding="utf-8"))

    # 1. Resolve all UniProt accessions
    all_accs: set[str] = set()
    for val in fp_df["uniprot_kb"].dropna():
        for a in str(val).split(";"):
            if a.strip():
                all_accs.add(a.strip().upper())
    for val in tm_df["uniprot_kb"].dropna():
        if str(val).strip():
            all_accs.add(str(val).strip().upper())

    uniprot_cache = resolve_uniprot_accessions(sorted(all_accs), cache_dir / "uniprot_ec_cache.json")

    # 2. Harmonize FireProtDB records + check EC
    harmonized_rows: list[dict[str, Any]] = []
    drop_reasons = Counter()

    for r in fp_df.to_dict(orient="records"):
        accs = [a.strip().upper() for a in str(r.get("uniprot_kb") or "").split(";") if a.strip()]
        ecs: list[str] = []
        if r.get("fireprot_ec_numbers"):
            ecs.extend([e.strip() for e in str(r["fireprot_ec_numbers"]).split(";") if e.strip()])
        for a in accs:
            ecs.extend(uniprot_cache.get(a, {}).get("ec_numbers") or [])
        ecs = sorted(set(ecs))
        top_ecs = extract_top_ec_classes(ecs)

        if not top_ecs:
            drop_reasons["fireprot_non_enzyme_no_ec"] += 1
            continue
        if not r.get("wt_matches_source_seq") or not r.get("wt_sequence"):
            drop_reasons["fireprot_wt_seq_mismatch"] += 1
            continue

        seq = str(r["wt_sequence"]).strip().upper()
        harmonized_rows.append(
            {
                "source_db": "FireProtDB_2.0",
                "source_record_id": r["source_record_id"],
                "source_dataset": r["source_dataset"],
                "uniprot_kb": accs[0] if accs else None,
                "ec_numbers": ";".join(ecs),
                "ec_top_classes": top_ecs,
                "protein_name": r.get("protein_name"),
                "organism": r.get("organism"),
                "wt_sequence": seq,
                "seq_sha256": seq_sha256(seq),
                "sequence_length": len(seq),
                "position_1idx": int(r["position_1idx"]),
                "wt_aa": r["wt_aa"],
                "mut_aa": r["mut_aa"],
                "mutation": r["mutation"],
                "ddg_raw": float(r["ddg_raw"]),
                "source_sign_multiplier": float(r["source_sign_multiplier"]),
                "ddg_enzystab_kcal_mol": float(r["ddg_enzystab_kcal_mol"]),
                "stability_class": r["stability_class"],
                "publication_pmid": str(r["publication_pmid"]) if r.get("publication_pmid") else None,
                "publication_doi": r.get("publication_doi"),
                "method": r.get("method"),
                "measure": r.get("measure"),
                "ph": str(r["ph"]) if r.get("ph") is not None else None,
                "exp_temperature": str(r["exp_temperature"]) if r.get("exp_temperature") is not None else None,
                "pdb_id": None,
            }
        )

    # 3. Harmonize ThermoMutDB records + check EC + check canonical WT match
    for r in tm_df.to_dict(orient="records"):
        if r["sign_status"] == "EFFECT_SIGN_CONFLICT":
            drop_reasons["thermomut_effect_sign_conflict"] += 1
            continue
        if r["sign_status"] == "UNVERIFIED_2026":
            drop_reasons["thermomut_unverified_2026_sign"] += 1
            continue

        acc = str(r.get("uniprot_kb") or "").strip().upper()
        if not acc or acc not in uniprot_cache or not uniprot_cache[acc].get("sequence"):
            drop_reasons["thermomut_missing_uniprot_sequence"] += 1
            continue

        uinfo = uniprot_cache[acc]
        ecs = sorted(set(uinfo.get("ec_numbers") or []))
        top_ecs = extract_top_ec_classes(ecs)
        if not top_ecs:
            drop_reasons["thermomut_non_enzyme_no_ec"] += 1
            continue

        seq = str(uinfo["sequence"]).strip().upper()
        pos = int(r["position_1idx"])
        wt_aa = r["wt_aa"]
        if not (1 <= pos <= len(seq) and seq[pos - 1] == wt_aa):
            drop_reasons["thermomut_pdb_offset_or_wt_mismatch"] += 1
            continue

        harmonized_rows.append(
            {
                "source_db": "ThermoMutDB_2.0",
                "source_record_id": r["source_record_id"],
                "source_dataset": "ThermoMutDB_legacy_verified",
                "uniprot_kb": uinfo.get("primary_accession") or acc,
                "ec_numbers": ";".join(ecs),
                "ec_top_classes": top_ecs,
                "protein_name": uinfo.get("protein_name") or r.get("protein_name"),
                "organism": uinfo.get("organism") or r.get("organism"),
                "wt_sequence": seq,
                "seq_sha256": seq_sha256(seq),
                "sequence_length": len(seq),
                "position_1idx": pos,
                "wt_aa": wt_aa,
                "mut_aa": r["mut_aa"],
                "mutation": r["mutation"],
                "ddg_raw": float(r["ddg_raw"]),
                "source_sign_multiplier": float(r["source_sign_multiplier"]),
                "ddg_enzystab_kcal_mol": float(r["ddg_enzystab_kcal_mol"]),
                "stability_class": r["stability_class"],
                "publication_pmid": str(r["publication_pmid"]) if r.get("publication_pmid") else None,
                "publication_doi": None,
                "method": r.get("method"),
                "measure": r.get("measure"),
                "ph": str(r["ph"]) if r.get("ph") is not None else None,
                "exp_temperature": str(r["exp_temperature"]) if r.get("exp_temperature") is not None else None,
                "pdb_id": r.get("pdb_wild"),
            }
        )

    pre_dedup_df = pd.DataFrame(harmonized_rows)
    ec_stage2_enzyme_validated = _ec_distribution(pre_dedup_df)

    # 4. Deduplicate exact replicates & flag conflicts
    # Step 4a: exact/cross-DB replicate collapse on (seq_sha256, mutation, ddg_round2, pmid_or_cond)
    pre_dedup_df["ddg_r2"] = pre_dedup_df["ddg_enzystab_kcal_mol"].round(2)
    pre_dedup_df["pmid_norm"] = pre_dedup_df["publication_pmid"].fillna("NO_PMID")

    # Collapse exact same observation reported across FireProtDB/ThermoMutDB or duplicate sub-datasets
    exact_groups = pre_dedup_df.groupby(["seq_sha256", "mutation", "ddg_r2", "pmid_norm"], sort=False)
    collapsed_rows = []
    exact_duplicates_removed = 0
    for _, grp in exact_groups:
        exact_duplicates_removed += len(grp) - 1
        first = grp.iloc[0].to_dict()
        first["merged_source_ids"] = sorted(set(grp["source_record_id"].tolist()))
        first["merged_source_dbs"] = sorted(set(grp["source_db"].tolist()))
        collapsed_rows.append(first)
    collapsed_df = pd.DataFrame(collapsed_rows)

    # Step 4b: group all observations of same (seq_sha256, mutation) to check conflicts vs consistent replicates
    clean_records: list[dict[str, Any]] = []
    conflicted_records: list[dict[str, Any]] = []
    replicate_groups_summarized = 0

    for (s_hash, mut), grp in collapsed_df.groupby(["seq_sha256", "mutation"], sort=False):
        vals = grp["ddg_enzystab_kcal_mol"].to_numpy(dtype=float)
        spread = float(vals.max() - vals.min())
        has_stab = bool((vals < -0.5).any())
        has_destab = bool((vals > 0.5).any())

        if len(grp) > 1 and (spread > 1.0 or (has_stab and has_destab)):
            conflicted_records.append(
                {
                    "seq_sha256": s_hash,
                    "mutation": mut,
                    "uniprot_kb": grp.iloc[0]["uniprot_kb"],
                    "n_observations": int(len(grp)),
                    "ddg_min": float(vals.min()),
                    "ddg_max": float(vals.max()),
                    "spread": spread,
                    "source_record_ids": [sid for sub in grp["merged_source_ids"] for sid in sub],
                }
            )
            continue

        if len(grp) > 1:
            replicate_groups_summarized += 1

        median_ddg = float(np.median(vals))
        rep = grp.iloc[0].to_dict()
        rep["ddg_enzystab_kcal_mol"] = median_ddg
        rep["stability_class"] = classify_ddg(median_ddg).value
        rep["n_observations_collapsed"] = int(len(grp))
        rep["ddg_spread_kcal_mol"] = spread
        rep["merged_source_ids"] = sorted({sid for sub in grp["merged_source_ids"] for sid in sub})
        rep["merged_source_dbs"] = sorted({db for sub in grp["merged_source_dbs"] for db in sub})
        rep["ec_top_classes"] = sorted({ec for sub in grp["ec_top_classes"] for ec in sub})
        clean_records.append(rep)

    clean_df = pd.DataFrame(clean_records)
    conflicted_df = pd.DataFrame(conflicted_records)
    conflicted_df.to_parquet(processed_dir / "enzyme_conflicted_mutations.parquet", index=False)

    # 5. MMseqs2 sequence clustering at 30% identity, 80% coverage (plus sensitivity checks)
    unique_seqs = clean_df[["seq_sha256", "wt_sequence"]].drop_duplicates()
    enz_fasta = processed_dir / "eligible_enzymes.fasta"
    enz_fasta.write_text(
        "".join(f">{row.seq_sha256}\n{row.wt_sequence}\n" for row in unique_seqs.itertuples()),
        encoding="utf-8",
        newline="\n",
    )

    cluster_map_30_80 = run_wsl_mmseqs_cluster(
        enz_fasta, processed_dir / "mmseqs" / "enz_id30_c80", min_seq_id=0.3, coverage=0.8, cov_mode=0
    )
    cluster_map_30_50 = run_wsl_mmseqs_cluster(
        enz_fasta, processed_dir / "mmseqs" / "enz_id30_c50", min_seq_id=0.3, coverage=0.5, cov_mode=0
    )
    cluster_map_50_80 = run_wsl_mmseqs_cluster(
        enz_fasta, processed_dir / "mmseqs" / "enz_id50_c80", min_seq_id=0.5, coverage=0.8, cov_mode=0
    )

    clean_df["cluster_id"] = clean_df["seq_sha256"].map(cluster_map_30_80)
    clean_df["cluster_id_c50"] = clean_df["seq_sha256"].map(cluster_map_30_50)
    clean_df["cluster_id_id50"] = clean_df["seq_sha256"].map(cluster_map_50_80)

    ec_stage4_clean = _ec_distribution(clean_df)

    # 6. Baseline Supervised-Training Exposure Audit (SPURS & ThermoMPNN)
    mega_fasta = processed_dir / "megascale_wt_sequences.fasta"
    mega_hits = run_wsl_mmseqs_search(
        enz_fasta, mega_fasta, processed_dir / "mmseqs" / "hits_vs_megascale.m8", min_seq_id=0.3, coverage=0.5, cov_mode=1
    )
    megascale_hit_seqs = set(mega_hits["query"].astype(str).tolist())

    # Also check ThermoMPNN FireProt train+val split PDB sequences
    import pickle
    fp_splits_path = baseline_dir / "ThermoMPNN" / "dataset_splits" / "fireprot_splits.pkl"
    with fp_splits_path.open("rb") as f:
        fp_splits = pickle.load(f)
    thermo_fp_trainval_pdbs = list(fp_splits.get("train", [])) + list(fp_splits.get("val", []))
    thermo_fp_fasta = fetch_rcsb_fasta_for_pdbs(
        thermo_fp_trainval_pdbs, processed_dir / "thermompnn_fireprot_trainval.fasta"
    )
    thermo_fp_hits = run_wsl_mmseqs_search(
        enz_fasta, thermo_fp_fasta, processed_dir / "mmseqs" / "hits_vs_thermompnn_fp.m8", min_seq_id=0.3, coverage=0.5, cov_mode=1
    )
    thermo_fp_hit_seqs = set(thermo_fp_hits["query"].astype(str).tolist())

    # Cluster-level exposure classification
    # Note: Both SPURS (spurs/checkpoints/best.ckpt) and ThermoMPNN (thermoMPNN_default.pt)
    # list MegaScale as their primary supervised training set. We report ThermoMPNN both
    # against MegaScale alone AND against MegaScale + FireProt train/val conservatively.
    seq_to_cluster = clean_df.set_index("seq_sha256")["cluster_id"].to_dict()
    megascale_hit_clusters = {seq_to_cluster[s] for s in megascale_hit_seqs if s in seq_to_cluster}
    thermo_fp_hit_clusters = {seq_to_cluster[s] for s in thermo_fp_hit_seqs if s in seq_to_cluster}

    def _spurs_exposure(cid: str) -> str:
        return "known_supervised_overlap" if cid in megascale_hit_clusters else "no_known_supervised_overlap"

    def _thermo_exposure(cid: str) -> str:
        if cid in megascale_hit_clusters or cid in thermo_fp_hit_clusters:
            return "known_supervised_overlap"
        return "no_known_supervised_overlap"

    clean_df["spurs_exposure"] = clean_df["cluster_id"].map(_spurs_exposure)
    clean_df["thermompnn_exposure"] = clean_df["cluster_id"].map(_thermo_exposure)
    clean_df["joint_zero_overlap"] = (
        (clean_df["spurs_exposure"] == "no_known_supervised_overlap")
        & (clean_df["thermompnn_exposure"] == "no_known_supervised_overlap")
    )

    # 7. Proposed deterministic cluster-disjoint train / calibration / test split
    # Prioritize joint zero-known-overlap clusters into test, then calibration, then train.
    cluster_stats = (
        clean_df.groupby("cluster_id")
        .agg(
            n_mutations=("mutation", "count"),
            n_stabilizing=("stability_class", lambda s: int((s == "Stabilizing").sum())),
            joint_zero=("joint_zero_overlap", "all"),
        )
        .reset_index()
    )
    # Deterministic sort: joint_zero desc, then cluster_id
    cluster_stats = cluster_stats.sort_values(
        by=["joint_zero", "n_mutations", "cluster_id"], ascending=[False, False, True]
    ).reset_index(drop=True)

    # Allocate clusters greedily while keeping test/cal/train proportions reasonable:
    # Target test >= 10 clusters & >= 100 mutations & >= 50 stabilizing across >= 5 clusters if possible,
    # calibration >= 20 clusters if total allows, rest to train.
    test_clusters: list[str] = []
    cal_clusters: list[str] = []
    train_clusters: list[str] = []

    zero_clusters = cluster_stats[cluster_stats["joint_zero"]]
    overlap_clusters = cluster_stats[~cluster_stats["joint_zero"]]

    # Round-robin / greedy assignment among zero_clusters first for test (~20%), cal (~20%), train (~60%)
    for idx, row in zero_clusters.iterrows():
        cid = row["cluster_id"]
        if len(test_clusters) < max(12, int(0.20 * len(cluster_stats))):
            test_clusters.append(cid)
        elif len(cal_clusters) < max(20, int(0.20 * len(cluster_stats))):
            cal_clusters.append(cid)
        else:
            train_clusters.append(cid)
    # Wait: ensure train has enough clusters if total clusters are moderate!
    # Re-balance cleanly: use 60% train / 20% cal / 20% test stratified by zero_overlap & size
    test_clusters, cal_clusters, train_clusters = [], [], []
    # Keep overlap_clusters in train first (never put known-overlap in zero-overlap test if avoidable)
    train_clusters.extend(overlap_clusters["cluster_id"].tolist())

    # Interleave zero_clusters sorted by n_stabilizing/n_mutations into test, cal, train (approx 20/20/60 of total)
    n_total_cl = len(cluster_stats)
    target_test = max(10, round(0.20 * n_total_cl))
    target_cal = max(20, round(0.20 * n_total_cl))
    zero_sorted = zero_clusters.sort_values(by=["n_stabilizing", "n_mutations", "cluster_id"], ascending=[False, False, True])
    for i, row in enumerate(zero_sorted.itertuples()):
        cid = row.cluster_id
        # Pattern: every 5th -> test, every 5th+1 -> cal (until targets reached), else train
        mod = i % 5
        if mod == 0 and len(test_clusters) < target_test:
            test_clusters.append(cid)
        elif mod == 1 and len(cal_clusters) < target_cal:
            cal_clusters.append(cid)
        else:
            train_clusters.append(cid)

    # Top up test/cal from train_zero if needed and train still >= 30
    train_zero_list = [c for c in zero_sorted["cluster_id"].tolist() if c in set(train_clusters)]
    while len(test_clusters) < 10 and len(train_clusters) > 30 and train_zero_list:
        c = train_zero_list.pop(0)
        train_clusters.remove(c)
        test_clusters.append(c)
    while len(cal_clusters) < 20 and len(train_clusters) > 30 and train_zero_list:
        c = train_zero_list.pop(0)
        train_clusters.remove(c)
        cal_clusters.append(c)

    split_map = {}
    for c in train_clusters:
        split_map[c] = "train"
    for c in cal_clusters:
        split_map[c] = "calibration"
    for c in test_clusters:
        split_map[c] = "test"
    clean_df["proposed_split"] = clean_df["cluster_id"].map(split_map)

    clean_df.to_parquet(processed_dir / "enzyme_clean_ddg.parquet", index=False)

    # 8. Evaluate PRD Section 6.5 Gates
    test_df = clean_df[clean_df["proposed_split"] == "test"]
    cal_df = clean_df[clean_df["proposed_split"] == "calibration"]
    train_df = clean_df[clean_df["proposed_split"] == "train"]

    test_zero_df = test_df[test_df["joint_zero_overlap"]]
    test_stab_df = test_df[test_df["stability_class"] == "Stabilizing"]

    # Check EC skew (>60% in a single EC class)
    total_clean = len(clean_df)
    ec_skew_warnings = [
        ec for ec, d in ec_stage4_clean.items() if total_clean > 0 and (d["records"] / total_clean) > 0.60
    ]

    gates = {
        "gate_1_confirmatory_unseen_cluster_benchmark": {
            "train_clusters": int(train_df["cluster_id"].nunique()),
            "target_train_clusters": 30,
            "test_clusters": int(test_df["cluster_id"].nunique()),
            "test_zero_known_overlap_clusters": int(test_zero_df["cluster_id"].nunique()),
            "target_test_clusters": 10,
            "test_mutations": int(len(test_df)),
            "test_zero_known_overlap_mutations": int(len(test_zero_df)),
            "target_test_mutations": 100,
            "passed": bool(
                train_df["cluster_id"].nunique() >= 30
                and test_zero_df["cluster_id"].nunique() >= 10
                and len(test_zero_df) >= 100
            ),
        },
        "gate_2_group_uncertainty_calibration": {
            "calibration_clusters": int(cal_df["cluster_id"].nunique()),
            "calibration_mutations": int(len(cal_df)),
            "target_calibration_clusters": 20,
            "passed": bool(cal_df["cluster_id"].nunique() >= 20),
        },
        "gate_3_confirmatory_positive_class_ranking": {
            "test_stabilizing_mutations": int(len(test_stab_df)),
            "test_stabilizing_clusters": int(test_stab_df["cluster_id"].nunique()),
            "target_test_stabilizing_mutations": 50,
            "target_test_stabilizing_clusters": 5,
            "passed": bool(len(test_stab_df) >= 50 and test_stab_df["cluster_id"].nunique() >= 5),
        },
        "gate_4_trainable_enzyme_stacker_or_head": {
            "train_clusters": int(train_df["cluster_id"].nunique()),
            "target_train_clusters": 30,
            "train_mutations": int(len(train_df)),
            "train_no_known_overlap_mutations": int(train_df["joint_zero_overlap"].sum()),
            "total_eligible_unique_ddg_labels": int(len(clean_df)),
            "target_eligible_labels": 500,
            "passed": bool(train_df["cluster_id"].nunique() >= 30 and len(clean_df) >= 500),
        },
    }

    report = {
        "fireprot_raw_audit": fp_audit,
        "thermomutdb_raw_audit": tm_audit,
        "drop_reasons_during_harmonization": dict(drop_reasons),
        "pre_dedup_enzyme_records": int(len(pre_dedup_df)),
        "exact_duplicates_removed": int(exact_duplicates_removed),
        "replicate_groups_summarized_by_median": int(replicate_groups_summarized),
        "conflicted_mutations_excluded": int(len(conflicted_df)),
        "clean_eligible_enzyme_records": int(len(clean_df)),
        "clean_unique_sequences": int(clean_df["seq_sha256"].nunique()),
        "clean_unique_uniprot_accessions": int(clean_df["uniprot_kb"].nunique()),
        "clustering_sensitivity": {
            "id30_cov80_primary": int(clean_df["cluster_id"].nunique()),
            "id30_cov50": int(clean_df["cluster_id_c50"].nunique()),
            "id50_cov80": int(clean_df["cluster_id_id50"].nunique()),
        },
        "stability_class_counts": clean_df["stability_class"].value_counts().to_dict(),
        "ddg_summary_stats_kcal_mol": {
            "min": float(clean_df["ddg_enzystab_kcal_mol"].min()),
            "q25": float(clean_df["ddg_enzystab_kcal_mol"].quantile(0.25)),
            "median": float(clean_df["ddg_enzystab_kcal_mol"].median()),
            "mean": float(clean_df["ddg_enzystab_kcal_mol"].mean()),
            "q75": float(clean_df["ddg_enzystab_kcal_mol"].quantile(0.75)),
            "max": float(clean_df["ddg_enzystab_kcal_mol"].max()),
        },
        "ec_stage2_pre_dedup": ec_stage2_enzyme_validated,
        "ec_stage4_clean_final": ec_stage4_clean,
        "ec_skew_over_60pct_warnings": ec_skew_warnings,
        "condition_completeness": {
            "has_method_pct": round(100.0 * clean_df["method"].notna().mean(), 2),
            "has_measure_pct": round(100.0 * clean_df["measure"].notna().mean(), 2),
            "has_ph_pct": round(100.0 * clean_df["ph"].notna().mean(), 2),
            "has_temperature_pct": round(100.0 * clean_df["exp_temperature"].notna().mean(), 2),
        },
        "exposure_audit": {
            "spurs_known_overlap_clusters": int(clean_df.loc[clean_df["spurs_exposure"] == "known_supervised_overlap", "cluster_id"].nunique()),
            "spurs_no_known_overlap_clusters": int(clean_df.loc[clean_df["spurs_exposure"] == "no_known_supervised_overlap", "cluster_id"].nunique()),
            "thermompnn_known_overlap_clusters": int(clean_df.loc[clean_df["thermompnn_exposure"] == "known_supervised_overlap", "cluster_id"].nunique()),
            "thermompnn_no_known_overlap_clusters": int(clean_df.loc[clean_df["thermompnn_exposure"] == "no_known_supervised_overlap", "cluster_id"].nunique()),
            "joint_zero_overlap_clusters": int(clean_df.loc[clean_df["joint_zero_overlap"], "cluster_id"].nunique()),
            "joint_zero_overlap_mutations": int(clean_df["joint_zero_overlap"].sum()),
        },
        "proposed_splits": {
            sp: {
                "clusters": int(g["cluster_id"].nunique()),
                "sequences": int(g["seq_sha256"].nunique()),
                "mutations": int(len(g)),
                "stabilizing": int((g["stability_class"] == "Stabilizing").sum()),
                "neutral": int((g["stability_class"] == "Neutral").sum()),
                "destabilizing": int((g["stability_class"] == "Destabilizing").sum()),
            }
            for sp, g in clean_df.groupby("proposed_split")
        },
        "prd_section_6_5_gates": gates,
    }
    (processed_dir / "phase1_audit_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    return report


if __name__ == "__main__":
    rep = run_harmonization_and_audit(
        PROJECT_ROOT / "artifacts" / "processed",
        PROJECT_ROOT / "artifacts" / "cache",
        PROJECT_ROOT / "artifacts" / "baselines",
    )
    print(json.dumps(rep, indent=2))
