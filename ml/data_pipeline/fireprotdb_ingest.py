"""Fast, memory-lean streaming ingestion and audit for FireProtDB 2.0 PostgreSQL dump.

Reads `01_fireprotdb_2025-09-20.sql` directly inside the compressed ZIP archive
using two bytes-level passes (<100 MB RAM) without extracting the 4.83 GB SQL file.
"""

from __future__ import annotations

import json
import sys
import zipfile
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from ml.models.sign_conventions import normalize_ddg


PROXY_OR_COMPUTED_DATASETS = {
    "MegaScale",
    "Domainome DDG",
    "Domainome FITNESS",
}


def _null(val: str) -> str | None:
    return None if val == r"\N" else val


def _float_or_none(val: bytes) -> float | None:
    if val == rb"\N" or val == b"":
        return None
    try:
        return float(val)
    except ValueError:
        return None


def ingest_fireprotdb(zip_path: Path, out_dir: Path) -> dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)

    datasets: dict[int, str] = {}
    proxy_ds_ids: set[int] = set()

    direct_exp_meta: dict[int, tuple[str | None, int]] = {}  # exp_id -> (pub_id, ds_id)
    exp_ann: dict[int, dict[str, str]] = defaultdict(dict)

    measurement_type_counts: Counter[str] = Counter()
    ddg_by_dataset_raw: Counter[str] = Counter()
    dtm_by_dataset_raw: Counter[str] = Counter()
    total_experiments = 0
    inactive_experiments = 0

    direct_ddg_rows: list[dict[str, Any]] = []
    dtm_rows: list[dict[str, Any]] = []
    needed_mutant_ids: set[int] = set()

    exp_ds_arr = bytearray(6_500_000)
    proteins: dict[int, tuple[str | None, str | None]] = {}
    prot_uniprot: dict[int, list[str]] = defaultdict(list)
    prot_ec: dict[int, list[str]] = defaultdict(list)
    megascale_prot_ids: set[int] = set()
    publications: dict[str, dict[str, str | None]] = {}

    pass1_tables = {
        b"public.dataset",
        b"public.experiment",
        b"public.experiment_annotation",
        b"public.measurement",
        b"public.protein",
        b"public.protein_reference",
        b"public.publication",
    }

    print("[Pass 1/2] Scanning FireProtDB metadata & measurements...", flush=True)
    current_table: bytes | None = None
    with zipfile.ZipFile(zip_path) as zf:
        with zf.open("01_fireprotdb_2025-09-20.sql") as f:
            for raw_line in f:
                if current_table is None:
                    if raw_line.startswith(b"COPY public."):
                        tbl = raw_line.split(None, 2)[1]
                        if tbl in pass1_tables:
                            current_table = tbl
                    continue

                if raw_line.startswith(rb"\."):
                    current_table = None
                    continue

                line = raw_line.rstrip(b"\r\n")
                p = line.split(b"\t")

                if current_table == b"public.dataset":
                    ds_id = int(p[0])
                    ds_name = p[2].decode("utf-8", errors="replace")
                    datasets[ds_id] = ds_name
                    if ds_name in PROXY_OR_COMPUTED_DATASETS:
                        proxy_ds_ids.add(ds_id)
                elif current_table == b"public.experiment":
                    total_experiments += 1
                    exp_id = int(p[0])
                    ds_id = int(p[2])
                    exp_ds_arr[exp_id] = ds_id
                    if p[4] != rb"\N":
                        inactive_experiments += 1
                    elif ds_id not in proxy_ds_ids:
                        pub_s = None if p[1] == rb"\N" else p[1].decode("ascii")
                        direct_exp_meta[exp_id] = (pub_s, ds_id)
                elif current_table == b"public.experiment_annotation":
                    exp_id = int(p[0])
                    if exp_id in direct_exp_meta:
                        val_b = p[3] if p[3] != rb"\N" else p[2]
                        if val_b != rb"\N":
                            exp_ann[exp_id][p[1].decode("ascii")] = val_b.decode("utf-8", errors="replace")
                elif current_table == b"public.measurement":
                    mtype_b = p[4]
                    mtype = mtype_b.decode("ascii")
                    measurement_type_counts[mtype] += 1
                    if mtype_b not in (b"DDG", b"DTM"):
                        continue
                    exp_id = int(p[1])
                    ds_id = exp_ds_arr[exp_id]
                    ds_name = datasets.get(ds_id, f"dataset_{ds_id}")
                    if mtype_b == b"DDG":
                        ddg_by_dataset_raw[ds_name] += 1
                        if exp_id in direct_exp_meta and p[2] != rb"\N":
                            val = _float_or_none(p[5])
                            if val is not None:
                                mut_id = int(p[2])
                                pub_id, _ = direct_exp_meta[exp_id]
                                needed_mutant_ids.add(mut_id)
                                direct_ddg_rows.append(
                                    {
                                        "measurement_id": int(p[0]),
                                        "experiment_id": exp_id,
                                        "mutant_id": mut_id,
                                        "dataset_name": ds_name,
                                        "publication_id": pub_id,
                                        "ddg_raw": val,
                                    }
                                )
                    elif mtype_b == b"DTM":
                        dtm_by_dataset_raw[ds_name] += 1
                        if p[2] != rb"\N" and ds_id not in proxy_ds_ids:
                            val = _float_or_none(p[5])
                            if val is not None:
                                mut_id = int(p[2])
                                needed_mutant_ids.add(mut_id)
                                dtm_rows.append(
                                    {
                                        "measurement_id": int(p[0]),
                                        "experiment_id": exp_id,
                                        "mutant_id": mut_id,
                                        "dataset_name": ds_name,
                                        "dtm_raw": val,
                                    }
                                )
                elif current_table == b"public.protein":
                    pid = int(p[0])
                    pname = None if p[1] == rb"\N" else p[1].decode("utf-8", errors="replace")
                    org = None if p[2] == rb"\N" else p[2].decode("utf-8", errors="replace")
                    proteins[pid] = (pname, org)
                elif current_table == b"public.protein_reference":
                    pid = int(p[0])
                    rtype = p[1]
                    if rtype == b"UNIPROTKB":
                        prot_uniprot[pid].append(p[2].decode("ascii"))
                    elif rtype == b"EC_NUMBER":
                        prot_ec[pid].append(p[2].decode("ascii"))
                    elif rtype == b"MEGASCALE":
                        megascale_prot_ids.add(pid)
                elif current_table == b"public.publication":
                    publications[p[0].decode("ascii")] = {
                        "year": None if p[4] == rb"\N" else p[4].decode("ascii"),
                        "doi": None if p[5] == rb"\N" else p[5].decode("utf-8", errors="replace"),
                        "pmid": None if p[6] == rb"\N" else p[6].decode("ascii"),
                    }

    del exp_ds_arr
    print(f"[Pass 1/2] Done. Direct DDG candidates={len(direct_ddg_rows)}, needed mutants={len(needed_mutant_ids)}", flush=True)

    # Pass 2: deletion, insertion, mutant, protein_sequence, sequence, substitution
    # Note the file order: deletion -> insertion -> mutant -> protein_sequence -> sequence -> substitution
    # So mutant & protein_sequence populate needed_seq_ids BEFORE sequence is reached!
    indel_mutants: set[int] = set()
    mutant_seq_map: dict[int, int] = {}
    subst_by_mutant: dict[int, list[tuple[int, str, str]]] = defaultdict(list)
    seq_to_proteins: dict[int, list[int]] = defaultdict(list)
    needed_seq_ids: set[int] = set()
    megascale_seq_ids: set[int] = set()
    sequences: dict[int, str] = {}

    pass2_tables = {
        b"public.deletion",
        b"public.insertion",
        b"public.mutant",
        b"public.protein_sequence",
        b"public.sequence",
        b"public.substitution",
    }

    print("[Pass 2/2] Extracting needed mutants, substitutions, and sequences...", flush=True)
    with zipfile.ZipFile(zip_path) as zf:
        with zf.open("01_fireprotdb_2025-09-20.sql") as f:
            current_table = None
            for raw_line in f:
                if current_table is None:
                    if raw_line.startswith(b"COPY public."):
                        tbl = raw_line.split(None, 2)[1]
                        if tbl in pass2_tables:
                            current_table = tbl
                    continue

                if raw_line.startswith(rb"\."):
                    if current_table == b"public.substitution":
                        break  # Done with all tables needed!
                    current_table = None
                    continue

                p = raw_line.rstrip(b"\r\n").split(b"\t")
                if current_table in (b"public.deletion", b"public.insertion"):
                    mid = int(p[0])
                    if mid in needed_mutant_ids:
                        indel_mutants.add(mid)
                elif current_table == b"public.mutant":
                    mid = int(p[0])
                    if mid in needed_mutant_ids:
                        sid = int(p[1])
                        mutant_seq_map[mid] = sid
                        needed_seq_ids.add(sid)
                elif current_table == b"public.protein_sequence":
                    pid = int(p[0])
                    sid = int(p[1])
                    seq_to_proteins[sid].append(pid)
                    if pid in megascale_prot_ids:
                        megascale_seq_ids.add(sid)
                elif current_table == b"public.sequence":
                    sid = int(p[0])
                    if sid in needed_seq_ids or sid in megascale_seq_ids:
                        sequences[sid] = p[1].decode("ascii", errors="replace")
                elif current_table == b"public.substitution":
                    mid = int(p[0])
                    if mid in needed_mutant_ids:
                        subst_by_mutant[mid].append(
                            (int(p[1]), p[2].decode("ascii"), p[3].decode("ascii"))
                        )

    print(f"[Pass 2/2] Done. Sequences loaded={len(sequences)}", flush=True)

    enriched_ddg: list[dict[str, Any]] = []
    skipped_multi_or_indel = 0
    for row in direct_ddg_rows:
        mid = row["mutant_id"]
        if mid in indel_mutants:
            skipped_multi_or_indel += 1
            continue
        subs = subst_by_mutant.get(mid, [])
        if len(subs) != 1 or mid not in mutant_seq_map:
            skipped_multi_or_indel += 1
            continue
        pos, wt_aa, mut_aa = subs[0]
        src_seq_id = mutant_seq_map[mid]
        wt_seq = sequences.get(src_seq_id, "")
        pids = seq_to_proteins.get(src_seq_id, [])
        pid = pids[0] if pids else None
        pname, org = proteins.get(pid, (None, None)) if pid is not None else (None, None)
        uniprots = sorted({u for p_i in pids for u in prot_uniprot.get(p_i, [])})
        ecs = sorted({e for p_i in pids for e in prot_ec.get(p_i, [])})
        pub = publications.get(row["publication_id"] or "", {})
        anns = exp_ann.get(row["experiment_id"], {})

        norm = normalize_ddg(row["ddg_raw"], "fireprotdb_ddg")
        wt_match = bool(wt_seq and 1 <= pos <= len(wt_seq) and wt_seq[pos - 1] == wt_aa)

        enriched_ddg.append(
            {
                "source_db": "FireProtDB_2.0",
                "source_record_id": f"fp_m_{row['measurement_id']}",
                "measurement_id": row["measurement_id"],
                "experiment_id": row["experiment_id"],
                "mutant_id": str(mid),
                "source_dataset": row["dataset_name"],
                "protein_id": str(pid) if pid is not None else None,
                "protein_name": pname,
                "organism": org,
                "uniprot_kb": ";".join(uniprots) if uniprots else None,
                "fireprot_ec_numbers": ";".join(ecs) if ecs else None,
                "source_seq_id": str(src_seq_id),
                "wt_sequence": wt_seq,
                "sequence_length": len(wt_seq),
                "position_1idx": pos,
                "wt_aa": wt_aa,
                "mut_aa": mut_aa,
                "mutation": f"{wt_aa}{pos}{mut_aa}",
                "wt_matches_source_seq": wt_match,
                "ddg_raw": row["ddg_raw"],
                "source_sign_multiplier": norm.source_sign_multiplier,
                "source_unit": norm.source_unit,
                "ddg_enzystab_kcal_mol": norm.ddg_enzystab_kcal_mol,
                "stability_class": norm.stability_class.value,
                "publication_pmid": pub.get("pmid"),
                "publication_doi": pub.get("doi"),
                "publication_year": pub.get("year"),
                "method": anns.get("METHOD"),
                "measure": anns.get("MEASURE"),
                "ph": anns.get("PH"),
                "exp_temperature": anns.get("EXP_TEMPERATURE"),
                "buffer": anns.get("BUFFER"),
            }
        )

    ddg_df = pd.DataFrame(enriched_ddg)
    ddg_df.to_parquet(out_dir / "fireprot_direct_ddg_single.parquet", index=False)

    dtm_enriched = []
    for row in dtm_rows:
        mid = row["mutant_id"]
        if mid in indel_mutants:
            continue
        subs = subst_by_mutant.get(mid, [])
        if len(subs) != 1 or mid not in mutant_seq_map:
            continue
        pos, wt_aa, mut_aa = subs[0]
        src_seq_id = mutant_seq_map[mid]
        pids = seq_to_proteins.get(src_seq_id, [])
        uniprots = sorted({u for p_i in pids for u in prot_uniprot.get(p_i, [])})
        ecs = sorted({e for p_i in pids for e in prot_ec.get(p_i, [])})
        dtm_enriched.append(
            {
                "measurement_id": row["measurement_id"],
                "experiment_id": row["experiment_id"],
                "source_dataset": row["dataset_name"],
                "uniprot_kb": ";".join(uniprots) if uniprots else None,
                "fireprot_ec_numbers": ";".join(ecs) if ecs else None,
                "mutation": f"{wt_aa}{pos}{mut_aa}",
                "dtm_raw": row["dtm_raw"],
            }
        )
    pd.DataFrame(dtm_enriched).to_parquet(out_dir / "fireprot_dtm_single.parquet", index=False)

    mega_fasta_lines = []
    seen_mega_seqs: dict[str, int] = {}
    for sid in sorted(megascale_seq_ids):
        seq = sequences.get(sid, "")
        if seq and seq not in seen_mega_seqs:
            seen_mega_seqs[seq] = sid
            mega_fasta_lines.append(f">megascale_seq_{sid}\n{seq}\n")
    (out_dir / "megascale_wt_sequences.fasta").write_text(
        "".join(mega_fasta_lines), encoding="utf-8", newline="\n"
    )

    audit = {
        "total_experiments": total_experiments,
        "inactive_experiments": inactive_experiments,
        "total_measurements": sum(measurement_type_counts.values()),
        "measurement_type_counts": dict(measurement_type_counts),
        "ddg_by_dataset_raw": dict(ddg_by_dataset_raw),
        "dtm_by_dataset_raw": dict(dtm_by_dataset_raw),
        "direct_ddg_active_non_proxy_rows": len(direct_ddg_rows),
        "skipped_multi_or_indel_ddg": skipped_multi_or_indel,
        "direct_single_ddg_rows": len(ddg_df),
        "direct_single_ddg_wt_match_rows": int(ddg_df["wt_matches_source_seq"].sum()) if len(ddg_df) else 0,
        "direct_single_ddg_unique_sequences": int(ddg_df["wt_sequence"].nunique()) if len(ddg_df) else 0,
        "direct_single_ddg_with_fireprot_ec": int(ddg_df["fireprot_ec_numbers"].notna().sum()) if len(ddg_df) else 0,
        "direct_single_ddg_with_uniprot": int(ddg_df["uniprot_kb"].notna().sum()) if len(ddg_df) else 0,
        "dtm_single_rows": len(dtm_enriched),
        "megascale_unique_wt_sequences": len(seen_mega_seqs),
    }
    (out_dir / "fireprot_audit_counts.json").write_text(json.dumps(audit, indent=2), encoding="utf-8")
    return audit


if __name__ == "__main__":
    summary = ingest_fireprotdb(
        PROJECT_ROOT / "artifacts" / "raw" / "fireprotdb" / "fireprotdb_dump_2025_09_22.zip",
        PROJECT_ROOT / "artifacts" / "processed",
    )
    print(json.dumps(summary, indent=2))
