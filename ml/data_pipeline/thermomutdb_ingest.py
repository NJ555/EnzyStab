"""Ingestion and audit for ThermoMutDB 2.0 JSON export.

Separates verified legacy records (with explicit stabilizing/destabilizing effect
annotations and sign consistency checks) from unverified 2026 additions where
`effect` is null, separates ΔΔG from ΔTm, and normalizes verified legacy ΔΔG
into the EnzyStab convention (ddg_enzystab = -ddg_raw).
"""

from __future__ import annotations

import json
import re
import sys
from collections import Counter
from pathlib import Path
from typing import Any

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from ml.models.sign_conventions import normalize_ddg


SINGLE_MUT_RE = re.compile(r"^([ACDEFGHIKLMNPQRSTVWY])(\d+)([ACDEFGHIKLMNPQRSTVWY])$")


def _clean_uniprot(val: Any) -> str | None:
    if val is None:
        return None
    s = str(val).strip()
    if not s or s.lower() in {"none", "null", "na", "nan", "-"}:
        return None
    # Handle cases like "P0A877 " or multiple accessions separated by comma/space
    return s.split()[0].strip(",")


def ingest_thermomutdb(json_path: Path, out_dir: Path) -> dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    payload = json.loads(json_path.read_text(encoding="utf-8"))
    rows = payload["rows"] if isinstance(payload, dict) and "rows" in payload else payload

    mut_type_counts = Counter()
    sign_status_counts = Counter()
    ddg_records: list[dict[str, Any]] = []
    dtm_records: list[dict[str, Any]] = []

    for r in rows:
        mtype = str(r.get("mutation_type") or "").strip()
        mut_type_counts[mtype or "MISSING"] += 1

        mut_code = str(r.get("mutation_code") or "").strip()
        m = SINGLE_MUT_RE.match(mut_code)
        is_single = mtype.lower() == "single" and m is not None and m.group(1) != m.group(3)

        ddg_val = r.get("ddg")
        dtm_val = r.get("dtm")
        uniprot = _clean_uniprot(r.get("uniprot"))
        pdb_wild = str(r.get("PDB_wild") or "").strip() or None
        effect = r.get("effect")

        if is_single and dtm_val is not None:
            try:
                dtm_records.append(
                    {
                        "thermomut_id": int(r["id"]),
                        "uniprot_kb": uniprot,
                        "pdb_wild": pdb_wild,
                        "mutation": mut_code,
                        "dtm_raw": float(dtm_val),
                    }
                )
            except (TypeError, ValueError):
                pass

        if not is_single or ddg_val is None:
            continue

        try:
            ddg_raw = float(ddg_val)
        except (TypeError, ValueError):
            continue

        # Determine sign verification status
        if effect is None:
            sign_status = "UNVERIFIED_2026"
            ddg_enzystab = None
            stability_class = None
            sign_mult = None
        else:
            eff_l = str(effect).strip().lower()
            if (eff_l == "destabilizing" and ddg_raw > 0) or (eff_l == "stabilizing" and ddg_raw < 0):
                sign_status = "EFFECT_SIGN_CONFLICT"
                ddg_enzystab = None
                stability_class = None
                sign_mult = None
            else:
                sign_status = "VERIFIED_LEGACY"
                norm = normalize_ddg(ddg_raw, "thermomutdb_ddg")
                ddg_enzystab = norm.ddg_enzystab_kcal_mol
                stability_class = norm.stability_class.value
                sign_mult = norm.source_sign_multiplier

        sign_status_counts[sign_status] += 1
        wt_aa, pos_s, mut_aa = m.group(1), m.group(2), m.group(3)

        ddg_records.append(
            {
                "source_db": "ThermoMutDB_2.0",
                "source_record_id": f"tm_{r['id']}",
                "thermomut_id": int(r["id"]),
                "protein_name": r.get("protein"),
                "organism": r.get("source"),
                "uniprot_kb": uniprot,
                "pdb_wild": pdb_wild,
                "mutated_chain": r.get("mutated_chain"),
                "mutation_based": r.get("mutation_based"),
                "position_1idx": int(pos_s),
                "wt_aa": wt_aa,
                "mut_aa": mut_aa,
                "mutation": mut_code,
                "ddg_raw": ddg_raw,
                "effect_label": effect,
                "sign_status": sign_status,
                "source_sign_multiplier": sign_mult,
                "source_unit": "kcal/mol",
                "ddg_enzystab_kcal_mol": ddg_enzystab,
                "stability_class": stability_class,
                "publication_pmid": str(r.get("PMID")) if r.get("PMID") is not None else None,
                "method": r.get("method"),
                "measure": r.get("measure"),
                "ph": str(r.get("ph")) if r.get("ph") is not None else None,
                "exp_temperature": str(r.get("temperature")) if r.get("temperature") is not None else None,
                "review_stars": r.get("review_stars"),
            }
        )

    ddg_df = pd.DataFrame(ddg_records)
    ddg_df.to_parquet(out_dir / "thermomutdb_single_ddg.parquet", index=False)
    pd.DataFrame(dtm_records).to_parquet(out_dir / "thermomutdb_single_dtm.parquet", index=False)

    audit = {
        "total_raw_rows": len(rows),
        "mutation_type_counts": dict(mut_type_counts),
        "single_ddg_rows_total": len(ddg_df),
        "sign_status_counts": dict(sign_status_counts),
        "verified_single_ddg_with_uniprot": int(
            ddg_df.loc[ddg_df["sign_status"] == "VERIFIED_LEGACY", "uniprot_kb"].notna().sum()
        ),
        "single_dtm_rows_total": len(dtm_records),
    }
    (out_dir / "thermomutdb_audit_counts.json").write_text(json.dumps(audit, indent=2), encoding="utf-8")
    return audit


if __name__ == "__main__":
    summary = ingest_thermomutdb(
        PROJECT_ROOT / "artifacts" / "raw" / "thermomutdb" / "thermomutdb_v2_rawdata.json",
        PROJECT_ROOT / "artifacts" / "processed",
    )
    print(json.dumps(summary, indent=2))
