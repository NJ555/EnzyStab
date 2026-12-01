"""Phase 2 end-to-end vertical slice CLI demonstration & verification.

Runs a single-enzyme, single-mutation workflow (resolution -> biological assembly ->
residue mapping -> Biotite descriptors -> M-CSA/UniProt annotations -> ThermoMPNN ->
SQLite WAL persistence -> JSON report export).
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from backend.app.core.config import get_settings
from backend.app.core.database import get_session_factory
from backend.app.services.pipeline_service import run_single_mutation_pipeline


def main() -> None:
    parser = argparse.ArgumentParser(description="EnzyStab Phase 2 Vertical Slice CLI")
    parser.add_argument("--input-type", default="uniprot", choices=["fasta", "uniprot", "pdb"])
    parser.add_argument("--value", default="P00720", help="FASTA string, UniProt accession, or PDB ID")
    parser.add_argument("--mutation", default="T157I", help="Mutation e.g. T157I")
    parser.add_argument(
        "--numbering-reference",
        default="canonical_uniprot",
        choices=["input_sequence", "canonical_uniprot", "pdb_author"],
    )
    parser.add_argument("--chain-id", default=None)
    parser.add_argument("--auth-seq-id", type=int, default=None)
    parser.add_argument("--ins-code", default="")
    args = parser.parse_args()

    settings = get_settings()
    session_factory = get_session_factory(settings.db_path)
    with session_factory() as db:
        result = run_single_mutation_pipeline(
            settings=settings,
            db=db,
            input_type=args.input_type,
            value=args.value,
            mutation=args.mutation,
            numbering_reference=args.numbering_reference,
            chain_id=args.chain_id,
            auth_seq_id=args.auth_seq_id,
            ins_code=args.ins_code,
        )

    settings.reports_dir.mkdir(parents=True, exist_ok=True)
    out_file = settings.reports_dir / f"{result['run_id']}.json"
    out_file.write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(f"Saved vertical slice JSON report: {out_file}")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
