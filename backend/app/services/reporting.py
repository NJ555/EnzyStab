"""Reproducible CSV, JSON, and self-contained HTML report exporters (PRD FR-13/FR-14)."""

from __future__ import annotations

import csv
import html
import io
import json
from typing import Any

from ml.structure.annotations import STABILITY_NOT_ACTIVITY_DISCLAIMER


CITATIONS = [
    "SPURS: Lu et al. / luo-group/SPURS (MIT License)",
    "ThermoMPNN: Dieckhaus et al., PNAS 2024 (10.1073/pnas.2314853121, MIT License)",
    "Biotite: Kunzmann et al., BMC Bioinformatics 2018",
    "M-CSA: Ribeiro et al., Nucleic Acids Research (EMBL-EBI)",
    "UniProtKB: The UniProt Consortium (CC BY 4.0)",
    "wwPDB / RCSB PDB (CC0 1.0) & AlphaFold Protein Structure Database (CC BY 4.0)",
]


def export_scan_csv(payload: dict[str, Any]) -> str:
    """Serialize scan job candidate results as CSV with provenance header comments."""
    buf = io.StringIO()
    protein = payload.get("protein") or {}
    structure = payload.get("structure") or {}
    buf.write(f"# EnzyStab V1 Report | job_id={payload.get('job_id')} | disclaimer={STABILITY_NOT_ACTIVITY_DISCLAIMER}\n")
    buf.write(
        f"# protein={protein.get('uniprot_accession') or protein.get('sequence_hash')} "
        f"| ec={','.join(protein.get('ec_numbers') or [])} "
        f"| structure={structure.get('structure_source')}:{structure.get('structure_id')}:{structure.get('selected_chain')} "
        f"| assembly={structure.get('assembly_type')}\n"
    )
    rows = payload.get("results") or []
    cols = [
        "mutation",
        "position_1idx",
        "canonical_pos",
        "auth_seq_id",
        "ins_code",
        "pred_spurs",
        "spurs_class",
        "spurs_ci90_lower",
        "spurs_ci90_upper",
        "pred_thermompnn",
        "thermompnn_class",
        "thermompnn_ci90_lower",
        "thermompnn_ci90_upper",
        "abs_disagreement_kcal_mol",
        "directional_agreement",
        "evidence_status",
        "abstain_insufficient_evidence",
        "ood_novel_cluster_warning",
        "heuristic_distance_band",
        "min_dist_curated_mcsa_angstrom",
        "min_dist_uniprot_curated_angstrom",
        "min_dist_metal_or_cofactor_angstrom",
        "possible_oligomer_interface_flag",
        "delta_rsasa_interface",
        "rsasa_chain",
        "secondary_structure",
        "local_plddt",
        "pareto_optimal",
        "pareto_rank",
        "triage_tags",
    ]
    writer = csv.DictWriter(buf, fieldnames=cols, extrasaction="ignore")
    writer.writeheader()
    for row in rows:
        writer.writerow(row)
    return buf.getvalue()


def export_single_run_csv(payload: dict[str, Any]) -> str:
    """Serialize a single-mutation run payload as CSV."""
    buf = io.StringIO()
    prot = payload.get("protein") or {}
    mut = payload.get("mutation") or {}
    preds = payload.get("predictions_by_model") or {}
    sp = preds.get("spurs") or {}
    th = preds.get("thermompnn") or payload.get("prediction") or {}
    unc = payload.get("uncertainty") or {}
    dis = unc.get("disagreement") or {}
    ood = unc.get("ood") or {}
    cat = payload.get("catalytic_context") or {}
    desc = payload.get("structural_descriptors") or {}

    buf.write(f"# EnzyStab V1 Single Run | run_id={payload.get('run_id')} | disclaimer={STABILITY_NOT_ACTIVITY_DISCLAIMER}\n")
    cols = [
        "run_id",
        "uniprot_accession",
        "sequence_hash",
        "submitted_mutation",
        "canonical_pos",
        "auth_seq_id",
        "ins_code",
        "spurs_ddg_kcal_mol",
        "spurs_class",
        "thermompnn_ddg_kcal_mol",
        "thermompnn_class",
        "abs_disagreement_kcal_mol",
        "directional_agreement",
        "evidence_status",
        "abstain_insufficient_evidence",
        "heuristic_distance_band",
        "min_dist_curated_mcsa_angstrom",
        "min_dist_metal_or_cofactor_angstrom",
        "possible_oligomer_interface_flag",
        "rsasa_chain",
        "delta_rsasa_interface",
    ]
    writer = csv.DictWriter(buf, fieldnames=cols)
    writer.writeheader()
    writer.writerow(
        {
            "run_id": payload.get("run_id"),
            "uniprot_accession": prot.get("uniprot_accession"),
            "sequence_hash": prot.get("sequence_hash"),
            "submitted_mutation": mut.get("submitted_notation"),
            "canonical_pos": mut.get("canonical_pos"),
            "auth_seq_id": mut.get("auth_seq_id"),
            "ins_code": mut.get("ins_code"),
            "spurs_ddg_kcal_mol": sp.get("ddg_enzystab_kcal_mol"),
            "spurs_class": sp.get("stability_class"),
            "thermompnn_ddg_kcal_mol": th.get("ddg_enzystab_kcal_mol"),
            "thermompnn_class": th.get("stability_class"),
            "abs_disagreement_kcal_mol": dis.get("abs_disagreement_kcal_mol"),
            "directional_agreement": dis.get("directional_agreement"),
            "evidence_status": ood.get("evidence_status"),
            "abstain_insufficient_evidence": ood.get("abstain_insufficient_evidence"),
            "heuristic_distance_band": cat.get("heuristic_distance_band"),
            "min_dist_curated_mcsa_angstrom": cat.get("min_distance_to_curated_mcsa_angstrom"),
            "min_dist_metal_or_cofactor_angstrom": cat.get("min_distance_to_ligand_or_metal_angstrom"),
            "possible_oligomer_interface_flag": cat.get("possible_oligomer_interface_risk"),
            "rsasa_chain": desc.get("rsasa_chain"),
            "delta_rsasa_interface": desc.get("delta_rsasa_interface"),
        }
    )
    return buf.getvalue()


def export_html_report(payload: dict[str, Any], is_scan: bool) -> str:
    """Generate a self-contained reproducible HTML report per PRD §11 FR-13/FR-14."""
    prot = payload.get("protein") or {}
    struct = payload.get("structure") or {}
    esc = lambda v: html.escape(str(v) if v is not None else "—")
    id_val = payload.get("job_id") if is_scan else payload.get("run_id")

    rows_html = ""
    if is_scan:
        top_rows = (payload.get("results") or [])[:50]
        for r in top_rows:
            rows_html += (
                "<tr>"
                f"<td><b>{esc(r.get('mutation'))}</b></td>"
                f"<td>{esc(round(float(r['pred_spurs']), 3) if r.get('pred_spurs') is not None else '—')} ({esc(r.get('spurs_class'))})</td>"
                f"<td>{esc(round(float(r['pred_thermompnn']), 3) if r.get('pred_thermompnn') is not None else '—')} ({esc(r.get('thermompnn_class'))})</td>"
                f"<td>{esc(r.get('abs_disagreement_kcal_mol'))}</td>"
                f"<td>{esc(r.get('evidence_status'))}</td>"
                f"<td>{esc(r.get('heuristic_distance_band'))}</td>"
                f"<td>{esc(r.get('possible_oligomer_interface_flag'))}</td>"
                f"<td>{'Pareto #1' if r.get('pareto_optimal') else esc(r.get('pareto_rank'))}</td>"
                "</tr>"
            )
    else:
        mut = payload.get("mutation") or {}
        preds = payload.get("predictions_by_model") or {}
        sp = preds.get("spurs") or {}
        th = preds.get("thermompnn") or payload.get("prediction") or {}
        unc = payload.get("uncertainty") or {}
        dis = unc.get("disagreement") or {}
        ood = unc.get("ood") or {}
        cat = payload.get("catalytic_context") or {}
        rows_html = (
            "<tr>"
            f"<td><b>{esc(mut.get('submitted_notation'))}</b></td>"
            f"<td>{esc(sp.get('ddg_enzystab_kcal_mol'))} ({esc(sp.get('stability_class'))})</td>"
            f"<td>{esc(th.get('ddg_enzystab_kcal_mol'))} ({esc(th.get('stability_class'))})</td>"
            f"<td>{esc(dis.get('abs_disagreement_kcal_mol'))}</td>"
            f"<td>{esc(ood.get('evidence_status'))}</td>"
            f"<td>{esc(cat.get('heuristic_distance_band'))}</td>"
            f"<td>{esc(cat.get('possible_oligomer_interface_risk'))}</td>"
            "<td>Single</td>"
            "</tr>"
        )

    failed_list = payload.get("failed_variants_detail") or []
    failed_note = f"<p><b>Failed / Unmapped Variants ({len(failed_list)}):</b> " + esc(
        ", ".join(f"{x.get('mutation')} ({x.get('reason')})" for x in failed_list[:20])
    ) + "</p>" if failed_list else ""

    citations_li = "".join(f"<li>{esc(c)}</li>" for c in CITATIONS)
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<title>EnzyStab Report — {esc(id_val)}</title>
<style>
  body {{ font-family: system-ui, -apple-system, Segoe UI, Roboto, sans-serif; margin: 2rem auto; max-width: 1100px; color: #111827; line-height: 1.5; }}
  .banner {{ background: #fef3c7; border-left: 5px solid #d97706; padding: 1rem; margin-bottom: 1.5rem; border-radius: 4px; }}
  .grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(260px, 1fr)); gap: 1rem; margin-bottom: 1.5rem; }}
  .card {{ border: 1px solid #e5e7eb; border-radius: 6px; padding: 0.9rem; background: #f9fafb; }}
  table {{ width: 100%; border-collapse: collapse; margin-top: 1rem; font-size: 0.9rem; }}
  th, td {{ border: 1px solid #d1d5db; padding: 0.45rem 0.6rem; text-align: left; }}
  th {{ background: #f3f4f6; }}
  code {{ background: #f3f4f6; padding: 0.1rem 0.3rem; border-radius: 3px; font-size: 0.85em; }}
</style>
</head>
<body>
  <h1>EnzyStab V1 Analysis Report — <code>{esc(id_val)}</code></h1>
  <div class="banner">
    <strong>Scientific &amp; Safety Disclosure:</strong> {esc(STABILITY_NOT_ACTIVITY_DISCLAIMER)}<br/>
    <small>Normalized ΔΔG sign convention: &lt; 0 = predicted stabilizing (kcal/mol); &gt; 0 = predicted destabilizing. Cluster conformal intervals calibrated on M=19 independent clusters (exploratory/coarse per PRD §8.8).</small>
  </div>
  <div class="grid">
    <div class="card">
      <h3>Protein Provenance</h3>
      <div><b>Accession:</b> {esc(prot.get('uniprot_accession'))}</div>
      <div><b>Name:</b> {esc(prot.get('protein_name'))}</div>
      <div><b>EC:</b> {esc(', '.join(prot.get('ec_numbers') or []))}</div>
      <div><b>Length:</b> {esc(prot.get('sequence_length'))} aa</div>
      <div><b>Sequence SHA256:</b> <code>{esc((prot.get('sequence_hash') or '')[:16])}...</code></div>
    </div>
    <div class="card">
      <h3>Structure &amp; Assembly</h3>
      <div><b>Source:</b> {esc(struct.get('structure_source'))}</div>
      <div><b>ID / Chain:</b> {esc(struct.get('structure_id'))} : {esc(struct.get('selected_chain'))}</div>
      <div><b>Context:</b> {esc(struct.get('assembly_type'))}</div>
      <div><b>Resolution / pLDDT:</b> {esc(struct.get('resolution_angstrom'))} Å / {esc(struct.get('plddt_mean'))}</div>
      <div><b>File SHA256:</b> <code>{esc((struct.get('file_sha256') or '')[:16])}...</code></div>
    </div>
    <div class="card">
      <h3>Model Versions</h3>
      <div><b>SPURS:</b> <code>70cbb99af5c (cyclization9/SPURS)</code></div>
      <div><b>ThermoMPNN:</b> <code>370f76ec2bd (thermoMPNN_default.pt)</code></div>
      <div><b>Preprocessing:</b> <code>{esc(payload.get('preprocessing_version'))}</code></div>
      <div><b>Conformal Mode:</b> <code>cluster_single_rep_90 (M=19 coarse)</code></div>
    </div>
  </div>
  <h2>Candidate Results { '(Top 50 Displayed)' if is_scan else '' }</h2>
  <table>
    <thead>
      <tr>
        <th>Mutation</th><th>SPURS ΔΔG</th><th>ThermoMPNN ΔΔG</th><th>|Disagreement|</th>
        <th>Evidence / OOD</th><th>Catalytic Band</th><th>Interface Risk</th><th>Prioritization</th>
      </tr>
    </thead>
    <tbody>{rows_html}</tbody>
  </table>
  {failed_note}
  <h3>Attributions &amp; Citations</h3>
  <ul>{citations_li}</ul>
</body>
</html>"""
