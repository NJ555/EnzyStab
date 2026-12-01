"use client";

import React from "react";
import MolstarViewer from "@/components/MolstarViewer";
import { CONFORMAL_NOTE, formatNumber } from "@/lib/constants";
import type { ScanCandidateRow, ScanResultsResponse, SinglePredictionResponse } from "@/lib/types";

interface MutationDetailPanelProps {
  singleResult: SinglePredictionResponse | null;
  scanCandidate: ScanCandidateRow | null;
  scanMeta: ScanResultsResponse | null;
}

export default function MutationDetailPanel({
  singleResult,
  scanCandidate,
  scanMeta,
}: MutationDetailPanelProps) {
  if (!singleResult && !scanCandidate) {
    return (
      <div className="panel muted">
        Select a candidate row from the Results Dashboard or submit a single mutation on Screen 3 to inspect 3D
        structural context in Mol*, side-by-side predictors, and functional proximity evidence.
      </div>
    );
  }

  // Normalize either SinglePredictionResponse or selected ScanCandidateRow cleanly
  const isSingle = Boolean(singleResult && (!scanCandidate || singleResult.mutation.submitted_notation === scanCandidate.mutation));

  if (isSingle && singleResult) {
    const sp = singleResult.predictions_by_model?.spurs as Record<string, unknown> | undefined;
    const th = (singleResult.predictions_by_model?.thermompnn || singleResult.prediction) as Record<string, unknown> | undefined;
    const desc = singleResult.structural_descriptors as Record<string, unknown>;
    const cat = singleResult.catalytic_context;
    const unc = singleResult.uncertainty;

    return (
      <div className="grid-2" style={{ alignItems: "start" }}>
        <div>
          <MolstarViewer
            structureSource={singleResult.structure.structure_source}
            structureId={singleResult.structure.structure_id}
            selectedChain={singleResult.mutation.chain_id || singleResult.structure.selected_chain}
            authSeqId={singleResult.mutation.auth_seq_id}
            assemblyType={singleResult.structure.assembly_type}
            mutationLabel={singleResult.mutation.submitted_notation}
            catalyticBand={cat.heuristic_distance_band}
            ligandDist={cat.min_distance_to_ligand_or_metal_angstrom}
            interfaceFlag={cat.possible_oligomer_interface_risk}
          />
        </div>

        <div>
          <div className="panel">
            <div className="flex-between">
              <h3 style={{ margin: 0 }}>
                Mutation <span className="mono">{singleResult.mutation.submitted_notation}</span>
              </h3>
              <span
                className={`badge ${
                  unc.ood.evidence_status === "sufficient"
                    ? "badge-ok"
                    : unc.ood.evidence_status === "caution"
                    ? "badge-warn"
                    : "badge-danger"
                }`}
              >
                {unc.ood.evidence_status}
              </span>
            </div>
            <p className="muted" style={{ fontSize: "0.85rem", margin: "0.4rem 0" }}>
              Numbering: <code>{singleResult.mutation.numbering_reference}</code> · Canonical pos{" "}
              <code>{singleResult.mutation.canonical_pos ?? "—"}</code> · Chain/Auth{" "}
              <code>
                {singleResult.mutation.chain_id}:{singleResult.mutation.auth_seq_id}
                {singleResult.mutation.ins_code}
              </code>
            </p>

            {/* Side-by-Side Predictors (Gate E policy: no forced consensus) */}
            <div className="grid-2" style={{ marginTop: "0.75rem" }}>
              <div className="panel" style={{ marginBottom: 0, background: "#f8fafc" }}>
                <strong>SPURS</strong>
                <div style={{ fontSize: "1.2rem", fontWeight: 700, marginTop: "0.2rem" }}>
                  {sp ? `${formatNumber(Number(sp.ddg_enzystab_kcal_mol), 3)} kcal/mol` : "Not run / Blocked"}
                </div>
                {sp && (
                  <>
                    <span className="badge badge-info">{String(sp.stability_class)}</span>
                    {unc.conformal_intervals?.spurs && (
                      <div className="muted" style={{ fontSize: "0.78rem", marginTop: "0.3rem" }}>
                        90% exploratory interval: [{unc.conformal_intervals.spurs.lower_kcal_mol},{" "}
                        {unc.conformal_intervals.spurs.upper_kcal_mol}]
                      </div>
                    )}
                  </>
                )}
              </div>

              <div className="panel" style={{ marginBottom: 0, background: "#f8fafc" }}>
                <strong>ThermoMPNN</strong>
                <div style={{ fontSize: "1.2rem", fontWeight: 700, marginTop: "0.2rem" }}>
                  {th ? `${formatNumber(Number(th.ddg_enzystab_kcal_mol), 3)} kcal/mol` : "Not run / Blocked"}
                </div>
                {th && (
                  <>
                    <span className="badge badge-info">{String(th.stability_class)}</span>
                    {unc.conformal_intervals?.thermompnn && (
                      <div className="muted" style={{ fontSize: "0.78rem", marginTop: "0.3rem" }}>
                        90% exploratory interval: [{unc.conformal_intervals.thermompnn.lower_kcal_mol},{" "}
                        {unc.conformal_intervals.thermompnn.upper_kcal_mol}]
                      </div>
                    )}
                  </>
                )}
              </div>
            </div>

            <div style={{ marginTop: "0.75rem", fontSize: "0.86rem" }}>
              <strong>Model Disagreement:</strong>{" "}
              <span className="mono">{formatNumber(unc.disagreement.abs_disagreement_kcal_mol, 3)} kcal/mol</span> (
              {unc.disagreement.directional_agreement})
              <div className="muted" style={{ fontSize: "0.78rem", marginTop: "0.25rem" }}>
                {CONFORMAL_NOTE}
              </div>
              {unc.ood.reasons.length > 0 && (
                <div style={{ marginTop: "0.4rem" }}>
                  <strong>OOD / Abstention Basis:</strong>{" "}
                  <span className="mono">{unc.ood.reasons.join("; ")}</span>
                </div>
              )}
            </div>
          </div>

          <div className="panel">
            <h4 style={{ marginTop: 0 }}>Biotite Structural &amp; Functional Context</h4>
            <div className="grid-2" style={{ fontSize: "0.84rem" }}>
              <div><b>rSASA (chain / assembly):</b> {formatNumber(desc.rsasa_chain as number, 3)} / {formatNumber(desc.rsasa_assembly as number, 3)}</div>
              <div><b>Interface ΔrSASA:</b> {formatNumber(desc.delta_rsasa_interface as number, 3)}</div>
              <div><b>8 Å Contacts (intra / inter):</b> {String(desc.local_contacts_8a_intra ?? "—")} / {String(desc.local_contacts_8a_inter ?? "—")}</div>
              <div><b>Secondary Structure:</b> {String(desc.secondary_structure ?? "—")}</div>
              <div><b>ΔVolume / ΔHydropathy:</b> {formatNumber(desc.delta_volume_a3 as number, 1)} Å³ / {formatNumber(desc.delta_hydropathy as number, 2)}</div>
              <div><b>Metal/Cofactor Dist:</b> {formatNumber(cat.min_distance_to_ligand_or_metal_angstrom, 2)} Å</div>
            </div>

            <div style={{ marginTop: "0.75rem" }}>
              <strong>Catalytic Annotations ({cat.annotations_found_count}):</strong>{" "}
              <span className="badge badge-neutral">{cat.heuristic_distance_band}</span>
              {cat.no_annotation_note && (
                <p className="muted" style={{ fontSize: "0.82rem", marginTop: "0.35rem" }}>
                  {cat.no_annotation_note}
                </p>
              )}
              {cat.annotations.length > 0 && (
                <ul style={{ fontSize: "0.82rem", paddingLeft: "1.1rem", marginTop: "0.4rem" }}>
                  {cat.annotations.slice(0, 6).map((a, idx) => (
                    <li key={idx}>
                      <b>{a.source}</b> ({a.evidence_category}
                      {a.evidence_tier ? `, ${a.evidence_tier}` : ""}) pos {a.canonical_pos}: {a.feature_type} —{" "}
                      {a.description} ({a.min_heavy_atom_distance_angstrom ?? "—"} Å)
                    </li>
                  ))}
                </ul>
              )}
            </div>

            <div style={{ marginTop: "0.7rem", fontSize: "0.84rem" }}>
              <strong>Triage Notes (PRD §9.3):</strong>
              <ul style={{ margin: "0.3rem 0", paddingLeft: "1.1rem" }}>
                {unc.triage_tags.map((t, i) => (
                  <li key={i}>{t}</li>
                ))}
              </ul>
            </div>
          </div>
        </div>
      </div>
    );
  }

  // Scan row detail view
  const r = scanCandidate!;
  return (
    <div className="grid-2" style={{ alignItems: "start" }}>
      <div>
        <MolstarViewer
          structureSource={r.structure_source}
          structureId={r.structure_id}
          selectedChain={r.selected_chain}
          authSeqId={r.auth_seq_id}
          assemblyType={scanMeta?.structure.assembly_type || "unknown"}
          mutationLabel={r.mutation}
          catalyticBand={r.heuristic_distance_band}
          ligandDist={r.min_dist_metal_or_cofactor_angstrom}
          interfaceFlag={r.possible_oligomer_interface_flag}
        />
      </div>

      <div>
        <div className="panel">
          <div className="flex-between">
            <h3 style={{ margin: 0 }}>
              Candidate <span className="mono">{r.mutation}</span>
            </h3>
            <span
              className={`badge ${
                r.evidence_status === "sufficient"
                  ? "badge-ok"
                  : r.evidence_status === "caution"
                  ? "badge-warn"
                  : "badge-danger"
              }`}
            >
              {r.evidence_status}
            </span>
          </div>
          <p className="muted" style={{ fontSize: "0.84rem" }}>
            Input pos <code>{r.position_1idx}</code> · Canonical pos <code>{r.canonical_pos ?? "—"}</code> · PDB Auth{" "}
            <code>
              {r.selected_chain}:{r.auth_seq_id}
              {r.ins_code || ""}
            </code>{" "}
            · Pareto Rank <b>#{r.pareto_rank}</b>
          </p>

          <div className="grid-2" style={{ marginTop: "0.65rem" }}>
            <div className="panel" style={{ marginBottom: 0, background: "#f8fafc" }}>
              <strong>SPURS</strong>
              <div style={{ fontSize: "1.15rem", fontWeight: 700 }}>{formatNumber(r.pred_spurs, 3)} kcal/mol</div>
              <span className="badge badge-info">{r.spurs_class || "—"}</span>
              <div className="muted" style={{ fontSize: "0.76rem", marginTop: "0.25rem" }}>
                90% exploratory: [{formatNumber(r.spurs_ci90_lower, 2)}, {formatNumber(r.spurs_ci90_upper, 2)}]
              </div>
            </div>
            <div className="panel" style={{ marginBottom: 0, background: "#f8fafc" }}>
              <strong>ThermoMPNN</strong>
              <div style={{ fontSize: "1.15rem", fontWeight: 700 }}>{formatNumber(r.pred_thermompnn, 3)} kcal/mol</div>
              <span className="badge badge-info">{r.thermompnn_class || "—"}</span>
              <div className="muted" style={{ fontSize: "0.76rem", marginTop: "0.25rem" }}>
                90% exploratory: [{formatNumber(r.thermompnn_ci90_lower, 2)}, {formatNumber(r.thermompnn_ci90_upper, 2)}]
              </div>
            </div>
          </div>

          <div style={{ marginTop: "0.75rem", fontSize: "0.85rem" }}>
            <div><b>Inter-Model Disagreement:</b> {formatNumber(r.abs_disagreement_kcal_mol, 3)} kcal/mol ({r.directional_agreement})</div>
            <div><b>Nearest Train Seq ID / ESM-2 Cos Dist:</b> {formatNumber(r.nearest_train_seq_id, 2)} / {formatNumber(r.esm2_cosine_dist, 4)}</div>
            {r.ood_reasons && <div><b>OOD Reasons:</b> <span className="mono">{r.ood_reasons}</span></div>}
            <div className="muted" style={{ fontSize: "0.77rem", marginTop: "0.25rem" }}>{CONFORMAL_NOTE}</div>
          </div>
        </div>

        <div className="panel" style={{ fontSize: "0.85rem" }}>
          <h4 style={{ marginTop: 0 }}>Measured Biotite Descriptors &amp; Risk Context</h4>
          <div className="grid-2">
            <div><b>rSASA (chain / assembly):</b> {formatNumber(r.rsasa_chain, 3)} / {formatNumber(r.rsasa_assembly, 3)}</div>
            <div><b>Interface ΔrSASA:</b> {formatNumber(r.delta_rsasa_interface, 3)} ({r.possible_oligomer_interface_flag ? "Interface" : "Non-interface"})</div>
            <div><b>8 Å Contacts (intra / inter):</b> {r.local_contacts_8a_intra ?? "—"} / {r.local_contacts_8a_inter ?? "—"}</div>
            <div><b>Secondary Structure / pLDDT:</b> {r.secondary_structure || "—"} / {formatNumber(r.local_plddt, 1)}</div>
            <div><b>Catalytic Band:</b> {r.heuristic_distance_band}</div>
            <div><b>M-CSA Curated Dist:</b> {formatNumber(r.min_dist_curated_mcsa_angstrom, 2)} Å</div>
            <div><b>UniProt Curated Dist:</b> {formatNumber(r.min_dist_uniprot_curated_angstrom, 2)} Å</div>
            <div><b>Metal / Cofactor Dist:</b> {formatNumber(r.min_dist_metal_or_cofactor_angstrom, 2)} Å</div>
          </div>
          {r.heuristic_distance_band === "No mapped annotation" && (
            <p className="muted" style={{ marginTop: "0.5rem" }}>
              No mapped annotation found for this enzyme; absence of annotation does NOT indicate confirmed absence of
              catalytic relevance.
            </p>
          )}
          <div style={{ marginTop: "0.6rem" }}>
            <strong>Triage Tags:</strong> {r.triage_tags}
          </div>
        </div>
      </div>
    </div>
  );
}
