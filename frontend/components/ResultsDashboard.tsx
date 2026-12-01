"use client";

import React, { useMemo, useState } from "react";
import ParetoScatterPlot from "@/components/ParetoScatterPlot";
import { reportDownloadUrl } from "@/lib/api";
import { formatNumber, METRIC_GLOSSARY } from "@/lib/constants";
import type { PrioritizationView, ScanCandidateRow, ScanResultsResponse } from "@/lib/types";

interface ResultsDashboardProps {
  scanData: ScanResultsResponse | null;
  view: PrioritizationView;
  onChangeView: (view: PrioritizationView) => void;
  selectedRow: ScanCandidateRow | null;
  onInspectRow: (row: ScanCandidateRow) => void;
}

export default function ResultsDashboard({
  scanData,
  view,
  onChangeView,
  selectedRow,
  onInspectRow,
}: ResultsDashboardProps) {
  const [classFilter, setClassFilter] = useState<string>("all");
  const [evidenceFilter, setEvidenceFilter] = useState<string>("all");
  const [bandFilter, setBandFilter] = useState<string>("all");
  const [interfaceOnly, setInterfaceOnly] = useState<boolean>(false);
  const [paretoOnly, setParetoOnly] = useState<boolean>(false);
  const [maxDisagreement, setMaxDisagreement] = useState<string>("");
  const [searchMut, setSearchMut] = useState<string>("");
  const [sortCol, setSortCol] = useState<"default" | "spurs" | "thermompnn" | "disagreement">("default");

  const filteredRows = useMemo(() => {
    const rows = scanData?.results || [];
    const maxDis = maxDisagreement.trim() ? Number(maxDisagreement) : null;
    const q = searchMut.trim().toUpperCase();

    const f = rows.filter((r) => {
      if (classFilter === "both_stabilizing" && r.directional_agreement !== "both_stabilizing") return false;
      if (classFilter === "spurs_stab" && (r.pred_spurs === null || r.pred_spurs >= -0.5)) return false;
      if (classFilter === "thermo_stab" && (r.pred_thermompnn === null || r.pred_thermompnn >= -0.5)) return false;
      if (evidenceFilter !== "all" && r.evidence_status !== evidenceFilter) return false;
      if (bandFilter !== "all" && r.heuristic_distance_band !== bandFilter) return false;
      if (interfaceOnly && !r.possible_oligomer_interface_flag) return false;
      if (paretoOnly && !r.pareto_optimal) return false;
      if (maxDis !== null && Number.isFinite(maxDis) && (r.abs_disagreement_kcal_mol ?? 99) > maxDis) return false;
      if (q && !r.mutation.toUpperCase().includes(q)) return false;
      return true;
    });

    if (sortCol === "spurs") {
      return [...f].sort((a, b) => (a.pred_spurs ?? 99) - (b.pred_spurs ?? 99));
    }
    if (sortCol === "thermompnn") {
      return [...f].sort((a, b) => (a.pred_thermompnn ?? 99) - (b.pred_thermompnn ?? 99));
    }
    if (sortCol === "disagreement") {
      return [...f].sort((a, b) => (a.abs_disagreement_kcal_mol ?? 99) - (b.abs_disagreement_kcal_mol ?? 99));
    }
    return f;
  }, [scanData, classFilter, evidenceFilter, bandFilter, interfaceOnly, paretoOnly, maxDisagreement, searchMut, sortCol]);

  if (!scanData) {
    return (
      <div className="panel muted">
        No multi-variant scan loaded yet. Launch an Offline Demo enzyme on Screen 1 or submit a scan on Screen 3.
      </div>
    );
  }

  return (
    <div>
      {/* Header & Exports */}
      <div className="panel">
        <div className="flex-between" style={{ flexWrap: "wrap", gap: "0.75rem" }}>
          <div>
            <h2 style={{ margin: "0 0 0.25rem 0", fontSize: "1.15rem" }}>
              Results Dashboard — {scanData.protein.protein_name || scanData.protein.uniprot_accession || "Enzyme"}
            </h2>
            <div style={{ display: "flex", gap: "0.45rem", flexWrap: "wrap", alignItems: "center" }}>
              <span className="badge badge-info">Job: {scanData.job_id}</span>
              {scanData.from_offline_demo_fixture && <span className="badge badge-ok">Offline Demo Fixture</span>}
              <span className="badge badge-neutral">
                {scanData.completed_variants} / {scanData.total_variants} variants
              </span>
              {scanData.failed_variants > 0 && (
                <span className="badge badge-warn">{scanData.failed_variants} unmapped/failed explicitly tracked</span>
              )}
              <span className="badge badge-neutral">
                Structure: {scanData.structure.structure_source} ({scanData.structure.structure_id})
              </span>
            </div>
          </div>

          <div style={{ display: "flex", gap: "0.45rem", flexWrap: "wrap" }}>
            <a className="btn btn-secondary btn-sm" href={reportDownloadUrl(scanData.job_id, "csv")} download>
              Export CSV
            </a>
            <a className="btn btn-secondary btn-sm" href={reportDownloadUrl(scanData.job_id, "json")} download>
              Export JSON
            </a>
            <a
              className="btn btn-primary btn-sm"
              href={reportDownloadUrl(scanData.job_id, "html")}
              target="_blank"
              rel="noreferrer"
            >
              Open HTML Report
            </a>
          </div>
        </div>

        {/* PRD §9.2 Default Prioritization Views */}
        <div style={{ display: "flex", gap: "0.5rem", marginTop: "0.85rem", flexWrap: "wrap", alignItems: "center" }}>
          <strong style={{ fontSize: "0.86rem" }}>Prioritization View (PRD §9.2):</strong>
          <button
            type="button"
            className={`btn btn-sm ${view === "pareto_frontier" ? "btn-primary" : "btn-secondary"}`}
            onClick={() => onChangeView("pareto_frontier")}
          >
            Risk-Aware Pareto Frontier
          </button>
          <button
            type="button"
            className={`btn btn-sm ${view === "stability_first" ? "btn-primary" : "btn-secondary"}`}
            onClick={() => onChangeView("stability_first")}
          >
            Stability-First
          </button>
          <button
            type="button"
            className={`btn btn-sm ${view === "evidence_first" ? "btn-primary" : "btn-secondary"}`}
            onClick={() => onChangeView("evidence_first")}
          >
            Evidence-First
          </button>
        </div>
      </div>

      {/* Pareto Scatter Plot */}
      <ParetoScatterPlot
        rows={filteredRows}
        selectedMutation={selectedRow?.mutation ?? null}
        onSelect={onInspectRow}
      />

      {/* Multi-Criteria Filters (FR-11) */}
      <div className="panel">
        <div className="grid-3">
          <div>
            <label htmlFor="flt-class">Stability Class</label>
            <select id="flt-class" value={classFilter} onChange={(e) => setClassFilter(e.target.value)}>
              <option value="all">All stability classes</option>
              <option value="both_stabilizing">Consensus Stabilizing (both &lt; -0.5)</option>
              <option value="spurs_stab">SPURS Stabilizing (&lt; -0.5)</option>
              <option value="thermo_stab">ThermoMPNN Stabilizing (&lt; -0.5)</option>
            </select>
          </div>
          <div>
            <label htmlFor="flt-ev">Evidence / OOD Status</label>
            <select id="flt-ev" value={evidenceFilter} onChange={(e) => setEvidenceFilter(e.target.value)}>
              <option value="all">All evidence statuses</option>
              <option value="sufficient">Sufficient evidence only</option>
              <option value="caution">Caution (e.g. OOD novel cluster / low pLDDT)</option>
              <option value="insufficient_evidence">Insufficient evidence (abstained)</option>
            </select>
          </div>
          <div>
            <label htmlFor="flt-band">Catalytic Distance Band</label>
            <select id="flt-band" value={bandFilter} onChange={(e) => setBandFilter(e.target.value)}>
              <option value="all">All catalytic bands</option>
              <option value="> 8 Å">&gt; 8 Å (farther from mapped sites)</option>
              <option value="5–8 Å">5–8 Å (moderate proximity)</option>
              <option value="< 5 Å">&lt; 5 Å (near functional site)</option>
              <option value="Direct overlap">Direct overlap</option>
              <option value="No mapped annotation">No mapped annotation</option>
            </select>
          </div>
          <div>
            <label htmlFor="flt-dis">Max |Disagreement| (kcal/mol)</label>
            <input
              id="flt-dis"
              type="number"
              step="0.05"
              placeholder="e.g. 0.50"
              value={maxDisagreement}
              onChange={(e) => setMaxDisagreement(e.target.value)}
            />
          </div>
          <div>
            <label htmlFor="flt-mut">Filter Mutation Text</label>
            <input
              id="flt-mut"
              type="text"
              placeholder="e.g. C54T or D101"
              value={searchMut}
              onChange={(e) => setSearchMut(e.target.value)}
            />
          </div>
          <div>
            <label htmlFor="flt-sort">Column Sort Override</label>
            <select id="flt-sort" value={sortCol} onChange={(e) => setSortCol(e.target.value as typeof sortCol)}>
              <option value="default">Active View Order ({view})</option>
              <option value="spurs">SPURS ΔΔG (lowest first)</option>
              <option value="thermompnn">ThermoMPNN ΔΔG (lowest first)</option>
              <option value="disagreement">Smallest |Disagreement|</option>
            </select>
          </div>
        </div>

        <div style={{ display: "flex", gap: "1rem", marginTop: "0.75rem", flexWrap: "wrap", alignItems: "center" }}>
          <label style={{ display: "inline-flex", alignItems: "center", gap: "0.35rem", margin: 0, cursor: "pointer" }}>
            <input type="checkbox" checked={paretoOnly} onChange={(e) => setParetoOnly(e.target.checked)} style={{ width: "auto" }} />
            Pareto Rank #1 Only
          </label>
          <label style={{ display: "inline-flex", alignItems: "center", gap: "0.35rem", margin: 0, cursor: "pointer" }}>
            <input type="checkbox" checked={interfaceOnly} onChange={(e) => setInterfaceOnly(e.target.checked)} style={{ width: "auto" }} />
            Oligomer Interface Sites Only (ΔrSASA &gt; 0.1)
          </label>
          <span className="muted" style={{ fontSize: "0.85rem" }}>
            Showing {filteredRows.length} of {scanData.results.length} loaded rows
          </span>
        </div>
      </div>

      {/* Multi-Dimension Table */}
      <div className="panel" style={{ padding: 0 }}>
        <div className="table-scroll">
          <table>
            <thead>
              <tr>
                <th>Mutation</th>
                <th>
                  <span className="glossary-tip" title={METRIC_GLOSSARY.ddg}>SPURS ΔΔG (±CI90)</span>
                </th>
                <th>
                  <span className="glossary-tip" title={METRIC_GLOSSARY.ddg}>ThermoMPNN ΔΔG (±CI90)</span>
                </th>
                <th>
                  <span className="glossary-tip" title={METRIC_GLOSSARY.disagreement}>|Disagreement|</span>
                </th>
                <th>
                  <span className="glossary-tip" title={METRIC_GLOSSARY.ood}>Evidence / OOD</span>
                </th>
                <th>
                  <span className="glossary-tip" title={METRIC_GLOSSARY.catalytic}>Catalytic &amp; Metal Risk</span>
                </th>
                <th>
                  <span className="glossary-tip" title={METRIC_GLOSSARY.interface}>Oligomer Interface</span>
                </th>
                <th>
                  <span className="glossary-tip" title={METRIC_GLOSSARY.pareto}>Pareto</span>
                </th>
                <th>Action</th>
              </tr>
            </thead>
            <tbody>
              {filteredRows.slice(0, 200).map((r) => (
                <tr
                  key={r.mutation}
                  style={{
                    background: selectedRow?.mutation === r.mutation ? "#e0f2fe" : undefined,
                  }}
                >
                  <td>
                    <strong className="mono">{r.mutation}</strong>
                    <div className="muted" style={{ fontSize: "0.75rem" }}>
                      {r.selected_chain}:{r.auth_seq_id}{r.ins_code || ""}
                    </div>
                  </td>
                  <td>
                    <span className="mono">{formatNumber(r.pred_spurs, 3)}</span>{" "}
                    <span
                      className={`badge ${
                        r.spurs_class === "Stabilizing"
                          ? "badge-ok"
                          : r.spurs_class === "Destabilizing"
                          ? "badge-danger"
                          : "badge-neutral"
                      }`}
                    >
                      {r.spurs_class || "—"}
                    </span>
                    <div className="muted" style={{ fontSize: "0.72rem" }}>
                      [{formatNumber(r.spurs_ci90_lower, 2)}, {formatNumber(r.spurs_ci90_upper, 2)}]
                    </div>
                  </td>
                  <td>
                    <span className="mono">{formatNumber(r.pred_thermompnn, 3)}</span>{" "}
                    <span
                      className={`badge ${
                        r.thermompnn_class === "Stabilizing"
                          ? "badge-ok"
                          : r.thermompnn_class === "Destabilizing"
                          ? "badge-danger"
                          : "badge-neutral"
                      }`}
                    >
                      {r.thermompnn_class || "—"}
                    </span>
                    <div className="muted" style={{ fontSize: "0.72rem" }}>
                      [{formatNumber(r.thermompnn_ci90_lower, 2)}, {formatNumber(r.thermompnn_ci90_upper, 2)}]
                    </div>
                  </td>
                  <td>
                    <span className="mono">{formatNumber(r.abs_disagreement_kcal_mol, 3)}</span>
                    <div className="muted" style={{ fontSize: "0.74rem" }}>
                      {r.directional_agreement}
                    </div>
                  </td>
                  <td>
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
                    {r.local_plddt !== null && (
                      <div className="muted" style={{ fontSize: "0.72rem" }}>pLDDT: {formatNumber(r.local_plddt, 1)}</div>
                    )}
                  </td>
                  <td>
                    <span
                      className={`badge ${
                        r.heuristic_distance_band === "Direct overlap" || r.heuristic_distance_band === "< 5 Å"
                          ? "badge-danger"
                          : r.heuristic_distance_band === "5–8 Å"
                          ? "badge-warn"
                          : "badge-neutral"
                      }`}
                    >
                      {r.heuristic_distance_band}
                    </span>
                    {r.min_dist_metal_or_cofactor_angstrom !== null && (
                      <div className="muted" style={{ fontSize: "0.72rem" }}>
                        Ligand/Metal: {formatNumber(r.min_dist_metal_or_cofactor_angstrom, 2)} Å
                      </div>
                    )}
                  </td>
                  <td>
                    {r.possible_oligomer_interface_flag ? (
                      <span className="badge badge-warn">
                        Interface (Δ{formatNumber(r.delta_rsasa_interface, 2)})
                      </span>
                    ) : (
                      <span className="muted">No (Δ{formatNumber(r.delta_rsasa_interface, 2)})</span>
                    )}
                  </td>
                  <td>
                    {r.pareto_optimal ? (
                      <span className="badge badge-info">Rank #1</span>
                    ) : (
                      <span className="muted">Rank {r.pareto_rank}</span>
                    )}
                  </td>
                  <td>
                    <button type="button" className="btn btn-secondary btn-sm" onClick={() => onInspectRow(r)}>
                      Inspect 3D
                    </button>
                  </td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
      </div>
    </div>
  );
}
