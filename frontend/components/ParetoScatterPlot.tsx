"use client";

import React, { useState } from "react";
import type { ScanCandidateRow } from "@/lib/types";

interface ParetoScatterPlotProps {
  rows: ScanCandidateRow[];
  selectedMutation: string | null;
  onSelect: (row: ScanCandidateRow) => void;
}

export default function ParetoScatterPlot({ rows, selectedMutation, onSelect }: ParetoScatterPlotProps) {
  const [yAxisMode, setYAxisMode] = useState<"clearance" | "disagreement">("clearance");

  const valid = rows
    .filter((r) => Number.isFinite(r.conservative_ddg_kcal_mol))
    .slice(0, 400);

  if (valid.length === 0) {
    return (
      <div className="panel muted">
        No plottable candidates available for the scatter trade-off view.
      </div>
    );
  }

  const w = 680;
  const h = 300;
  const pad = { top: 20, right: 24, bottom: 42, left: 56 };

  const xVals = valid.map((r) => r.conservative_ddg_kcal_mol);
  const yVals = valid.map((r) =>
    yAxisMode === "clearance" ? (r.functional_clearance_angstrom ?? 20) : (r.abs_disagreement_kcal_mol ?? 0)
  );

  const xMin = Math.min(-2.5, ...xVals) - 0.15;
  const xMax = Math.max(1.5, ...xVals) + 0.15;
  const yMin = 0;
  const yMax = yAxisMode === "clearance" ? 21 : Math.max(1.5, ...yVals) + 0.1;

  const toX = (v: number) => pad.left + ((v - xMin) / Math.max(1e-6, xMax - xMin)) * (w - pad.left - pad.right);
  const toY = (v: number) => h - pad.bottom - ((v - yMin) / Math.max(1e-6, yMax - yMin)) * (h - pad.top - pad.bottom);

  const zeroX = toX(0);
  const stabX = toX(-0.5);

  return (
    <div className="panel">
      <div className="flex-between" style={{ marginBottom: "0.5rem", flexWrap: "wrap", gap: "0.5rem" }}>
        <div>
          <strong>Trade-Off &amp; Pareto Frontier Plot</strong>{" "}
          <span className="muted" style={{ fontSize: "0.85rem" }}>
            (click any point to inspect residue in Mol*)
          </span>
        </div>
        <div style={{ display: "flex", gap: "0.4rem" }}>
          <button
            type="button"
            className={`btn btn-sm ${yAxisMode === "clearance" ? "btn-primary" : "btn-secondary"}`}
            onClick={() => setYAxisMode("clearance")}
          >
            Y: Functional Clearance (Å)
          </button>
          <button
            type="button"
            className={`btn btn-sm ${yAxisMode === "disagreement" ? "btn-primary" : "btn-secondary"}`}
            onClick={() => setYAxisMode("disagreement")}
          >
            Y: Model Disagreement (kcal/mol)
          </button>
        </div>
      </div>

      <svg
        viewBox={`0 0 ${w} ${h}`}
        style={{ width: "100%", height: "auto", maxHeight: "320px", display: "block" }}
        role="img"
        aria-label="Scatter plot comparing predicted conservative ΔΔG stability against functional clearance or inter-model disagreement"
      >
        <rect x={pad.left} y={pad.top} width={w - pad.left - pad.right} height={h - pad.top - pad.bottom} fill="#f8fafc" stroke="#cbd5e1" />

        {/* Reference lines at 0 and -0.5 kcal/mol */}
        <line x1={stabX} y1={pad.top} x2={stabX} y2={h - pad.bottom} stroke="#059669" strokeDasharray="4 4" />
        <text x={stabX + 3} y={pad.top + 12} fontSize="10" fill="#047857">-0.5 stab</text>
        <line x1={zeroX} y1={pad.top} x2={zeroX} y2={h - pad.bottom} stroke="#94a3b8" strokeDasharray="2 3" />

        {yAxisMode === "clearance" && (
          <>
            <line x1={pad.left} y1={toY(5)} x2={w - pad.right} y2={toY(5)} stroke="#dc2626" strokeDasharray="4 3" />
            <text x={pad.left + 6} y={toY(5) - 4} fontSize="10" fill="#b91c1c">5 Å hazard cutoff</text>
          </>
        )}

        {valid.map((r) => {
          const cx = toX(r.conservative_ddg_kcal_mol);
          const cy = toY(yAxisMode === "clearance" ? (r.functional_clearance_angstrom ?? 20) : (r.abs_disagreement_kcal_mol ?? 0));
          const isSel = selectedMutation === r.mutation;
          const fill = r.pareto_optimal
            ? "#0284c7"
            : r.abstain_insufficient_evidence
            ? "#94a3b8"
            : r.heuristic_distance_band === "Direct overlap" || r.heuristic_distance_band === "< 5 Å"
            ? "#dc2626"
            : "#475569";
          return (
            <circle
              key={r.mutation}
              cx={cx}
              cy={cy}
              r={isSel ? 6.5 : r.pareto_optimal ? 5 : 3.4}
              fill={fill}
              fillOpacity={r.abstain_insufficient_evidence ? 0.45 : 0.85}
              stroke={isSel ? "#111827" : r.pareto_optimal ? "#0c4a6e" : "none"}
              strokeWidth={isSel ? 2 : 1.2}
              style={{ cursor: "pointer" }}
              onClick={() => onSelect(r)}
            >
              <title>
                {`${r.mutation} | SPURS: ${r.pred_spurs?.toFixed(2) ?? "—"} | ThermoMPNN: ${r.pred_thermompnn?.toFixed(2) ?? "—"} | Disagreement: ${r.abs_disagreement_kcal_mol ?? "—"} | Band: ${r.heuristic_distance_band}${r.pareto_optimal ? " | Pareto Rank #1" : ""}`}
              </title>
            </circle>
          );
        })}

        <text x={(pad.left + w - pad.right) / 2} y={h - 10} textAnchor="middle" fontSize="11" fill="#334155">
          Conservative ΔΔG = max(SPURS, ThermoMPNN) (kcal/mol; more negative = more stabilizing)
        </text>
        <text
          x={16}
          y={(pad.top + h - pad.bottom) / 2}
          textAnchor="middle"
          fontSize="11"
          fill="#334155"
          transform={`rotate(-90 16 ${(pad.top + h - pad.bottom) / 2})`}
        >
          {yAxisMode === "clearance" ? "Functional Clearance (Å)" : "|SPURS - ThermoMPNN| (kcal/mol)"}
        </text>
      </svg>

      <div style={{ display: "flex", gap: "1rem", fontSize: "0.8rem", marginTop: "0.4rem", flexWrap: "wrap" }}>
        <span><span className="dot" style={{ background: "#0284c7" }} /> Pareto Frontier (Rank #1)</span>
        <span><span className="dot" style={{ background: "#dc2626" }} /> Direct / &lt; 5 Å Functional Proximity</span>
        <span><span className="dot" style={{ background: "#475569" }} /> Other Valid Candidate</span>
        <span><span className="dot" style={{ background: "#94a3b8" }} /> Insufficient Evidence (Abstained)</span>
      </div>
    </div>
  );
}
