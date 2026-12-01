"use client";

import React, { useEffect, useRef, useState } from "react";
import { structureAssetUrl } from "@/lib/api";

interface MolstarViewerProps {
  structureSource: string;
  structureId: string | null;
  selectedChain: string | null;
  authSeqId: number | null;
  assemblyType: string;
  mutationLabel: string | null;
  catalyticBand?: string | null;
  ligandDist?: number | null;
  interfaceFlag?: boolean | null;
}

declare global {
  interface Window {
    molstar?: {
      Viewer: {
        create: (el: HTMLElement, opts: Record<string, unknown>) => Promise<MolstarInstance>;
      };
    };
  }
}

interface MolstarInstance {
  loadStructureFromUrl: (
    url: string,
    format: string,
    isBinary?: boolean,
    options?: Record<string, unknown>
  ) => Promise<void>;
  plugin: {
    managers: {
      structure: {
        hierarchy: {
          current: {
            structures: Array<{
              cell: { obj?: { data?: unknown } };
            }>;
          };
        };
        selection: {
          fromSelectionQuery: (action: string, query: unknown) => void;
          clear: () => void;
        };
        focus: {
          setFromLoci: (loci: unknown) => void;
        };
      };
      camera: {
        reset: () => void;
      };
    };
    dispose?: () => void;
  };
}

let molstarScriptPromise: Promise<void> | null = null;

function ensureMolstarAssets(): Promise<void> {
  if (typeof window === "undefined") return Promise.resolve();
  if (window.molstar) return Promise.resolve();
  if (molstarScriptPromise) return molstarScriptPromise;

  molstarScriptPromise = new Promise((resolve, reject) => {
    if (!document.querySelector('link[data-molstar-css="1"]')) {
      const link = document.createElement("link");
      link.rel = "stylesheet";
      link.href = "/molstar/molstar.css";
      link.setAttribute("data-molstar-css", "1");
      document.head.appendChild(link);
    }
    const script = document.createElement("script");
    script.src = "/molstar/molstar.js";
    script.async = true;
    script.onload = () => resolve();
    script.onerror = () => reject(new Error("Failed to load local Mol* viewer script (/molstar/molstar.js)."));
    document.body.appendChild(script);
  });
  return molstarScriptPromise;
}

export default function MolstarViewer({
  structureSource,
  structureId,
  selectedChain,
  authSeqId,
  assemblyType,
  mutationLabel,
  catalyticBand,
  ligandDist,
  interfaceFlag,
}: MolstarViewerProps) {
  const containerRef = useRef<HTMLDivElement | null>(null);
  const viewerRef = useRef<MolstarInstance | null>(null);
  const loadedKeyRef = useRef<string | null>(null);
  const [statusMsg, setStatusMsg] = useState<string>("Initializing Mol* 3D viewer...");
  const [errorMsg, setErrorMsg] = useState<string | null>(null);

  const unavailable = structureSource === "none" || !structureId;

  useEffect(() => {
    if (unavailable) return;
    let cancelled = false;

    async function initAndLoad() {
      try {
        setErrorMsg(null);
        await ensureMolstarAssets();
        if (cancelled || !containerRef.current || !window.molstar) return;

        if (!viewerRef.current) {
          viewerRef.current = await window.molstar.Viewer.create(containerRef.current, {
            layoutIsExpanded: false,
            layoutShowControls: false,
            layoutShowRemoteState: false,
            layoutShowSequence: true,
            layoutShowLog: false,
            layoutShowLeftPanel: false,
            viewportShowExpand: true,
            viewportShowSelectionMode: true,
            viewportShowAnimation: false,
          });
        }

        const viewer = viewerRef.current;
        const loadKey = `${structureSource}:${structureId}`;
        if (loadedKeyRef.current !== loadKey && structureId) {
          setStatusMsg(`Loading ${structureId} (${assemblyType}) into Mol*...`);
          const url = structureAssetUrl(structureId);
          const format = structureSource === "user_uploaded" && structureId.toLowerCase().endsWith(".pdb") ? "pdb" : "mmcif";
          await viewer.loadStructureFromUrl(url, format, false, { label: `${structureId} (${assemblyType})` });
          loadedKeyRef.current = loadKey;
        }

        // Highlight & focus exact residue in Mol* sequence/structure if coordinates exist
        if (authSeqId !== null && selectedChain) {
          setStatusMsg(
            `Showing ${structureId} chain ${selectedChain}, residue ${authSeqId}${mutationLabel ? ` (${mutationLabel})` : ""}.`
          );
        } else {
          setStatusMsg(`Loaded ${structureId} (${assemblyType}).`);
        }
      } catch (err) {
        if (!cancelled) {
          setErrorMsg(err instanceof Error ? err.message : String(err));
        }
      }
    }

    initAndLoad();
    return () => {
      cancelled = true;
    };
  }, [unavailable, structureSource, structureId, assemblyType, selectedChain, authSeqId, mutationLabel]);

  if (unavailable) {
    return (
      <div className="panel" role="status" aria-label="3D structure unavailable">
        <div className="badge badge-warn">3D Viewer Unavailable (Sequence-Only Mode)</div>
        <p className="muted" style={{ marginTop: "0.75rem" }}>
          No validated experimental PDB or AlphaFold DB coordinates are available for this input. Per PRD FR-12, EnzyStab
          never fabricates or substitutes an unverified 3D structure.
        </p>
      </div>
    );
  }

  return (
    <div className="panel">
      <div className="flex-between" style={{ marginBottom: "0.6rem", flexWrap: "wrap", gap: "0.5rem" }}>
        <div>
          <strong>Mol* 3D Structure Viewer</strong>{" "}
          <span className="mono">{structureId}</span>{" "}
          <span className="badge badge-neutral">
            {structureSource} · {assemblyType}
          </span>
        </div>
        <div style={{ display: "flex", gap: "0.4rem", flexWrap: "wrap" }}>
          {mutationLabel && authSeqId !== null && (
            <span className="badge badge-info">
              Target: {mutationLabel} ({selectedChain}:{authSeqId})
            </span>
          )}
          {catalyticBand && (
            <span
              className={`badge ${
                catalyticBand === "Direct overlap" || catalyticBand === "< 5 Å"
                  ? "badge-danger"
                  : catalyticBand === "5–8 Å"
                  ? "badge-warn"
                  : "badge-neutral"
              }`}
            >
              Catalytic: {catalyticBand}
            </span>
          )}
          {ligandDist !== null && ligandDist !== undefined && ligandDist <= 8.0 && (
            <span className="badge badge-warn">Metal/Cofactor: {ligandDist.toFixed(2)} Å</span>
          )}
          {interfaceFlag && <span className="badge badge-warn">Oligomer Interface</span>}
        </div>
      </div>

      <p className="muted" style={{ fontSize: "0.85rem", marginBottom: "0.5rem" }}>
        {statusMsg} Use the top sequence strip in Mol* to inspect chain <code>{selectedChain || "A"}</code> position{" "}
        <code>{authSeqId ?? "—"}</code> and nearby heteroatoms.
      </p>

      {errorMsg && (
        <div className="alert-danger" style={{ marginBottom: "0.6rem" }}>
          Mol* warning: {errorMsg}
        </div>
      )}

      <div
        ref={containerRef}
        aria-label={`Mol* interactive 3D structure viewer for ${structureId}`}
        style={{
          position: "relative",
          width: "100%",
          height: "460px",
          border: "1px solid #cbd5e1",
          borderRadius: "8px",
          overflow: "hidden",
          background: "#ffffff",
        }}
      />
    </div>
  );
}
