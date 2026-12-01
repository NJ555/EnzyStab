"use client";

import React, { useCallback, useEffect, useMemo, useState } from "react";
import MutationDetailPanel from "@/components/MutationDetailPanel";
import ResultsDashboard from "@/components/ResultsDashboard";
import {
  getHealth,
  getJobResults,
  getJobStatus,
  listDemos,
  listJobHistory,
  listModels,
  loadDemoFixture,
  reportDownloadUrl,
  resolveProtein,
  runSinglePrediction,
  submitScanJob,
  uploadStructureFile,
} from "@/lib/api";
import { formatNumber, SIGN_CONVENTION_NOTE, STABILITY_DISCLAIMER } from "@/lib/constants";
import type {
  DemoFixture,
  HealthInfo,
  InputType,
  JobHistoryResponse,
  ModelInfo,
  NumberingReference,
  PrioritizationView,
  ResolvedProteinResponse,
  ScanCandidateRow,
  ScanResultsResponse,
  SinglePredictionResponse,
} from "@/lib/types";

type ScreenTab = "start" | "resolve" | "mutate" | "results" | "detail" | "history";

const EXAMPLE_FASTA =
  ">P00720_T4_Lysozyme\nMNIFEMLRIDEGLRLKIYKDTEGYYTIGIGHLLTKSPSLNAAKSELDKAIGRNTNGVITKDEAEKLFNQDVDAAVRGILRNAKLKPVYDSLDAVRRAALINMVFQMGETGVAGFTNSLRMLQQKRWDEAAVNLAKSRWYNQTPNRAKRVITTFRTGTWDAYKNL";

export default function EnzyStabPage() {
  const [tab, setTab] = useState<ScreenTab>("start");
  const [health, setHealth] = useState<HealthInfo | null>(null);
  const [models, setModels] = useState<ModelInfo[]>([]);
  const [demos, setDemos] = useState<DemoFixture[]>([]);
  const [history, setHistory] = useState<JobHistoryResponse | null>(null);
  const [busy, setBusy] = useState<string | null>(null);
  const [errorMsg, setErrorMsg] = useState<string | null>(null);

  // Screen 1 inputs
  const [inputType, setInputType] = useState<InputType>("uniprot");
  const [inputValue, setInputValue] = useState<string>("P00720");
  const [preferredChain, setPreferredChain] = useState<string>("");
  const [uploadId, setUploadId] = useState<string | undefined>(undefined);
  const [uploadLabel, setUploadLabel] = useState<string | null>(null);

  // Screen 2 resolved protein
  const [resolved, setResolved] = useState<ResolvedProteinResponse | null>(null);

  // Screen 3 mutation & scan controls
  const [numberingRef, setNumberingRef] = useState<NumberingReference>("input_sequence");
  const [singleMut, setSingleMut] = useState<string>("T157I");
  const [authChain, setAuthChain] = useState<string>("A");
  const [authSeqId, setAuthSeqId] = useState<string>("157");
  const [insCode, setInsCode] = useState<string>("");
  const [scanMode, setScanMode] = useState<"site_saturation" | "range" | "full_chain">("site_saturation");
  const [scanPos, setScanPos] = useState<string>("157");
  const [rangeStart, setRangeStart] = useState<string>("150");
  const [rangeEnd, setRangeEnd] = useState<string>("160");
  const [modelMode, setModelMode] = useState<"both" | "thermompnn" | "spurs">("both");

  // Active job & results
  const [activeJobId, setActiveJobId] = useState<string | null>(null);
  const [activeJobProgress, setActiveJobProgress] = useState<{ status: string; pct: number; msg?: string | null } | null>(null);
  const [view, setView] = useState<PrioritizationView>("pareto_frontier");
  const [scanResults, setScanResults] = useState<ScanResultsResponse | null>(null);
  const [selectedCandidate, setSelectedCandidate] = useState<ScanCandidateRow | null>(null);
  const [singleResult, setSingleResult] = useState<SinglePredictionResponse | null>(null);

  const refreshMetadata = useCallback(async () => {
    try {
      const [h, m, d, hist] = await Promise.all([getHealth(), listModels(), listDemos(), listJobHistory()]);
      setHealth(h);
      setModels(m);
      setDemos(d.fixtures || []);
      setHistory(hist);
    } catch {
      // Initial load may run before backend starts
    }
  }, []);

  useEffect(() => {
    refreshMetadata();
  }, [refreshMetadata]);

  // Poll SQLite WAL job progress when a queued/running job is active
  useEffect(() => {
    if (!activeJobId) return;
    if (activeJobProgress?.status === "completed" || activeJobProgress?.status === "failed" || activeJobProgress?.status === "blocked") {
      return;
    }
    const timer = setInterval(async () => {
      try {
        const st = await getJobStatus(activeJobId);
        setActiveJobProgress({ status: st.queue_status, pct: st.progress_pct, msg: st.error_message });
        if (st.queue_status === "completed") {
          const res = await getJobResults(activeJobId, view);
          setScanResults(res);
          setSelectedCandidate(res.results?.[0] || null);
          setTab("results");
          refreshMetadata();
        }
      } catch {
        // retry on next tick
      }
    }, 1200);
    return () => clearInterval(timer);
  }, [activeJobId, activeJobProgress?.status, view, refreshMetadata]);

  async function handleFileUpload(e: React.ChangeEvent<HTMLInputElement>) {
    const file = e.target.files?.[0];
    if (!file) return;
    setErrorMsg(null);
    setBusy("Uploading and validating PDB/mmCIF structure...");
    try {
      const up = await uploadStructureFile(file);
      setUploadId(up.upload_id);
      setUploadLabel(`${up.filename} (${Math.round(up.size_bytes / 1024)} KB, SHA256 ${up.file_sha256.slice(0, 10)})`);
    } catch (err) {
      setErrorMsg(err instanceof Error ? err.message : String(err));
    } finally {
      setBusy(null);
    }
  }

  async function handleResolve() {
    setErrorMsg(null);
    setBusy("Resolving sequence, biological assembly, and functional annotations...");
    try {
      const res = await resolveProtein({
        input_type: inputType,
        value: inputValue,
        preferred_chain: preferredChain.trim() || undefined,
        upload_id: uploadId,
      });
      setResolved(res);
      setAuthChain(res.structure.selected_chain || "A");
      setTab("resolve");
    } catch (err) {
      setErrorMsg(err instanceof Error ? err.message : String(err));
    } finally {
      setBusy(null);
    }
  }

  async function handleLaunchDemo(acc: string) {
    setErrorMsg(null);
    setBusy(`Loading Offline Demo Fixture ${acc}...`);
    try {
      const loaded = await loadDemoFixture(acc);
      setActiveJobId(loaded.job_id);
      setActiveJobProgress({ status: "completed", pct: 100 });
      const res = await getJobResults(loaded.job_id, view);
      setScanResults(res);
      setSelectedCandidate(res.results?.[0] || null);
      // Also populate Screen 2 resolved context cleanly from cache
      resolveProtein({ input_type: "uniprot", value: acc }).then(setResolved).catch(() => {});
      setTab("results");
      refreshMetadata();
    } catch (err) {
      setErrorMsg(err instanceof Error ? err.message : String(err));
    } finally {
      setBusy(null);
    }
  }

  async function handleRunSingle() {
    setErrorMsg(null);
    setBusy("Running SPURS + ThermoMPNN single-mutation analysis...");
    try {
      const res = await runSinglePrediction({
        input_type: inputType,
        value: inputValue,
        mutation: singleMut.trim(),
        numbering_reference: numberingRef,
        chain_id: authChain.trim() || resolved?.structure.selected_chain || undefined,
        auth_seq_id: numberingRef === "pdb_author" ? Number(authSeqId) : undefined,
        ins_code: numberingRef === "pdb_author" ? insCode.trim() : "",
        upload_id: uploadId,
        model_name: modelMode,
      });
      setSingleResult(res);
      setSelectedCandidate(null);
      setTab("detail");
      refreshMetadata();
    } catch (err) {
      setErrorMsg(err instanceof Error ? err.message : String(err));
    } finally {
      setBusy(null);
    }
  }

  async function handleSubmitScan() {
    setErrorMsg(null);
    setBusy("Submitting persistent scan job to SQLite WAL queue...");
    try {
      const res = await submitScanJob({
        input_type: inputType,
        value: inputValue,
        scan_mode: scanMode,
        numbering_reference: numberingRef,
        position: scanMode === "site_saturation" ? Number(scanPos) : undefined,
        start_pos: scanMode === "range" ? Number(rangeStart) : undefined,
        end_pos: scanMode === "range" ? Number(rangeEnd) : undefined,
        chain_id: authChain.trim() || resolved?.structure.selected_chain || undefined,
        auth_seq_id: numberingRef === "pdb_author" ? Number(scanPos) : undefined,
        ins_code: insCode.trim(),
        upload_id: uploadId,
        model_mode: modelMode,
      });
      setActiveJobId(res.job_id);
      setActiveJobProgress({ status: res.queue_status, pct: 0, msg: res.error_message });
      refreshMetadata();
    } catch (err) {
      setErrorMsg(err instanceof Error ? err.message : String(err));
    } finally {
      setBusy(null);
    }
  }

  async function handleChangeView(nextView: PrioritizationView) {
    setView(nextView);
    if (!scanResults) return;
    try {
      const res = await getJobResults(scanResults.job_id, nextView);
      setScanResults(res);
    } catch (err) {
      setErrorMsg(err instanceof Error ? err.message : String(err));
    }
  }

  // Live residue preview for Screen 3 validation guidance
  const mappingPreview = useMemo(() => {
    if (!resolved) return null;
    const rows = resolved.mapping_residues || [];
    if (numberingRef === "pdb_author") {
      const aid = Number(authSeqId);
      return rows.find(
        (r) =>
          r.chain_id === (authChain || resolved.structure.selected_chain) &&
          r.auth_seq_id === aid &&
          (r.ins_code || "") === insCode.trim()
      );
    }
    const m = singleMut.trim().toUpperCase().match(/^([A-Z])(\d+)([A-Z])$/);
    const pos = m ? Number(m[2]) : Number(scanPos);
    if (!Number.isFinite(pos)) return null;
    return numberingRef === "canonical_uniprot"
      ? rows.find((r) => r.canonical_pos === pos)
      : rows.find((r) => r.input_pos === pos);
  }, [resolved, numberingRef, singleMut, scanPos, authChain, authSeqId, insCode]);

  const variantCountEstimate = useMemo(() => {
    const seqLen = resolved?.protein.normalized_sequence.length || 0;
    if (scanMode === "site_saturation") return 19;
    if (scanMode === "range") {
      const s = Number(rangeStart) || 1;
      const e = Number(rangeEnd) || seqLen || 1;
      return Math.max(0, e - s + 1) * 19;
    }
    return seqLen * 19;
  }, [scanMode, rangeStart, rangeEnd, resolved]);

  return (
    <div>
      <header className="topbar">
        <div className="container flex-between" style={{ padding: 0, flexWrap: "wrap", gap: "0.75rem" }}>
          <div>
            <h1 style={{ margin: 0, fontSize: "1.35rem" }}>EnzyStab V1 — Enzyme Stability Intelligence</h1>
            <div style={{ fontSize: "0.84rem", color: "#cbd5e1" }}>
              Side-by-side normalized SPURS + ThermoMPNN predictions with cluster conformal intervals, OOD checks &amp; catalytic/assembly context.
            </div>
          </div>
          <div style={{ display: "flex", gap: "0.5rem", flexWrap: "wrap" }}>
            <span className={`badge ${health?.status === "ok" ? "badge-ok" : "badge-warn"}`}>
              API: {health?.status === "ok" ? "Online" : "Connecting..."}
            </span>
            <span className="badge badge-info">
              SQLite WAL: {health?.sqlite_wal_enabled ? "Active" : "Checking"}
            </span>
            {health?.offline_demo && <span className="badge badge-ok">Offline Demo Mode</span>}
          </div>
        </div>
      </header>

      <div className="disclaimer-bar" role="alert">
        <strong>Scientific Integrity Notice:</strong> {STABILITY_DISCLAIMER} &nbsp;|&nbsp;{" "}
        <span>{SIGN_CONVENTION_NOTE}</span>
      </div>

      <main className="container">
        {/* 6-Screen PRD §10.1 Navigation Tabs */}
        <nav className="tabs" aria-label="EnzyStab analysis workflow screens">
          {[
            ["start", "1. Analysis Start & Demo"],
            ["resolve", "2. Protein & Structure"],
            ["mutate", "3. Mutation & Scan"],
            ["results", "4. Results Dashboard"],
            ["detail", "5. 3D Mol* & Detail"],
            ["history", "6. History & Reports"],
          ].map(([id, label]) => (
            <button
              key={id}
              type="button"
              className={`tab-btn ${tab === id ? "active" : ""}`}
              onClick={() => setTab(id as ScreenTab)}
            >
              {label}
            </button>
          ))}
        </nav>

        {busy && <div className="alert-info" style={{ marginBottom: "1rem" }}>{busy}</div>}
        {errorMsg && <div className="alert-danger" style={{ marginBottom: "1rem" }}>Error: {errorMsg}</div>}

        {/* SCREEN 1: HOME / ANALYSIS START & OFFLINE DEMO PACK */}
        {tab === "start" && (
          <div className="grid-2" style={{ alignItems: "start" }}>
            <section className="panel">
              <h2 style={{ marginTop: 0 }}>Start New Enzyme Stability Analysis</h2>
              <p className="muted" style={{ fontSize: "0.9rem" }}>
                EnzyStab benchmarks general stability predictors (SPURS &amp; ThermoMPNN) with enzyme biological
                assemblies, M-CSA/UniProt annotations, and cluster-calibrated uncertainty.
              </p>

              <div style={{ marginBottom: "0.75rem" }}>
                <label htmlFor="inp-type">Input Type</label>
                <select
                  id="inp-type"
                  value={inputType}
                  onChange={(e) => {
                    const next = e.target.value as InputType;
                    setInputType(next);
                    if (next === "fasta") setInputValue(EXAMPLE_FASTA);
                    else if (next === "uniprot") setInputValue("P00720");
                    else setInputValue("2LZM");
                  }}
                >
                  <option value="uniprot">UniProt Accession (e.g. P00720, P9WGE7, P00918)</option>
                  <option value="pdb">RCSB PDB ID (e.g. 2LZM, 1IDS, 1JLV)</option>
                  <option value="fasta">FASTA / Amino-Acid Sequence</option>
                </select>
              </div>

              <div style={{ marginBottom: "0.75rem" }}>
                <label htmlFor="inp-val">Sequence or Identifier</label>
                {inputType === "fasta" ? (
                  <textarea id="inp-val" rows={5} value={inputValue} onChange={(e) => setInputValue(e.target.value)} />
                ) : (
                  <input id="inp-val" type="text" value={inputValue} onChange={(e) => setInputValue(e.target.value)} />
                )}
              </div>

              <div className="grid-2" style={{ marginBottom: "0.75rem" }}>
                <div>
                  <label htmlFor="inp-chain">Preferred Chain (optional)</label>
                  <input
                    id="inp-chain"
                    type="text"
                    placeholder="e.g. A"
                    value={preferredChain}
                    onChange={(e) => setPreferredChain(e.target.value)}
                  />
                </div>
                <div>
                  <label htmlFor="inp-upload">Optional PDB / mmCIF Upload (max 50 MB)</label>
                  <input id="inp-upload" type="file" accept=".pdb,.cif,.mmcif" onChange={handleFileUpload} />
                </div>
              </div>
              {uploadLabel && (
                <div className="badge badge-ok" style={{ marginBottom: "0.75rem" }}>
                  Uploaded: {uploadLabel}
                </div>
              )}

              <div style={{ display: "flex", gap: "0.6rem", flexWrap: "wrap" }}>
                <button type="button" className="btn btn-primary" onClick={handleResolve} disabled={Boolean(busy)}>
                  Resolve Protein &amp; Structure →
                </button>
              </div>
            </section>

            <section className="panel">
              <h2 style={{ marginTop: 0 }}>Offline Demo Fixture Pack (EC 1 – EC 4)</h2>
              <p className="muted" style={{ fontSize: "0.88rem" }}>
                License-cleared precomputed saturation scans (wwPDB CC0, UniProt/AFDB CC BY 4.0, M-CSA curated sites,
                MIT predictor outputs — zero raw FireProtDB/ThermoMutDB redistribution). Loads cleanly offline.
              </p>
              <div style={{ display: "flex", flexDirection: "column", gap: "0.65rem" }}>
                {demos.map((d) => (
                  <div key={d.uniprot_accession} className="panel" style={{ marginBottom: 0, background: "#f8fafc" }}>
                    <div className="flex-between" style={{ gap: "0.5rem", flexWrap: "wrap" }}>
                      <div>
                        <strong>{d.uniprot_accession}</strong> ·{" "}
                        <span className="badge badge-info">{d.ec_top_class}</span>{" "}
                        <span className="badge badge-neutral">
                          {d.structure_source} ({d.structure_id})
                        </span>
                      </div>
                      <button
                        type="button"
                        className="btn btn-primary btn-sm"
                        onClick={() => handleLaunchDemo(d.uniprot_accession)}
                        disabled={Boolean(busy)}
                      >
                        Load Instant Scan ({d.total_variants} muts)
                      </button>
                    </div>
                    <div style={{ fontSize: "0.84rem", marginTop: "0.3rem" }}>{d.description}</div>
                    <div className="muted" style={{ fontSize: "0.77rem", marginTop: "0.15rem" }}>
                      {d.protein_name} ({d.sequence_length} aa) · {d.pareto_optimal_count} Pareto Rank #1 candidates · Nearest train seq ID:{" "}
                      <code>{d.nearest_train_seq_id.toFixed(2)}</code>
                    </div>
                  </div>
                ))}
                {demos.length === 0 && (
                  <div className="muted">Demo fixtures not detected yet (check backend `/api/v1/demos`).</div>
                )}
              </div>
            </section>
          </div>
        )}

        {/* SCREEN 2: PROTEIN RESOLUTION & MAPPING */}
        {tab === "resolve" && (
          <div>
            {!resolved ? (
              <div className="panel muted">Resolve a protein on Screen 1 first to inspect structure and residue mappings.</div>
            ) : (
              <div className="grid-2" style={{ alignItems: "start" }}>
                <section className="panel">
                  <h2 style={{ marginTop: 0 }}>Protein &amp; Sequence Validation</h2>
                  <div style={{ fontSize: "0.9rem", display: "grid", gap: "0.35rem" }}>
                    <div><b>Name:</b> {resolved.protein.protein_name || "Unannotated FASTA"}</div>
                    <div><b>UniProt Accession:</b> {resolved.protein.uniprot_accession || "None"}</div>
                    <div><b>Organism:</b> {resolved.protein.organism || "Unknown"}</div>
                    <div><b>EC Number(s):</b> {resolved.protein.ec_numbers.join(", ") || "Unresolved"}</div>
                    <div><b>Sequence Length:</b> {resolved.protein.normalized_sequence.length} aa</div>
                    <div><b>Sequence SHA256:</b> <code>{resolved.protein.sequence_hash.slice(0, 20)}...</code></div>
                  </div>
                  <div style={{ marginTop: "0.75rem" }}>
                    <label>Normalized Sequence Preview</label>
                    <textarea
                      readOnly
                      rows={3}
                      className="mono"
                      value={resolved.protein.normalized_sequence}
                    />
                  </div>
                  <div style={{ marginTop: "0.75rem", display: "flex", gap: "0.5rem" }}>
                    <button type="button" className="btn btn-primary" onClick={() => setTab("mutate")}>
                      Confirm Mapping &amp; Configure Mutations →
                    </button>
                  </div>
                </section>

                <section className="panel">
                  <h2 style={{ marginTop: 0 }}>Structure, Assembly &amp; Ligand Provenance</h2>
                  <div style={{ fontSize: "0.9rem", display: "grid", gap: "0.35rem" }}>
                    <div>
                      <b>Structure Source:</b>{" "}
                      <span className="badge badge-info">{resolved.structure.structure_source}</span>{" "}
                      <span className="mono">{resolved.structure.structure_id || "none"}</span>
                    </div>
                    <div><b>Context:</b> <code>{resolved.structure.assembly_type}</code> · Chain <code>{resolved.structure.selected_chain || "—"}</code> (Available: {resolved.structure.available_chains.join(", ") || "—"})</div>
                    <div><b>Resolution / Mean pLDDT:</b> {formatNumber(resolved.structure.resolution_angstrom, 2)} Å / {formatNumber(resolved.structure.plddt_mean, 1)}</div>
                    <div>
                      <b>Sequence-to-Structure Mapping:</b>{" "}
                      <span className={`badge ${resolved.mapping.mapping_status === "OK" ? "badge-ok" : "badge-danger"}`}>
                        {resolved.mapping.mapping_status}
                      </span>{" "}
                      (Identity {(resolved.mapping.alignment_identity * 100).toFixed(1)}%, Coverage{" "}
                      {(resolved.mapping.alignment_coverage * 100).toFixed(1)}%)
                    </div>
                    <div><b>M-CSA / UniProt Annotations:</b> {resolved.annotation_counts.mcsa_curated_residues} M-CSA curated, {resolved.annotation_counts.uniprot_functional_positions} UniProt features</div>
                    <div>
                      <b>Biological Ligands / Metals:</b>{" "}
                      {resolved.ligand_context.functional_hetatms.length > 0
                        ? resolved.ligand_context.functional_hetatms.map((h) => `${h.res_name}(${h.chain_id}:${h.auth_seq_id}, ${h.category})`).join(", ")
                        : "None"}
                      {" "}· <span className="muted">{resolved.ligand_context.ignored_water_or_additives} water/buffer/additive entities ignored</span>
                    </div>
                    <div className="muted" style={{ fontSize: "0.8rem", marginTop: "0.3rem" }}>
                      {resolved.provenance.structure_license} {resolved.provenance.uniprot_license || ""}
                    </div>
                  </div>
                </section>
              </div>
            )}
          </div>
        )}

        {/* SCREEN 3: MUTATION SELECTION & SCAN QUEUE LAUNCH */}
        {tab === "mutate" && (
          <div className="grid-2" style={{ alignItems: "start" }}>
            <section className="panel">
              <h2 style={{ marginTop: 0 }}>Numbering Reference &amp; Predictor Selection</h2>
              <div style={{ marginBottom: "0.75rem" }}>
                <label htmlFor="num-ref">Numbering Reference Selector (PRD §5.1, FR-03)</label>
                <select
                  id="num-ref"
                  value={numberingRef}
                  onChange={(e) => setNumberingRef(e.target.value as NumberingReference)}
                >
                  <option value="input_sequence">Input Sequence (1-based submitted sequence index)</option>
                  <option value="canonical_uniprot">Canonical UniProt Position</option>
                  <option value="pdb_author">PDB Author Numbering (Chain + auth_seq_id + ins_code)</option>
                </select>
              </div>

              {numberingRef === "pdb_author" && (
                <div className="grid-3" style={{ marginBottom: "0.75rem" }}>
                  <div>
                    <label htmlFor="auth-ch">Chain ID</label>
                    <input id="auth-ch" type="text" value={authChain} onChange={(e) => setAuthChain(e.target.value)} />
                  </div>
                  <div>
                    <label htmlFor="auth-id">auth_seq_id</label>
                    <input id="auth-id" type="number" value={authSeqId} onChange={(e) => setAuthSeqId(e.target.value)} />
                  </div>
                  <div>
                    <label htmlFor="auth-ins">Insertion Code</label>
                    <input id="auth-ins" type="text" placeholder="blank" value={insCode} onChange={(e) => setInsCode(e.target.value)} />
                  </div>
                </div>
              )}

              <div style={{ marginBottom: "0.75rem" }}>
                <label htmlFor="mod-mode">Predictors</label>
                <select id="mod-mode" value={modelMode} onChange={(e) => setModelMode(e.target.value as typeof modelMode)}>
                  <option value="both">SPURS + ThermoMPNN Side-by-Side (V1 Default)</option>
                  <option value="thermompnn">ThermoMPNN Only (~14× faster on CPU)</option>
                  <option value="spurs">SPURS Only</option>
                </select>
              </div>

              {mappingPreview && (
                <div className="alert-info" style={{ fontSize: "0.84rem" }}>
                  <strong>Live Coordinate Preview:</strong> Input <code>{mappingPreview.input_aa}{mappingPreview.input_pos}</code>{" "}
                  → Canonical <code>{mappingPreview.canonical_pos ?? "—"}</code> → PDB{" "}
                  <code>{mappingPreview.chain_id}:{mappingPreview.auth_seq_id}{mappingPreview.ins_code}</code> (WT in PDB:{" "}
                  <code>{mappingPreview.struct_aa || "missing"}</code>, Has Coords:{" "}
                  <b>{mappingPreview.has_coordinates ? "Yes" : "No (will flag/block)"}</b>)
                </div>
              )}
            </section>

            <section className="panel">
              <h2 style={{ marginTop: 0 }}>Run Single Mutation or Persistent Scan</h2>
              <div style={{ borderBottom: "1px solid #e2e8f0", paddingBottom: "0.85rem", marginBottom: "0.85rem" }}>
                <label htmlFor="single-mut">Single Mutation (e.g. T157I or A50V)</label>
                <div style={{ display: "flex", gap: "0.5rem" }}>
                  <input id="single-mut" type="text" value={singleMut} onChange={(e) => setSingleMut(e.target.value)} />
                  <button type="button" className="btn btn-primary" onClick={handleRunSingle} disabled={Boolean(busy)}>
                    Predict Single
                  </button>
                </div>
              </div>

              <div>
                <label htmlFor="scan-mode">Background Scan Mode (SQLite WAL Worker)</label>
                <select id="scan-mode" value={scanMode} onChange={(e) => setScanMode(e.target.value as typeof scanMode)}>
                  <option value="site_saturation">Site Saturation (19 substitutions at 1 position)</option>
                  <option value="range">Position Range Scan</option>
                  <option value="full_chain">Full-Chain Saturation Scan</option>
                </select>

                {scanMode === "site_saturation" && (
                  <div style={{ marginTop: "0.55rem" }}>
                    <label htmlFor="scan-pos">Target Position ({numberingRef})</label>
                    <input id="scan-pos" type="number" value={scanPos} onChange={(e) => setScanPos(e.target.value)} />
                  </div>
                )}
                {scanMode === "range" && (
                  <div className="grid-2" style={{ marginTop: "0.55rem" }}>
                    <div>
                      <label htmlFor="rng-s">Start Position</label>
                      <input id="rng-s" type="number" value={rangeStart} onChange={(e) => setRangeStart(e.target.value)} />
                    </div>
                    <div>
                      <label htmlFor="rng-e">End Position</label>
                      <input id="rng-e" type="number" value={rangeEnd} onChange={(e) => setRangeEnd(e.target.value)} />
                    </div>
                  </div>
                )}

                <p className="muted" style={{ fontSize: "0.82rem", marginTop: "0.55rem" }}>
                  Estimated variants: <b>{variantCountEstimate}</b> · Runs asynchronously in{" "}
                  <code>backend/app/workers/scan_worker.py</code>.
                </p>

                <button type="button" className="btn btn-primary" onClick={handleSubmitScan} disabled={Boolean(busy)}>
                  Enqueue Scan Job (HTTP 202)
                </button>

                {activeJobId && activeJobProgress && (
                  <div className="alert-info" style={{ marginTop: "0.75rem" }}>
                    <strong>Active Job <code>{activeJobId}</code>:</strong> Status <b>{activeJobProgress.status}</b> ({activeJobProgress.pct.toFixed(0)}%)
                    {activeJobProgress.msg && <div>{activeJobProgress.msg}</div>}
                  </div>
                )}
              </div>
            </section>
          </div>
        )}

        {/* SCREEN 4: RESULTS DASHBOARD */}
        {tab === "results" && (
          <ResultsDashboard
            scanData={scanResults}
            view={view}
            onChangeView={handleChangeView}
            selectedRow={selectedCandidate}
            onInspectRow={(row) => {
              setSelectedCandidate(row);
              setTab("detail");
            }}
          />
        )}

        {/* SCREEN 5: MUTATION DETAIL & MOL* 3D VIEWER */}
        {tab === "detail" && (
          <MutationDetailPanel
            singleResult={singleResult}
            scanCandidate={selectedCandidate}
            scanMeta={scanResults}
          />
        )}

        {/* SCREEN 6: RUN HISTORY & REPRODUCIBILITY MANIFEST */}
        {tab === "history" && (
          <div>
            <section className="panel">
              <div className="flex-between">
                <h2 style={{ margin: 0 }}>Run History &amp; Reproducibility Manifest (SQLite WAL)</h2>
                <button type="button" className="btn btn-secondary btn-sm" onClick={refreshMetadata}>
                  Refresh
                </button>
              </div>

              <h3 style={{ marginTop: "1rem", fontSize: "1rem" }}>Active Model Governance</h3>
              <div className="grid-2">
                {models.map((m) => (
                  <div key={m.name} className="panel" style={{ marginBottom: 0, background: "#f8fafc", fontSize: "0.85rem" }}>
                    <b>{m.name}</b> · <code>{m.version}</code> · <span className="badge badge-neutral">{m.license}</span>
                    <div className="muted">{m.exposure_note}</div>
                  </div>
                ))}
              </div>

              <h3 style={{ marginTop: "1rem", fontSize: "1rem" }}>Queued &amp; Completed Scan Jobs</h3>
              <div className="table-scroll">
                <table>
                  <thead>
                    <tr>
                      <th>Job ID</th>
                      <th>Type</th>
                      <th>Protein / Structure</th>
                      <th>Status</th>
                      <th>Variants (Completed / Failed)</th>
                      <th>Actions &amp; Exports</th>
                    </tr>
                  </thead>
                  <tbody>
                    {(history?.scan_jobs || []).map((j) => (
                      <tr key={j.job_id}>
                        <td className="mono">{j.job_id}</td>
                        <td>{j.job_type}</td>
                        <td>{j.uniprot_accession || "FASTA"} · {j.structure_id || "—"}:{j.chain_id || "—"}</td>
                        <td>
                          <span className={`badge ${j.queue_status === "completed" ? "badge-ok" : j.queue_status === "failed" || j.queue_status === "blocked" ? "badge-danger" : "badge-info"}`}>
                            {j.queue_status} ({j.progress_pct.toFixed(0)}%)
                          </span>
                        </td>
                        <td>{j.completed_variants} / {j.failed_variants} (of {j.total_variants})</td>
                        <td style={{ display: "flex", gap: "0.35rem", flexWrap: "wrap" }}>
                          {j.queue_status === "completed" && (
                            <>
                              <button
                                type="button"
                                className="btn btn-secondary btn-sm"
                                onClick={async () => {
                                  const res = await getJobResults(j.job_id, view);
                                  setScanResults(res);
                                  setSelectedCandidate(res.results?.[0] || null);
                                  setTab("results");
                                }}
                              >
                                View
                              </button>
                              <a className="btn btn-secondary btn-sm" href={reportDownloadUrl(j.job_id, "csv")} download>CSV</a>
                              <a className="btn btn-secondary btn-sm" href={reportDownloadUrl(j.job_id, "json")} download>JSON</a>
                              <a className="btn btn-secondary btn-sm" href={reportDownloadUrl(j.job_id, "html")} target="_blank" rel="noreferrer">HTML</a>
                            </>
                          )}
                        </td>
                      </tr>
                    ))}
                  </tbody>
                </table>
              </div>

              <h3 style={{ marginTop: "1.1rem", fontSize: "1rem" }}>Single-Mutation Runs</h3>
              <div className="table-scroll">
                <table>
                  <thead>
                    <tr>
                      <th>Run ID</th>
                      <th>Mutation</th>
                      <th>Protein / Structure</th>
                      <th>Primary ΔΔG (kcal/mol)</th>
                      <th>Status</th>
                      <th>Reports</th>
                    </tr>
                  </thead>
                  <tbody>
                    {(history?.single_runs || []).map((r) => (
                      <tr key={r.run_id}>
                        <td className="mono">{r.run_id}</td>
                        <td><b>{r.submitted_mutation}</b> ({r.numbering_reference})</td>
                        <td>{r.uniprot_accession || "FASTA"} · {r.structure_id || "none"}</td>
                        <td className="mono">{formatNumber(r.ddg_enzystab_kcal_mol, 3)} ({r.stability_class || "—"})</td>
                        <td>{r.status} {r.cache_hit ? "(cache hit)" : ""}</td>
                        <td style={{ display: "flex", gap: "0.35rem" }}>
                          <a className="btn btn-secondary btn-sm" href={reportDownloadUrl(r.run_id, "csv")} download>CSV</a>
                          <a className="btn btn-secondary btn-sm" href={reportDownloadUrl(r.run_id, "json")} download>JSON</a>
                          <a className="btn btn-secondary btn-sm" href={reportDownloadUrl(r.run_id, "html")} target="_blank" rel="noreferrer">HTML</a>
                        </td>
                      </tr>
                    ))}
                  </tbody>
                </table>
              </div>
            </section>
          </div>
        )}
      </main>
    </div>
  );
}
