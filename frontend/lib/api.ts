import type {
  DemoFixture,
  HealthInfo,
  InputType,
  JobHistoryResponse,
  ModelInfo,
  NumberingReference,
  PrioritizationView,
  ResolvedProteinResponse,
  ScanResultsResponse,
  SinglePredictionResponse,
} from "./types";

async function apiJson<T>(path: string, init?: RequestInit): Promise<T> {
  const resp = await fetch(path, {
    ...init,
    headers: {
      "Content-Type": "application/json",
      ...(init?.headers || {}),
    },
  });
  if (!resp.ok) {
    let detail = `HTTP ${resp.status}`;
    try {
      const errBody = await resp.json();
      detail = errBody.detail || detail;
    } catch {
      // keep status text
    }
    throw new Error(detail);
  }
  return (await resp.json()) as T;
}

export async function getHealth(): Promise<HealthInfo> {
  return apiJson<HealthInfo>("/api/v1/health");
}

export async function listModels(): Promise<ModelInfo[]> {
  return apiJson<ModelInfo[]>("/api/v1/models");
}

export async function listDemos(): Promise<{
  offline_demo_ready: boolean;
  offline_mode_env: boolean;
  fixtures: DemoFixture[];
}> {
  return apiJson("/api/v1/demos");
}

export async function loadDemoFixture(accession: string): Promise<{ job_id: string }> {
  return apiJson(`/api/v1/demos/${encodeURIComponent(accession)}/load`, { method: "POST" });
}

export async function uploadStructureFile(file: File): Promise<{
  upload_id: string;
  filename: string;
  format: string;
  size_bytes: number;
  file_sha256: string;
}> {
  const fd = new FormData();
  fd.append("file", file);
  const resp = await fetch("/api/v1/proteins/upload", { method: "POST", body: fd });
  if (!resp.ok) {
    const err = await resp.json().catch(() => ({}));
    throw new Error(err.detail || `Upload failed (${resp.status})`);
  }
  return resp.json();
}

export async function resolveProtein(params: {
  input_type: InputType;
  value: string;
  preferred_chain?: string;
  upload_id?: string;
}): Promise<ResolvedProteinResponse> {
  return apiJson<ResolvedProteinResponse>("/api/v1/proteins/resolve", {
    method: "POST",
    body: JSON.stringify(params),
  });
}

export async function runSinglePrediction(params: {
  input_type: InputType;
  value: string;
  mutation: string;
  numbering_reference: NumberingReference;
  chain_id?: string;
  auth_seq_id?: number;
  ins_code?: string;
  upload_id?: string;
  model_name?: "both" | "thermompnn" | "spurs";
}): Promise<SinglePredictionResponse> {
  return apiJson<SinglePredictionResponse>("/api/v1/predictions/single", {
    method: "POST",
    body: JSON.stringify(params),
  });
}

export async function submitScanJob(params: {
  input_type: InputType;
  value: string;
  scan_mode: "site_saturation" | "range" | "full_chain";
  numbering_reference: NumberingReference;
  position?: number;
  start_pos?: number;
  end_pos?: number;
  chain_id?: string;
  auth_seq_id?: number;
  ins_code?: string;
  upload_id?: string;
  model_mode?: "both" | "thermompnn" | "spurs";
}): Promise<{
  job_id: string;
  queue_status: string;
  total_variants: number;
  estimated_cpu_seconds: number;
  error_message?: string | null;
}> {
  return apiJson("/api/v1/predictions/scan", {
    method: "POST",
    body: JSON.stringify(params),
  });
}

export async function listJobHistory(): Promise<JobHistoryResponse> {
  return apiJson<JobHistoryResponse>("/api/v1/jobs");
}

export async function getJobStatus(jobId: string): Promise<{
  job_id: string;
  queue_status: string;
  progress_pct: number;
  total_variants: number;
  completed_variants: number;
  failed_variants: number;
  error_message: string | null;
}> {
  return apiJson(`/api/v1/jobs/${encodeURIComponent(jobId)}`);
}

export async function getJobResults(
  jobId: string,
  view: PrioritizationView = "pareto_frontier",
  limit = 500
): Promise<ScanResultsResponse> {
  return apiJson<ScanResultsResponse>(
    `/api/v1/jobs/${encodeURIComponent(jobId)}/results?view=${encodeURIComponent(view)}&limit=${limit}`
  );
}

export function reportDownloadUrl(id: string, format: "csv" | "json" | "html"): string {
  return `/api/v1/reports/${encodeURIComponent(id)}?format=${format}`;
}

export function structureAssetUrl(structureKey: string): string {
  return `/api/v1/structures/${encodeURIComponent(structureKey)}`;
}
