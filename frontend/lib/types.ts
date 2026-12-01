export type NumberingReference = "input_sequence" | "canonical_uniprot" | "pdb_author";
export type PrioritizationView = "pareto_frontier" | "stability_first" | "evidence_first";
export type InputType = "fasta" | "uniprot" | "pdb";

export interface HealthInfo {
  status: string;
  thermompnn_available: boolean;
  spurs_available: boolean;
  sqlite_wal_enabled: boolean;
  offline_demo: boolean;
  queued_jobs: number;
  running_jobs: number;
  disclaimer: string;
}

export interface ModelInfo {
  name: string;
  version: string;
  license: string;
  requires_structure: boolean;
  sign_convention: string;
  unit: string;
  available: boolean;
  role: string;
  exposure_note: string;
}

export interface DemoFixture {
  uniprot_accession: string;
  protein_name: string;
  organism: string;
  ec_numbers: string[];
  ec_top_class: string;
  sequence_length: number;
  sequence_hash: string;
  structure_source: string;
  structure_id: string;
  selected_chain: string;
  assembly_type: string;
  nearest_train_seq_id: number;
  esm2_cosine_dist: number;
  total_variants: number;
  pareto_optimal_count: number;
  description: string;
}

export interface MappingResidueRow {
  input_pos: number | null;
  input_aa: string | null;
  canonical_pos: number | null;
  canonical_aa: string | null;
  chain_id: string | null;
  auth_seq_id: number | null;
  label_seq_id: number | null;
  ins_code: string;
  struct_aa: string | null;
  coord_0idx: number | null;
  has_coordinates: boolean;
  plddt: number | null;
}

export interface ResolvedProteinResponse {
  protein: {
    input_type: string;
    raw_input: string;
    normalized_sequence: string;
    sequence_hash: string;
    uniprot_accession: string | null;
    canonical_sequence: string | null;
    protein_name: string | null;
    organism: string | null;
    ec_numbers: string[];
    pdb_id_hint: string | null;
    warnings: string[];
  };
  structure: {
    structure_source: string;
    structure_id: string | null;
    pdb_id: string | null;
    selected_chain: string | null;
    available_chains: string[];
    assembly_id: string | null;
    assembly_type: string;
    oligomeric_state: string | null;
    method: string | null;
    resolution_angstrom: number | null;
    plddt_mean: number | null;
    retrieval_date: string;
    source_url: string | null;
    file_sha256: string | null;
    warnings: string[];
  };
  mapping: {
    alignment_identity: number;
    alignment_coverage: number;
    mapping_status: string;
    sifts_uniprot_range: string | null;
    missing_coordinate_positions: number[];
    warnings: string[];
  };
  mapping_residues: MappingResidueRow[];
  ligand_context: {
    counts: Record<string, number>;
    functional_hetatms: Array<{
      res_name: string;
      chain_id: string;
      auth_seq_id: number;
      category: string;
    }>;
    ignored_water_or_additives: number;
  };
  annotation_counts: {
    mcsa_curated_residues: number;
    uniprot_functional_positions: number;
  };
  provenance: {
    structure_license: string;
    uniprot_license: string | null;
  };
  disclaimer: string;
}

export interface ScanCandidateRow {
  mutation: string;
  position_1idx: number;
  canonical_pos: number | null;
  auth_seq_id: number | null;
  ins_code: string | null;
  wt_aa: string;
  mut_aa: string;
  structure_source: string;
  structure_id: string | null;
  selected_chain: string | null;
  pred_spurs: number | null;
  spurs_class: string | null;
  spurs_ci90_lower: number | null;
  spurs_ci90_upper: number | null;
  pred_thermompnn: number | null;
  thermompnn_class: string | null;
  thermompnn_ci90_lower: number | null;
  thermompnn_ci90_upper: number | null;
  abs_disagreement_kcal_mol: number | null;
  directional_agreement: string;
  high_disagreement_flag: boolean;
  evidence_status: "sufficient" | "caution" | "insufficient_evidence";
  abstain_insufficient_evidence: boolean;
  ood_novel_cluster_warning: boolean;
  low_structure_confidence_warning: boolean;
  nearest_train_seq_id: number | null;
  esm2_cosine_dist: number | null;
  ood_reasons: string;
  heuristic_distance_band: string;
  direct_functional_overlap: boolean;
  min_dist_curated_mcsa_angstrom: number | null;
  min_dist_uniprot_curated_angstrom: number | null;
  min_dist_uniprot_homology_angstrom: number | null;
  min_dist_metal_or_cofactor_angstrom: number | null;
  possible_oligomer_interface_flag: boolean | null;
  delta_rsasa_interface: number | null;
  rsasa_chain: number | null;
  rsasa_assembly: number | null;
  local_contacts_8a_intra: number | null;
  local_contacts_8a_inter: number | null;
  secondary_structure: string | null;
  local_plddt: number | null;
  conservative_ddg_kcal_mol: number;
  functional_clearance_angstrom: number;
  pareto_optimal: boolean;
  pareto_rank: number;
  triage_tags: string;
}

export interface ScanResultsResponse {
  job_id: string;
  view: PrioritizationView;
  from_offline_demo_fixture?: boolean;
  protein: {
    uniprot_accession: string | null;
    protein_name: string | null;
    organism: string | null;
    ec_numbers: string[];
    sequence_length: number;
    sequence_hash: string;
  };
  structure: ResolvedProteinResponse["structure"];
  mapping: ResolvedProteinResponse["mapping"];
  model_versions: Record<string, string>;
  total_variants: number;
  completed_variants: number;
  failed_variants: number;
  failed_variants_detail: Array<{ mutation: string; reason: string }>;
  total_results_available: number;
  results: ScanCandidateRow[];
  disclaimer: string;
}

export interface SinglePredictionResponse {
  run_id: string;
  created_at: string;
  status: string;
  cache_hit: boolean;
  preprocessing_version: string;
  protein: ResolvedProteinResponse["protein"] & { sequence_length: number };
  structure: ResolvedProteinResponse["structure"];
  mapping: ResolvedProteinResponse["mapping"];
  mutation: {
    submitted_notation: string;
    numbering_reference: string;
    wt_aa: string;
    mut_aa: string;
    input_pos: number | null;
    canonical_pos: number | null;
    chain_id: string | null;
    auth_seq_id: number | null;
    ins_code: string;
    has_coordinates: boolean;
  };
  prediction: Record<string, unknown> | null;
  predictions_by_model: Record<string, Record<string, unknown>>;
  uncertainty: {
    disagreement: {
      abs_disagreement_kcal_mol: number | null;
      signed_diff_spurs_minus_thermompnn: number | null;
      directional_agreement: string;
      high_disagreement_flag: boolean;
    };
    ood: {
      evidence_status: "sufficient" | "caution" | "insufficient_evidence";
      abstain_insufficient_evidence: boolean;
      ood_novel_cluster_warning: boolean;
      low_structure_confidence_warning: boolean;
      high_disagreement_warning: boolean;
      nearest_train_seq_id: number | null;
      esm2_cosine_dist: number | null;
      reasons: string[];
    };
    conformal_intervals: Record<
      string,
      {
        method: string;
        lower_kcal_mol: number;
        upper_kcal_mol: number;
        half_width_kcal_mol: number;
        calibration_clusters: number;
        exploratory_coarse: boolean;
        coverage_target: string;
      }
    >;
    triage_tags: string[];
  };
  structural_descriptors: Record<string, unknown>;
  catalytic_context: {
    distance_metric_definition: string;
    heuristic_distance_band: string;
    direct_catalytic_or_functional_overlap: boolean;
    min_distance_to_curated_mcsa_angstrom: number | null;
    min_distance_to_uniprot_feature_angstrom: number | null;
    min_distance_to_ligand_or_metal_angstrom: number | null;
    possible_oligomer_interface_risk: boolean | null;
    annotations_found_count: number;
    curated_mcsa_count: number;
    uniprot_feature_count: number;
    no_annotation_note: string | null;
    disclaimer: string;
    annotations: Array<{
      source: string;
      evidence_category: string;
      evidence_tier?: string;
      feature_type: string;
      canonical_pos: number;
      description: string;
      mapped_chain_id: string | null;
      mapped_auth_seq_id: number | null;
      mapped_ins_code: string;
      min_heavy_atom_distance_angstrom: number | null;
    }>;
  };
  scientific_limitations: string[];
  citations: string[];
}

export interface JobHistoryResponse {
  scan_jobs: Array<{
    job_id: string;
    job_type: string;
    queue_status: string;
    progress_pct: number;
    total_variants: number;
    completed_variants: number;
    failed_variants: number;
    uniprot_accession: string | null;
    protein_name: string | null;
    structure_source: string;
    structure_id: string | null;
    chain_id: string | null;
    created_at: string | null;
    error_message: string | null;
  }>;
  single_runs: Array<{
    run_id: string;
    uniprot_accession: string | null;
    submitted_mutation: string;
    numbering_reference: string;
    structure_source: string;
    structure_id: string | null;
    model_name: string;
    ddg_enzystab_kcal_mol: number | null;
    stability_class: string | null;
    status: string;
    cache_hit: boolean;
    created_at: string | null;
  }>;
}
