export const STABILITY_DISCLAIMER =
  "Stability is not activity. EnzyStab predicts thermodynamic ΔΔG stability hypotheses alongside heuristic catalytic/ligand/interface proximity flags — never proof of preserved enzymatic activity or 'safe mutation'.";

export const SIGN_CONVENTION_NOTE =
  "Normalized ΔΔG (kcal/mol): < -0.5 Stabilizing | [-0.5, +0.5] Neutral | > +0.5 Destabilizing.";

export const CONFORMAL_NOTE =
  "Prediction intervals calibrated on M = 19 independent 30%-identity clusters (exploratory/coarse per PRD §8.8; targets marginal 90% per-mutation coverage on a new exchangeable cluster, not conditional coverage across every EC family).";

export const METRIC_GLOSSARY: Record<string, string> = {
  ddg: "EnzyStab-normalized ΔΔG (kcal/mol). Negative values indicate predicted thermodynamic stabilization relative to wild type.",
  disagreement: "|SPURS - ThermoMPNN| (kcal/mol). Values >= 0.80 kcal/mol trigger high-disagreement abstention.",
  conformal: "Exploratory cluster-exchangeable 90% split conformal interval (±5.31 SPURS / ±5.36 ThermoMPNN kcal/mol, M = 19 clusters < 20 target).",
  ood: "Out-of-distribution evidence state combining MMseqs2 sequence identity to train (< 30%), coordinate/mapping validity, AlphaFold pLDDT (< 70 caution, < 50 abstain), and disagreement.",
  catalytic: "Minimum heavy-atom distance (Å) to M-CSA curated or UniProt functional residues. 'No mapped annotation' does NOT mean confirmed absence of biological function.",
  interface: "ΔrSASA_interface = rSASA_chain - rSASA_assembly (> 0.1 flags potential oligomer interface burial when biological assembly exists).",
  pareto: "Rank-1 candidates are non-dominated across stabilizing ΔΔG, low inter-model disagreement, and larger clearance from catalytic/cofactor/interface sites.",
};

export const PROHIBITED_PHRASES = [
  "safe mutation",
  "activity preserved",
  "activity will be preserved",
  "guaranteed to stabilize",
  "catalytic mechanism is unchanged",
] as const;

export function containsProhibitedWording(text: string): boolean {
  const low = text.toLowerCase();
  return PROHIBITED_PHRASES.some((p) => low.includes(p));
}

export function formatNumber(val: number | null | undefined, digits = 3): string {
  if (val === null || val === undefined || !Number.isFinite(val)) return "—";
  return val.toFixed(digits);
}
