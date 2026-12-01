"""Generate publication-grade (300 DPI) thesis & defense figures for EnzyStab V1.

Reads strictly from frozen experiment outputs under ``docs/experiments/`` and
documented Phase 1 dataset funnel/EC audit numbers without altering any code,
manifests, or experiment JSONs.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


ROOT = Path(__file__).resolve().parent.parent
EXP_DIR = ROOT / "docs" / "experiments"
OUT_DIR = ROOT / "docs" / "figures"


def _load_json(name: str) -> dict:
    return json.loads((EXP_DIR / name).read_text(encoding="utf-8"))


def _configure_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "axes.titlesize": 11.5,
            "axes.titleweight": "bold",
            "axes.labelsize": 10,
            "axes.labelweight": "bold",
            "xtick.labelsize": 9,
            "ytick.labelsize": 9,
            "legend.fontsize": 8.5,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": True,
            "grid.alpha": 0.25,
            "grid.linestyle": "--",
            "figure.facecolor": "white",
            "axes.facecolor": "white",
        }
    )


def generate_fig1_data_funnel_and_ec_skew(split_summary: dict) -> Path:
    """Figure 1: Dataset filtering funnel & EC 1-EC 7 skew audit."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.4, 5.6), dpi=300)
    fig.subplots_adjust(wspace=0.58, bottom=0.14, top=0.83)

    stages = [
        "Raw Sources\n(FireProtDB 2.0 +\nThermoMutDB 2.0)",
        "Single-Point DDG\n(Non-Proxy, Verified)",
        "Harmonized Enzymes\n(Traceable EC 1-7,\nMatched WT)",
        "Clean Unique Muts\n(Dedup + Conflict\nFiltered)",
        "MMseqs2 Clusters\n(30% ID / 80% Cov:\n53 / 20 / 12)",
    ]
    counts = [12_930_369, 15_660, 5_174, 2_092, int(split_summary["total_clusters"])]
    stage_notes = [
        "12.92M FPDB + 15.1k TMDB",
        "6,974 FPDB + 8,686 TMDB",
        "7,881 non-enzymes dropped",
        "1,285 dupes; 261 conflicts",
        (
            f"Train {split_summary['split_totals']['train']['clusters']} | "
            f"Cal {split_summary['split_totals']['calibration']['clusters']} | "
            f"Test {split_summary['split_totals']['test']['clusters']} cl"
        ),
    ]
    y_pos = list(range(len(stages)))[::-1]
    colors_a = ["#4C72B0", "#5B84C4", "#2B8CBE", "#1B9E77", "#006D2C"]

    bars = ax1.barh(y_pos, counts, color=colors_a, height=0.58, edgecolor="#1F2937", linewidth=0.6)
    ax1.set_xscale("log")
    ax1.set_xlim(10, 5e11)
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(stages, fontsize=8.5)
    ax1.set_xlabel("Record / Cluster Count (Log Scale)")
    ax1.set_title("(A) Leakage-Controlled Ingestion & Split Funnel")
    for bar, val, note in zip(bars, counts, stage_notes):
        ax1.text(
            val * 1.4,
            bar.get_y() + bar.get_height() / 2,
            f"{val:,} ({note})",
            va="center",
            ha="left",
            fontsize=7.8,
            color="#111827",
        )

    # Panel B: EC 1 - EC 7 distribution from DATA_CARD.md / PHASE1_GATE_B_REPORT.md
    ec_labels = [
        "EC 1 (Oxidoreductases)",
        "EC 2 (Transferases)",
        "EC 3 (Hydrolases) *SKEW*",
        "EC 4 (Lyases)",
        "EC 5 (Isomerases)",
        "EC 6 (Ligases)",
        "EC 7 (Translocases)",
    ]
    ec_muts = [153, 215, 1385, 207, 128, 12, 1]
    ec_clusters = [12, 27, 29, 11, 5, 3, 1]
    total_clean = int(split_summary["total_mutations"])  # 2092 unique clean mutations
    y_ec = list(range(len(ec_labels)))[::-1]
    colors_b = ["#64748B", "#64748B", "#D97706", "#64748B", "#64748B", "#64748B", "#94A3B8"]

    bars_b = ax2.barh(y_ec, ec_muts, color=colors_b, height=0.6, edgecolor="#1F2937", linewidth=0.6)
    ax2.set_xlim(0, 1950)
    ax2.set_yticks(y_ec)
    ax2.set_yticklabels(ec_labels, fontsize=8.5)
    ax2.set_xlabel("Clean Mutations (2,092 Unique; Multi-EC Tagging Included)")
    ax2.set_title("(B) Enzyme Commission (EC 1-EC 7) Skew Audit")
    for bar, val, cl in zip(bars_b, ec_muts, ec_clusters):
        pct = 100.0 * val / total_clean
        weight = "bold" if val == 1385 else "normal"
        col = "#9A3412" if val == 1385 else "#111827"
        ax2.text(
            val + 25,
            bar.get_y() + bar.get_height() / 2,
            f"{val:,} ({pct:.1f}%) | {cl} cl",
            va="center",
            ha="left",
            fontsize=8.0,
            fontweight=weight,
            color=col,
        )

    ax2.annotate(
        "Gate B Warning (>60% EC 3):\nOnly 177 (8.5%) stabilizing overall;\n14 stabilizing in test (Gate 3 exploratory)",
        xy=(1385, 4),
        xytext=(780, 1.15),
        fontsize=8.0,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#FEF3C7", edgecolor="#D97706"),
        arrowprops=dict(arrowstyle="->", color="#D97706", lw=1.2),
    )

    fig.suptitle(
        "EnzyStab V1 Clean Benchmark: 2,092 Mutations Across 85 MMseqs2 30%-Identity Clusters",
        fontsize=13,
        fontweight="bold",
        y=0.95,
    )
    out = OUT_DIR / "fig1_data_funnel_and_ec_skew.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out


def generate_fig2_exposure_inflation_and_e1_parity(e1: dict, e2: dict) -> Path:
    """Figure 2: Supervised exposure inflation vs unseen E1 parity & baselines."""
    fig, ax = plt.subplots(figsize=(13.6, 6.0), dpi=300)

    exp = e1["exposure_stratified_slices"]
    cc = e1["test_common_coverage_metrics"]
    excl = e2["common_test_excluding_p03958_outlier"]["metrics"]

    # Left-to-right comparison categories
    # Pair bars for SPURS & ThermoMPNN across exposure slices, plus standalone baselines on common_test
    groups = [
        ("MegaScale Overlap\n(nontest: 5 cl / 149)", exp["nontest_megascale_known_overlap_contrast"]["spurs"], exp["nontest_megascale_known_overlap_contrast"]["thermompnn"]),
        ("MegaScale / FireProt\n(nontest: 26 cl / 1,543)", exp["nontest_fireprot_or_mega_overlap_contrast"]["spurs"], exp["nontest_fireprot_or_mega_overlap_contrast"]["thermompnn"]),
        ("Zero-Overlap Contrast\n(nontest: 41 cl / 322)", exp["nontest_joint_zero_overlap_contrast"]["spurs"], exp["nontest_joint_zero_overlap_contrast"]["thermompnn"]),
        ("Untouched Common Test\n(10 cl / 117) [PRIMARY]", cc["spurs"], cc["thermompnn"]),
        ("Excl. P03958 Outlier\n(9 cl / 116) [Sensitivity]", excl["pred_spurs"], excl["pred_thermompnn"]),
    ]

    x_centers = [0.0, 1.15, 2.30, 3.55, 4.70]
    width = 0.36

    spurs_vals, spurs_lo, spurs_hi = [], [], []
    th_vals, th_lo, th_hi = [], [], []
    for _, sp_d, th_d in groups:
        s_m = sp_d["cluster_macro_mae"]
        s_ci = sp_d["cluster_macro_mae_ci95"]
        t_m = th_d["cluster_macro_mae"]
        t_ci = th_d["cluster_macro_mae_ci95"]
        spurs_vals.append(s_m)
        spurs_lo.append(max(0.0, s_m - s_ci[0]))
        spurs_hi.append(max(0.0, s_ci[1] - s_m))
        th_vals.append(t_m)
        th_lo.append(max(0.0, t_m - t_ci[0]))
        th_hi.append(max(0.0, t_ci[1] - t_m))

    b_sp = ax.bar(
        [x - width / 2 for x in x_centers],
        spurs_vals,
        width=width,
        yerr=[spurs_lo, spurs_hi],
        capsize=4,
        color="#0072B2",
        edgecolor="#111827",
        linewidth=0.6,
        label="SPURS (Seq + 3D, MIT)",
        error_kw={"elinewidth": 1.1, "ecolor": "#1E293B"},
    )
    b_th = ax.bar(
        [x + width / 2 for x in x_centers],
        th_vals,
        width=width,
        yerr=[th_lo, th_hi],
        capsize=4,
        color="#009E73",
        edgecolor="#111827",
        linewidth=0.6,
        label="ThermoMPNN (3D, MIT, ~14x faster CPU)",
        error_kw={"elinewidth": 1.1, "ecolor": "#1E293B"},
    )

    # Non-3D / simple baselines on common_test
    base_specs = [
        (5.90, "Phys GBDT\n(10 cl / 117)", cc["physicochemical_gbdt"], "#E69F00"),
        (6.75, "Phys Ridge\n(10 cl / 117)", cc["physicochemical_ridge"], "#D55E00"),
        (7.60, "ESM-2 8M Seq\n(9 cl / 95)", cc["esm2_8m_seq_only"], "#CC79A7"),
    ]
    for bx, _, bd, col in base_specs:
        m = bd["cluster_macro_mae"]
        ci = bd["cluster_macro_mae_ci95"]
        ax.bar(
            bx,
            m,
            width=0.52,
            yerr=[[max(0.0, m - ci[0])], [max(0.0, ci[1] - m)]],
            capsize=4,
            color=col,
            edgecolor="#111827",
            linewidth=0.6,
            error_kw={"elinewidth": 1.1, "ecolor": "#1E293B"},
        )
        ax.text(bx, ci[1] + 0.10, f"{m:.2f}", ha="center", va="bottom", fontsize=8.2, fontweight="bold")

    for i, (bar_s, bar_t) in enumerate(zip(b_sp, b_th)):
        s_top = spurs_vals[i] + spurs_hi[i]
        t_top = th_vals[i] + th_hi[i]
        ax.text(bar_s.get_x() + bar_s.get_width() / 2, s_top + 0.08, f"{spurs_vals[i]:.2f}", ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#004C78")
        ax.text(bar_t.get_x() + bar_t.get_width() / 2, t_top + 0.08, f"{th_vals[i]:.2f}", ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#00664B")

    ax.axvline(2.92, color="#64748B", linestyle=":", linewidth=1.2)
    ax.axvline(5.30, color="#64748B", linestyle=":", linewidth=1.2)

    all_ticks = x_centers + [5.90, 6.75, 7.60]
    all_labels = [g[0] for g in groups] + [b[1] for b in base_specs]
    ax.set_xticks(all_ticks)
    ax.set_xticklabels(all_labels, fontsize=8.2)
    ax.set_ylim(0, 5.45)
    ax.set_ylabel("Cluster-Macro MAE (kcal/mol) +/- 95% Boot CI")
    ax.set_title(
        "Experiment E1: Supervised-Training Overlap Deflates Error 2x-3x vs. Unseen Cluster Parity",
        pad=14,
    )
    ax.legend(loc="upper left", frameon=True, framealpha=0.95)

    # Annotations for leakage inflation and primary delta
    ax.annotate(
        "2x-3x Overlap Optimism\n(0.62-0.72 -> 2.14-2.19)",
        xy=(0.0, 0.90),
        xytext=(0.75, 4.35),
        fontsize=8.5,
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#EFF6FF", edgecolor="#2563EB"),
        arrowprops=dict(arrowstyle="->", color="#2563EB", lw=1.2),
    )
    diff_e1 = e1["primary_comparison_common_test"]["diff_a_minus_b"]
    ci_e1 = e1["primary_comparison_common_test"]["diff_ci95"]
    ax.annotate(
        f"E1 Primary Parity:\ndMAE(SPURS - ThermoMPNN) = {diff_e1:+.4f}\n95% CI [{ci_e1[0]:+.4f}, {ci_e1[1]:+.4f}]",
        xy=(3.55, 3.92),
        xytext=(3.05, 4.55),
        fontsize=8.2,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#ECFDF5", edgecolor="#059669"),
    )

    out = OUT_DIR / "fig2_exposure_inflation_and_e1_parity.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out


def generate_fig3_gate_e_stacker_and_e5_ablations(e2: dict) -> Path:
    """Figure 3: Forest plot of paired bootstrap Delta-MAE for E2 (NO-GO) & E5."""
    pb = e2["paired_cluster_bootstrap"]
    entries = [
        ("E5: Path B (ESM-2 8M + Biotite)\nvs. Phys Ridge (9 cl / 95)", pb["path_b_esm2_struct_vs_phys_ridge"], "#009E73"),
        ("E5: Path B (ESM-2 8M + Biotite)\nvs. ESM-2 Seq-Only (9 cl / 95)", pb["path_b_esm2_struct_vs_esm2_seq"], "#0072B2"),
        ("Sens: Strict Zero-Overlap Base\nvs. SPURS (10 cl / 117)", pb["strict_base_vs_spurs"], "#64748B"),
        ("E2: Path A Full (ElasticNet)\nvs. ThermoMPNN (10 cl / 117)", pb["path_a_primary_vs_thermompnn"], "#475569"),
        ("E5: Path A Full vs. Base-Only\n(Biotite+Phys Ablation, 10 cl / 117)", pb["path_a_primary_vs_base_only_stacker"], "#475569"),
        ("E2 Primary: Path A Full (ElasticNet)\nvs. SPURS (10 cl / 117) [GATE E NO-GO]", pb["path_a_primary_vs_spurs"], "#DC2626"),
        ("E5: Base-Only Stacker (Huber)\nvs. SPURS (10 cl / 117)", pb["base_only_stacker_vs_spurs"], "#D97706"),
        ("Sens: Strict Zero-Overlap Full\nvs. SPURS (10 cl / 117)", pb["strict_full_vs_spurs"], "#64748B"),
    ]

    fig, ax = plt.subplots(figsize=(11.8, 5.6), dpi=300)
    y_pos = list(range(len(entries)))

    ax.axvline(0.0, color="#111827", linestyle="--", linewidth=1.3, zorder=2)
    ax.axvspan(-0.85, 0.0, color="#ECFDF5", alpha=0.45, zorder=0)
    ax.axvspan(0.0, 0.45, color="#FEF2F2", alpha=0.45, zorder=0)

    for y, (label, item, col) in zip(y_pos, entries):
        diff = float(item["diff_a_minus_b"])
        lo, hi = float(item["diff_ci95"][0]), float(item["diff_ci95"][1])
        ax.errorbar(
            diff,
            y,
            xerr=[[diff - lo], [hi - diff]],
            fmt="o",
            markersize=7.5,
            color=col,
            ecolor=col,
            elinewidth=2.0,
            capsize=4.5,
            zorder=4,
        )
        ax.text(
            hi + 0.025,
            y,
            f"{diff:+.4f} [{lo:+.4f}, {hi:+.4f}]",
            va="center",
            ha="left",
            fontsize=8.3,
            fontweight="bold" if col == "#DC2626" or col == "#009E73" else "normal",
            color=col if col != "#64748B" else "#1F2937",
        )

    ax.set_yticks(y_pos)
    ax.set_yticklabels([e[0] for e in entries], fontsize=8.6)
    ax.set_xlim(-0.82, 0.68)
    ax.set_xlabel("Paired Cluster Bootstrap ΔMAE = Model A − Reference B (kcal/mol, 95% CI, B = 10,000)")
    ax.set_title("Experiments E2 & E5: Gate E Custom Stacker Evaluation (Negative / NO-GO Result)", pad=12)

    ax.text(-0.79, 7.25, "<- Model A Lower MAE (Better)", fontsize=8.5, fontweight="bold", color="#065F46")
    ax.text(0.02, 7.25, "Model A Worse ->", fontsize=8.5, fontweight="bold", color="#991B1B")

    ax.annotate(
        "Operational V1 Policy (PRD §8.4, §8.7):\nDrop consensus stacker; serve normalized\nSPURS + ThermoMPNN side-by-side.",
        xy=(0.0362, 5),
        xytext=(-0.78, 3.6),
        fontsize=8.2,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#FEF2F2", edgecolor="#DC2626"),
        arrowprops=dict(arrowstyle="->", color="#DC2626", lw=1.2),
    )

    out = OUT_DIR / "fig3_gate_e_stacker_and_e5_ablations.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out


def generate_fig4_e4_ood_and_e3_catalytic_triage(e3: dict) -> Path:
    """Figure 4: (A) OOD error correlations vs disagreement, (B) E3 top-K risk rates."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.6), dpi=300)
    fig.subplots_adjust(wspace=0.30, bottom=0.18, top=0.84)

    corr = e3["e4_uncertainty_and_ood"]["error_correlations_common_test"]
    signals = [
        ("Nearest Train Seq ID\nvs. SPURS Error (n=117)", corr["nearest_train_seq_id__vs__err_spurs"]),
        ("Nearest Train Seq ID\nvs. ThermoMPNN Err (n=117)", corr["nearest_train_seq_id__vs__err_th"]),
        ("ESM-2 Cosine Dist\nvs. SPURS Error (n=95)", corr["esm2_cosine_dist__vs__err_spurs"]),
        ("ESM-2 Cosine Dist\nvs. ThermoMPNN Err (n=95)", corr["esm2_cosine_dist__vs__err_th"]),
        ("|SPURS - ThermoMPNN|\nvs. SPURS Error (n=117)", corr["abs_disagreement_kcal_mol__vs__err_spurs"]),
        ("|SPURS - ThermoMPNN|\nvs. ThermoMPNN Err (n=117)", corr["abs_disagreement_kcal_mol__vs__err_th"]),
    ]

    y_s = list(range(len(signals)))[::-1]
    rhos = [float(s[1]["spearman_rho"]) for s in signals]
    pearsons = [float(s[1]["pearson_r"]) for s in signals]
    h = 0.34

    ax1.axvline(0.0, color="#111827", linestyle="--", linewidth=1.1)
    ax1.barh([y + h / 2 for y in y_s], rhos, height=h, color="#0072B2", edgecolor="#111827", linewidth=0.5, label="Spearman ρ")
    ax1.barh([y - h / 2 for y in y_s], pearsons, height=h, color="#56B4E9", edgecolor="#111827", linewidth=0.5, label="Pearson r")

    for y, rho, r in zip(y_s, rhos, pearsons):
        offset = 0.02 if rho >= 0 else -0.02
        ha = "left" if rho >= 0 else "right"
        ax1.text(rho + offset, y + h / 2, f"{rho:+.3f}", va="center", ha=ha, fontsize=7.8, fontweight="bold")
        offset_r = 0.02 if r >= 0 else -0.02
        ha_r = "left" if r >= 0 else "right"
        ax1.text(r + offset_r, y - h / 2, f"{r:+.3f}", va="center", ha=ha_r, fontsize=7.6)

    ax1.set_yticks(y_s)
    ax1.set_yticklabels([s[0] for s in signals], fontsize=8.3)
    ax1.set_xlim(-0.58, 0.58)
    ax1.set_xlabel("Correlation with Absolute Error on Untouched Test")
    ax1.set_title("(A) Sequence/PLM OOD Signals vs. Model Disagreement")
    ax1.legend(loc="lower right", frameon=True)

    # Panel B: E3 top-K risk rates across P00720, P9WGE7, P00918
    cs = e3["case_studies"]
    categories = [
        ("P00720 (2LZM)\nTop-5", cs["P00720"]["top_k_risk_by_spurs"]["top_k"]["5"]["any_risk_flag_within_8a_or_interface_rate"], cs["P00720"]["top_k_risk_by_thermompnn"]["top_k"]["5"]["any_risk_flag_within_8a_or_interface_rate"]),
        ("P00720 (2LZM)\nTop-20", cs["P00720"]["top_k_risk_by_spurs"]["top_k"]["20"]["any_risk_flag_within_8a_or_interface_rate"], cs["P00720"]["top_k_risk_by_thermompnn"]["top_k"]["20"]["any_risk_flag_within_8a_or_interface_rate"]),
        ("P9WGE7 (1IDS)\nTop-5", cs["P9WGE7"]["top_k_risk_by_spurs"]["top_k"]["5"]["any_risk_flag_within_8a_or_interface_rate"], cs["P9WGE7"]["top_k_risk_by_thermompnn"]["top_k"]["5"]["any_risk_flag_within_8a_or_interface_rate"]),
        ("P9WGE7 (1IDS)\nTop-20", cs["P9WGE7"]["top_k_risk_by_spurs"]["top_k"]["20"]["any_risk_flag_within_8a_or_interface_rate"], cs["P9WGE7"]["top_k_risk_by_thermompnn"]["top_k"]["20"]["any_risk_flag_within_8a_or_interface_rate"]),
        ("P00918 (AF-F1)\nTop-5", cs["P00918"]["top_k_risk_by_spurs"]["top_k"]["5"]["any_risk_flag_within_8a_or_interface_rate"], cs["P00918"]["top_k_risk_by_thermompnn"]["top_k"]["5"]["any_risk_flag_within_8a_or_interface_rate"]),
        ("P00918 (AF-F1)\nTop-20", cs["P00918"]["top_k_risk_by_spurs"]["top_k"]["20"]["any_risk_flag_within_8a_or_interface_rate"], cs["P00918"]["top_k_risk_by_thermompnn"]["top_k"]["20"]["any_risk_flag_within_8a_or_interface_rate"]),
    ]

    x_b = list(range(len(categories)))
    w = 0.36
    sp_pct = [100.0 * c[1] for c in categories]
    th_pct = [100.0 * c[2] for c in categories]

    b1 = ax2.bar([x - w / 2 for x in x_b], sp_pct, width=w, color="#0072B2", edgecolor="#111827", linewidth=0.5, label="SPURS Stability-First")
    b2 = ax2.bar([x + w / 2 for x in x_b], th_pct, width=w, color="#D55E00", edgecolor="#111827", linewidth=0.5, label="ThermoMPNN Stability-First")

    for bar, val in zip(b1, sp_pct):
        ax2.text(bar.get_x() + bar.get_width() / 2, val + 2.0, f"{val:.0f}%", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
    for bar, val in zip(b2, th_pct):
        ax2.text(bar.get_x() + bar.get_width() / 2, val + 2.0, f"{val:.0f}%", ha="center", va="bottom", fontsize=7.8, fontweight="bold")

    ax2.set_xticks(x_b)
    ax2.set_xticklabels([c[0] for c in categories], fontsize=7.8, rotation=18)
    ax2.set_ylim(0, 128)
    ax2.set_ylabel("Top-K Variants <= 8 A Functional / Interface (%)")
    ax2.set_title("(B) Unfiltered Top-K Proximity & Assembly Hazard Rate")
    ax2.legend(loc="upper left", frameon=True, ncol=2)

    fig.suptitle(
        "Experiments E4 & E3: Sequence/PLM OOD Tracking & Catalytic-Context Triage (11,780 Live Scan Variants)",
        fontsize=12.8,
        fontweight="bold",
        y=0.95,
    )
    fig.text(
        0.5,
        0.02,
        "Mandatory Disclaimer: Stability is not activity. Conformal intervals are exploratory/coarse (M = 19 < 20 clusters); 21,992 water/additive HETATMs excluded.",
        ha="center",
        fontsize=8.2,
        style="italic",
        color="#374151",
    )

    out = OUT_DIR / "fig4_e4_ood_and_e3_catalytic_triage.png"
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out


def main() -> None:
    _configure_style()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    split_summary = _load_json("E1_split_manifest_summary.json")
    e1 = _load_json("E1_results.json")
    e2 = _load_json("E2_E5_results.json")
    e3 = _load_json("E3_E4_results.json")
    latency = _load_json("latency_benchmark_v1.json")
    # Touch latency hardware metadata cleanly to validate all 4 frozen JSON inputs load cleanly
    assert "measurements" in latency and math.isfinite(latency["measurements"]["api_health"]["p50_ms"])

    outputs = [
        generate_fig1_data_funnel_and_ec_skew(split_summary),
        generate_fig2_exposure_inflation_and_e1_parity(e1, e2),
        generate_fig3_gate_e_stacker_and_e5_ablations(e2),
        generate_fig4_e4_ood_and_e3_catalytic_triage(e3),
    ]
    for p in outputs:
        print(f"Generated {p.relative_to(ROOT)} ({p.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
