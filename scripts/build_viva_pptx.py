"""Build the 14-slide 16:9 PowerPoint viva deck for EnzyStab V1.

Outputs: ``docs/EnzyStab_V1_Viva_Presentation.pptx``
Reads exclusively from verified project documentation and rendered figures in
``docs/figures/`` without altering any codebase or experiment files.
"""

from __future__ import annotations

from pathlib import Path

from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.util import Inches, Pt


ROOT = Path(__file__).resolve().parent.parent
FIG_DIR = ROOT / "docs" / "figures"
OUT_PPTX = ROOT / "docs" / "EnzyStab_V1_Viva_Presentation.pptx"

# Palette (accessible academic slate / deep navy / teal / amber / crimson)
NAVY = RGBColor(15, 23, 42)        # #0F172A
BLUE = RGBColor(0, 114, 178)       # #0072B2
TEAL = RGBColor(15, 118, 110)      # #0F766E
SLATE = RGBColor(51, 65, 85)       # #334155
MUTED = RGBColor(100, 116, 139)    # #64748B
LIGHT_BG = RGBColor(248, 250, 252) # #F8FAFC
CARD_BORDER = RGBColor(203, 213, 225)
AMBER_BG = RGBColor(254, 243, 199)
AMBER_BORDER = RGBColor(217, 119, 6)
AMBER_TEXT = RGBColor(146, 64, 14)
RED_BG = RGBColor(254, 226, 226)
RED_BORDER = RGBColor(220, 38, 38)
WHITE = RGBColor(255, 255, 255)

SLIDE_W = Inches(13.333)
SLIDE_H = Inches(7.5)


def _set_bg(slide, color: RGBColor = WHITE) -> None:
    bg = slide.background
    fill = bg.fill
    fill.solid()
    fill.fore_color.rgb = color


def _add_header(slide, title: str, slide_num: int, subtitle: str = "") -> None:
    # Top navy accent bar
    bar = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0), Inches(0), SLIDE_W, Inches(0.92))
    bar.fill.solid()
    bar.fill.fore_color.rgb = NAVY
    bar.line.fill.background()

    tb = slide.shapes.add_textbox(Inches(0.55), Inches(0.10), Inches(11.4), Inches(0.75))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
    p = tf.paragraphs[0]
    r = p.add_run()
    r.text = title
    r.font.name = "Calibri"
    r.font.size = Pt(22)
    r.font.bold = True
    r.font.color.rgb = WHITE

    if subtitle:
        p2 = tf.add_paragraph()
        r2 = p2.add_run()
        r2.text = subtitle
        r2.font.name = "Calibri"
        r2.font.size = Pt(11.5)
        r2.font.color.rgb = RGBColor(148, 163, 184)

    # Slide number pill
    nb = slide.shapes.add_textbox(Inches(12.25), Inches(0.24), Inches(0.75), Inches(0.4))
    ntf = nb.text_frame
    np = ntf.paragraphs[0]
    np.alignment = PP_ALIGN.RIGHT
    nr = np.add_run()
    nr.text = f"{slide_num} / 14"
    nr.font.name = "Calibri"
    nr.font.size = Pt(12)
    nr.font.bold = True
    nr.font.color.rgb = RGBColor(186, 230, 253)


def _add_guardrail_footer(slide, text: str, urgent: bool = False) -> None:
    box = slide.shapes.add_shape(
        MSO_SHAPE.ROUNDED_RECTANGLE,
        Inches(0.45),
        Inches(6.82),
        Inches(12.43),
        Inches(0.50),
    )
    box.fill.solid()
    box.fill.fore_color.rgb = RED_BG if urgent else AMBER_BG
    box.line.color.rgb = RED_BORDER if urgent else AMBER_BORDER
    box.line.width = Pt(1.0)
    box.adjustments[0] = 0.12

    tf = box.text_frame
    tf.word_wrap = True
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    tf.margin_left = Inches(0.15)
    tf.margin_right = Inches(0.15)
    p = tf.paragraphs[0]
    r = p.add_run()
    r.text = f"GUARDRAIL: {text}"
    r.font.name = "Calibri"
    r.font.size = Pt(10.5)
    r.font.bold = True
    r.font.color.rgb = RGBColor(127, 29, 29) if urgent else AMBER_TEXT


def _add_bullets_card(
    slide,
    left: float,
    top: float,
    width: float,
    height: float,
    bullets: list[tuple[str, str]],
    heading: str | None = None,
    font_size: int = 12,
    fill_color: RGBColor = LIGHT_BG,
) -> None:
    card = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(left), Inches(top), Inches(width), Inches(height))
    card.fill.solid()
    card.fill.fore_color.rgb = fill_color
    card.line.color.rgb = CARD_BORDER
    card.line.width = Pt(1.0)
    card.adjustments[0] = 0.03

    tf = card.text_frame
    tf.word_wrap = True
    tf.margin_left = Inches(0.20)
    tf.margin_right = Inches(0.18)
    tf.margin_top = Inches(0.14)
    tf.margin_bottom = Inches(0.12)

    first = True
    if heading:
        p = tf.paragraphs[0]
        first = False
        r = p.add_run()
        r.text = heading
        r.font.name = "Calibri"
        r.font.size = Pt(font_size + 2)
        r.font.bold = True
        r.font.color.rgb = NAVY
        p.space_after = Pt(6)

    for lead, body in bullets:
        p = tf.paragraphs[0] if first else tf.add_paragraph()
        first = False
        p.space_after = Pt(6)
        r0 = p.add_run()
        r0.text = f"• {lead}: " if lead else "• "
        r0.font.name = "Calibri"
        r0.font.size = Pt(font_size)
        r0.font.bold = True
        r0.font.color.rgb = NAVY

        r1 = p.add_run()
        r1.text = body
        r1.font.name = "Calibri"
        r1.font.size = Pt(font_size)
        r1.font.color.rgb = SLATE


def _add_notes(slide, notes: str) -> None:
    ns = slide.notes_slide
    tf = ns.notes_text_frame
    tf.text = notes


def _add_picture_fit(slide, img_path: Path, left: float, top: float, max_w: float, max_h: float) -> None:
    from PIL import Image

    with Image.open(img_path) as im:
        iw, ih = im.size
    ratio = iw / ih
    box_ratio = max_w / max_h
    if ratio >= box_ratio:
        w = max_w
        h = max_w / ratio
    else:
        h = max_h
        w = max_h * ratio
    cx = left + (max_w - w) / 2.0
    cy = top + (max_h - h) / 2.0
    slide.shapes.add_picture(str(img_path), Inches(cx), Inches(cy), Inches(w), Inches(h))


def build_deck() -> Path:
    prs = Presentation()
    prs.slide_width = SLIDE_W
    prs.slide_height = SLIDE_H
    blank = prs.slide_layouts[6]

    # ------------------------------------------------------------------
    # SLIDE 1 — Title, Problem Statement & Core Thesis Contribution
    # ------------------------------------------------------------------
    s1 = prs.slides.add_slide(blank)
    _set_bg(s1, WHITE)
    hero = s1.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0), Inches(0), SLIDE_W, Inches(2.55))
    hero.fill.solid()
    hero.fill.fore_color.rgb = NAVY
    hero.line.fill.background()

    tb = s1.shapes.add_textbox(Inches(0.65), Inches(0.35), Inches(12.0), Inches(2.05))
    tf = tb.text_frame
    tf.word_wrap = True
    p = tf.paragraphs[0]
    r = p.add_run()
    r.text = "EnzyStab V1: Leakage-Controlled, Functional-Context-Aware\nEnzyme Mutation Stability Workbench"
    r.font.name = "Calibri"
    r.font.size = Pt(30)
    r.font.bold = True
    r.font.color.rgb = WHITE

    p2 = tf.add_paragraph()
    p2.space_before = Pt(10)
    r2 = p2.add_run()
    r2.text = "B.Tech Biotechnology Major Project  |  Neeraj Jayaswal (Roll No. 23111032)  |  NIT Jalandhar  |  Tag: v1.0.0-enzystab-v1"
    r2.font.name = "Calibri"
    r2.font.size = Pt(13)
    r2.font.color.rgb = RGBColor(148, 163, 184)

    # 3 Pillar Cards
    pillars = [
        ("1. Leakage-Audited Benchmark", "2,092 clean enzyme muts / 85 MMseqs2 30%-id clusters; MegaScale + FireProt overlap audit proving 2x-3x error inflation.", BLUE),
        ("2. Uncertainty & Gate E Rigor", "Side-by-side normalized SPURS + ThermoMPNN (< 0 stabilizing); honest Gate E NO-GO stacker rejection; M=19<20 exploratory conformal.", TEAL),
        ("3. Catalytic Context & Zero-Cost UI", "Biotite biological-assembly interfaces + M-CSA/UniProt ECO + 21,992 water/buffer exclusions; Next.js + Mol* + SQLite WAL (Rs 0).", NAVY),
    ]
    for idx, (ptitle, pbody, col) in enumerate(pillars):
        x = 0.55 + idx * 4.18
        c = s1.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(x), Inches(2.90), Inches(3.88), Inches(3.45))
        c.fill.solid()
        c.fill.fore_color.rgb = LIGHT_BG
        c.line.color.rgb = col
        c.line.width = Pt(1.8)
        ctf = c.text_frame
        ctf.word_wrap = True
        ctf.margin_left = Inches(0.20)
        ctf.margin_right = Inches(0.18)
        ctf.margin_top = Inches(0.22)
        cp = ctf.paragraphs[0]
        cr = cp.add_run()
        cr.text = ptitle
        cr.font.name = "Calibri"
        cr.font.size = Pt(15)
        cr.font.bold = True
        cr.font.color.rgb = col
        cp.space_after = Pt(10)

        cp2 = ctf.add_paragraph()
        cr2 = cp2.add_run()
        cr2.text = pbody
        cr2.font.name = "Calibri"
        cr2.font.size = Pt(13)
        cr2.font.color.rgb = SLATE

    _add_guardrail_footer(s1, "Stability is not activity — predicted ddG estimates do not guarantee catalytic turnover, expression, or safety.", urgent=True)
    _add_notes(
        s1,
        "Slide 1 (0:00-0:45): Good morning to the examination panel. EnzyStab V1 addresses why published ML protein stability "
        "tools fail in biotechnology labs: benchmarks hide homology and training overlap, tools flip sign conventions and residue offsets, "
        "monomer processing misses oligomer interfaces, and naive stability ranking hits active sites. Instead of training another leaky model, "
        "EnzyStab builds a 30%-identity leakage-audited benchmark, pairs SPURS and ThermoMPNN side-by-side over isolated adapters, attaches "
        "exploratory cluster conformal intervals and OOD flags, and presents catalytic/assembly risks inside a zero-cost Mol* workbench.",
    )

    # ------------------------------------------------------------------
    # SLIDE 2 — Biological & Engineering Pitfalls
    # ------------------------------------------------------------------
    s2 = prs.slides.add_slide(blank)
    _set_bg(s2)
    _add_header(s2, "Four Failure Modes Breaking Naive Enzyme Stability Tools", 2, "Scientific & Biophysical Engineering Audit (PRD Section 1 & Gate B)")
    quads = [
        (0.55, 1.15, "1. Homology & Overlap Leakage", [("Error Inflation", "Evaluating on proteins seen in MegaScale/FireProt understates true unseen-enzyme MAE by 2x-3x (0.62-0.72 vs 2.14-2.19 kcal/mol)."), ("Bloated DMS Skew", "Row-level averages weight huge single-protein scans equally with independent enzymes unless cluster-macro metrics are enforced.")]),
        (6.75, 1.15, "2. Sign Polarity & Numbering Offsets", [("Sign Contradictions", "Databases mix <0 vs >0 stabilizing conventions (caught 112 internal EFFECT_SIGN_CONFLICT rows in ThermoMutDB)."), ("Coordinate Shifts", "PDB auth_seq_id + ins_code diverges from UniProt/FASTA indices (caught 2,464 WT/offset mismatches in raw data).")]),
        (0.55, 3.95, "3. Monomer & HETATM Blindness", [("Missed Interfaces", "Asymmetric-unit monomers miss tetramer/dimer interfaces (34 benchmark hits >0.1 d_rSASA; P9WGE7 E63C = 0.3527)."), ("Crystallization Artifacts", "Naive distance queries flag HOH, SO4, GOL, or PEG additives as cofactors (21,992 entities filtered cleanly in E3).")]),
        (6.75, 3.95, "4. Stability-Activity Trade-Off", [("Active-Site Rigidification", "Hydrophobic cavity fills improve thermostability while blocking dynamics or substrate access (P00918 stability #1 N67W = 0.0 A pocket hit)."), ("Missing Annotations", "Incomplete M-CSA coverage means lack of annotation never guarantees mutation safety.")]),
    ]
    for qx, qy, qh, qbullets in quads:
        _add_bullets_card(s2, qx, qy, 6.02, 2.58, qbullets, heading=qh, font_size=11)
    _add_guardrail_footer(s2, "Absence of an M-CSA or UniProt annotation never implies absence of catalytic function or mutation safety.")
    _add_notes(
        s2,
        "Slide 2 (0:45-1:30): Four real-world pitfalls surfaced in Phase 1. First, training-corpus overlap makes benchmarks look artificially easy. "
        "Second, datasets even contradict themselves on sign polarity (112 conflicts caught) and PDB author numbering shifts relative to UniProt (2,464 mismatches). "
        "Third, asymmetric monomers miss subunit interfaces and mistake buffer sulfate/glycerol for biological ligands (we filtered 21,992 entities). "
        "Fourth, stabilizing an active site often kills catalysis—exemplified later by N67W in Carbonic Anhydrase II.",
    )

    # ------------------------------------------------------------------
    # SLIDE 3 — End-to-End Architecture
    # ------------------------------------------------------------------
    s3 = prs.slides.add_slide(blank)
    _set_bg(s3)
    _add_header(s3, "Decoupled Local Architecture (Zero-Cost Workstation Stack)", 3, "ARCHITECTURE.md — FastAPI + SQLite WAL Persistent Worker + Subprocess Runners + Next.js/Mol*")

    # Visual pipeline diagram built cleanly with PPTX shapes
    flow_nodes = [
        (0.50, 1.35, 2.45, 1.65, "Next.js 15 + React 18\nTypeScript 5.7 + Mol* 4.10\n(6 PRD Screens, Port 3000)", BLUE),
        (3.45, 1.35, 2.55, 1.65, "FastAPI REST (/api/v1)\nBiotite 1.8.0 Context +\nConformal / OOD (Py 3.13)", TEAL),
        (6.50, 1.35, 2.65, 1.65, "SQLite WAL Database\n(busy_timeout=15000) +\nStandalone scan_worker.py", NAVY),
        (9.65, 1.35, 3.15, 1.65, "Isolated Subprocess Runners\nThermoMPNN (Py 3.12, MIT)\nSPURS (Py 3.12, MIT)", SLATE),
    ]
    for i, (nx, ny, nw, nh, ntxt, ncol) in enumerate(flow_nodes):
        sh = s3.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(nx), Inches(ny), Inches(nw), Inches(nh))
        sh.fill.solid()
        sh.fill.fore_color.rgb = ncol
        sh.line.fill.background()
        stf = sh.text_frame
        stf.word_wrap = True
        stf.vertical_anchor = MSO_ANCHOR.MIDDLE
        sp = stf.paragraphs[0]
        sp.alignment = PP_ALIGN.CENTER
        sr = sp.add_run()
        sr.text = ntxt
        sr.font.name = "Calibri"
        sr.font.size = Pt(12)
        sr.font.bold = True
        sr.font.color.rgb = WHITE
        if i < len(flow_nodes) - 1:
            arr = s3.shapes.add_shape(MSO_SHAPE.RIGHT_ARROW, Inches(nx + nw + 0.08), Inches(ny + 0.65), Inches(0.34), Inches(0.32))
            arr.fill.solid()
            arr.fill.fore_color.rgb = MUTED
            arr.line.fill.background()

    _add_bullets_card(
        s3,
        0.50,
        3.25,
        6.00,
        3.35,
        [
            ("Dependency Isolation", "ThermoMPNN and SPURS run inside pinned Python 3.12 virtualenvs via JSON subprocess bridges, avoiding PyTorch/PyG/FastAPI dependency hell."),
            ("Crash-Safe Async Queue", "Separate scan_worker.py recovers interrupted 'running' jobs at startup and logs failed_variants_detail explicitly."),
            ("Strict Zero-Budget Policy", "No PostgreSQL, Redis, Celery, auth, or paid GPU servers; reproducible native (.ps1/.sh) + Docker Compose profiles."),
        ],
        heading="Engineering Decisions",
        font_size=11,
    )
    _add_bullets_card(
        s3,
        6.75,
        3.25,
        6.05,
        3.35,
        [
            ("3-System Numbering Map", "Reconciles input_sequence, canonical_uniprot, and pdb_author (chain_id, auth_seq_id, ins_code) without silent shifts."),
            ("Offline Demo Pack (EC 1-4)", "Serves P9WGE7, Q7KIF2, P00720, P00918 from artifacts/demo_fixtures/ with zero outbound HTTP during viva."),
            ("Auditable Reports", "CSV/JSON/HTML exports embed sequence SHA256, model commits/hashes, M=19<20 warning, and citations (PDF deferred P1)."),
        ],
        heading="Reproducibility & Provenance",
        font_size=11,
    )
    _add_guardrail_footer(s3, "Offline Demo Pack packages only wwPDB CC0, UniProt/AFDB CC BY 4.0, M-CSA, and MIT model predictions — zero raw FireProtDB/ThermoMutDB rows.")
    _add_notes(
        s3,
        "Slide 3 (1:30-2:15): Under our zero-budget workstation constraint, we avoided Redis, Celery, and PostgreSQL. SQLite in WAL mode handles "
        "concurrent API reads while scan_worker.py executes full-chain scans asynchronously with crash recovery. Equally crucial: ThermoMPNN and SPURS "
        "run in isolated Python 3.12 virtualenvs over strict subprocess JSON contracts, resolving PyTorch conflicts while guaranteeing exact reproducibility.",
    )

    # ------------------------------------------------------------------
    # SLIDE 4 — Data Funnel & EC Skew (Figure 1)
    # ------------------------------------------------------------------
    s4 = prs.slides.add_slide(blank)
    _set_bg(s4)
    _add_header(s4, "Gate B: Data Harmonization, Hygiene & MMseqs2 30%-Cluster Splits", 4, "FireProtDB 2.0 + ThermoMutDB 2.0 -> 2,092 Clean Mutations Across 85 Clusters")
    _add_picture_fit(s4, FIG_DIR / "fig1_data_funnel_and_ec_skew.png", 0.45, 1.05, 12.43, 4.00)
    _add_bullets_card(
        s4,
        0.45,
        5.12,
        12.43,
        1.58,
        [
            ("Cluster-Disjoint Splits (MMseqs2 18-8cc5c+ds-1, 30% ID / 80% Cov)", "85 clusters -> 53 train (1,697 muts) / 20 calibration (269 muts) / 12 untouched test (126 muts)."),
            ("Feasibility Verdict (PRD Sec 6.5)", "Gate 1 & Gate 2 PASS; Gate 3 FAIL (only 14 stabilizing muts in test, 13 in common_test -> Precision@K exploratory). Path C from-scratch NN declared NO-GO."),
        ],
        font_size=11,
    )
    _add_guardrail_footer(s4, "Disclosed Dataset Biases: 66.2% EC 3 Hydrolase skew (>60% warning) and only 8.5% (177/2,092) stabilizing mutations.")
    _add_notes(
        s4,
        "Slide 4 (2:15-3:05): Figure 1 traces Phase 1. From 12.93M raw rows across FireProtDB 2.0 and ThermoMutDB 2.0, we stripped high-throughput "
        "Domainome/MegaScale proxy blocks, excluded 112 internal sign-polarity contradictions and 2,464 coordinate mismatches, deduplicated replicates, "
        "and clustered with MMseqs2 at 30% sequence identity in WSL2. Panel B candidly exposes our main dataset skew: 66.2% hydrolases (EC 3) and just 14 stabilizing test mutations.",
    )

    # ------------------------------------------------------------------
    # SLIDE 5 — Supervised-Training Exposure Audit & Pre-Registration
    # ------------------------------------------------------------------
    s5 = prs.slides.add_slide(blank)
    _set_bg(s5)
    _add_header(s5, "Supervised-Training Exposure Audit & Pre-Registration Discipline", 5, "MMseqs2 Homology Screen Against MegaScale (740,205 Seqs) & ThermoMPNN FireProt Splits")
    _add_bullets_card(
        s5,
        0.50,
        1.15,
        6.10,
        5.45,
        [
            ("Why Cluster Splits Alone Fail", "Pre-trained predictors memorize proteins seen in upstream supervised corpora even across cross-database merges."),
            ("Two-Layer Exposure Screen", "Ran mmseqs easy-search (--min-seq-id 0.3 -c 0.5) against MegaScale (SPURS & ThermoMPNN supervised set) and fireprot_splits.pkl (train+val)."),
            ("Exact Overlap Breakdown (85 Clusters)", "5/85 overlap MegaScale (80 clean clusters, 1,918 muts); 28/85 overlap conservative union -> 57 joint-zero-overlap clusters (471 muts)."),
            ("100% Clean Eval Splits", "All 20 calibration clusters and all 12 untouched test clusters have zero known supervised overlap."),
        ],
        heading="Exposure Stratification Results",
        font_size=12,
    )
    _add_bullets_card(
        s5,
        6.80,
        1.15,
        6.00,
        5.45,
        [
            ("Pre-Registration Before Unblinding", "Committed E1_PREREGISTRATION.md, E2_E5_PREREGISTRATION.md, and E3_E4_PREREGISTRATION.md before running on test."),
            ("Cluster-Macro Primary Endpoint", "Each 30%-id cluster weighted equally to prevent single heavily mutated proteins from dominating accuracy."),
            ("Paired Cluster Bootstrap (B = 10,000)", "Non-parametric cluster-level resampling computes 95% confidence intervals for pairwise model comparisons."),
            ("Hard Anti-Leakage Code Guards", "Automated pytest assertions block calibration/test rows from entering model fitting or CV tuning."),
        ],
        heading="Pre-Registered Statistical Governance",
        font_size=12,
    )
    _add_guardrail_footer(s5, "Unsupervised backbone/PLM pretraining corpora (ProteinMPNN, ESM-2) cannot be exhaustively audited and are disclosed in MODEL_CARD.md.")
    _add_notes(
        s5,
        "Slide 5 (3:05-3:45): Clustering our clean dataset wasn't enough if SPURS or ThermoMPNN saw those enzymes during upstream supervised training. "
        "We screened every sequence via MMseqs2 against 740,205 MegaScale sequences and ThermoMPNN's FireProt train+val splits. "
        "Every cluster in calibration and test has zero known overlap, while overlapping clusters in train let us quantify leakage inflation directly. "
        "All endpoints and cluster-bootstrap CIs were pre-registered before touching test.",
    )

    # ------------------------------------------------------------------
    # SLIDE 6 — Experiment E1 Results (Figure 2)
    # ------------------------------------------------------------------
    s6 = prs.slides.add_slide(blank)
    _set_bg(s6)
    _add_header(s6, "Experiment E1: Unseen-Cluster Parity, 14x Speedup & 2x-3x Leakage Proof", 6, "Gate D PASS — Primary Comparison on Common Untouched Test (10 Clusters / 117 Mutations)")
    _add_picture_fit(s6, FIG_DIR / "fig2_exposure_inflation_and_e1_parity.png", 0.45, 1.02, 12.43, 4.18)
    _add_bullets_card(
        s6,
        0.45,
        5.26,
        12.43,
        1.45,
        [
            ("Statistical Parity + 14x Speed", "SPURS (2.1394 [0.8788, 3.8500], PR-AUC 0.6642) vs ThermoMPNN (2.1925 [0.9569, 3.9154], rho=0.4602): dMAE = -0.0530 [-0.2713, +0.1051]. ThermoMPNN is ~14x faster (0.53 s vs 7.52 s CPU median) & 3x lighter RAM (1,868 vs 5,684 MB)."),
            ("Leakage & Outlier Sensitivity", "MegaScale overlap drops MAE 2x-3x to 0.62-0.72 kcal/mol. Excluding outlier P03958 (-8.64 kcal/mol) reduces 9-cluster MAE to 1.39 (SPURS) vs 1.45 (ThermoMPNN); cluster medians are 0.89 vs 1.09."),
        ],
        font_size=10,
    )
    _add_guardrail_footer(s6, "Exploratory Ranking Notice (Gate 3): Common-test stabilizing count is 13 (<50), so P@5 (1.00 SPURS / 0.80 ThermoMPNN) is descriptive only.")
    _add_notes(
        s6,
        "Slide 6 (3:45-4:40): Figure 2 shows two decisive findings. Left: MegaScale-overlapping clusters report 0.62 to 0.72 kcal/mol MAE, "
        "whereas zero-overlap unseen enzymes jump 2x-3x to 2.14 and 2.19 kcal/mol—largely driven by extreme outliers like P03958 (1.39 vs 1.45 excluding it). "
        "Center: SPURS and ThermoMPNN are statistically tied on unseen accuracy, both beat Phys GBDT and ESM-2 8M significantly, and ThermoMPNN runs 14x faster on CPU.",
    )

    # ------------------------------------------------------------------
    # SLIDE 7 — Experiment E2 & E5 Gate E NO-GO (Figure 3)
    # ------------------------------------------------------------------
    s7 = prs.slides.add_slide(blank)
    _set_bg(s7)
    _add_header(s7, "Experiments E2 & E5: Conditional Stacker Evaluation & Gate E NO-GO", 7, "Scientific Restraint (PRD Sec 8.4, 8.7) — Why EnzyStab V1 Drops Consensus Stacking")
    _add_picture_fit(s7, FIG_DIR / "fig3_gate_e_stacker_and_e5_ablations.png", 0.45, 1.02, 12.43, 4.18)
    _add_bullets_card(
        s7,
        0.45,
        5.26,
        12.43,
        1.45,
        [
            ("Path A Primary Failed Acceptance", "CV-selected ElasticNet (train MegaScale-unexposed 43 cl / 1,461 muts) scored 2.1756 MAE vs SPURS 2.1394 (+0.0362 [-0.1547, +0.2587]) -> Gate E NO-GO."),
            ("E5 Feature Ablations", "Adding Biotite + phys features added 0 net gain over base stacking (-0.0022); Path B (ESM-2 8M + Biotite) beat Phys Ridge (-0.3421) yet trailed 3D inverse folding (2.4355 MAE, rho=0.0244)."),
        ],
        font_size=10,
    )
    _add_guardrail_footer(s7, "V1 Production Policy: Do NOT force an underperforming custom consensus score; render normalized SPURS + ThermoMPNN side-by-side with |Disagreement|.")
    _add_notes(
        s7,
        "Slide 7 (4:40-5:25): In Phase 4, we tested lightweight regularized meta-regressors inside train via 5-fold GroupKFold. "
        "On untouched test, our ElasticNet stacker obtained +0.0362 worse MAE than standalone SPURS with CIs crossing zero, and its positive intercept hurt "
        "extreme stabilizers like P03958. Declaring an honest NO-GO per PRD Gate E prevented shipping biased consensus scores and keeps dual predictions transparent.",
    )

    # ------------------------------------------------------------------
    # SLIDE 8 — Experiment E4 Conformal & OOD (Figure 4A)
    # ------------------------------------------------------------------
    s8 = prs.slides.add_slide(blank)
    _set_bg(s8)
    _add_header(s8, "Experiment E4: Cluster-Aware Conformal Calibration & OOD Detection", 8, "Reserved Calibration Partition (M = 19 Common-Eligible Clusters / 255 Muts) -> Exploratory/Coarse")
    _add_picture_fit(s8, FIG_DIR / "fig4_e4_ood_and_e3_catalytic_triage.png", 0.45, 1.05, 7.65, 5.55)
    _add_bullets_card(
        s8,
        8.25,
        1.08,
        4.60,
        5.52,
        [
            ("Cluster Exchangeability", "Calibrated across M = 19 independent 30%-id clusters (never bloated per-row splits)."),
            ("Exploratory Widths & Coverage", "cluster_single_rep_90 (+/-5.31 SPURS, +/-5.36 ThermoMPNN) achieved 95.73% (112/117) untouched test coverage (83.24% macro; EC 3 outlier cluster 50%)."),
            ("Why Disagreement Fails Alone", "Both models share ProteinMPNN priors and fail together (disagreement rho approx 0 on test)."),
            ("Effective OOD Signals (Panel A)", "nearest_train_seq_id (rho = -0.4330) and esm2_cosine_dist (rho = +0.3750) track error and drive 'caution' / 'insufficient_evidence' abstention (15/126 test muts abstained)."),
        ],
        heading="Uncertainty & OOD Rules",
        font_size=11,
    )
    _add_guardrail_footer(s8, "M = 19 < 20 Mandatory Disclosure (PRD Sec 8.8): All V1 conformal intervals are labeled 'exploratory / coarse' with zero conditional coverage claim.", urgent=True)
    _add_notes(
        s8,
        "Slide 8 (5:25-6:15): Row-level conformal fails on proteins because single scans contribute hundreds of correlated mutations. "
        "We calibrated across 19 independent clusters—marked 'exploratory/coarse' because 19 is below PRD's 20-cluster floor—achieving 95.73% empirical test mutation coverage. "
        "Crucially, Panel A proves shared-backbone disagreement barely correlates with error; train sequence identity (-0.433) and ESM-2 distance (+0.375) catch OOD shifts instead.",
    )

    # ------------------------------------------------------------------
    # SLIDE 9 — Experiment E3 Catalytic & Biological Assembly Triage
    # ------------------------------------------------------------------
    s9 = prs.slides.add_slide(blank)
    _set_bg(s9)
    _add_header(s9, "Experiment E3: Catalytic, Ligand & Biological-Assembly Triage", 9, "Preventing Active-Site & Oligomer Interface Disruption Across 97 Enzymes & 11,780 Scan Variants")
    _add_bullets_card(
        s9,
        0.50,
        1.12,
        5.55,
        5.48,
        [
            ("89/97 (91.8%) Proteins Annotated", "Fuses M-CSA curated catalytic mechanisms (26 proteins), UniProtKB experimental ECO features (70), and separated homology ECO rules (38)."),
            ("21,992 Crystal Additives Excluded", "Biotite preserves 21 genuine metal/cofactor enzymes while filtering crystallographic waters/salts (HOH, SO4, GOL, PEG)."),
            ("Biological Assembly SASA", "Computes delta_rSASA_interface on biological assemblies (34 benchmark flags > 0.1); explicitly marks AlphaFold monomers as carrying zero oligomer evidence."),
            ("Multi-View Prioritization (Panel B)", "Naive Top-20 stability picks hit active pockets or interfaces 25-100% of the time; Risk-Aware Pareto surfaces safe distal mutations."),
        ],
        heading="Functional Context Engineering",
        font_size=11,
    )
    _add_picture_fit(s9, FIG_DIR / "fig4_e4_ood_and_e3_catalytic_triage.png", 6.20, 1.12, 6.65, 5.48)
    _add_guardrail_footer(s9, "Stability is not activity — E3 proximity bands (Direct, <5 A, 5-8 A, >8 A, Interface) are triage warnings only, never activity assays.", urgent=True)
    _add_notes(
        s9,
        "Slide 9 (6:15-7:00): Experiment E3 guards functional machinery using curated M-CSA sites, ECO-stratified UniProt features, genuine biological metals/cofactors, "
        "and biological-assembly interface SASA—excluding nearly 22,000 crystallization waters and additives. Panel B shows why naive Top-K stability ranking breaks enzymes: "
        "up to 100% of Top-5 or Top-20 picks lie within 8 Angstroms of functional pockets or oligomer interfaces.",
    )

    # ------------------------------------------------------------------
    # SLIDE 10 — Case Studies: P9WGE7 & P00918
    # ------------------------------------------------------------------
    s10 = prs.slides.add_slide(blank)
    _set_bg(s10)
    _add_header(s10, "Case Studies: Oligomer Interface Trap (P9WGE7) & Test OOD Trap (P00918)", 10, "Live Full-Chain Saturation Scans Proving Why Biological Assembly & Pareto Sorting Matter")
    _add_bullets_card(
        s10,
        0.50,
        1.15,
        6.00,
        5.45,
        [
            ("Resolved Assembly", "Experimental 1IDS-assembly1.cif (4-chain tetramer) + 4 FE ions (656 crystal HOH excluded); 3,762 variants scanned (562 abstained, 21 Pareto Rank #1)."),
            ("Monomer-Blind Trap: E63C", "Strong stabilization (-1.0004 / -1.0025 kcal/mol) & >8 A from UniProt/FE sites — BUT assembly d_rSASA = 0.3527 catches deep tetramer interface burial!"),
            ("Active-Pocket Hit: H73W", "Stability #1 (-1.7160 / -1.5763) sits just 3.51 A from metal-coordinating site."),
            ("Pareto Winner: D101A", "Consensus stabilizer (-0.7970 / -0.8300, diff 0.0327), d_rSASA = 0.0, clean 20.0 A clearance from active/FE residues."),
        ],
        heading="P9WGE7 — M. tb Iron SOD (EC 1, 1IDS)",
        font_size=11,
    )
    _add_bullets_card(
        s10,
        6.80,
        1.15,
        6.00,
        5.45,
        [
            ("OOD & Predicted Monomer", "Untouched zero-overlap test cluster (nearest_train_seq_id = 0.0, ESM-2 cos dist 0.02129); AlphaFold AF-P00918-F1 carries zero assembly evidence (4,940 variants)."),
            ("Active-Site Trap: N67W", "Stability-First Rank #1 (-1.3323 / -1.3918, pLDDT 97.69) hits Direct overlap (0.0 A UniProt / 3.03 A M-CSA)! (100% of ThermoMPNN Top-5 <5 A)."),
            ("Pareto Trade-Off: V222L", "Retains stabilization (-1.2662 / -1.2800) with 7.29 A M-CSA clearance and pLDDT 98.25, alongside OOD caution."),
            ("High-Clearance Pick: K39I", "Tight agreement (-0.7438 / -0.7476, diff 0.0039) at 18.02 A M-CSA clearance."),
        ],
        heading="P00918 — Carbonic Anhydrase II (EC 4, Test OOD)",
        font_size=11,
    )
    _add_guardrail_footer(s10, "Both D101A and V222L require experimental Tm and activity validation; AlphaFold DB AF-P00918-F1 carries zero biological-assembly oligomer evidence.")
    _add_notes(
        s10,
        "Slide 10 (7:00-7:55): Two biological case studies illustrate EnzyStab's practical triage power. On tetrameric Iron SOD (P9WGE7), E63C passes sequence/monomer "
        "checks easily yet buries across the 4-chain interface (delta rSASA 0.3527), shifting engineering focus to D101A at 20 Angstroms clearance. On unseen Human Carbonic "
        "Anhydrase II (P00918), Stability-First picks N67W right inside the active pocket (0.0 A), whereas Pareto Frontier surfaces V222L and K39I with explicit OOD caution.",
    )

    # ------------------------------------------------------------------
    # SLIDE 11 — Live Offline Demo & Mol* UI Screenshot (Figure 5)
    # ------------------------------------------------------------------
    s11 = prs.slides.add_slide(blank)
    _set_bg(s11)
    _add_header(s11, "Live System Walkthrough: Zero-Network EC 1-EC 4 Offline Demo & Mol* 3D", 11, "P9WGE7 (1IDS Tetramer) Pareto Dashboard & D101A Inspection in Local Browser (VIVA_DEMO_RUNBOOK.md)")
    fig5 = FIG_DIR / "fig5_ui_molstar_demo.png"
    if fig5.exists():
        _add_picture_fit(s11, fig5, 0.45, 1.02, 12.43, 4.42)
    else:
        _add_bullets_card(s11, 0.45, 1.05, 12.43, 4.35, [("Live Browser Demo", "Launch via .\\scripts\\start_local.ps1 -> http://localhost:3000")], font_size=14)
    _add_bullets_card(
        s11,
        0.45,
        5.50,
        12.43,
        1.22,
        [
            ("Live 4-Stop Tour (1920x1080 Above: Screen 4 Pareto + Screen 5 Mol* 1IDS D101A)", "1) P00720 (2LZM): C54T (-0.69/-0.81, 17.4 A);  2) P9WGE7 (1IDS): E63C interface trap vs D101A;  3) P00918 (AF-F1): N67W trap vs V222L Pareto + OOD caution;  4) Q7KIF2 (1JLV dimer): T165M + Export HTML."),
        ],
        font_size=10,
    )
    _add_guardrail_footer(s11, "Live UI displays persistent 'Stability is not activity' bar, Offline Demo badge, and M=19<20 exploratory conformal widths on every candidate.")
    _add_notes(
        s11,
        "Slide 11 (7:55-9:55 — Live Demo Cue): Transition cleanly to http://localhost:3000 running via ./scripts/start_local.ps1 with ENZYSTAB_OFFLINE_DEMO=true. "
        "Follow docs/VIVA_DEMO_RUNBOOK.md across the 4 fixtures: P00720 C54T (showing skipped crystal mismatches), P9WGE7 E63C interface trap vs D101A in Mol*, "
        "P00918 N67W active-site trap vs V222L under Stability-First -> Risk-Aware Pareto toggle, and Q7KIF2 Export HTML audit report.",
    )

    # ------------------------------------------------------------------
    # SLIDE 12 — Software Rigor, Measured Latency & Clean-Clone Verification
    # ------------------------------------------------------------------
    s12 = prs.slides.add_slide(blank)
    _set_bg(s12)
    _add_header(s12, "Software Engineering Rigor, Workstation Latency & Gate H Release", 12, "Measured CPU Latencies (i5-1155G7, 15.65 GB RAM) & Fresh Git Clean-Clone Verification")
    _add_bullets_card(
        s12,
        0.50,
        1.12,
        6.10,
        5.48,
        [
            ("Health & Cached Resolve", "GET /api/v1/health P50 5.05 ms; cached P00720 (164 aa) resolve P50 192.62 ms (P95 276.14 ms, meets <500 ms PRD target)."),
            ("SQLite Cache Speedup", "Cold single-mutation dual run (SPURS + ThermoMPNN) 36.98 s -> warm SQLite cache P50 583.73 ms (~63x faster)."),
            ("Async WAL Queue", "Live 19-mut site saturation enqueues HTTP 202 in 173.07 ms; persistent scan_worker.py finishes in 36.75 s."),
            ("Offline Demo & Exports", "EC 1-4 fixtures (3,078-4,940 muts) load in 150-244 ms; CSV/JSON/HTML full exports P50 114-196 ms."),
        ],
        heading="Measured CPU Latencies (latency_benchmark_v1.json)",
        font_size=11,
    )
    _add_bullets_card(
        s12,
        6.80,
        1.12,
        6.00,
        5.48,
        [
            ("Workspace Full Suite", "36 / 36 Python tests pass (288.00 s live integration) + Next.js tsc --noEmit, next build (3.9 s), and 3/3 PRD Sec 9.3 safety tests."),
            ("Clean-Clone Check (%TEMP%)", "135 tracked files: 0 secret hits, 0 raw FireProtDB/ThermoMutDB rows, 29 passed / 7 clean artifact-guarded skips on bare checkout + clean npm ci."),
            ("All 8 PRD Sec 17.4 E2E Scenarios", "Verified live in clean clone: resolve, T157 mapping, dual prediction, 19-variant saturation worker, Pareto table, 2LZM Mol*, exports, E1 config."),
            ("Docker & Native Parity", "docker-compose.yml YAML validated statically; native 3-process stack verified live (Docker Desktop absent on host)."),
        ],
        heading="Gate H Release Verification (v1.0.0-enzystab-v1)",
        font_size=11,
    )
    _add_guardrail_footer(s12, "Zero mocked timing claims: offline full-chain scans (3,078-4,940 muts) measure ~143-248 ms JSON/Pareto slicing and are reported honestly.")
    _add_notes(
        s12,
        "Slide 12 (9:55-10:35): Every engineering timing was benchmarked on our CPU-only i5 laptop. Cached resolution takes 193 ms, warm prediction cache cuts dual-model runtime "
        "from 37 seconds to 584 ms (~63x speedup), and 19-variant saturation jobs enqueue non-blockingly in 173 ms. Under Gate H, we verified a fresh git clone from scratch: "
        "0 secret hits, clean Mol* frontend build, 36/36 Python tests passing, and all 8 PRD acceptance scenarios verified.",
    )

    # ------------------------------------------------------------------
    # SLIDE 13 — Limitations, Licensing & V2 Roadmap
    # ------------------------------------------------------------------
    s13 = prs.slides.add_slide(blank)
    _set_bg(s13)
    _add_header(s13, "Honest Limitations, IP Hygiene & Disciplined V2 Scope", 13, "Transparent Scientific Boundaries (MODEL_CARD.md, DATA_CARD.md, THIRD_PARTY_LICENSES.md)")
    _add_bullets_card(
        s13,
        0.50,
        1.15,
        3.95,
        5.42,
        [
            ("Calibration Floor (M=19<20)", "Exploratory conformal intervals provide marginal coverage, not EC-conditional guarantees."),
            ("66.2% EC 3 Hydrolase Skew", "Limited coverage of ligases (12) and translocases (1)."),
            ("Sparse Stabilizers", "Only 13 common-test stabilizing muts (Gate 3 exploratory)."),
        ],
        heading="Statistical Boundaries",
        font_size=11,
    )
    _add_bullets_card(
        s13,
        4.68,
        1.15,
        3.95,
        5.42,
        [
            ("Stability != Activity", "Ignores kcat/KM, substrate binding, soluble expression, and conformational kinetics."),
            ("Shared Backbone Blind Spots", "SPURS & ThermoMPNN both rely on ProteinMPNN representations."),
            ("Strict IP Compliance", "Zero FireProtDB/ThermoMutDB measurement redistribution in git or demo pack."),
        ],
        heading="Biophysical & IP Scope",
        font_size=11,
    )
    _add_bullets_card(
        s13,
        8.86,
        1.15,
        3.95,
        5.42,
        [
            ("Expanded Calibration", "Scale to M >= 30 clusters with Mondrian EC stratification."),
            ("Higher-Order Engineering", "Multi-point epistasis (ThermoMPNN-D), delta-Tm, & pH/cosolvent modeling."),
            ("Clinical / Lab Extensions", "Wet-lab assay loop & optional P1 PDF export (strictly post-V1)."),
        ],
        heading="Future V2 Roadmap",
        font_size=11,
    )
    _add_guardrail_footer(s13, "Strict V1 Discipline: All V2 directions remain deferred — zero unverified epistatic or conditional-coverage features were rushed into V1.")
    _add_notes(
        s13,
        "Slide 13 (10:35-11:10): Good biotechnology engineering owns its boundaries. Nineteen calibration clusters leave intervals exploratory, 66% of mutations are hydrolases, "
        "and ddG ignores turnover rate, expression, pH, and epistasis. Those exact limitations frame a clean V2 roadmap once more non-overlapping enzyme clusters become available.",
    )

    # ------------------------------------------------------------------
    # SLIDE 14 — Conclusion & Q&A Cheat-Sheet
    # ------------------------------------------------------------------
    s14 = prs.slides.add_slide(blank)
    _set_bg(s14)
    _add_header(s14, "Conclusion (Gates A-H PASS) & Anticipated Examiner Q&A", 14, "Release v1.0.0-enzystab-v1 (c0b6d79) — Scientific Rigor + Zero-Cost Engineering Delivery")
    _add_bullets_card(
        s14,
        0.50,
        1.15,
        5.25,
        5.42,
        [
            ("All 8 Gates Complete", "Gates A-H passed on frozen cluster splits (2,092 muts / 85 clusters) and pre-registered E1-E5 protocols."),
            ("Key Scientific Verdict", "Overlap deflates error 2x-3x; SPURS & ThermoMPNN tie on unseen accuracy (ThermoMPNN 14x faster); Path A stacker cleanly rejected (NO-GO)."),
            ("Actionable Context & UI", "Cluster conformal bands, sequence/ESM-2 OOD alerts, 21,992 additive exclusions, and Mol* Pareto workspace running at Rs 0."),
        ],
        heading="Project Synthesis",
        font_size=11,
    )
    _add_bullets_card(
        s14,
        5.95,
        1.15,
        6.85,
        5.42,
        [
            ("Q1: Why show a NO-GO custom stacker?", "Rejecting +0.0362 worse MAE under pre-registered rules prevents deploying leaky/biased scores and preserves dual transparency."),
            ("Q2: Why subprocess virtualenvs?", "Upstream PyTorch/PyG pins in ThermoMPNN & SPURS clash with Python 3.13 FastAPI/Biotite; JSON adapters keep checkpoints pinned."),
            ("Q3: Why cluster-level conformal?", "DMS proteins correlate hundreds of rows; cluster exchangeability prevents severe under-coverage on unseen enzymes."),
            ("Q4: Why SQLite WAL over Redis/Celery?", "Zero external daemons at Rs 0 budget with concurrent reads, atomic job claims, and startup crash recovery."),
            ("Q5: How are database licenses respected?", "Demo pack bundles only CC0 PDB, CC BY 4.0 UniProt/AFDB, M-CSA, and MIT predictions — zero raw FireProtDB/ThermoMutDB rows."),
        ],
        heading="Examiner Q&A Ready Anchors",
        font_size=10,
    )
    _add_guardrail_footer(s14, "Thank you! Ready for live demonstration & panel questions. Mandatory principle: Stability is not activity (M = 19 < 20 exploratory conformal).")
    _add_notes(
        s14,
        "Slide 14 (11:10-12:00+): To conclude, EnzyStab V1 passed all eight PRD gates from environment reproducibility to clean-clone release. "
        "Its key thesis contribution bridges scientific rigor and practical software: exposing 2x-3x overlap inflation, honestly rejecting an underperforming stacker, "
        "anchoring uncertainty in cluster conformal and sequence OOD signals, and uniting M-CSA/UniProt/Biotite assembly warnings in an offline-ready Mol* tool. Thank you!",
    )

    OUT_PPTX.parent.mkdir(parents=True, exist_ok=True)
    prs.save(OUT_PPTX)
    print(f"Saved 14-slide Viva PowerPoint deck: {OUT_PPTX.relative_to(ROOT)} ({OUT_PPTX.stat().st_size:,} bytes)")
    return OUT_PPTX


if __name__ == "__main__":
    build_deck()
