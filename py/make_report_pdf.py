"""Build the report PDF by rendering results/REPORT.md, then appending every figure.

The previous version carried the whole report as hardcoded prose, which drifted
out of step with the analysis. This one renders the markdown, so the PDF and
REPORT.md can never disagree again.

The one exception is the closing appendix page (CLOSING_TABLE below): a
component/purpose/status summary that is deliberately PDF-only and lives last,
after the figures. It carries no analysis numbers that REPORT.md also states,
so it cannot drift against the results; its rows mirror
results/tables/planned_vs_done_checklist.csv.
"""
from __future__ import annotations

import html
import re
from pathlib import Path

from reportlab.lib.colors import HexColor, white
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (
    Image,
    KeepTogether,
    ListFlowable,
    ListItem,
    PageBreak,
    Paragraph,
    SimpleDocTemplate,
    Spacer,
    Table,
    TableStyle,
)

ROOT = Path(__file__).resolve().parents[1]
FIGURES = ROOT / "results" / "figures"
REPORT_MD = ROOT / "results" / "REPORT.md"
OUT = ROOT / "results" / "CXCL16_CXCR6_CSF_report.pdf"
DESKTOP = Path.home() / "Desktop" / "CXCL16_CXCR6_CSF_report.pdf"

NAVY = HexColor("#1B3A4B")
TEAL = HexColor("#0F6C6C")
RULE = HexColor("#D5DDD8")
ROW = HexColor("#F4F7F6")
MUTED = HexColor("#4A5854")

# Figures appended after the text, in reading order.
FIGURE_ORDER = [
    ("figure5_synthesis.png", "Synthesis: axis strength by condition, sender and receiver, the "
                              "CXCL16-CXCR6 ablation, and the cross-disease evidence ledger."),
    ("figure1_setup_signature.png", "Setup: annotation, CXCL16/CXCR6 localisation, ICANS "
                                    "differential expression and GSEA."),
    ("figure2_communication.png", "Ligand-receptor communication across the four conditions."),
    ("figure3_crossdisease.png", "AUCell signature transfer into AD and shared/distinct counts."),
    ("figure_tcr.png", "TCR repertoire: clonal size classes, CXCR6+ vs CXCR6- expansion paired "
                       "by patient, and repertoire richness."),
    ("figure_nichenet.png", "NicheNet ligand activity for CXCR6+ T cells, and ligand-target "
                            "regulatory potential."),
    ("figure_spatial.png", "Visium HD section GSM8968967: myeloid, CXCL16, choroid plexus, "
                           "T-cell, CXCR6 and neighbourhood CXCL16."),
    ("figure_car.png", "CAR construct distribution and the Decision 3 CAR-independence test."),
    ("figure_stability.png", "Leave-one-patient-out and bootstrap stability, and communication "
                             "robustness across seeds and downsample sizes."),
    ("figure_abundance.png", "Differential abundance by propeller with empirical-Bayes "
                             "moderation."),
    ("figure_protein_cxcl16.png", "CSF CXCL16 protein against neurodegeneration markers "
                                  "(Piehl et al. S6)."),
    ("figure_ncm_rescue.png", "Marker-based rescue of non-classical monocytes."),
    ("figure_harmony.png", "Merged embedding before and after Harmony, visualisation only."),
    ("umap_icans.png", "ICANS annotation UMAP with CXCL16 and CXCR6."),
    ("umap_ad.png", "AD annotation UMAP with CXCL16 and CXCR6."),
    ("dotplot_ligands_icans.png", "ICANS sender/receiver expression check."),
    ("dotplot_ligands_ad.png", "AD sender/receiver expression check."),
]


def register_fonts() -> tuple[str, str]:
    regular = Path(r"C:\Windows\Fonts\segoeui.ttf")
    bold = Path(r"C:\Windows\Fonts\segoeuib.ttf")
    if regular.exists() and bold.exists():
        pdfmetrics.registerFont(TTFont("ReportSans", str(regular)))
        pdfmetrics.registerFont(TTFont("ReportSans-Bold", str(bold)))
        return "ReportSans", "ReportSans-Bold"
    return "Helvetica", "Helvetica-Bold"


FONT, FONT_BOLD = register_fonts()


def make_styles() -> dict:
    base = getSampleStyleSheet()
    return {
        "title": ParagraphStyle("TitleC", parent=base["Title"], fontName=FONT_BOLD,
                                fontSize=21, leading=25, textColor=NAVY, spaceAfter=10),
        "subtitle": ParagraphStyle("SubC", parent=base["Normal"], fontName=FONT,
                                   fontSize=11, leading=15, textColor=MUTED, spaceAfter=14),
        "h1": ParagraphStyle("H1C", parent=base["Heading1"], fontName=FONT_BOLD, fontSize=15,
                             leading=19, textColor=NAVY, spaceBefore=16, spaceAfter=7),
        "h2": ParagraphStyle("H2C", parent=base["Heading2"], fontName=FONT_BOLD, fontSize=12,
                             leading=16, textColor=TEAL, spaceBefore=11, spaceAfter=5),
        "h3": ParagraphStyle("H3C", parent=base["Heading3"], fontName=FONT_BOLD, fontSize=10.5,
                             leading=14, textColor=TEAL, spaceBefore=9, spaceAfter=4),
        "body": ParagraphStyle("BodyC", parent=base["Normal"], fontName=FONT, fontSize=9.5,
                               leading=13.6, alignment=TA_LEFT, textColor=HexColor("#1F2A2E"),
                               spaceAfter=6),
        "cell": ParagraphStyle("CellC", parent=base["Normal"], fontName=FONT, fontSize=7.6,
                               leading=10, textColor=HexColor("#1F2A2E")),
        "cellhead": ParagraphStyle("CellH", parent=base["Normal"], fontName=FONT_BOLD,
                                   fontSize=7.6, leading=10, textColor=white),
        "caption": ParagraphStyle("CapC", parent=base["Normal"], fontName=FONT, fontSize=8.4,
                                  leading=11.4, textColor=MUTED, spaceBefore=4, spaceAfter=12),
        # Tighter variants, used only by the appendix table so 27 rows fit one page.
        "cell_sm": ParagraphStyle("CellS", parent=base["Normal"], fontName=FONT, fontSize=7.1,
                                  leading=9.1, textColor=HexColor("#1F2A2E")),
        "cellhead_sm": ParagraphStyle("CellHS", parent=base["Normal"], fontName=FONT_BOLD,
                                      fontSize=7.1, leading=9.1, textColor=white),
    }


S = make_styles()


def inline(text: str) -> str:
    """Markdown inline -> reportlab markup."""
    text = html.escape(text, quote=False)
    text = re.sub(r"`([^`]+)`", r'<font face="Courier" size="8.4">\1</font>', text)
    text = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", text)
    text = re.sub(r"(?<!\*)\*([^*]+)\*(?!\*)", r"<i>\1</i>", text)
    return text


def split_row(line: str) -> list[str]:
    return [c.strip() for c in line.strip().strip("|").split("|")]


def build_table(rows: list[list[str]], usable_w: float,
                weights: list[float] | None = None, compact: bool = False) -> Table:
    header, body = rows[0], rows[1:]
    ncols = len(header)
    if weights is None:
        weights = []
        for i in range(ncols):
            longest = max([len(header[i])] + [len(r[i]) if i < len(r) else 0 for r in body])
            weights.append(max(longest, 6))
    total = sum(weights)
    widths = [usable_w * w / total for w in weights]
    # Keep any column from collapsing.
    floor = usable_w * 0.06
    widths = [max(w, floor) for w in widths]
    scale = usable_w / sum(widths)
    widths = [w * scale for w in widths]

    hstyle = S["cellhead_sm" if compact else "cellhead"]
    cstyle = S["cell_sm" if compact else "cell"]
    pad = 2 if compact else 3
    data = [[Paragraph(inline(c), hstyle) for c in header]]
    for r in body:
        padded = r + [""] * (ncols - len(r))
        data.append([Paragraph(inline(c), cstyle) for c in padded[:ncols]])
    tbl = Table(data, colWidths=widths, repeatRows=1, hAlign="LEFT")
    tbl.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), NAVY),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [white, ROW]),
        ("GRID", (0, 0), (-1, -1), 0.4, RULE),
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("LEFTPADDING", (0, 0), (-1, -1), 4),
        ("RIGHTPADDING", (0, 0), (-1, -1), 4),
        ("TOPPADDING", (0, 0), (-1, -1), pad),
        ("BOTTOMPADDING", (0, 0), (-1, -1), pad),
    ]))
    return tbl


def render_markdown(md: str, usable_w: float) -> list:
    story, lines, i = [], md.splitlines(), 0
    pending_bullets: list[str] = []

    def flush_bullets():
        # Items arrive already converted to reportlab markup, so do not escape them again.
        nonlocal pending_bullets
        if pending_bullets:
            story.append(ListFlowable(
                [ListItem(Paragraph(b, S["body"]), leftIndent=12) for b in pending_bullets],
                bulletType="bullet", start="square", leftIndent=14, bulletFontSize=6))
            story.append(Spacer(1, 4))
            pending_bullets = []

    while i < len(lines):
        line = lines[i].rstrip()
        stripped = line.strip()

        if not stripped:
            flush_bullets(); i += 1; continue
        if stripped.startswith("---") and set(stripped) <= {"-"}:
            flush_bullets(); story.append(Spacer(1, 6)); i += 1; continue

        if stripped.startswith("#"):
            flush_bullets()
            level = len(stripped) - len(stripped.lstrip("#"))
            text = stripped.lstrip("#").strip()
            if level == 1:
                story.append(Paragraph(inline(text), S["title"]))
            elif level == 2:
                story.append(Paragraph(inline(text), S["h1"]))
            else:
                story.append(Paragraph(inline(text), S["h2" if level == 3 else "h3"]))
            i += 1; continue

        # table
        if stripped.startswith("|") and i + 1 < len(lines) and re.match(
                r"^\|[\s:|-]+\|$", lines[i + 1].strip()):
            flush_bullets()
            rows = [split_row(stripped)]
            i += 2
            while i < len(lines) and lines[i].strip().startswith("|"):
                rows.append(split_row(lines[i].strip()))
                i += 1
            story.append(build_table(rows, usable_w))
            story.append(Spacer(1, 9))
            continue

        m = re.match(r"^[-*]\s+(.*)", stripped)
        if m:
            pending_bullets.append(inline(m.group(1))); i += 1; continue
        m = re.match(r"^(\d+)\.\s+(.*)", stripped)
        if m:
            pending_bullets.append(f"<b>{m.group(1)}.</b> {inline(m.group(2))}")
            i += 1; continue

        flush_bullets()
        para = [stripped]
        i += 1
        while i < len(lines) and lines[i].strip() and not re.match(
                r"^([#|>\-*]|\d+\.)", lines[i].strip()):
            para.append(lines[i].strip()); i += 1
        story.append(Paragraph(inline(" ".join(para)), S["body"]))

    flush_bullets()
    return story


def figure_flowable(path: Path, caption: str, usable_w: float, max_h: float) -> KeepTogether:
    from PIL import Image as PILImage
    with PILImage.open(path) as im:
        w, h = im.size
    scale = min(usable_w / w, max_h / h)
    img = Image(str(path), width=w * scale, height=h * scale)
    img.hAlign = "CENTER"
    return KeepTogether([img, Paragraph(inline(caption), S["caption"])])


def header_footer(canvas, doc) -> None:
    canvas.saveState()
    canvas.setFont(FONT, 7.5)
    canvas.setFillColor(MUTED)
    canvas.drawString(18 * mm, A4[1] - 12 * mm, "CXCL16-CXCR6 in ICANS and Alzheimer's CSF")
    canvas.drawRightString(A4[0] - 18 * mm, 12 * mm, f"Page {doc.page}")
    canvas.setStrokeColor(RULE)
    canvas.setLineWidth(0.4)
    canvas.line(18 * mm, A4[1] - 14 * mm, A4[0] - 18 * mm, A4[1] - 14 * mm)
    canvas.restoreState()


# Final page: every component of the project, what it does, and where it stands.
# Order follows results/tables/planned_vs_done_checklist.csv.
CLOSING_TABLE: list[list[str]] = [
    ["Component", "What it does", "Status"],
    ["Pipeline and config",
     "23 numbered steps run by a single command, against a frozen config and pinned package "
     "versions, so the whole analysis rebuilds from the raw GEO deposits.", "Done"],
    ["Shared annotation",
     "CellTypist Immune_All_Low labels collapsed into one label set used by both datasets, so "
     "ICANS and Alzheimer's cell types are directly comparable.", "Done"],
    ["Sanity gate",
     "Confirms CXCL16 sits on myeloid cells and CXCR6 on T cells, and that each source paper's "
     "published findings re-emerge, before any new claim is made.", "Done"],
    ["Differential abundance",
     "propeller (speckle) reimplemented in Python: tests whether cell-type proportions shift "
     "with disease, with empirical-Bayes moderation on patient-level proportions.", "Done"],
    ["Pseudobulk DE",
     "Sums counts per patient per cell type and runs DESeq2, so the patient is the unit of "
     "replication rather than the cell. The AD model adds age and sex.", "Done"],
    ["CXCR6+ signature",
     "Paired within-patient DE between CXCR6+ and CXCR6- T cells, excluding CXCR6 itself plus "
     "CAR, mitochondrial, ribosomal and cell-cycle genes to avoid circularity.", "Done, thin"],
    ["Module-score sensitivity",
     "Repeats the signature using a continuous CXCR6 score instead of a positive/negative "
     "split, to show the result does not hang on one threshold.", "Done"],
    ["GSEA",
     "Ranks the signature against Hallmark, KEGG and Su et al.'s brain-resident CD8 gene set "
     "to name the biology behind the gene list.", "Done"],
    ["TCR repertoire",
     "Pairs CDR3 clonotypes onto each T cell to ask whether CXCR6+ cells are clonally "
     "expanded. They are not: 6.9% against 19.8%, in 4 of 4 patients.", "Done (new)"],
    ["Communication",
     "LIANA+ scores ligand-receptor activity across all four conditions with sender and "
     "receiver expression checked. Stands in for R CellChat, whose scorer it includes.",
     "Done, substitution"],
    ["Axis ablation",
     "Deletes CXCL16-CXCR6 from the interaction database and re-runs, testing whether the axis "
     "carries the network. It does not: 124 to 123 pairs, a 1% change.", "Done (new)"],
    ["NicheNet activity",
     "Scores which ligands best explain the receiver's gene programme, against NicheNet's own "
     "published prior, reimplemented in Python because this machine has no R.", "Done (new)"],
    ["Communication robustness",
     "Repeats the inference at two downsampling depths by three seeds, 24 runs, to check the "
     "axis is not an artefact of sequencing depth or of one random seed.", "Done (new)"],
    ["Spatial, Visium HD",
     "Tests on an ICANS brain section whether CXCL16 is co-located with myeloid cells. It is "
     "(rho 0.247). Adjacency and choroid enrichment are reported as negatives.", "Done (new)"],
    ["Signature transfer",
     "Scores the ICANS signature in Alzheimer's cells with AUCell and tests it per patient "
     "against a 100-set matched null.", "Done"],
    ["Tier A concordance",
     "Correlates this reanalysis against Piehl's published supplementary tables, a check that "
     "does not depend on our own sparse AD FDR table. Spearman 0.61 to 0.75.", "Done"],
    ["Shared versus distinct",
     "Splits genes, pathways and ligand-receptor pairs into shared, ICANS-only and AD-only, "
     "with the overlap drawn as an UpSet plot.", "Done"],
    ["Stability",
     "Drops one patient at a time and bootstraps the cohort, separating findings that survive "
     "resampling from those that do not.", "Done (new)"],
    ["Protein link",
     "Correlates CSF CXCL16 protein against neurodegeneration markers from Piehl's S6 tables. "
     "NFL r = 0.65 in MCI-AD.", "Done (new)"],
    ["Decision 3, CAR independence",
     "Tests whether the signature is driven by CAR transcript. The count-threshold core is "
     "CAR-linked; the module-score core is not, so use the module-score version.", "Done (new)"],
    ["Harmony embedding",
     "Merges both datasets into one embedding for figures only. Disease and batch are "
     "perfectly confounded here, so no statistic is computed on these coordinates.",
     "Done (new)"],
    ["Figures",
     "17 panels, including the one-page synthesis figure that carries the whole argument and "
     "the evidence ledger.", "Done"],
    ["Report, PDF and gate",
     "This document, rendered from REPORT.md so the two can never disagree, plus a 24-check "
     "verification script that must print 24/24 after any rerun.", "Done"],
    ["AD reproduction",
     "CXCR6 direction in impaired CD8 TEM recovered (log2FC 0.33) but FDR recovery failed. "
     "Tier A concordance is the check that stands in for it.", "Partial"],
    ["Non-classical monocytes",
     "Marker-based rescue recovers 59 cells in ICANS but 0 in AD: CD14 is detected across "
     "every AD myeloid subcluster, so this comparison stays open.", "Not recoverable"],
    ["scCODA abundance",
     "Superseded by propeller, which the project guide prefers and which gives moderated "
     "patient-level tests directly.", "Superseded"],
    ["R CellChat and nichenetr",
     "Cannot be installed: no R and no C++ compiler on this machine. LIANA+ and a Python "
     "NicheNet reimplementation are the substitutions, both stated in the report.",
     "Substitution"],
]

CLOSING_INTRO = (
    "Every component, in the order it runs. *Substitution* means the planned tool could not run "
    "on this machine and a named replacement was used; *new* marks work added in the close-out "
    "pass. Same rows without explanations: `results/tables/planned_vs_done_checklist.csv`."
)


def closing_page(usable_w: float) -> list:
    """The final page: every component, its purpose, and its status."""
    return [
        PageBreak(),
        Paragraph(inline("Appendix \u2014 what is in this project, "
                         "and what each part does"), S["h1"]),
        Paragraph(inline(CLOSING_INTRO), S["body"]),
        build_table(CLOSING_TABLE, usable_w, weights=[19, 64, 17], compact=True),
    ]


def build() -> Path:
    doc = SimpleDocTemplate(
        str(OUT), pagesize=A4, leftMargin=18 * mm, rightMargin=18 * mm,
        topMargin=20 * mm, bottomMargin=18 * mm,
        title="CXCL16-CXCR6 in ICANS and Alzheimer's CSF",
        author="Cross-disease CSF analysis",
    )
    usable_w = doc.width

    if not REPORT_MD.exists():
        raise FileNotFoundError(f"missing {REPORT_MD}")
    story = render_markdown(REPORT_MD.read_text(encoding="utf-8"), usable_w)

    story.append(PageBreak())
    story.append(Paragraph("Result figures", S["title"]))
    story.append(Paragraph(
        "Every figure produced by the pipeline, at full width. Each is regenerated from "
        "files in results/ by its own script, so nothing here is hand-edited.", S["body"]))
    story.append(Spacer(1, 8))

    missing = []
    for name, caption in FIGURE_ORDER:
        path = FIGURES / name
        if not path.exists():
            missing.append(name)
            continue
        # Pass markdown, not reportlab markup: figure_flowable() runs inline(),
        # which html-escapes first, so pre-inserted <b>/&mdash; would render literally.
        story.append(figure_flowable(path, f"**{name}** \u2014 {caption}",
                                     usable_w, 205 * mm))
    if missing:
        story.append(Paragraph(
            "Figures not found at build time: " + ", ".join(missing), S["caption"]))

    story.extend(closing_page(usable_w))

    doc.build(story, onFirstPage=header_footer, onLaterPages=header_footer)

    try:
        DESKTOP.write_bytes(OUT.read_bytes())
    except Exception as exc:  # pragma: no cover
        print(f"could not copy to Desktop: {exc}")
    return OUT


if __name__ == "__main__":
    out = build()
    size_mb = out.stat().st_size / 1e6
    print(f"wrote {out} ({size_mb:.1f} MB)")
    if DESKTOP.exists():
        print(f"copied to {DESKTOP}")
