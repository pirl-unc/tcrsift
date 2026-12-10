#!/usr/bin/env python3
"""Build the living TCRsift Technical Report (PDF + DOCX).

Reads ``docs/technical-report.md`` (structured as Main -> Supplement -> Appendices)
and builds:

- ``docs/assets/technical-report/tcrsift-technical-report.pdf``
- ``docs/assets/technical-report/tcrsift-technical-report.docx``

This script never touches the frozen bioRxiv preprint snapshot in ``preprint/``;
rebuild the preprint independently via ``python preprint/build_preprint.py``.
"""

from __future__ import annotations

import os
import re
import subprocess
import tempfile
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

from PIL import Image as PILImage
from reportlab.lib import colors
from reportlab.lib.enums import TA_JUSTIFY
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import inch
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (
    HRFlowable,
    KeepTogether,
    PageBreak,
    Paragraph,
    SimpleDocTemplate,
    Spacer,
    Table,
    TableStyle,
)
from reportlab.platypus import (
    Image as RLImage,
)

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / "docs"
REPORT_MD = DOCS / "technical-report.md"
OUT_REPORT_PDF = DOCS / "assets" / "technical-report" / "tcrsift-technical-report.pdf"
OUT_REPORT_DOCX = DOCS / "assets" / "technical-report" / "tcrsift-technical-report.docx"

TAG = "v3.45.0"
GH_DOCS = f"https://github.com/pirl-unc/tcrsift/blob/{TAG}/docs/"
AUTHORS_META = "Alex Rubinsteyn, Sarah Bennett, Benjamin G. Vincent"
TITLE_META = "TCRsift: Prioritizing and assembling antigen-reactive T cell receptors from single-cell sequencing"
SUBTITLE_META = "Statistical clonotype selection and empirical evaluation across 15 harmonized public single-cell cohorts"

SUPPLEMENT_MARKER = "<!-- PART: SUPPLEMENT -->"
APPENDICES_MARKER = "<!-- PART: APPENDICES -->"

# Classic academic preprint palette (monochrome ink + restrained academic blue accent)
NAVY = colors.HexColor("#111111")
ACCENT = colors.HexColor("#1B4F72")
INK = colors.HexColor("#141414")
MUTED = colors.HexColor("#525860")
CODE_INK = colors.HexColor("#26323D")
RULE = colors.HexColor("#D2D7DC")
RULE_DARK = colors.HexColor("#1C1C1C")
TINT = colors.HexColor("#F7F8FA")

SYS_FONT_DIR = Path("/System/Library/Fonts")

_FONTS_REGISTERED = False


def register_fonts() -> None:
    global _FONTS_REGISTERED
    if _FONTS_REGISTERED:
        return
    pal = str(SYS_FONT_DIR / "Palatino.ttc")
    pdfmetrics.registerFont(TTFont("Serif", pal, subfontIndex=0))
    pdfmetrics.registerFont(TTFont("Serif-Italic", pal, subfontIndex=1))
    pdfmetrics.registerFont(TTFont("Serif-Bold", pal, subfontIndex=2))
    pdfmetrics.registerFont(TTFont("Serif-BoldItalic", pal, subfontIndex=3))
    pdfmetrics.registerFontFamily(
        "Serif",
        normal="Serif",
        bold="Serif-Bold",
        italic="Serif-Italic",
        boldItalic="Serif-BoldItalic",
    )
    hn = str(SYS_FONT_DIR / "HelveticaNeue.ttc")
    pdfmetrics.registerFont(TTFont("Sans", hn, subfontIndex=0))
    pdfmetrics.registerFont(TTFont("Sans-Bold", hn, subfontIndex=1))
    pdfmetrics.registerFont(TTFont("Sans-Italic", hn, subfontIndex=2))
    pdfmetrics.registerFont(TTFont("Sans-BoldItalic", hn, subfontIndex=3))
    pdfmetrics.registerFont(TTFont("Sans-Medium", hn, subfontIndex=10))
    pdfmetrics.registerFontFamily(
        "Sans",
        normal="Sans",
        bold="Sans-Bold",
        italic="Sans-Italic",
        boldItalic="Sans-BoldItalic",
    )
    pdfmetrics.registerFont(TTFont("Mono", str(SYS_FONT_DIR / "Menlo.ttc"), subfontIndex=0))
    _FONTS_REGISTERED = True


def render_svg_to_png(svg_path: Path, png_path: Path, zoom: float = 3.0) -> tuple[int, int]:
    subprocess.run(
        ["rsvg-convert", "-z", str(zoom), "-o", str(png_path), str(svg_path)],
        check=True,
    )
    with PILImage.open(png_path) as im:
        return im.size


def resolve_url(href: str) -> str:
    if href.startswith(("http://", "https://", "mailto:")):
        return href
    return GH_DOCS + href.lstrip("./")


def escape_xml(s: str) -> str:
    return (
        s.replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
    )


def md_inline_to_rl(text: str) -> str:
    """Convert inline markdown (**bold**, *italic*, `code`, [label](url)) to ReportLab XML."""
    text = text.replace(r"\*", "*")
    tokens: list[str] = []
    pos = 0
    pattern = re.compile(r"\[([^\]]+)\]\(([^)]+)\)|\*\*([^*]+)\*\*|\*([^*]+)\*|`([^`]+)`")
    for m in pattern.finditer(text):
        if m.start() > pos:
            tokens.append(escape_xml(text[pos : m.start()]))
        if m.group(1) is not None:
            label = escape_xml(m.group(1))
            url = escape_xml(resolve_url(m.group(2)))
            tokens.append(f'<a href="{url}" color="#1B4F72">{label}</a>')
        elif m.group(3) is not None:
            inner = re.sub(
                r"`([^`]+)`",
                lambda cm: f'<font face="Mono" size="8.0" color="#26323D">{escape_xml(cm.group(1))}</font>',
                escape_xml(m.group(3)),
            )
            tokens.append(f"<b>{inner}</b>")
        elif m.group(4) is not None:
            tokens.append(f"<i>{escape_xml(m.group(4))}</i>")
        elif m.group(5) is not None:
            tokens.append(f'<font face="Mono" size="8.0" color="#26323D">{escape_xml(m.group(5))}</font>')
        pos = m.end()
    if pos < len(text):
        tokens.append(escape_xml(text[pos:]))
    out = "".join(tokens)
    # Substitute glyphs absent from Palatino / HelveticaNeue using Menlo + native super/sub
    out = out.replace("→", '<font face="Mono" size="8.5">→</font>')
    out = out.replace("∈", '<font face="Mono" size="8.5">∈</font>')
    out = out.replace("∪", '<font face="Mono" size="8.5">∪</font>')
    out = out.replace("★", '<font face="Mono" size="8.5">★</font>')
    out = out.replace("⁺", "<super>+</super>")
    out = out.replace("⁻", "<super>−</super>")
    out = out.replace("³", "<super>3</super>")
    out = out.replace("⁵", "<super>5</super>")
    out = out.replace("₂", "<sub>2</sub>")
    out = out.replace("₀", "<sub>0</sub>")
    out = out.replace("₆", "<sub>6</sub>")
    out = out.replace("₁", "<sub>1</sub>")
    out = out.replace("₄", "<sub>4</sub>")
    return out


def make_styles() -> dict[str, ParagraphStyle]:
    return {
        "eyebrow": ParagraphStyle(
            "eyebrow",
            fontName="Sans-Bold",
            fontSize=7.6,
            leading=10,
            textColor=ACCENT,
            spaceAfter=5,
        ),
        "title": ParagraphStyle(
            "title",
            fontName="Sans-Bold",
            fontSize=17.2,
            leading=21.6,
            textColor=INK,
            spaceAfter=4.5,
        ),
        "subtitle": ParagraphStyle(
            "subtitle",
            fontName="Serif-Italic",
            fontSize=10.6,
            leading=14.2,
            textColor=MUTED,
            spaceAfter=7,
        ),
        "authors": ParagraphStyle(
            "authors",
            fontName="Sans-Bold",
            fontSize=9.6,
            leading=13.0,
            textColor=INK,
            spaceAfter=2.5,
        ),
        "affiliation": ParagraphStyle(
            "affiliation",
            fontName="Serif-Italic",
            fontSize=8.6,
            leading=11.8,
            textColor=MUTED,
            spaceAfter=5,
        ),
        "meta": ParagraphStyle(
            "meta",
            fontName="Sans",
            fontSize=8.1,
            leading=11.2,
            textColor=MUTED,
            spaceAfter=7,
        ),
        "h2": ParagraphStyle(
            "h2",
            fontName="Sans-Bold",
            fontSize=12.4,
            leading=16.0,
            textColor=INK,
            spaceBefore=1.5,
            spaceAfter=5,
            keepWithNext=True,
        ),
        "kicker": ParagraphStyle(
            "kicker",
            fontName="Sans-Medium",
            fontSize=7.4,
            leading=9.5,
            textColor=ACCENT,
            spaceBefore=13,
            spaceAfter=1.5,
            keepWithNext=True,
        ),
        "h3": ParagraphStyle(
            "h3",
            fontName="Sans-Bold",
            fontSize=9.8,
            leading=13.5,
            textColor=INK,
            spaceBefore=9,
            spaceAfter=3.5,
            keepWithNext=True,
        ),
        "abstract_heading": ParagraphStyle(
            "abstract_heading",
            fontName="Sans-Bold",
            fontSize=8.6,
            leading=11.5,
            textColor=ACCENT,
            spaceBefore=1,
            spaceAfter=4,
            keepWithNext=True,
        ),
        "abstract_body": ParagraphStyle(
            "abstract_body",
            fontName="Serif",
            fontSize=9.4,
            leading=13.4,
            textColor=INK,
            alignment=TA_JUSTIFY,
            spaceAfter=5.2,
        ),
        "body": ParagraphStyle(
            "body",
            fontName="Serif",
            fontSize=10.1,
            leading=14.0,
            textColor=INK,
            alignment=TA_JUSTIFY,
            spaceAfter=6.2,
        ),
        "bullet": ParagraphStyle(
            "bullet",
            fontName="Serif",
            fontSize=9.7,
            leading=13.5,
            textColor=INK,
            alignment=TA_JUSTIFY,
            leftIndent=14,
            firstLineIndent=-9,
            spaceAfter=4.0,
        ),
        "caption": ParagraphStyle(
            "caption",
            fontName="Serif",
            fontSize=8.8,
            leading=12.4,
            textColor=MUTED,
            alignment=TA_JUSTIFY,
            spaceBefore=4,
            spaceAfter=9,
        ),
        "table_caption": ParagraphStyle(
            "table_caption",
            fontName="Serif",
            fontSize=8.8,
            leading=12.4,
            textColor=MUTED,
            alignment=TA_JUSTIFY,
            spaceBefore=8,
            spaceAfter=4,
            keepWithNext=True,
        ),
        "ref_item": ParagraphStyle(
            "ref_item",
            fontName="Serif",
            fontSize=8.4,
            leading=11.8,
            textColor=INK,
            leftIndent=20,
            firstLineIndent=-20,
            spaceBefore=1.2,
            spaceAfter=2.6,
        ),
        "footnote": ParagraphStyle(
            "footnote",
            fontName="Serif-Italic",
            fontSize=8.6,
            leading=12.0,
            textColor=MUTED,
            spaceBefore=2,
            spaceAfter=7,
        ),
        "links": ParagraphStyle(
            "links",
            fontName="Serif",
            fontSize=8.9,
            leading=13.6,
            textColor=ACCENT,
            spaceBefore=3,
            spaceAfter=3,
        ),
        "th": ParagraphStyle(
            "th",
            fontName="Sans-Bold",
            fontSize=8.2,
            leading=11.0,
            textColor=INK,
        ),
        "td": ParagraphStyle(
            "td",
            fontName="Serif",
            fontSize=8.5,
            leading=11.6,
            textColor=INK,
        ),
        "methods_box": ParagraphStyle(
            "methods_box",
            fontName="Serif",
            fontSize=9.0,
            leading=13.2,
            textColor=INK,
            alignment=TA_JUSTIFY,
        ),
    }


def build_callout_box(text: str, styles: dict[str, ParagraphStyle], page_width: float) -> Table:
    tbl = Table([[Paragraph(md_inline_to_rl(text), styles["methods_box"])]], colWidths=[page_width])
    tbl.setStyle(
        TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, -1), TINT),
                ("LINEBEFORE", (0, 0), (0, -1), 1.8, ACCENT),
                ("TOPPADDING", (0, 0), (-1, -1), 7),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 7),
                ("LEFTPADDING", (0, 0), (-1, -1), 10),
                ("RIGHTPADDING", (0, 0), (-1, -1), 10),
            ]
        )
    )
    return tbl


def make_page_callbacks(running_left: str, running_right: str):
    def draw_first_page(canvas, doc) -> None:
        canvas.saveState()
        canvas.setFont("Serif", 8.8)
        canvas.setFillColor(MUTED)
        canvas.drawCentredString(letter[0] / 2.0, 0.50 * inch, f"{doc.page}")
        canvas.restoreState()

    def draw_later_pages(canvas, doc) -> None:
        margin = 0.90 * inch
        canvas.saveState()
        y_hdr = letter[1] - 0.52 * inch
        canvas.setFont("Serif-Italic", 8.4)
        canvas.setFillColor(MUTED)
        canvas.drawString(margin, y_hdr, running_left)
        canvas.setFont("Sans", 7.6)
        canvas.drawRightString(letter[0] - margin, y_hdr, running_right)
        canvas.setStrokeColor(RULE)
        canvas.setLineWidth(0.4)
        canvas.line(margin, y_hdr - 4.5, letter[0] - margin, y_hdr - 4.5)
        canvas.setFont("Serif", 8.8)
        canvas.drawCentredString(letter[0] / 2.0, 0.50 * inch, f"{doc.page}")
        canvas.restoreState()

    return draw_first_page, draw_later_pages


def build_table(rows: list[list[str]], styles: dict[str, ParagraphStyle], page_width: float) -> Table:
    ncols = len(rows[0])
    h0 = rows[0][0]
    if ncols == 3 and h0 == "Period":
        col_widths = [page_width * 0.17, page_width * 0.19, page_width * 0.64]
    elif ncols == 3 and h0 == "Pipeline stage":
        col_widths = [page_width * 0.21, page_width * 0.30, page_width * 0.49]
    elif ncols == 3 and h0 == "Experimental regime":
        col_widths = [page_width * 0.23, page_width * 0.31, page_width * 0.46]
    elif ncols == 3 and h0 == "Tool":
        col_widths = [page_width * 0.22, page_width * 0.24, page_width * 0.54]
    elif ncols == 3:
        col_widths = [page_width * 0.25, page_width * 0.36, page_width * 0.39]
    elif ncols == 2:
        col_widths = [page_width * 0.28, page_width * 0.72]
    elif ncols == 4 and h0 == "Cohort":
        col_widths = [page_width * 0.26, page_width * 0.42, page_width * 0.17, page_width * 0.15]
    elif ncols == 4 and h0 == "Signature":
        col_widths = [page_width * 0.22, page_width * 0.18, page_width * 0.12, page_width * 0.48]
    elif ncols == 4:
        col_widths = [page_width * 0.40, page_width * 0.20, page_width * 0.20, page_width * 0.20]
    elif ncols == 5 and h0 == "Cohort":
        col_widths = [page_width * f for f in (0.17, 0.17, 0.15, 0.22, 0.29)]
    elif ncols == 6 and h0 == "Selection rules":
        col_widths = [page_width * f for f in (0.27, 0.10, 0.12, 0.15, 0.07, 0.29)]
    elif ncols == 8 and h0 == "Culture":
        col_widths = [page_width * f for f in (0.18, 0.10, 0.11, 0.145, 0.145, 0.11, 0.105, 0.105)]
    else:
        col_widths = [page_width / ncols] * ncols

    compact = h0 in {"Culture", "Cohort", "Signature"} and (ncols >= 5 or len(rows) > 10)
    pad_v = 3.0 if compact else (3.8 if h0 in {"Pipeline stage", "Selection rules", "Tool"} else 4.8)
    th_style = ParagraphStyle("th_sm", parent=styles["th"], fontSize=7.4, leading=9.8) if compact else styles["th"]
    td_style = ParagraphStyle("td_sm", parent=styles["td"], fontSize=7.5, leading=10.0) if compact else styles["td"]
    data = [[Paragraph(md_inline_to_rl(cell), th_style) for cell in rows[0]]]
    for r in rows[1:]:
        data.append([Paragraph(md_inline_to_rl(cell), td_style) for cell in r])

    ts = [
        ("BACKGROUND", (0, 0), (-1, -1), colors.white),
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("TOPPADDING", (0, 0), (-1, -1), pad_v),
        ("BOTTOMPADDING", (0, 0), (-1, -1), pad_v),
        ("LEFTPADDING", (0, 0), (-1, -1), 4.5),
        ("RIGHTPADDING", (0, 0), (-1, -1), 4.5),
        ("LINEABOVE", (0, 0), (-1, 0), 1.0, RULE_DARK),
        ("LINEBELOW", (0, 0), (-1, 0), 0.55, RULE_DARK),
        ("LINEBELOW", (0, -1), (-1, -1), 1.0, RULE_DARK),
    ]
    for idx in range(1, len(data) - 1):
        ts.append(("LINEBELOW", (0, idx), (-1, idx), 0.25, colors.HexColor("#E6E9EC")))

    tbl = Table(data, colWidths=col_widths, repeatRows=1)
    tbl.setStyle(TableStyle(ts))
    return tbl


def split_parts(raw_md: str) -> tuple[str, str, str]:
    """Split docs/technical-report.md into (main_md, supplement_md, appendices_md)."""
    if SUPPLEMENT_MARKER not in raw_md or APPENDICES_MARKER not in raw_md:
        raise ValueError("docs/technical-report.md must contain SUPPLEMENT and APPENDICES markers")
    main_md, rest = raw_md.split(SUPPLEMENT_MARKER, 1)
    supp_md, app_md = rest.split(APPENDICES_MARKER, 1)
    return main_md.strip(), supp_md.strip(), app_md.strip()


def render_markdown_to_pdf(
    md_text: str,
    out_pdf: Path,
    png_map: dict[str, tuple[Path, int, int]],
    *,
    eyebrow: str,
    meta_line_html: str,
    running_left: str,
    running_right: str,
    doc_title: str = TITLE_META,
    standalone_supplement_header: bool = False,
) -> None:
    register_fonts()
    styles = make_styles()
    margin = 0.90 * inch
    page_w = letter[0] - 2 * margin

    lines = md_text.splitlines()
    story = []

    if standalone_supplement_header:
        story.append(Paragraph(escape_xml(eyebrow), styles["eyebrow"]))
        story.append(Paragraph(escape_xml(TITLE_META), styles["title"]))
        story.append(Paragraph(escape_xml(SUBTITLE_META), styles["subtitle"]))
        story.append(Paragraph("Alex Rubinsteyn*, Sarah Bennett, Benjamin G. Vincent", styles["authors"]))
        story.append(
            Paragraph(
                "Personalized Immunotherapy Research Lab (PIRL), Lineberger Comprehensive Cancer Center, "
                "University of North Carolina at Chapel Hill, Chapel Hill, NC, USA · *Correspondence: alex.rubinsteyn@unc.edu",
                styles["affiliation"],
            )
        )
        story.append(Paragraph(meta_line_html, styles["meta"]))
        story.append(HRFlowable(width="100%", thickness=0.6, color=RULE_DARK, spaceBefore=2, spaceAfter=10))

    i = 0
    seen_first_supp = standalone_supplement_header
    while i < len(lines):
        line = lines[i].strip()
        if not line or line.startswith("<!--"):
            i += 1
            continue

        # Cover title block (# Title, subtitle, authors, affiliation, web download bar)
        if line.startswith("# "):
            story.append(Paragraph(escape_xml(eyebrow), styles["eyebrow"]))
            story.append(Paragraph(escape_xml(line[2:].strip()), styles["title"]))
            i += 1
            while i < len(lines) and not lines[i].strip():
                i += 1
            if i < len(lines):
                story.append(Paragraph(escape_xml(lines[i].strip()), styles["subtitle"]))
                i += 1
            # Optional author + affiliation paragraphs directly below subtitle
            while i < len(lines) and not lines[i].strip():
                i += 1
            if i < len(lines) and lines[i].strip().startswith("**") and "Rubinsteyn" in lines[i]:
                author_txt = lines[i].strip().strip("*").replace(r"\*", "*")
                story.append(Paragraph(escape_xml(author_txt), styles["authors"]))
                i += 1
                while i < len(lines) and not lines[i].strip():
                    i += 1
            if i < len(lines) and lines[i].strip().startswith("*") and "University of North Carolina" in lines[i]:
                aff_txt = lines[i].strip()[1:-1].replace(r"\*", "*")
                story.append(Paragraph(escape_xml(aff_txt), styles["affiliation"]))
                i += 1
                while i < len(lines) and not lines[i].strip():
                    i += 1
            story.append(Paragraph(meta_line_html, styles["meta"]))
            story.append(HRFlowable(width="100%", thickness=0.6, color=RULE_DARK, spaceBefore=2, spaceAfter=10))
            # Skip web-only download bar line ("**December 2026** · [Download ...]...")
            if i < len(lines) and (
                lines[i].strip().startswith("**December 2026**")
                or lines[i].strip().startswith("**November 2026**")
            ):
                i += 1
            continue

        # Framed Abstract block
        if line == "### Abstract":
            i += 1
            abs_paras: list[Paragraph] = [Paragraph("ABSTRACT", styles["abstract_heading"])]
            while i < len(lines):
                nxt = lines[i].strip()
                if nxt.startswith("#"):
                    break
                if nxt:
                    abs_paras.append(Paragraph(md_inline_to_rl(nxt), styles["abstract_body"]))
                i += 1
            abs_tbl = Table([[abs_paras]], colWidths=[page_w])
            abs_tbl.setStyle(
                TableStyle(
                    [
                        ("BACKGROUND", (0, 0), (-1, -1), TINT),
                        ("LINEBEFORE", (0, 0), (0, -1), 1.8, ACCENT),
                        ("LINEABOVE", (0, 0), (-1, 0), 0.4, RULE),
                        ("LINEBELOW", (0, -1), (-1, -1), 0.4, RULE),
                        ("TOPPADDING", (0, 0), (-1, -1), 8),
                        ("BOTTOMPADDING", (0, 0), (-1, -1), 5),
                        ("LEFTPADDING", (0, 0), (-1, -1), 11),
                        ("RIGHTPADDING", (0, 0), (-1, -1), 11),
                    ]
                )
            )
            story.append(abs_tbl)
            story.append(Spacer(1, 8))
            continue

        # Major section heading
        if line.startswith("## "):
            heading_text = line[3:].strip()
            i += 1
            while i < len(lines) and not lines[i].strip():
                i += 1
            kicker_text = None
            if (
                i < len(lines)
                and lines[i].strip().startswith("*")
                and lines[i].strip().endswith("*")
                and not lines[i].strip().startswith("**")
            ):
                kicker_text = re.sub(r"\s*/\s*", "   /   ", lines[i].strip().strip("*"))
                i += 1
            if kicker_text and kicker_text.startswith("Appendix"):
                story.append(PageBreak())
            elif kicker_text == "Supplementary Information":
                if not seen_first_supp:
                    story.append(PageBreak())
                    seen_first_supp = True
                elif heading_text in {"Supplementary Tables", "Supplementary Figures"}:
                    story.append(PageBreak())
            if kicker_text:
                story.append(Paragraph(escape_xml(kicker_text.upper()), styles["kicker"]))
            story.append(Paragraph(md_inline_to_rl(heading_text), styles["h2"]))
            continue

        if line.startswith("### "):
            story.append(Paragraph(md_inline_to_rl(line[4:].strip()), styles["h3"]))
            i += 1
            continue

        # Numbered table caption (**Table 1.** or **Table S1.**) attached to table
        m_tcap = re.match(r"^\*\*(Table\s+[A-Z]?\d+\.)\*\*\s+(.*)", line)
        if m_tcap:
            tcap_html = (
                f'<font face="Sans-Bold" color="#141414">{escape_xml(m_tcap.group(1))}</font>  '
                f"{md_inline_to_rl(m_tcap.group(2))}"
            )
            tcap_para = Paragraph(tcap_html, styles["table_caption"])
            i += 1
            j = i
            while j < len(lines) and not lines[j].strip():
                j += 1
            if j < len(lines) and lines[j].strip().startswith("|"):
                i = j
                rows = []
                while i < len(lines) and lines[i].strip().startswith("|"):
                    raw = lines[i].strip().strip("|")
                    cells = [c.strip() for c in raw.split("|")]
                    if not all(set(c) <= {"-", ":"} for c in cells):
                        rows.append(cells)
                    i += 1
                tbl = build_table(rows, styles, page_w)
                if len(rows) <= 10:
                    story.append(KeepTogether([tcap_para, tbl, Spacer(1, 6)]))
                else:
                    story.append(tcap_para)
                    story.append(tbl)
                    story.append(Spacer(1, 6))
            else:
                story.append(tcap_para)
            continue

        # Bare markdown table
        if line.startswith("|"):
            rows = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                raw = lines[i].strip().strip("|")
                cells = [c.strip() for c in raw.split("|")]
                if not all(set(c) <= {"-", ":"} for c in cells):
                    rows.append(cells)
                i += 1
            tbl = build_table(rows, styles, page_w)
            if len(rows) <= 10:
                story.append(KeepTogether([Spacer(1, 4), tbl, Spacer(1, 6)]))
            else:
                story.append(Spacer(1, 4))
                story.append(tbl)
                story.append(Spacer(1, 6))
            continue

        # Blockquote -> callout box
        if line.startswith("> "):
            quote_lines = []
            while i < len(lines) and lines[i].strip().startswith("> "):
                quote_lines.append(lines[i].strip()[2:].strip())
                i += 1
            story.append(build_callout_box(" ".join(quote_lines), styles, page_w))
            story.append(Spacer(1, 6))
            continue

        # Bullet item ("- ...")
        if line.startswith("- "):
            story.append(Paragraph("•  " + md_inline_to_rl(line[2:].strip()), styles["bullet"]))
            i += 1
            continue

        # Figure image
        m_img = re.match(r"!\[([^\]]*)\]\(([^)]+)\)", line)
        if m_img:
            rel_path = m_img.group(2)
            png_path, pw, ph = png_map[rel_path]
            is_heatmap = "signature_benchmark_16cohorts" in rel_path
            is_e2_tall = "appendix_e2_tcr26" in rel_path
            is_e5_tall = "appendix_e5_" in rel_path or "public_datasets_ground_truth" in rel_path
            is_e_wide = any(k in rel_path for k in ("appendix_e1_", "appendix_e3_", "appendix_e4_", "appendix_e6_", "appendix_e7_"))
            is_appendix_fig = "appendix_" in rel_path and not (is_e2_tall or is_e5_tall or is_e_wide)
            is_h2h = "h2h_" in rel_path
            two_fig_teaching = any(
                k in rel_path
                for k in ("background_reference", "background_floor", "subset_cells", "subset_probability")
            )
            max_w = page_w * (0.90 if two_fig_teaching else (0.92 if is_h2h else 1.00))
            if two_fig_teaching:
                max_h = 2.68 * inch
            elif is_heatmap:
                max_h = 5.65 * inch
            elif is_e5_tall:
                max_h = 4.65 * inch
            elif is_e2_tall:
                max_h = 4.35 * inch
            elif is_e_wide:
                max_h = 3.35 * inch
            elif is_h2h:
                max_h = 3.15 * inch
            elif is_appendix_fig:
                max_h = 2.75 * inch
            else:
                max_h = 3.45 * inch
            scale = min(max_w / pw, max_h / ph)
            img = RLImage(str(png_path), width=pw * scale, height=ph * scale)
            img.hAlign = "CENTER"
            fig_block = [Spacer(1, 5), img]
            i += 1
            j = i
            while j < len(lines) and not lines[j].strip():
                j += 1
            if j < len(lines) and lines[j].strip().startswith("*Figure ") and lines[j].strip().endswith("*"):
                cap = lines[j].strip()[1:-1]
                m_cap = re.match(r"(Figure [A-Z]?\d+\.)\s+(.*)", cap)
                if m_cap:
                    cap_html = (
                        f'<font face="Sans-Bold" color="#141414">{escape_xml(m_cap.group(1))}</font>  '
                        f"{md_inline_to_rl(m_cap.group(2))}"
                    )
                else:
                    cap_html = md_inline_to_rl(cap)
                fig_block.append(Paragraph(cap_html, styles["caption"]))
                i = j + 1
            story.append(KeepTogether(fig_block))
            continue

        # Standalone figure caption
        if line.startswith("*Figure ") and line.endswith("*"):
            cap = line[1:-1]
            m_cap = re.match(r"(Figure [A-Z]?\d+\.)\s+(.*)", cap)
            if m_cap:
                cap_html = f"<b>{escape_xml(m_cap.group(1))}</b>  {md_inline_to_rl(m_cap.group(2))}"
            else:
                cap_html = md_inline_to_rl(cap)
            story.append(Paragraph(cap_html, styles["caption"]))
            i += 1
            continue

        # Italic note / table footnote / reviewer comment
        if line.startswith("*") and line.endswith("*") and not line.startswith("**"):
            txt_it = line[1:-1]
            if txt_it.startswith("Reviewer "):
                st = ParagraphStyle("rev_q", parent=styles["footnote"], keepWithNext=True, textColor=NAVY)
                story.append(Paragraph(md_inline_to_rl(txt_it), st))
            else:
                story.append(Paragraph(md_inline_to_rl(txt_it), styles["footnote"]))
            i += 1
            continue

        # Numbered academic reference item ("1. Author et al. ...")
        m_ref = re.match(r"^(\d+\.)\s+(.*)", line)
        if m_ref:
            ref_html = (
                f'<font face="Sans-Bold" color="#141414">{escape_xml(m_ref.group(1))}</font>  '
                f"{md_inline_to_rl(m_ref.group(2))}"
            )
            story.append(Paragraph(ref_html, styles["ref_item"]))
            i += 1
            continue

        # Link footer row
        if line.startswith("[") and "](" in line:
            clean = re.sub(r"\s*·\s*", "   ·   ", line)
            story.append(Paragraph(md_inline_to_rl(clean), styles["links"]))
            i += 1
            continue

        # Regular paragraph
        story.append(Paragraph(md_inline_to_rl(line), styles["body"]))
        i += 1

    out_pdf.parent.mkdir(parents=True, exist_ok=True)
    doc = SimpleDocTemplate(
        str(out_pdf),
        pagesize=letter,
        leftMargin=margin,
        rightMargin=margin,
        topMargin=0.86 * inch,
        bottomMargin=0.80 * inch,
        title=doc_title,
        author=AUTHORS_META,
        subject=SUBTITLE_META,
    )
    on_first, on_later = make_page_callbacks(running_left, running_right)
    doc.build(story, onFirstPage=on_first, onLaterPages=on_later)


def rebuild_docx_from_md(
    md_text: str,
    out_docx: Path,
    png_map: dict[str, tuple[Path, int, int]],
) -> None:
    """Rebuild tcrsift-technical-report.docx from markdown using the styled Word template."""
    with zipfile.ZipFile(out_docx, "r") as zin:
        items = {name: zin.read(name) for name in zin.namelist()}

    ns_map = {
        "wpc": "http://schemas.microsoft.com/office/word/2010/wordprocessingCanvas",
        "mc": "http://schemas.openxmlformats.org/markup-compatibility/2006",
        "o": "urn:schemas-microsoft-com:office:office",
        "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships",
        "m": "http://schemas.openxmlformats.org/officeDocument/2006/math",
        "v": "urn:schemas-microsoft-com:vml",
        "wp14": "http://schemas.microsoft.com/office/word/2010/wordprocessingDrawing",
        "wp": "http://schemas.openxmlformats.org/drawingml/2006/wordprocessingDrawing",
        "w10": "urn:schemas-microsoft-com:office:word",
        "w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main",
        "w14": "http://schemas.microsoft.com/office/word/2010/wordprocessingWord",
        "wpg": "http://schemas.microsoft.com/office/word/2010/wordprocessingGroup",
        "wpi": "http://schemas.microsoft.com/office/word/2010/wordprocessingInk",
        "wne": "http://schemas.microsoft.com/office/word/2006/wordml",
        "wps": "http://schemas.microsoft.com/office/word/2010/wordprocessingShape",
        "a": "http://schemas.openxmlformats.org/drawingml/2006/main",
        "pic": "http://schemas.openxmlformats.org/drawingml/2006/picture",
    }
    for prefix, uri in ns_map.items():
        ET.register_namespace(prefix, uri)

    W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
    R = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"
    WP = "{http://schemas.openxmlformats.org/drawingml/2006/wordprocessingDrawing}"
    A = "{http://schemas.openxmlformats.org/drawingml/2006/main}"
    PIC = "{http://schemas.openxmlformats.org/drawingml/2006/picture}"
    XML_SPACE = "{http://www.w3.org/XML/1998/namespace}space"
    REL_NS = "http://schemas.openxmlformats.org/package/2006/relationships"
    ET.register_namespace("", REL_NS)

    old_doc = ET.fromstring(items["word/document.xml"])
    old_sect = old_doc.find(f"{W}body/{W}sectPr")

    old_rels = ET.fromstring(items["word/_rels/document.xml.rels"])
    new_rels = ET.Element(f"{{{REL_NS}}}Relationships")
    used_rids: set[int] = set()
    for rel in list(old_rels):
        rtype = rel.attrib.get("Type", "")
        if rtype.endswith(("/image", "/hyperlink")):
            continue
        new_rels.append(rel)
        m_id = re.match(r"rId(\d+)", rel.attrib.get("Id", ""))
        if m_id:
            used_rids.add(int(m_id.group(1)))

    next_rid = max(used_rids, default=10) + 1

    def alloc_rid() -> str:
        nonlocal next_rid
        rid = f"rId{next_rid}"
        next_rid += 1
        return rid

    hyperlink_rids: dict[str, str] = {}

    def get_hyperlink_rid(url: str) -> str:
        if url not in hyperlink_rids:
            rid = alloc_rid()
            ET.SubElement(
                new_rels,
                f"{{{REL_NS}}}Relationship",
                {
                    "Id": rid,
                    "Type": "http://schemas.openxmlformats.org/officeDocument/2006/relationships/hyperlink",
                    "Target": url,
                    "TargetMode": "External",
                },
            )
            hyperlink_rids[url] = rid
        return hyperlink_rids[url]

    for key in [k for k in list(items) if k.startswith("word/media/")]:
        del items[key]

    img_counter = 0
    inline_pat = re.compile(r"\[([^\]]+)\]\(([^)]+)\)|\*\*([^*]+)\*\*|\*([^*]+)\*|`([^`]+)`")

    def append_text_run(
        parent: ET.Element,
        text: str,
        *,
        bold: bool = False,
        italic: bool = False,
        code: bool = False,
        color_hex: str | None = None,
        underline: bool = False,
    ) -> None:
        if not text:
            return
        r = ET.SubElement(parent, f"{W}r")
        if bold or italic or code or color_hex or underline:
            rpr = ET.SubElement(r, f"{W}rPr")
            if code:
                ET.SubElement(rpr, f"{W}rFonts", {f"{W}ascii": "Courier New", f"{W}hAnsi": "Courier New"})
                ET.SubElement(rpr, f"{W}sz", {f"{W}val": "18"})
            if bold:
                ET.SubElement(rpr, f"{W}b")
            if italic:
                ET.SubElement(rpr, f"{W}i")
            if color_hex:
                ET.SubElement(rpr, f"{W}color", {f"{W}val": color_hex})
            if underline:
                ET.SubElement(rpr, f"{W}u", {f"{W}val": "single"})
        t = ET.SubElement(r, f"{W}t")
        if text[:1].isspace() or text[-1:].isspace():
            t.set(XML_SPACE, "preserve")
        t.text = text

    def append_md_runs(
        parent: ET.Element,
        text: str,
        *,
        base_bold: bool = False,
        base_italic: bool = False,
        base_color: str | None = None,
    ) -> None:
        text = text.replace(r"\*", "*")
        pos = 0
        for m in inline_pat.finditer(text):
            if m.start() > pos:
                append_text_run(
                    parent,
                    text[pos : m.start()],
                    bold=base_bold,
                    italic=base_italic,
                    color_hex=base_color,
                )
            if m.group(1) is not None:
                url = resolve_url(m.group(2))
                rid = get_hyperlink_rid(url)
                hl = ET.SubElement(parent, f"{W}hyperlink", {f"{R}id": rid})
                append_text_run(
                    hl,
                    m.group(1),
                    bold=base_bold,
                    italic=base_italic,
                    color_hex="205867",
                    underline=True,
                )
            elif m.group(3) is not None:
                sub = m.group(3)
                sub_pos = 0
                for cm in re.finditer(r"`([^`]+)`", sub):
                    if cm.start() > sub_pos:
                        append_text_run(parent, sub[sub_pos : cm.start()], bold=True, italic=base_italic, color_hex=base_color)
                    append_text_run(parent, cm.group(1), bold=True, italic=base_italic, code=True, color_hex=base_color)
                    sub_pos = cm.end()
                if sub_pos < len(sub):
                    append_text_run(parent, sub[sub_pos:], bold=True, italic=base_italic, color_hex=base_color)
            elif m.group(4) is not None:
                append_text_run(parent, m.group(4), bold=base_bold, italic=True, color_hex=base_color)
            elif m.group(5) is not None:
                append_text_run(parent, m.group(5), bold=base_bold, italic=base_italic, code=True, color_hex=base_color)
            pos = m.end()
        if pos < len(text):
            append_text_run(parent, text[pos:], bold=base_bold, italic=base_italic, color_hex=base_color)

    def make_p(
        style: str | None = None,
        *,
        page_break_before: bool = False,
        keep_next: bool = False,
        center: bool = False,
    ) -> ET.Element:
        p = ET.Element(f"{W}p")
        if style or page_break_before or keep_next or center:
            ppr = ET.SubElement(p, f"{W}pPr")
            if style:
                ET.SubElement(ppr, f"{W}pStyle", {f"{W}val": style})
            if page_break_before:
                ET.SubElement(ppr, f"{W}pageBreakBefore")
            if keep_next:
                ET.SubElement(ppr, f"{W}keepNext")
            if center:
                ET.SubElement(ppr, f"{W}jc", {f"{W}val": "center"})
        return p

    def make_docx_table(rows: list[list[str]]) -> ET.Element:
        ncols = len(rows[0])
        h0 = rows[0][0]
        total_dxa = 9600
        if ncols == 3 and h0 == "Period":
            fracs = [0.17, 0.19, 0.64]
        elif ncols == 3 and h0 == "Pipeline stage":
            fracs = [0.21, 0.30, 0.49]
        elif ncols == 3 and h0 == "Tool":
            fracs = [0.22, 0.24, 0.54]
        elif ncols == 3:
            fracs = [0.25, 0.36, 0.39]
        elif ncols == 2:
            fracs = [0.28, 0.72]
        elif ncols == 4 and h0 == "Cohort":
            fracs = [0.26, 0.42, 0.17, 0.15]
        elif ncols == 4 and h0 == "Signature":
            fracs = [0.22, 0.18, 0.12, 0.48]
        elif ncols == 4:
            fracs = [0.40, 0.20, 0.20, 0.20]
        elif ncols == 5 and h0 == "Cohort":
            fracs = [0.17, 0.17, 0.15, 0.22, 0.29]
        elif ncols == 6 and h0 == "Selection rules":
            fracs = [0.27, 0.10, 0.12, 0.15, 0.07, 0.29]
        elif ncols == 8 and h0 == "Culture":
            fracs = [0.18, 0.10, 0.11, 0.145, 0.145, 0.11, 0.105, 0.105]
        else:
            fracs = [1.0 / ncols] * ncols
        col_dxa = [int(round(total_dxa * f)) for f in fracs]

        tbl = ET.Element(f"{W}tbl")
        tbl_pr = ET.SubElement(tbl, f"{W}tblPr")
        ET.SubElement(tbl_pr, f"{W}tblW", {f"{W}type": "auto", f"{W}w": "0"})
        ET.SubElement(tbl_pr, f"{W}tblLayout", {f"{W}type": "fixed"})
        tbl_borders = ET.SubElement(tbl_pr, f"{W}tblBorders")
        ET.SubElement(tbl_borders, f"{W}top", {f"{W}val": "none"})
        ET.SubElement(tbl_borders, f"{W}left", {f"{W}val": "none"})
        ET.SubElement(tbl_borders, f"{W}right", {f"{W}val": "none"})
        ET.SubElement(tbl_borders, f"{W}insideV", {f"{W}val": "none"})
        ET.SubElement(tbl_borders, f"{W}insideH", {f"{W}val": "single", f"{W}sz": "4", f"{W}color": "D8E2E5"})
        ET.SubElement(tbl_borders, f"{W}bottom", {f"{W}val": "single", f"{W}sz": "6", f"{W}color": "D8E2E5"})
        tbl_cm = ET.SubElement(tbl_pr, f"{W}tblCellMar")
        for side, val in (("top", "80"), ("bottom", "80"), ("left", "105"), ("right", "105")):
            ET.SubElement(tbl_cm, f"{W}{side}", {f"{W}w": val, f"{W}type": "dxa"})

        grid = ET.SubElement(tbl, f"{W}tblGrid")
        for w in col_dxa:
            ET.SubElement(grid, f"{W}gridCol", {f"{W}w": str(w)})

        for r_idx, row in enumerate(rows):
            tr = ET.SubElement(tbl, f"{W}tr")
            if r_idx == 0:
                tr_pr = ET.SubElement(tr, f"{W}trPr")
                ET.SubElement(tr_pr, f"{W}tblHeader")
            fill = "183145" if r_idx == 0 else ("EEF4F4" if r_idx % 2 == 0 else "FAFBFC")
            for c_idx, cell in enumerate(row):
                tc = ET.SubElement(tr, f"{W}tc")
                tc_pr = ET.SubElement(tc, f"{W}tcPr")
                ET.SubElement(tc_pr, f"{W}tcW", {f"{W}type": "dxa", f"{W}w": str(col_dxa[c_idx])})
                ET.SubElement(tc_pr, f"{W}shd", {f"{W}val": "clear", f"{W}color": "auto", f"{W}fill": fill})
                p = make_p("Tabletext")
                if r_idx == 0:
                    append_md_runs(p, cell, base_bold=True, base_color="FFFFFF")
                else:
                    append_md_runs(p, cell)
                tc.append(p)
        return tbl

    def make_docx_callout(text: str) -> ET.Element:
        tbl = ET.Element(f"{W}tbl")
        tbl_pr = ET.SubElement(tbl, f"{W}tblPr")
        ET.SubElement(tbl_pr, f"{W}tblW", {f"{W}type": "dxa", f"{W}w": "9600"})
        ET.SubElement(tbl_pr, f"{W}tblLayout", {f"{W}type": "fixed"})
        borders = ET.SubElement(tbl_pr, f"{W}tblBorders")
        ET.SubElement(borders, f"{W}left", {f"{W}val": "single", f"{W}sz": "24", f"{W}color": "205867"})
        for side in ("top", "right", "bottom", "insideH", "insideV"):
            ET.SubElement(borders, f"{W}{side}", {f"{W}val": "none"})
        cm = ET.SubElement(tbl_pr, f"{W}tblCellMar")
        for side, val in (("top", "110"), ("bottom", "110"), ("left", "160"), ("right", "150")):
            ET.SubElement(cm, f"{W}{side}", {f"{W}w": val, f"{W}type": "dxa"})
        grid = ET.SubElement(tbl, f"{W}tblGrid")
        ET.SubElement(grid, f"{W}gridCol", {f"{W}w": "9600"})
        tr = ET.SubElement(tbl, f"{W}tr")
        tc = ET.SubElement(tr, f"{W}tc")
        tc_pr = ET.SubElement(tc, f"{W}tcPr")
        ET.SubElement(tc_pr, f"{W}tcW", {f"{W}type": "dxa", f"{W}w": "9600"})
        ET.SubElement(tc_pr, f"{W}shd", {f"{W}val": "clear", f"{W}color": "auto", f"{W}fill": "F4F8F9"})
        p = make_p("Tabletext")
        append_md_runs(p, text)
        tc.append(p)
        return tbl

    def make_drawing_p(rel_path: str, alt_text: str, n_figs_in_section: int) -> ET.Element:
        nonlocal img_counter
        img_counter += 1
        png_path, pw, ph = png_map[rel_path]
        media_rel = f"media/image{img_counter}.png"
        items[f"word/{media_rel}"] = png_path.read_bytes()
        rid = alloc_rid()
        ET.SubElement(
            new_rels,
            f"{{{REL_NS}}}Relationship",
            {
                "Id": rid,
                "Type": "http://schemas.openxmlformats.org/officeDocument/2006/relationships/image",
                "Target": media_rel,
            },
        )
        is_heatmap = "signature_benchmark_16cohorts" in rel_path
        is_e2_tall = "appendix_e2_tcr26" in rel_path
        is_e_wide = any(k in rel_path for k in ("appendix_e1_", "appendix_e3_", "appendix_e4_"))
        is_h2h = "h2h_" in rel_path
        two_fig_teaching = (n_figs_in_section == 2) and not (is_e2_tall or is_e_wide or is_h2h)
        max_w_in = 5.95 if (two_fig_teaching or is_h2h) else 6.65
        max_h_in = 2.65 if two_fig_teaching else (4.60 if (is_heatmap or is_e2_tall) else (3.15 if is_h2h else (3.35 if is_e_wide else 3.40)))
        scale = min((max_w_in * 914400) / pw, (max_h_in * 914400) / ph)
        cx = int(round(pw * scale))
        cy = int(round(ph * scale))

        p = make_p(keep_next=True, center=True)
        r = ET.SubElement(p, f"{W}r")
        drawing = ET.SubElement(r, f"{W}drawing")
        inline = ET.SubElement(drawing, f"{WP}inline")
        ET.SubElement(inline, f"{WP}extent", {"cx": str(cx), "cy": str(cy)})
        ET.SubElement(inline, f"{WP}docPr", {"id": str(img_counter), "name": f"Picture {img_counter}", "descr": alt_text})
        cnv_gf = ET.SubElement(inline, f"{WP}cNvGraphicFramePr")
        ET.SubElement(cnv_gf, f"{A}graphicFrameLocks", {"noChangeAspect": "1"})
        graphic = ET.SubElement(inline, f"{A}graphic")
        gdata = ET.SubElement(graphic, f"{A}graphicData", {"uri": "http://schemas.openxmlformats.org/drawingml/2006/picture"})
        pic = ET.SubElement(gdata, f"{PIC}pic")
        nv_pic = ET.SubElement(pic, f"{PIC}nvPicPr")
        ET.SubElement(nv_pic, f"{PIC}cNvPr", {"id": "0", "name": png_path.name})
        ET.SubElement(nv_pic, f"{PIC}cNvPicPr")
        blip_fill = ET.SubElement(pic, f"{PIC}blipFill")
        ET.SubElement(blip_fill, f"{A}blip", {f"{R}embed": rid})
        stretch = ET.SubElement(blip_fill, f"{A}stretch")
        ET.SubElement(stretch, f"{A}fillRect")
        sp_pr = ET.SubElement(pic, f"{PIC}spPr")
        xfrm = ET.SubElement(sp_pr, f"{A}xfrm")
        ET.SubElement(xfrm, f"{A}off", {"x": "0", "y": "0"})
        ET.SubElement(xfrm, f"{A}ext", {"cx": str(cx), "cy": str(cy)})
        ET.SubElement(sp_pr, f"{A}prstGeom", {"prst": "rect"})
        return p

    lines = md_text.splitlines()
    section_fig_counts: dict[int, int] = {}
    cur_sec = 0
    for ln in lines:
        if ln.startswith("## "):
            cur_sec += 1
        elif ln.startswith("!["):
            section_fig_counts[cur_sec] = section_fig_counts.get(cur_sec, 0) + 1

    new_doc = ET.Element(f"{W}document")
    body = ET.SubElement(new_doc, f"{W}body")

    i = 0
    sec_idx = 0
    while i < len(lines):
        line = lines[i].strip()
        if not line or line.startswith("<!--"):
            i += 1
            continue

        if line.startswith("# "):
            p_eye = make_p("Evidence")
            append_text_run(p_eye, "Technical Report     /     December 2026")
            body.append(p_eye)
            p_title = make_p("Title")
            append_text_run(p_title, line[2:].strip())
            body.append(p_title)
            i += 1
            while i < len(lines) and not lines[i].strip():
                i += 1
            if i < len(lines):
                p_sub = make_p("Heading2")
                append_text_run(p_sub, lines[i].strip())
                body.append(p_sub)
                i += 1
            while i < len(lines) and not lines[i].strip():
                i += 1
            if i < len(lines) and lines[i].strip().startswith("**") and "Rubinsteyn" in lines[i]:
                p_auth = make_p()
                append_md_runs(p_auth, lines[i].strip())
                body.append(p_auth)
                i += 1
                while i < len(lines) and not lines[i].strip():
                    i += 1
            if i < len(lines) and lines[i].strip().startswith("*") and "University of North Carolina" in lines[i]:
                p_aff = make_p("Figurenote")
                append_md_runs(p_aff, lines[i].strip())
                body.append(p_aff)
                i += 1
                while i < len(lines) and not lines[i].strip():
                    i += 1
            if i < len(lines) and (
                lines[i].strip().startswith("**December 2026**")
                or lines[i].strip().startswith("**November 2026**")
            ):
                i += 1
            continue

        if line.startswith("## "):
            sec_idx += 1
            heading_text = line[3:].strip()
            i += 1
            while i < len(lines) and not lines[i].strip():
                i += 1
            kicker_text = None
            if (
                i < len(lines)
                and lines[i].strip().startswith("*")
                and lines[i].strip().endswith("*")
                and not lines[i].strip().startswith("**")
            ):
                kicker_text = re.sub(r"\s*/\s*", "     /     ", lines[i].strip().strip("*"))
                i += 1
            is_break = bool(kicker_text and (kicker_text.startswith("Appendix") or kicker_text == "Supplementary Information"))
            p_h1 = make_p("Heading1", page_break_before=is_break)
            append_md_runs(p_h1, heading_text)
            body.append(p_h1)
            if kicker_text:
                p_k = make_p("Evidence")
                append_text_run(p_k, kicker_text)
                body.append(p_k)
            continue

        if line.startswith("### "):
            p_h2 = make_p("Heading2", keep_next=True)
            append_md_runs(p_h2, line[4:].strip())
            body.append(p_h2)
            i += 1
            continue

        if line.startswith("|"):
            rows = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                raw = lines[i].strip().strip("|")
                cells = [c.strip() for c in raw.split("|")]
                if not all(set(c) <= {"-", ":"} for c in cells):
                    rows.append(cells)
                i += 1
            body.append(make_docx_table(rows))
            continue

        if line.startswith("> "):
            quote_lines = []
            while i < len(lines) and lines[i].strip().startswith("> "):
                quote_lines.append(lines[i].strip()[2:].strip())
                i += 1
            body.append(make_docx_callout(" ".join(quote_lines)))
            continue

        if line.startswith("- "):
            p_b = make_p()
            append_text_run(p_b, "•  ")
            append_md_runs(p_b, line[2:].strip())
            body.append(p_b)
            i += 1
            continue

        m_img = re.match(r"!\[([^\]]*)\]\(([^)]+)\)", line)
        if m_img:
            body.append(make_drawing_p(m_img.group(2), m_img.group(1), section_fig_counts.get(sec_idx, 1)))
            i += 1
            continue

        if line.startswith("*Figure ") and line.endswith("*"):
            cap = line[1:-1]
            p_cap = make_p("Figurenote")
            m_cap = re.match(r"(Figure [A-Z]?\d+\.)\s+(.*)", cap)
            if m_cap:
                append_text_run(p_cap, m_cap.group(1) + "  ", bold=True)
                append_md_runs(p_cap, m_cap.group(2))
            else:
                append_md_runs(p_cap, cap)
            body.append(p_cap)
            i += 1
            continue

        if line.startswith("*") and line.endswith("*") and not line.startswith("**"):
            p_fn = make_p("Figurenote")
            append_md_runs(p_fn, line[1:-1], base_italic=True)
            body.append(p_fn)
            i += 1
            continue

        if line.startswith("[") and "](" in line:
            clean = re.sub(r"\s*·\s*", "   ·   ", line)
            p_ref = make_p("Reference")
            append_md_runs(p_ref, clean)
            body.append(p_ref)
            i += 1
            continue

        p_body = make_p()
        append_md_runs(p_body, line)
        body.append(p_body)
        i += 1

    if old_sect is not None:
        body.append(old_sect)

    items["word/document.xml"] = ET.tostring(new_doc, encoding="utf-8", xml_declaration=True)
    items["word/_rels/document.xml.rels"] = ET.tostring(new_rels, encoding="utf-8", xml_declaration=True)

    tmp_docx = out_docx.with_suffix(".docx.tmp")
    with zipfile.ZipFile(tmp_docx, "w", compression=zipfile.ZIP_DEFLATED) as zout:
        for name, data in items.items():
            zout.writestr(name, data)
    os.replace(tmp_docx, out_docx)
    print(f"Rebuilt DOCX ({img_counter} figures + full markdown sync): {out_docx}")


def main() -> None:
    raw_md = REPORT_MD.read_text(encoding="utf-8")
    svg_rels = sorted(set(re.findall(r"!\[[^\]]*\]\((assets/[^)]+\.svg)\)", raw_md)))
    with tempfile.TemporaryDirectory() as tmpdir:
        png_map: dict[str, tuple[Path, int, int]] = {}
        for rel in svg_rels:
            svg_path = DOCS / rel
            png_path = Path(tmpdir) / (svg_path.stem + ".png")
            pw, ph = render_svg_to_png(svg_path, png_path, zoom=3.0)
            png_map[rel] = (png_path, pw, ph)

        render_markdown_to_pdf(
            raw_md,
            OUT_REPORT_PDF,
            png_map,
            eyebrow="TECHNICAL REPORT  ·  METHODS, BENCHMARKS & APPENDICES",
            meta_line_html=(
                f'TCRsift {TAG}  ·  Living Technical Report (December 2026)  ·  Code &amp; benchmarks: '
                '<a href="https://github.com/pirl-unc/tcrsift" color="#1B4F72">github.com/pirl-unc/tcrsift</a>'
            ),
            running_left="Rubinsteyn et al.  ·  TCRsift Technical Report",
            running_right=f"Technical Report ({TAG})  ·  December 2026",
        )
        print(f"Wrote Technical Report PDF: {OUT_REPORT_PDF}")
        rebuild_docx_from_md(raw_md, OUT_REPORT_DOCX, png_map)


if __name__ == "__main__":
    main()
