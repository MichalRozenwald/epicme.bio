#!/usr/bin/env python3
"""A figure-led deck of the CD55 manuscript, for Aaron Streets and Fyodor Urnov.

The paper walks through its argument in figures; this deck does the same thing
in one slide per Results section. Each slide carries that section's claim as its
title, its headline figure, and the conclusion the section itself draws. Every
other figure follows in an appendix, one to a slide, so nothing is hidden.

Nothing here is written twice. The content tree comes from build_manuscript, so
a heading, a figure or a conclusion changed in the paper is changed here on the
next build; only the choice of which figure leads a section lives in this file.

Run:  ~/miniconda3/envs/cd55mo/bin/python build_deck.py
Out:  epicme_cd55_figures_deck.{pptx,pdf,docx}
"""
from __future__ import annotations

import importlib.util
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
STEM = "epicme_cd55_figures_deck"
FONT = "Red Hat Text"
INK, MUT, ACC, RULE = "#14211C", "#55615B", "#0072B2", "#C9D2CC"

_spec = importlib.util.spec_from_file_location("bm", HERE / "build_manuscript.py")
bm = importlib.util.module_from_spec(_spec)
sys.modules["bm"] = bm
_spec.loader.exec_module(bm)

# The one editorial choice in this file: which figure leads each Results section.
# Keyed by file name so it survives renumbering. A section whose pick is missing
# falls back to its first figure and says so on the console.
LEAD = [
    "mf1_framework_construct_facs.png",
    "fig2d_comethylation.png",
    "fig1_tcells.png",
    "mf4de_timecourse_footprints.png",
    "fig4g_alleles.png",
    "fig4_k562.png",
    "fig3_emseq.png",
    "fig6gh_natural_vs_edited.png",
    "fig8_binding_vs_expression.png",
    "fig9_predictions.png",
    None,                      # the processing audit carries no figure
    "fig5_position.png",
    "fig7_tcell_window.png",
]


def plain(t: str) -> str:
    return bm.strip(t) if hasattr(bm, "strip") else re.sub(r"</?[ib]>", "", t)


def sections():
    """Results sections: (claim, takeaway, [figure paths], [captions])."""
    C = bm.content(json.loads(bm.COMETH.read_text(encoding="utf-8")))
    out, cur, inres = [], None, False
    for b in C:
        if b[0] == "h2":
            if b[1] == "Results":
                inres = True
                continue
            if inres:
                break
        if not inres:
            continue
        if b[0] == "h3":
            cur = {"claim": plain(b[1]), "takeaway": "", "figs": [], "caps": []}
            out.append(cur)
        elif cur is None:
            continue
        elif b[0] == "fig":
            cur["figs"].append(b[1])
            cur["caps"].append(plain(b[2]))
        elif b[0] == "p" and not cur["takeaway"]:
            t = plain(b[1])
            if t.startswith("Taken together"):
                t = re.sub(r"^Taken together, these data demonstrate (that )?", "", t)
                cur["takeaway"] = t[0].upper() + t[1:]
    for s in out:                       # a section whose conclusion comes last
        if not s["takeaway"]:
            s["takeaway"] = ""
    return out


def plan():
    """The deck as a list of slides: (kind, *args)."""
    secs = sections()
    S = []
    S.append(("title",))
    S.append(("outline", [s["claim"] for s in secs]))
    rest = []
    for i, s in enumerate(secs):
        pick = LEAD[i] if i < len(LEAD) else None
        lead = next((f for f in s["figs"] if Path(f).name == pick), None)
        if pick and lead is None:
            print(f"  ! section {i+1}: {pick} is not in this section any more")
            lead = s["figs"][0] if s["figs"] else None
        elif pick is None:
            lead = None
        cap = s["caps"][s["figs"].index(lead)] if lead else ""
        S.append(("claim", i + 1, s["claim"], lead, cap, s["takeaway"]))
        for f, c in zip(s["figs"], s["caps"]):
            if f != lead:
                rest.append((i + 1, s["claim"], f, c))
    S.append(("asks",))
    S.append(("divider", "Appendix: every other figure, in the order the paper uses them"))
    for n, claim, f, c in rest:
        S.append(("figure", n, claim, f, c))
    return S


TITLE = plain(bm.TITLE)
SUB = plain(bm.SUBTITLE)
BY = plain(bm.BYLINE)
STATUS = plain(bm.STATUS)

MISSING = [
    "Flow percentages per group, per timepoint. The panels show the shift but do "
    "not print the number, so the paper says 'over 90%' where it should give a figure.",
    "Wet-lab parameters: donor and protocol, constructs and delivery, enrichment, "
    "antibody and gating, kit and instrument versions.",
    "Confirmation of which ZFPoff clone was used in the K562 Day 16 experiment.",
    "Artwork for four planned panels: the time-course schematic, the Day 35 "
    "replicate comparison, and the editor size comparison.",
]
ASKS = [
    "Headline methylation numbers: keep the strict threshold on the stored arrays, "
    "or move to counted calls at 0.7 and quote the offset? The processing audit "
    "argues for the second; several figures still use the first.",
    "Does the prediction arm belong in this paper, in two sentences of the "
    "Discussion, or in a companion?",
    "Is sequencing the ZFPoff T cells in scope? Until then the two editors are "
    "compared across a cell-type boundary rather than within one.",
    "Author list and order.",
]


def build_pptx(S, path: Path) -> None:
    from pptx import Presentation
    from pptx.dml.color import RGBColor
    from pptx.util import Inches, Pt
    from PIL import Image as PILImage

    def rgb(h): return RGBColor(int(h[1:3], 16), int(h[3:5], 16), int(h[5:7], 16))
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
    blank = prs.slide_layouts[6]

    def tb(s, text, x, y, w, h, size, bold=False, colour=INK, space=6, align=None):
        box = s.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
        tf = box.text_frame
        tf.word_wrap = True
        for i, line in enumerate(text if isinstance(text, list) else [text]):
            p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
            p.space_after = Pt(space)
            if align is not None:
                p.alignment = align
            r = p.add_run()
            r.text = line
            r.font.size, r.font.bold, r.font.name = Pt(size), bold, FONT
            r.font.color.rgb = rgb(colour)
        return box

    def picture(s, fp, top, bottom):
        w, h = PILImage.open(fp).size
        availw, availh = 12.1, bottom - top
        tw = min(availw, availh * w / h)
        th = tw * h / w
        s.shapes.add_picture(fp, Inches(0.6 + (availw - tw) / 2), Inches(top), width=Inches(tw))
        return top + th

    for sl in S:
        k = sl[0]
        s = prs.slides.add_slide(blank)
        if k == "title":
            tb(s, TITLE, 0.9, 2.0, 11.5, 1.8, 32, True)
            tb(s, SUB, 0.9, 3.8, 11.5, 0.9, 16, False, MUT)
            tb(s, BY, 0.9, 5.0, 11.5, 0.4, 14, False, MUT)
            tb(s, "The figures, in the order the paper uses them", 0.9, 5.45, 11.5, 0.4, 13, False, ACC)
        elif k == "outline":
            tb(s, "The argument, one line per section", 0.6, 0.5, 12.1, 0.7, 24, True)
            tb(s, [f"{i+1}.  {c}" for i, c in enumerate(sl[1])],
               0.6, 1.5, 12.1, 5.6, 12.5, space=7)
        elif k == "claim":
            n, claim, fp, cap, take = sl[1], sl[2], sl[3], sl[4], sl[5]
            tb(s, f"RESULT {n}", 0.6, 0.32, 11, 0.3, 11, True, ACC)
            tb(s, claim, 0.6, 0.62, 12.1, 0.95, 19, True)
            if fp and Path(fp).exists():
                picture(s, fp, 1.75, 6.05)
            if take:
                tb(s, take, 0.6, 6.25, 12.1, 1.0, 12, False, MUT)
        elif k == "asks":
            tb(s, "What the draft still needs, and what only you can decide",
               0.6, 0.5, 12.1, 0.8, 23, True)
            tb(s, "Missing from the paper", 0.6, 1.5, 5.8, 0.4, 13, True, ACC)
            tb(s, ["\u2022  " + m for m in MISSING], 0.6, 1.95, 5.8, 4.8, 11, space=9)
            tb(s, "Decisions", 7.0, 1.5, 5.7, 0.4, 13, True, ACC)
            tb(s, ["\u2022  " + a for a in ASKS], 7.0, 1.95, 5.7, 4.8, 11, space=9)
        elif k == "divider":
            tb(s, sl[1], 0.9, 3.2, 11.5, 1.2, 24, True, MUT)
        elif k == "figure":
            n, claim, fp, cap = sl[1], sl[2], sl[3], sl[4]
            tb(s, f"RESULT {n}  \u00b7  {claim}", 0.6, 0.32, 12.1, 0.55, 11, True, ACC)
            head = cap.split(". ")[0] + "."
            tb(s, head, 0.6, 0.85, 12.1, 0.6, 16, True)
            if Path(fp).exists():
                picture(s, fp, 1.6, 6.3)
            tail = cap[len(head):].strip()
            if tail:
                tb(s, tail[:300] + ("\u2026" if len(tail) > 300 else ""),
                   0.6, 6.45, 12.1, 0.8, 10, False, MUT)
    prs.save(str(path))
    print(f"  PPTX -> {path.name}  ({len(prs.slides.__iter__.__self__._sldIdLst)} slides)")


def build_pdf(S, path: Path) -> None:
    from reportlab.lib.pagesizes import landscape, A4
    from reportlab.lib.styles import ParagraphStyle
    from reportlab.lib.units import mm
    from reportlab.pdfbase import pdfmetrics
    from reportlab.pdfbase.ttfonts import TTFont
    from reportlab.platypus import (BaseDocTemplate, Frame, Image, PageBreak,
                                    PageTemplate, Paragraph, Spacer)
    from PIL import Image as PILImage

    for name, f in (("RHT", "Regular"), ("RHT-B", "Bold"), ("RHT-I", "Italic")):
        pdfmetrics.registerFont(TTFont(name, bm.FONTS / f"RedHatText-{f}.ttf"))
    page = landscape(A4)
    st = ParagraphStyle("b", fontName="RHT", fontSize=10, leading=14, textColor=INK)
    h = ParagraphStyle("h", parent=st, fontName="RHT-B", fontSize=17, leading=21, spaceAfter=4)
    kick = ParagraphStyle("k", parent=st, fontName="RHT-B", fontSize=8.5, textColor=ACC, spaceAfter=2)
    cap = ParagraphStyle("c", parent=st, fontSize=8.5, leading=11.5, textColor=MUT, spaceBefore=4)

    def deco(c, d):
        c.saveState(); c.setFont("RHT", 7.5); c.setFillColor(MUT)
        c.drawString(15 * mm, 9 * mm, STATUS)
        c.drawRightString(page[0] - 15 * mm, 9 * mm, str(c.getPageNumber()))
        c.restoreState()

    doc = BaseDocTemplate(str(path), pagesize=page, title=TITLE, author=BY,
                          leftMargin=15 * mm, rightMargin=15 * mm,
                          topMargin=13 * mm, bottomMargin=14 * mm)
    doc.addPageTemplates([PageTemplate(id="p", frames=[
        Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="f")], onPage=deco)])

    flow = []
    def pic(fp, maxh):
        w, hh = PILImage.open(fp).size
        tw = min(doc.width, maxh * w / hh)
        im = Image(fp, width=tw, height=tw * hh / w)
        im.hAlign = "CENTER"
        flow.append(im)

    for i, sl in enumerate(S):
        if i:
            flow.append(PageBreak())
        k = sl[0]
        if k == "title":
            flow += [Spacer(1, 50 * mm), Paragraph(TITLE, h), Paragraph(SUB, st),
                     Spacer(1, 6 * mm), Paragraph(BY, st),
                     Paragraph("The figures, in the order the paper uses them", kick)]
        elif k == "outline":
            flow.append(Paragraph("The argument, one line per section", h))
            flow.append(Spacer(1, 3 * mm))
            for n, c in enumerate(sl[1], 1):
                flow.append(Paragraph(f"{n}.&nbsp;&nbsp;{c}", st))
        elif k == "claim":
            n, claim, fp, capt, take = sl[1], sl[2], sl[3], sl[4], sl[5]
            flow += [Paragraph(f"RESULT {n}", kick), Paragraph(claim, h)]
            if fp and Path(fp).exists():
                pic(fp, 128 * mm)
            if take:
                flow.append(Paragraph(take, cap))
        elif k == "asks":
            flow.append(Paragraph("What the draft still needs, and what only you can decide", h))
            bullet = ParagraphStyle("bu", parent=st, leftIndent=5 * mm,
                                    firstLineIndent=-5 * mm, spaceAfter=3.5 * mm)
            flow.append(Spacer(1, 2 * mm))
            flow.append(Paragraph("Missing from the paper", kick))
            for m in MISSING:
                flow.append(Paragraph("\u2022&nbsp;&nbsp;" + m, bullet))
            flow.append(Spacer(1, 5 * mm))
            flow.append(Paragraph("Decisions", kick))
            for a in ASKS:
                flow.append(Paragraph("\u2022&nbsp;&nbsp;" + a, bullet))
        elif k == "divider":
            flow += [Spacer(1, 55 * mm), Paragraph(sl[1], h)]
        elif k == "figure":
            n, claim, fp, capt = sl[1], sl[2], sl[3], sl[4]
            flow.append(Paragraph(f"RESULT {n} &nbsp;\u00b7&nbsp; {claim}", kick))
            head = capt.split(". ")[0] + "."
            flow.append(Paragraph(head, ParagraphStyle("hh", parent=h, fontSize=13, leading=17)))
            if Path(fp).exists():
                pic(fp, 130 * mm)
            tail = capt[len(head):].strip()
            if tail:
                flow.append(Paragraph(tail, cap))
    doc.build(flow)
    print(f"  PDF  -> {path.name}")


def build_docx(S, path: Path) -> None:
    from docx import Document
    from docx.shared import Pt, RGBColor, Inches

    d = Document()
    for sty, size, bold in (("Normal", 10, False), ("Heading 1", 17, True), ("Heading 2", 12, True)):
        s = d.styles[sty]
        s.font.name = FONT; s.font.size = Pt(size); s.font.bold = bold
        s.font.color.rgb = RGBColor(0x14, 0x21, 0x1C)

    def para(t, style="Normal", grey=False):
        p = d.add_paragraph(style=style)
        r = p.add_run(t); r.font.name = FONT
        if grey:
            r.font.color.rgb = RGBColor(0x55, 0x61, 0x5B)
        return p

    for sl in S:
        k = sl[0]
        if k == "title":
            para(TITLE, "Heading 1"); para(SUB, grey=True); para(BY, grey=True)
            para("The figures, in the order the paper uses them", grey=True)
        elif k == "outline":
            para("The argument, one line per section", "Heading 2")
            for n, c in enumerate(sl[1], 1):
                para(f"{n}. {c}")
        elif k == "claim":
            n, claim, fp, capt, take = sl[1], sl[2], sl[3], sl[4], sl[5]
            para(f"Result {n}", grey=True); para(claim, "Heading 2")
            if fp and Path(fp).exists():
                d.add_picture(fp, width=Inches(6.3))
            if take:
                para(take, grey=True)
        elif k == "asks":
            para("What the draft still needs, and what only you can decide", "Heading 2")
            para("Missing from the paper", grey=True)
            for m in MISSING:
                d.add_paragraph(m, style="List Bullet")
            para("Decisions", grey=True)
            for a in ASKS:
                d.add_paragraph(a, style="List Bullet")
        elif k == "divider":
            para(sl[1], "Heading 1")
        elif k == "figure":
            n, claim, fp, capt = sl[1], sl[2], sl[3], sl[4]
            para(f"Result {n} \u00b7 {claim}", grey=True)
            if Path(fp).exists():
                d.add_picture(fp, width=Inches(6.3))
            para(capt, grey=True)
    d.save(str(path))
    print(f"  DOCX -> {path.name}")


def main() -> None:
    S = plan()
    kinds = [x[0] for x in S]
    print(f"building {STEM}: {len(S)} slides "
          f"({kinds.count('claim')} results, {kinds.count('figure')} appendix figures)")
    build_pptx(S, HERE / f"{STEM}.pptx")
    build_pdf(S, HERE / f"{STEM}.pdf")
    build_docx(S, HERE / f"{STEM}.docx")


if __name__ == "__main__":
    main()
