#!/usr/bin/env python3
"""A figure-led deck of the CD55 manuscript, for Aaron Streets and Fyodor Urnov.

The paper walks through its argument in figures; this deck shows those figures
in the paper's own order, one to a slide, so the two can be read side by side.
The first slide of each Results section carries that section's claim as its
title; the rest carry the figure's own caption. The last slide of a section
carries the conclusion that section draws.

Nothing here is written twice and nothing is reordered. The content tree comes
from build_manuscript, so a heading, a figure or a conclusion changed in the
paper is changed here on the next build, in the same place.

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

def plain(t: str) -> str:
    return bm.strip(t) if hasattr(bm, "strip") else re.sub(r"</?[ib]>", "", t)


def caphead(cap: str):
    """A caption's figure label and its first real sentence, separately."""
    m = re.match(r"((?:Figure|Table) [0-9]+[A-Z]?(?:-[A-Z])?\.)\s*(.*)", cap, re.S)
    label, rest = (m.group(1), m.group(2)) if m else ("", cap)
    first = rest.split(". ")[0].strip()
    return label.rstrip("."), (first + "." if first and not first.endswith(".") else first)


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
                # the lead-in sometimes carries a clause of its own ("..., on peak calls and
                # on measured signal alike, these data demonstrate that ..."), so allow one
                t = re.sub(r"^Taken together,(?: [^,]+,)* these data demonstrate (?:that )?", "", t)
                cur["takeaway"] = t[0].upper() + t[1:]
    for s in out:                       # a section whose conclusion comes last
        if not s["takeaway"]:
            s["takeaway"] = ""
    return out


def plan():
    """The deck as a list of slides, in the paper's own figure order."""
    secs = sections()
    S = [("title",), ("outline", [s["claim"] for s in secs])]
    for i, sec in enumerate(secs, 1):
        if not sec["figs"]:                      # a section that argues without a figure
            S.append(("stext", i, sec["claim"], sec["takeaway"]))
            continue
        last = len(sec["figs"]) - 1
        for j, (f, c) in enumerate(zip(sec["figs"], sec["caps"])):
            S.append(("sfig", i, sec["claim"], j == 0, f, c,
                      sec["takeaway"] if j == last else ""))
    qs = openq()
    for k in range(0, len(qs), PER_SLIDE):
        S.append(("asks", qs[k:k + PER_SLIDE], k == 0, len(qs), nfill()))
    return S


TITLE = plain(bm.TITLE)
SUB = plain(bm.SUBTITLE)
BY = plain(bm.BYLINE)
STATUS = plain(bm.STATUS)

def openq():
    """The paper's own open questions, minus the ones it records as settled.

    Hard-coding these went stale within a week: the deck was still asking for
    artwork that had been drawn and for a decision that had been taken. They
    now come from the content tree like everything else.
    """
    C = bm.content(json.loads(bm.COMETH.read_text(encoding="utf-8")))
    inq, out = False, []
    for b in C:
        if b[0] == "h2":
            inq = b[1] == "Open questions for co-authors"
        elif inq and b[0] == "task":
            t = plain(b[1])
            if t.startswith("Settled"):
                continue
            # whole sentences up to about a line and a half, so a lead-in
            # sentence like "all three need a decision" keeps what follows it
            t = re.sub(r"^Added \d+ \w+ \d{4}, and ", "", t)   # bookkeeping, not content
            t = t[0].upper() + t[1:] if t else t
            take, n = [], 0
            for sent in re.split(r"(?<=\.)\s+", t):
                if len(take) >= 2 and n + len(sent) > 265:
                    break
                take.append(sent)
                n += len(sent) + 1
            out.append(" ".join(take).strip())
    return out


def nfill():
    """How many wet-lab blanks are still open, counted in the built markdown."""
    md = HERE / "epicme_cd55_manuscript.md"
    return len(re.findall(r"\[fill", md.read_text(encoding="utf-8"))) if md.exists() else 0


PER_SLIDE = 7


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
        elif k == "sfig":
            n, claim, first, fp, cap, take = sl[1], sl[2], sl[3], sl[4], sl[5], sl[6]
            if first:
                tb(s, f"RESULT {n}", 0.6, 0.32, 11, 0.3, 11, True, ACC)
                tb(s, claim, 0.6, 0.62, 12.1, 0.95, 19, True)
                top = 1.75
            else:
                lab, head = caphead(cap)
                tb(s, f"RESULT {n}  \u00b7  {claim}", 0.6, 0.32, 12.1, 0.5, 10.5, True, ACC)
                tb(s, f"{lab}  \u00b7  {head}" if lab else head,
                   0.6, 0.78, 12.1, 0.62, 15, True)
                top = 1.55
            bottom = 6.05 if take else 6.9
            if Path(fp).exists():
                picture(s, fp, top, bottom)
            if take:
                tb(s, take, 0.6, 6.2, 12.1, 1.05, 12, False, MUT)
        elif k == "stext":
            n, claim, take = sl[1], sl[2], sl[3]
            tb(s, f"RESULT {n}", 0.6, 0.32, 11, 0.3, 11, True, ACC)
            tb(s, claim, 0.6, 0.62, 12.1, 1.3, 19, True)
            tb(s, "No figure: this section is an audit of how every number in the "
                  "paper was produced.", 0.6, 2.2, 12.1, 0.5, 13, False, MUT)
            if take:
                tb(s, take, 0.6, 3.0, 12.1, 2.2, 14)
        elif k == "asks":
            items, first, total, fills = sl[1], sl[2], sl[3], sl[4]
            tb(s, "What the paper still needs from you" + ("" if first else " (continued)"),
               0.6, 0.5, 12.1, 0.8, 23, True)
            if first:
                tb(s, f"{total} open questions, and {fills} wet-lab blanks still marked "
                      f"[fill] in Methods", 0.6, 1.3, 12.1, 0.4, 12, False, ACC)
            tb(s, ["\u2022  " + m for m in items], 0.6, 1.85, 12.1, 5.0, 13, space=14)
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
        elif k == "sfig":
            n, claim, first, fp, capt, take = sl[1], sl[2], sl[3], sl[4], sl[5], sl[6]
            if first:
                flow += [Paragraph(f"RESULT {n}", kick), Paragraph(claim, h)]
            else:
                lab, head = caphead(capt)
                flow.append(Paragraph(f"RESULT {n} &nbsp;\u00b7&nbsp; {claim}", kick))
                flow.append(Paragraph(f"{lab} &nbsp;\u00b7&nbsp; {head}" if lab else head,
                                      ParagraphStyle("hh", parent=h, fontSize=13, leading=17)))
            if Path(fp).exists():
                pic(fp, (122 if take else 134) * mm)
            if take:
                flow.append(Paragraph(take, cap))
        elif k == "stext":
            n, claim, take = sl[1], sl[2], sl[3]
            flow += [Paragraph(f"RESULT {n}", kick), Paragraph(claim, h), Spacer(1, 4 * mm),
                     Paragraph("No figure: this section is an audit of how every number in "
                               "the paper was produced.", cap), Spacer(1, 4 * mm)]
            if take:
                flow.append(Paragraph(take, st))
        elif k == "asks":
            items, first, total, fills = sl[1], sl[2], sl[3], sl[4]
            bullet = ParagraphStyle("bu", parent=st, leftIndent=5 * mm,
                                    firstLineIndent=-5 * mm, spaceAfter=4 * mm)
            flow.append(Paragraph("What the paper still needs from you"
                                  + ("" if first else " (continued)"), h))
            if first:
                flow.append(Paragraph(f"{total} open questions, and {fills} wet-lab blanks "
                                      f"still marked [fill] in Methods", kick))
            flow.append(Spacer(1, 3 * mm))
            for m in items:
                flow.append(Paragraph("\u2022&nbsp;&nbsp;" + m, bullet))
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
        elif k == "sfig":
            n, claim, first, fp, capt, take = sl[1], sl[2], sl[3], sl[4], sl[5], sl[6]
            if first:
                para(f"Result {n}", grey=True); para(claim, "Heading 2")
            if Path(fp).exists():
                d.add_picture(fp, width=Inches(6.3))
            para(capt, grey=True)
            if take:
                para(take)
        elif k == "stext":
            n, claim, take = sl[1], sl[2], sl[3]
            para(f"Result {n}", grey=True); para(claim, "Heading 2")
            para("No figure: this section is an audit of how every number in the paper "
                 "was produced.", grey=True)
            if take:
                para(take)
        elif k == "asks":
            items, first, total, fills = sl[1], sl[2], sl[3], sl[4]
            para("What the paper still needs from you" + ("" if first else " (continued)"),
                 "Heading 2")
            if first:
                para(f"{total} open questions, and {fills} wet-lab blanks still marked "
                     f"[fill] in Methods", grey=True)
            for m in items:
                d.add_paragraph(m, style="List Bullet")
    d.save(str(path))
    print(f"  DOCX -> {path.name}")


def main() -> None:
    S = plan()
    kinds = [x[0] for x in S]
    print(f"building {STEM}: {len(S)} slides, "
          f"{kinds.count('sfig')} figures in the paper's own order")
    build_pptx(S, HERE / f"{STEM}.pptx")
    build_pdf(S, HERE / f"{STEM}.pdf")
    build_docx(S, HERE / f"{STEM}.docx")


if __name__ == "__main__":
    main()
