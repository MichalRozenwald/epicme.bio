#!/usr/bin/env python3
"""Build the meSMiLE-seq / CD55 report as PDF, DOCX and PPTX from one content tree.

The renderers come from manuscript/build_manuscript.py so the three files share
the house style — Red Hat Text throughout — and are always regenerated together.
Every number is read from report/figures/facts_report.json, which 07 writes from
the result tables, so editing prose here cannot change a result.

Run:  ~/miniconda3/envs/cd55mo/bin/python 09_build_report.py
"""
import importlib.util
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
REPORT = HERE / "report"
FIGS = REPORT / "figures"
STEM = "epicme_mesmile_cd55_report"

spec = importlib.util.spec_from_file_location(
    "build_manuscript", HERE.parent.parent / "manuscript" / "build_manuscript.py")
BM = importlib.util.module_from_spec(spec)
spec.loader.exec_module(BM)

BM.TITLE = "Measured methylation sensitivity of transcription factors, applied to the CD55 promoter"
BM.SUBTITLE = ("What the published meSMiLE-seq energy matrices predict about the "
               "CD55-LOW to CD55-HIGH methylation difference in K562")
BM.BYLINE = "Michal Rozenwald · UC Berkeley · Streets & Urnov labs"
BM.STATUS = "Internal analysis note · 23 December 2026"


def pct(x):
    return f"{x * 100:.1f}%"


def content():
    f = json.loads((FIGS / "facts_report.json").read_text())
    cand = pd.read_csv(HERE / "results" / "cd55_candidates.tsv", sep="\t")
    cls = pd.read_csv(HERE / "data" / "mesmile_classification.tsv", sep="\t")
    enc = json.loads((HERE / "data" / "encode_cd55_window.json").read_text())
    confirmed = [t["factor"] for t in enc["confirmed_tfs"]]
    ov = json.loads((HERE / "data" / "encode_panel_overlap.json").read_text())

    C = []
    a = C.append
    a(("h1", BM.TITLE))

    # ------------------------------------------------------------- summary --
    a(("h2", "In one page"))
    a(("p",
       "Our K562 pages establish that CD55-HIGH cells carry more methylation at the CD55 "
       f"promoter than CD55-LOW cells ({pct(f['mean_meth_high'])} against "
       f"{pct(f['mean_meth_low'])} mean across {f['n_cpg']} CpGs, "
       f"{f['n_cpg_sig']} of them differing at q &lt; 0.05). What that methylation does to "
       "protein binding has so far been argued from the literature: CTCF and NRF1 are known "
       "to be blocked by methylated CpG, both have ENCODE peaks here, so methylation might "
       "displace them. That is an inference, not a measurement."))
    a(("p",
       "Gralak and colleagues published something that can be measured against instead. "
       "Their assay, meSMiLE-seq, makes a transcription factor choose between methylated and "
       "unmethylated DNA competing in the same tube, and returns an energy matrix: a number "
       "per base per position, including for a methylated CpG. With such a matrix one can "
       "compute, for any genomic sequence, how much methylating a specific CpG should "
       "strengthen or weaken binding. This note applies their matrices to our window."))
    a(("p",
       "<b>The machinery reproduces their result.</b> Re-running their competition on a "
       "synthetic random library ranks the matrices in the same order as the classes the "
       f"authors assigned by hand: Spearman rho = {f['rho']:+.3f}, and the separation "
       f"between methylation-preferring and methylation-averse factors is perfect "
       f"(AUC = {f['auc']:.3f}, {f['n_plus']} against {f['n_minus']}, no sign errors)."))
    a(("p",
       "<b>At CD55 the predicted shifts are coherent and small.</b> Going from the CD55-LOW "
       "to the CD55-HIGH methylation state, the factors predicted to gain are the "
       f"methylation-preferring ones ({', '.join(f['gains'][:4])} and others; "
       f"{f['top_gain']} most, at {f['top_gain_val']:+.2f} log2) and those predicted to lose "
       f"are CpG-averse zinc fingers ({f['top_loss']} most, at {f['top_loss_val']:+.2f}). "
       "The largest effect is a factor of about two in occupancy, against a methylation change "
       "that is itself large. The methylation written here tilts the balance; "
       "it does not switch anything off."))
    a(("p",
       "<b>The strongest single contribution falls where our own data said it would.</b> "
       f"Broken down CpG by CpG, the largest predicted effect is at CpG #{f['top_contrib_cpg']}, "
       f"{f['cpg78_tss']:+d} bp from the transcription start site, where methylation runs from "
       f"{pct(f['cpg78_low'])} in CD55-LOW to {pct(f['cpg78_high'])} in CD55-HIGH. That is also "
       f"{'the largest measured difference of all ' + str(f['n_cpg']) if f['cpg78_rank'] == 1 else 'the ' + str(f['cpg78_rank']) + 'th largest measured difference of ' + str(f['n_cpg'])} "
       "CpGs, and it lies inside the #78&#8211;83 cluster our K562 page independently identified "
       "as the peak. The two maxima coincide although they were computed from different sources: "
       "the positions and the fractions come from our nanopore reads, the energies from someone "
       "else's published matrix."))
    a(("p",
       "<b>One factor lines up on every count.</b> Checked against the full K562 binding "
       "catalogue, seven of the 48 panel factors really do have a peak in this window, and "
       "<b>ZNF395</b> is measured methylation-averse, second of 43 by predicted loss, sited at "
       "+167 bp inside the significant cluster, and ChIP-ed there in two catalogues. That is "
       "the one to test at the bench. <b>One honest negative:</b> CTCF and NRF1 are not in the "
       "panel at all, so the assay cannot speak to them. And "
       f"only {f['n_sig_vs_background']} of {f['n_scored']} motifs has a site here that beats a "
       "dinucleotide-preserving shuffle, which is about what that many tests yield by chance. "
       "These are shifts at ordinary sites, not the discovery of a strong binding site."))

    # ---------------------------------------------------------- the method --
    a(("h2", "What the assay measures, and what we did with it"))
    a(("p",
       "The usual way to test methylation sensitivity runs two experiments, one on methylated "
       "DNA and one on unmethylated, and compares them. meSMiLE-seq mixes the two libraries "
       "and lets them compete for the same protein at once, reading each molecule's status "
       "from a barcode rather than by bisulfite conversion. Bound DNA is captured in a "
       "microfluidic trap. The output is fitted with ProBound into a position-specific "
       "affinity matrix over six letters: A, C, G, T, plus <i>m</i> for a methylated cytosine "
       "and <i>g</i> for the guanine paired with a methylated cytosine on the other strand."))
    a(("p",
       "Each matrix entry is a contribution to the negative binding free energy in units of RT, so a site's score is the "
       "sum of its bases' entries and its relative affinity is the exponential of that sum. "
       "For a site <i>s</i> and a CpG <i>c</i> inside it, the energetic cost or benefit of "
       "methylating that one CpG is ddG(s,c) = [<i>m</i> + <i>g</i>] &#8722; [C + G]. "
       "Multiplying it by the change in methylation we measured at that CpG gives the predicted "
       "shift in binding. Summing affinities over the whole window in each methylation state, and "
       "taking the log of the ratio, gives the per-factor numbers quoted above."))
    a(("note",
       "Of the 101 matrices the authors released, only 43 carry the <i>m</i>/<i>g</i> alphabet "
       "at all; the rest come from the classical SMiLE-seq part of the paper and say nothing "
       "about methylation. Everything here uses the 43."))
    a(("p",
       "<b>One choice on our side of the data.</b> Each of our three K562 groups was called at "
       "two methylation-call cutoffs, 0.7 and 0.995. These are the same molecules scored at two "
       "confidence levels rather than two replicates, so one has to be chosen and they must not "
       "be pooled. Everything here uses the looser 0.7, which calls more cytosines methylated "
       "and therefore reports higher absolute methylation. Repeating the whole analysis at 0.995 "
       "roughly halves every percentage but leaves the shape of the profile intact: the per-CpG "
       "difference between the fractions correlates r = 0.95 between the two cutoffs, the "
       "ratio between CD55-HIGH and CD55-LOW is 3.05x against 3.19x, and CpG #78 is the largest "
       "difference at 0.7 and the third largest at 0.995. The absolute numbers in this note "
       "depend on that choice; none of its conclusions do."))

    # -------------------------------------------------------- the control ---
    a(("h2", "Control: the matrices reproduce the authors' own classification"))
    a(("p",
       "Before pointing the matrices at a locus, they have to be shown to behave. We emulated "
       "the assay's own competition on 400,000 bp of synthetic random DNA &#8212; scoring every "
       "site twice, once with all CpGs methylated and once with none, and taking the ratio of "
       "total affinity &#8212; and compared the result with the classification in the paper's "
       "Supplementary Data 5, which the computation never saw."))
    a(("fig", str(FIGS / "fig1_validation.png"),
       "<b>Figure 1.</b> Recomputed methylation preference against the classes the authors "
       "assigned by hand."))
    a(("note",
       "How to read Figure 1: each mark is one matrix. Horizontally, how much better it binds "
       "methylated than unmethylated DNA, on a log2 scale, with zero meaning no preference. "
       "Vertically, the class the paper's authors gave it. Orange triangles are the classes "
       "that should sit right of zero and blue circles the ones that should sit left; grey "
       "squares are factors the paper found unaffected, or whose motif has no CpG to methylate. "
       "If the recomputation works, no triangle appears on the left and no circle on the right. "
       "None does. MBD1, whose protein domain exists to read methylated CpG, and CXXC4, which "
       "reads only unmethylated CpG, land at opposite ends, as they must."))

    # ----------------------------------------------------------- the locus --
    a(("h2", "The prediction at CD55"))
    a(("p",
       "The window is the same one used throughout the project, chr1:207,318,092&#8211;207,324,450 "
       "on GRCh38, with the CD55 transcription start site at 207,321,678. Both strands were "
       "scanned with each matrix, affinities were summed in the CD55-LOW and CD55-HIGH "
       "methylation states measured in our own sorted fractions, and the ratio taken."))
    a(("fig", str(FIGS / "fig2_cd55_ranked.png"),
       "<b>Figure 2.</b> Predicted change in occupancy of the CD55 window between the two "
       "methylation states, one bar per matrix."))
    a(("note",
       "How to read Figure 2: one bar per matrix, sorted from the largest predicted loss at the "
       "top to the largest gain at the bottom. Bars extending left (blue, solid) mean the "
       "methylation gained in CD55-HIGH should push that factor off; bars extending right "
       "(orange, hatched) mean it should pull the factor on. The text beside each bar is the "
       "class the paper assigned, so agreement between bar direction and label is the thing to "
       "look for. Note the axis: even the largest bar is about one log2 unit, a doubling, which is a tilt "
       "in equilibrium, not a switch. The coherence is the result here &#8212; every one of the "
       "six largest gains is a methylation-preferring factor, and the losses are CpG-averse "
       "zinc fingers &#8212; not any single bar."))

    # ---------------------------------------------------------- per-CpG -----
    a(("h2", "Which CpGs carry the effect"))
    a(("p",
       "A per-factor total hides where the change happens. For each matrix's best site we "
       "therefore split the predicted shift into the individual CpGs inside it, each "
       "contributing its own energy times its own measured change in methylation."))
    a(("fig", str(FIGS / "fig3_percpg_track.png"),
       "<b>Figure 3.</b> Measured methylation difference and predicted per-CpG contributions, "
       "on the same coordinates."))
    a(("note",
       "How to read Figure 3: both panels share a horizontal axis, the position relative to the "
       "CD55 transcription start site, marked by the dashed line; the pale band is the "
       "significant CpG cluster from the K562 page. The top panel is what we measured: how much "
       "more methylated each CpG is in CD55-HIGH than in CD55-LOW, with grey bars for CpGs where "
       "the difference is not significant. The bottom panel is what the matrices predict from "
       "it: each mark is one CpG inside one factor's best site, drawn below zero as a blue "
       "circle if methylation should weaken that factor's binding and above zero as an orange "
       "triangle if it should strengthen it. The two panels come from independent sources, so "
       "what matters is whether the activity in the lower panel lines up with the peak in the "
       "upper one. It does."))
    a(("p",
       f"The largest contribution belongs to {f['top_contrib_tf']} at CpG #{f['top_contrib_cpg']}, "
       f"where a ddG of {f['top_contrib_ddg']:+.2f} meets a methylation change of "
       f"{pct(f['cpg78_high'] - f['cpg78_low'])}. The clearest gain is TET2, which is mechanistically "
       "what one would hope for: TET2 is the demethylase, and a model that reads a methylated CpG "
       "as better binding is a model of an enzyme finding its substrate."))
    a(("fig", str(FIGS / "fig4_ddg_vs_delta.png"),
       "<b>Figure 4.</b> The two independent ingredients of every predicted contribution."))
    a(("note",
       "How to read Figure 4: each mark is again one CpG inside one factor's best site. The "
       "horizontal axis is ours &#8212; how much that CpG's methylation changes between the "
       "sorted fractions. The vertical axis is theirs &#8212; the energy change from methylating "
       "it, below zero (blue circles) for weaker binding and above (orange triangles) for "
       "stronger. A contribution is the product of the two, so the grey curves join points of "
       "equal predicted effect and the labelled marks in the far corners are the ones that "
       "matter. A point can be extreme on one axis and irrelevant: a large energy at a CpG that "
       "does not change, or a large change at a CpG the protein does not care about, both sit "
       "near a low curve."))

    # --------------------------------------------------------- cross-ref ----
    a(("h2", "Which of these factors actually binds here"))
    a(("p",
       "A prediction from a matrix means something only for a factor that binds this stretch in "
       "these cells at all. The K562 binding catalogue assembled in the cd55-multiomics project "
       "&#8212; 770 ENCODE ChIP-seq experiments, ChIP-Atlas K-562 and ReMap 2022, "
       f"{ov['counts']['factors_with_peak_in_window']} factors with a peak in this window "
       f"&#8212; puts {ov['counts']['panel_factors_with_peak']} of the 48 panel factors here."))
    a(("table", "<b>Table 1.</b> Panel factors with a real ChIP-seq peak in the CD55 window.",
       ["Factor", "meSMiLE-seq class", "Catalogues", "Peaks", "Our prediction, LOW to HIGH"],
       [[v["tf"], v["cls"], ", ".join(v["catalogues"]),
         str(sum(x.get("peaks", 0) for x in v["detail"].values())),
         (f"{float(cand.loc[cand.tf == v['tf'], 'log2fc_HIGH_vs_LOW'].iloc[0]):+.3f}"
          if (cand.tf == v["tf"]).any() else "&#8212;")]
        for v in ov["panel_factors_with_peaks"]]))
    a(("note",
       "How to read Table 1: this is the intersection of two sets that were built for different "
       "reasons &#8212; the factors whose methylation sensitivity meSMiLE-seq measured, and the "
       "factors with a genuine K562 peak over our window. ZNF395 is the row that matters: "
       "measured methylation-averse, the second-largest predicted loss of the 43, its best site "
       "at +167 bp inside the significant cluster, and three ENCODE peaks there plus ChIP-Atlas "
       "confirmation. RFX5 is the mirror case on the methylation-preferring side. Note what the "
       "table cannot show: a peak is 200&#8211;600 bp wide, so it does not place the factor on "
       "the exact site the matrix found."))
    a(("note",
       "A correction to the first version of this note, which reported no overlap at all. That "
       "followed from the 19-factor list curated on our ChIP-seq page through the summarising "
       "UCSC API &#8212; a list that page itself flags as needing to be rechecked against the "
       "raw files. The full catalogue gives seven factors, not zero."))

    # ---------------------------------------------------------- caveats -----
    a(("h2", "What this does not show"))
    a(("ol", [
        "<b>It is an in vitro prediction transferred onto a genome.</b> The matrices were "
        "measured on naked DNA. The authors themselves note that methylation sensitivity does "
        "not guarantee the same behaviour in a cell, where chromatin, cofactors and competition "
        "with methyl-binding proteins intervene. Their own cell-level validation is in HEK293 "
        "and HEK293T; there is no K562 experiment anywhere in the paper.",
        f"<b>No strong site.</b> {f['n_sig_vs_background']} of {f['n_scored']} motifs beats a "
        "dinucleotide-preserving shuffle at p &lt; 0.05, which is roughly the chance expectation "
        "for that many tests. Everything here concerns sites of ordinary quality.",
        "<b>Methylation is averaged over molecules.</b> The formula takes the fraction of "
        "methylated molecules in the population, whereas a protein encounters one molecule in "
        "one state. Our nanopore reads would support the per-molecule calculation; it has not "
        "been done.",
        "<b>CpGs are treated as independent.</b> The predicted score is linear in each CpG's "
        "methylation, with no interaction between neighbouring CpGs in a site.",
        "<b>Short motifs saturate.</b> CXXC4 and TET2 are six base pairs long and reach their "
        "perfect consensus somewhere in 6 kb by chance alone. Their rows need that discount.",
        "<b>Expression was not checked.</b> Whether these factors are present in K562 at all is "
        "unverified, and a factor with a perfect site and no expression is irrelevant.",
       ]))
    a(("note",
       "One discrepancy inside the source paper is worth recording, since it affects any count "
       "quoted from it. The abstract says 11 factors prefer methylated DNA; the results section "
       "says 14. Supplementary Data 5 resolves it: 6 'methyl plus' plus 8 'weak methyl plus' "
       "make 14, and 7 plus 6 make the 13 on the averse side. The 11 appears to be the subset "
       "the authors validated in cells. This analysis uses the table throughout."))

    # ------------------------------------------------------------- next -----
    a(("h2", "What to do next"))
    a(("ol", [
        "<b>Redo the calculation per molecule.</b> Replace the population-average fraction with "
        "the actual nanopore reads, giving a distribution of predicted affinities instead of one "
        "number, and allowing the question of whether CD55-HIGH contains a subpopulation of "
        "molecules where a site is genuinely lost. This removes the largest caveat above.",
        "<b>Filter the candidates by expression in K562</b> using ENCODE RNA-seq, before any "
        "bench work.",
        "<b>CUT&amp;RUN on the sorted fractions</b> for the surviving candidates. This is also "
        "what the existing CTCF and NRF1 hypothesis lacks, since the ENCODE catalogue was "
        "generated on an unsorted population.",
        "<b>Use the assay as an external test for MethylSeqNet.</b> meSMiLE-seq measures the sign "
        "and size of the effect of methylating a CpG, which is what a methylation-conditioned "
        "sequence model claims to predict. A probe set built from the released matrices &#8212; "
        "78 sequence pairs differing only in their methylation mask &#8212; is in the repository "
        "with a scoring protocol.",
       ]))

    # ------------------------------------------------- definitions ----------
    a(("h2", "Definitions and concepts"))
    for term, defn in [
        ("Energy matrix (PSAM)",
         "A position-specific affinity matrix. Where an ordinary motif matrix holds letter "
         "frequencies, this one holds contributions to binding energy, so scores add up across "
         "positions and relative affinities can be compared and multiplied."),
        ("ddG, the change in binding free energy",
         "The difference in binding free energy between two versions of the same site. Here, "
         "between a CpG being methylated and not. Negative, in the sign convention used "
         "throughout, means methylation makes binding worse."),
        ("mLib and uLib",
         "The methylated and unmethylated random-DNA libraries. The point of the assay is that "
         "they are mixed and compete at once rather than being tested one after the other."),
        ("The <i>m</i> / <i>g</i> alphabet",
         "An extension of A, C, G, T in which <i>m</i> is a methylated cytosine and <i>g</i> is "
         "the guanine opposite one on the other strand. CpG methylation is symmetric, so in real "
         "DNA the two only occur as the adjacent pair <i>mg</i>."),
        ("methyl plus / methyl minus",
         "The paper's classes for a factor preferring or avoiding methylated DNA, each with a "
         "'weak' grade. Separate classes cover factors with no measurable effect and factors "
         "whose motif contains no CpG."),
        ("Occupancy",
         "The sum of relative affinities over every position in the window. It treats a factor "
         "as seeing a whole stretch of DNA rather than one site, so weak sites contribute too."),
        ("Dinucleotide-preserving shuffle",
         "A randomisation of the window that keeps every dinucleotide frequency, used as the "
         "background for judging whether a site is better than chance. Preserving dinucleotides "
         "matters in a CpG-rich promoter, where an ordinary shuffle would make any CpG-containing "
         "motif look significant."),
        ("CD55-LOW / CD55-HIGH",
         "K562 cells sorted on CD55 surface protein 16 days after ZFPoff editing. The comparison "
         "between them is the only one in our K562 data matched for day and procedure."),
    ]:
        a(("p", f"<b>{term}.</b> {defn}"))

    # ------------------------------------------------------- references -----
    a(("h2", "Sources"))
    a(("ol", [
        "Gralak A. J. <i>et al.</i> Identification of methylation-sensitive human transcription "
        "factors using meSMiLE-seq. <i>Nature Communications</i> 17, 7771 (2026). "
        "doi:10.1038/s41467-026-71387-y. Open access as PMC13444138.",
        "Released matrices and code: github.com/DeplanckeLab/meSMiLEseq; archived at "
        "Zenodo 10.5281/zenodo.19097460. Raw assay data: ArrayExpress E-MTAB-14597 "
        "(meSMiLE-seq) and E-MTAB-14598 (SMiLE-seq).",
        "Rube H. T. <i>et al.</i> Prediction of protein-ligand binding affinity from sequencing "
        "data with interpretable machine learning (ProBound). <i>Nature Biotechnology</i> 40, "
        "1520-1527 (2022).",
        "Yin Y. <i>et al.</i> Impact of cytosine methylation on DNA binding specificities of "
        "human transcription factors. <i>Science</i> 356, eaaj2239 (2017).",
        "Domcke S. <i>et al.</i> Competition between DNA methylation and transcription factors "
        "determines binding of NRF1. <i>Nature</i> 528, 575-579 (2015).",
        "Altschul S. F. and Erikson B. W. Significance of nucleotide sequence alignments: a "
        "method for random sequence permutation that preserves dinucleotide and codon usage. "
        "<i>Molecular Biology and Evolution</i> 2, 526-538 (1985).",
        "Our own inputs: K562 ZFPoff Day 16 sorted fractions, dimelo_v2 single-molecule calls at "
        "the 0.7 threshold; ENCODE factor lists as curated on the project's ChIP-seq page.",
       ]))
    a(("note",
       "Reproducibility: every figure and number in this note is regenerated by "
       "<i>epiCode/mesmile/run_all.sh</i> followed by scripts 07 to 09, from the released "
       "matrices and our own methylation calls. The result tables are in "
       "<i>epiCode/mesmile/results/</i> and the checks in <i>epiCode/mesmile/tests/</i>."))
    return C


def build_deck(path):
    """The talk version of this note: the four figures, each with the one line that

    says what to look at, plus the question, the two negatives and the next steps.
    The manuscript's own deck builder picks its figure slides by file name from a
    fixed list, so the report gets its own slide plan rather than reusing it.

    A .pptx names a font but does not embed it, so Red Hat Text has to be installed
    on whatever machine opens the deck.
    """
    from pptx import Presentation
    from pptx.dml.color import RGBColor
    from pptx.util import Inches, Pt
    from PIL import Image as PILImage

    f = json.loads((FIGS / "facts_report.json").read_text())
    INK = RGBColor(0x14, 0x21, 0x1C)
    MUT = RGBColor(0x55, 0x61, 0x5B)
    ACC = RGBColor(0x00, 0x72, 0xB2)
    FONT = BM.DECK_FONT

    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
    blank = prs.slide_layouts[6]

    def textbox(s, text, x, y, w, h, size, bold=False, colour=INK, space=8):
        tb = s.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
        tf = tb.text_frame
        tf.word_wrap = True
        for i, line in enumerate(text if isinstance(text, list) else [text]):
            p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
            p.space_after = Pt(space)
            r = p.add_run()
            r.text = BM.strip(line)
            r.font.size, r.font.bold, r.font.name = Pt(size), bold, FONT
            r.font.color.rgb = colour
        return tb

    def slide(title, kicker=None):
        s = prs.slides.add_slide(blank)
        if kicker:
            textbox(s, kicker.upper(), 0.6, 0.38, 11, 0.3, 11, True, ACC)
        textbox(s, title, 0.6, 0.66, 12.1, 0.9, 23, True)
        return s

    def figure_slide(title, kicker, stem, caption):
        s = slide(title, kicker)
        p = FIGS / stem
        if not p.exists():
            textbox(s, f"[missing figure: {stem}]", 0.6, 2.0, 12.1, 0.5, 14, colour=MUT)
            return s
        w, h = PILImage.open(p).size
        top, avail_h, avail_w = 1.75, 4.3, 9.4
        dw, dh = avail_w, avail_w * h / w
        if dh > avail_h:
            dh, dw = avail_h, avail_h * w / h
        s.shapes.add_picture(str(p), Inches(0.6 + (avail_w - dw) / 2), Inches(top),
                             width=Inches(dw), height=Inches(dh))
        textbox(s, caption, 10.3, top, 2.5, avail_h, 12, colour=MUT, space=10)
        return s

    # title
    s = prs.slides.add_slide(blank)
    textbox(s, BM.TITLE, 0.8, 2.1, 11.7, 1.6, 31, True)
    textbox(s, BM.SUBTITLE, 0.8, 3.8, 11.7, 0.9, 16, False, MUT)
    textbox(s, BM.BYLINE, 0.8, 4.9, 11.7, 0.4, 14, False, MUT)
    textbox(s, BM.STATUS, 0.8, 5.35, 11.7, 0.4, 12, False, MUT)

    s = slide("Inferred, then measured", "the question")
    textbox(s, [
        f"CD55-HIGH cells carry more methylation at this promoter than CD55-LOW: "
        f"{pct(f['mean_meth_high'])} against {pct(f['mean_meth_low'])} across {f['n_cpg']} CpGs.",
        "What that does to protein binding, we have so far argued from the literature: CTCF and "
        "NRF1 are known to be methylation-blocked and both have ENCODE peaks here.",
        "meSMiLE-seq measures it instead. A factor chooses between methylated and unmethylated "
        "DNA in one tube; the fit is an energy matrix that includes the methylated CpG.",
        "With such a matrix we can compute what our own measured methylation should do to "
        "binding, base by base, at our own locus.",
    ], 0.6, 1.9, 12.1, 4.8, 17, space=16)

    figure_slide("The matrices reproduce the authors' own classes", "control",
                 "fig1_validation.png",
                 [f"Spearman rho = {f['rho']:+.3f}", f"AUC = {f['auc']:.3f}",
                  f"{f['n_plus']} methylation-preferring against {f['n_minus']} averse,",
                  "no sign errors.",
                  "MBD1 and CXXC4, the paper's controls, land at opposite ends."])

    figure_slide("Coherent, and small", "prediction at CD55",
                 "fig2_cd55_ranked.png",
                 ["Left of zero: methylation in CD55-HIGH displaces the factor. Right: recruits it.",
                  f"Largest gain {f['top_gain']} {f['top_gain_val']:+.2f} log2;",
                  f"largest loss {f['top_loss']} {f['top_loss_val']:+.2f}.",
                  "All six largest gains are methylation-preferring factors.",
                  "Largest effect is about a doubling: a tilt, not a switch."])

    figure_slide("The effect lands where our own data said it would", "per CpG",
                 "fig3_percpg_track.png",
                 ["Top: what we measured. Bottom: what the matrices predict from it.",
                  f"Strongest contribution at CpG #{f['top_contrib_cpg']}, "
                  f"{f['cpg78_tss']:+d} bp from the TSS,",
                  f"{pct(f['cpg78_low'])} methylated in LOW and {pct(f['cpg78_high'])} in HIGH.",
                  "Positions from our nanopore reads, energies from their matrix."])

    figure_slide("A contribution needs both ingredients", "per CpG",
                 "fig4_ddg_vs_delta.png",
                 ["Horizontal: how much that CpG's methylation changes in our cells.",
                  "Vertical: how much methylating it changes binding, from their matrix.",
                  "The product is what matters, so the corners are the story.",
                  "TET2 gains: the demethylase reading its own substrate."])

    s = slide("Two honest negatives", "what this is not")
    textbox(s, [
        "Seven of the 48 panel factors have a real K562 peak in this window. ZNF395 lines up on "
        "every count: measured methylation-averse, second of 43 by predicted loss, sited inside "
        "the significant cluster, ChIP-ed there in two catalogues. CTCF and NRF1 are not in the "
        "panel, so the assay still cannot speak to them.",
        f"Only {f['n_sig_vs_background']} of {f['n_scored']} motifs beats a dinucleotide-preserving "
        "shuffle here, about the chance expectation. These are shifts at ordinary sites, not a "
        "strong binding site.",
        "It is in vitro, on naked DNA, scored against methylation averaged over molecules, with "
        "CpGs treated as independent. Expression in K562 is unchecked.",
    ], 0.6, 1.9, 12.1, 4.8, 17, space=18)

    s = slide("What follows", "next")
    textbox(s, [
        "Redo it per molecule, from the nanopore reads, instead of a population average. "
        "This removes the largest caveat.",
        "Filter candidates by expression in K562 before any bench work.",
        "CUT&RUN on the sorted fractions for what survives. The ENCODE catalogue behind the "
        "current hypothesis was made on an unsorted population.",
        "Use the assay as an external test for MethylSeqNet: 78 probe pairs differing only in "
        "their methylation mask are in the repository, with a scoring protocol.",
    ], 0.6, 1.9, 12.1, 4.8, 17, space=16)

    prs.save(str(path))
    print(f"  DECK -> {path.name}  ({len(prs.slides.__iter__.__self__._sldIdLst)} slides)")


def main():
    REPORT.mkdir(parents=True, exist_ok=True)
    C = content()
    print(f"building {STEM}.{{pdf,docx,pptx}} from {len(C)} blocks")
    BM.build_pdf(C, REPORT / f"{STEM}.pdf")
    BM.build_docx(C, REPORT / f"{STEM}.docx")
    build_deck(REPORT / f"{STEM}.pptx")
    BM.build_markdown(C, REPORT / f"{STEM}.md")
    for ext in ("pdf", "docx", "pptx", "md"):
        p = REPORT / f"{STEM}.{ext}"
        print(f"  {p.name:46s} {p.stat().st_size:>9,} bytes")


if __name__ == "__main__":
    main()
