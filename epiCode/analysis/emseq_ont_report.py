#!/usr/bin/env python3
"""Write up the coordinate-matched EM-seq / nanopore comparison as PDF, DOCX and PPTX.

Prose here, numbers from epiCode/analysis/data/emseq_ont/facts_emseq_ont.json at
build time, figures from epiCode/analysis/figures/eo*.png. The three files are
always produced together from this one source, in Red Hat Text, so they cannot
drift apart. Every figure carries a "how to read it" note, and the last two parts
define the terms and list the references, so the document stands on its own for a
reader who did not run the analysis.

Run:  ~/miniconda3/envs/cd55mo/bin/python epiCode/analysis/emseq_ont_report.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
DATA = HERE / "data" / "emseq_ont"
FIGS = HERE / "figures"
OUTDIR = HERE / "reports"
STEM = "EMSEQ_VS_NANOPORE_matched_cpgs"

sys.path.insert(0, str(REPO / "manuscript"))
import build_manuscript as bm        # noqa: E402  (renderers, fonts, block grammar)

F = json.loads((DATA / "facts_emseq_ont.json").read_text(encoding="utf-8"))


def fig(name: str) -> str:
    return str(FIGS / name)


def content() -> list[tuple]:
    M, A, D, G, C, FP, Z = (F["mapping"], F["agreement"], F["delta"], F["global"],
                            F["coverage"], F["footprint"], F["zfpoff"])
    nt_p, co_p = A["NT"]["pileup_thr0.7"], A["CRISPRoff"]["pileup_thr0.7"]
    nt_f, co_f = A["NT"]["filtered_floor_arrays"], A["CRISPRoff"]["filtered_floor_arrays"]
    dp = D["pileup_thr0.7"]
    B = []
    a = B.append

    a(("h1", "EM-seq and nanopore, CpG by CpG"))

    a(("h2", "What this settles"))
    a(("p", "The Day 35 CD55 locus was read twice on the same donor, by enzymatic methyl "
           "sequencing of an amplicon and by nanopore sequencing of native molecules. Until now "
           "the two could only be compared as global percentages, because the EM-seq table numbers "
           "its positions inside the read and the nanopore window numbers its CpGs 1 to 137, and "
           "nothing connected the two numberings. An earlier attempt to line the profiles up by "
           "relative position produced a correlation of essentially zero, which was reported "
           "honestly as a null result and left as an open task."))
    a(("p", "That task is now closed. The amplicon has been located in the genome from its own CpG "
           "spacing, every position has an hg38 coordinate, and the two chemistries can be compared "
           "at the CpGs they both measure."))
    a(("task", f"The {M['n_positions']} EM-seq positions are <b>CpG_{M['cpg_index_first']} to "
               f"CpG_{M['cpg_index_last']}</b> of the 137-CpG window, a contiguous run with no gaps: "
               f"hg38 chr1:{M['hg38_first']:,} to {M['hg38_last']:,}, "
               f"{M['rel_to_TSS_first']:+,} to {M['rel_to_TSS_last']:+,} bp from the TSS. The "
               f"assumption the earlier figures ran on was right, and is now a derived fact."))
    a(("task", f"Per CpG, the two chemistries agree: Pearson r = {nt_p['pearson_r']:.2f} in the "
               f"control and {co_p['pearson_r']:.2f} under CRISPRoff, over "
               f"{nt_p['n']} CpGs."))
    a(("task", f"The methylation <i>gained</i> at each CpG agrees as well, r = {dp['pearson_r']:.2f} "
               f"(p = {dp['pearson_p']:.0e}). This is the measurement that previously came out null; "
               f"the null was an artefact of the position axis, not a disagreement between methods."))
    a(("task", f"The editor footprint is reproduced by the orthogonal chemistry. The four CpGs under "
               f"the CRISPRoff protospacer and PAM gain {FP['emseq_median_gain_pp']:.0f} percentage "
               f"points by EM-seq against {FP['emseq_neighbour_median_gain_pp']:.0f} points in their "
               f"neighbours, a {FP['emseq_dip_fold']:.1f}-fold dip, measured without nanopore."))
    a(("task", "ZFPoff spares its own target and not CRISPRoff's. At CpG_77, inside the CRISPRoff PAM "
               f"but outside the zinc-finger target, CRISPRoff adds {FP['emseq_gain_pp'][3]:.0f} points "
               f"and ZFPoff adds {Z['gain_pp_at_footprint_cpgs'][3]:.0f}. The dip is where the protein "
               "sits, not a property of those CpGs."))
    a(("task", f"The old apparent disagreement in the control, {G['emseq_published_pct']['NT']}% by "
               f"EM-seq against 19.7% by nanopore, was two separate artefacts: the nanopore window "
               f"includes {C['n_outside']} flanking CpGs that the amplicon never sees and that sit at "
               f"{C['ont_nt_pileup_mean_outside']:.0f}% methylation, and the arrays used for that "
               "figure had been filtered to drop fully unmethylated molecules."))

    a(("h2", "1. Where the amplicon is, and how it was found"))
    a(("p", "The EM-seq table gives a methylation percentage at 91 positions numbered "
           f"{M['amplicon_pos_first']} to {M['amplicon_pos_last']} bp inside the read. Each position "
           "is the cytosine of a CpG, so the 91 numbers carry a spacing fingerprint that occurs in "
           "only one place in the genome. The analysis slides that fingerprint along the CHM13v2.0 "
           "reference across the ROI and 9 kb either side, in both orientations, and scores each "
           "candidate offset by how many of the 91 positions land on a real CpG."))
    a(("p", f"One offset scores {M['exact_hits']} of {M['n_positions']}. The best rival scores "
           f"{M['runner_up_hits']}. The map is therefore derived, not assumed, and the script refuses "
           "to continue if the best offset is not a perfect match or if any rival comes close."))
    a(("fig", fig("eo1_map.png"),
       "<b>Figure 1.</b> (A) The 137 CpGs of the nanopore window as ticks, with the 91 the amplicon "
       "covers in orange, against the CpG island, the TSS and the CRISPRoff target. (B) The score of "
       "every candidate offset in the search."))
    a(("note", "How to read it. In A, each tick is one CpG; grey ticks are CpGs only nanopore sees. "
               "The amplicon is a single unbroken block in the middle of the window, covering the "
               "promoter and about a kilobase of upstream flank, and it contains the editor target. "
               "In B, one spike reaches the top and nothing else comes near it: that is what makes "
               "the coordinate map safe to build on."))

    a(("h2", "2. The two chemistries along the locus"))
    a(("p", "With coordinates in hand the profiles can simply be drawn on the same axis. They track "
           "each other CpG by CpG, including the sharp drop at the edge of the CpG island, the flat "
           "unmethylated promoter in the control, and the jagged pattern of partial methylation that "
           "CRISPRoff leaves behind."))
    a(("fig", fig("eo2_profiles.png"),
       "<b>Figure 2.</b> Methylation at every CpG, Day 35, one donor. (A) non-targeting control. "
       "(B) CRISPRoff. Solid line with filled circles: nanopore pileup. Dashed line with open squares: "
       "EM-seq. Grey points: CpGs outside the amplicon, nanopore only."))
    a(("note", "How to read it. Follow the two lines of the same colour: where they overlap, the "
               "chemistries agree at that CpG. The grey points on either side are the part of the "
               "window EM-seq cannot reach, and they are the methylated part, which is why comparing "
               "whole-window averages to amplicon averages was never going to work. The jaggedness "
               "under CRISPRoff is real structure, not noise: both methods produce the same peaks and "
               "troughs at the same positions."))

    a(("h2", "3. How well they agree, per CpG"))
    a(("p", "Agreement is strong in both conditions and in both directions. The nanopore pileup reads "
           f"a little higher than EM-seq, by {nt_p['mean_bias_pp']:+.1f} points in the control and "
           f"{co_p['mean_bias_pp']:+.1f} points under CRISPRoff. The gain at each CpG, which is the "
           "quantity the biology is about, agrees better than either level does."))
    a(("table", "<b>Table 1.</b> Agreement over the 91 matched CpGs. Bias is nanopore minus EM-seq. "
                "The limits of agreement are the bias plus or minus 1.96 standard deviations of the "
                "per-CpG difference.",
       ["comparison", "Pearson r", "Spearman rho", "bias, pp", "median difference, pp",
        "limits of agreement, pp"],
       [["control, pileup", f"{nt_p['pearson_r']:+.3f}", f"{nt_p['spearman_rho']:+.3f}",
         f"{nt_p['mean_bias_pp']:+.1f}", f"{nt_p['median_abs_diff_pp']:.1f}",
         f"{nt_p['loa_lower_pp']:+.1f} to {nt_p['loa_upper_pp']:+.1f}"],
        ["CRISPRoff, pileup", f"{co_p['pearson_r']:+.3f}", f"{co_p['spearman_rho']:+.3f}",
         f"{co_p['mean_bias_pp']:+.1f}", f"{co_p['median_abs_diff_pp']:.1f}",
         f"{co_p['loa_lower_pp']:+.1f} to {co_p['loa_upper_pp']:+.1f}"],
        ["control, filtered arrays", f"{nt_f['pearson_r']:+.3f}", f"{nt_f['spearman_rho']:+.3f}",
         f"{nt_f['mean_bias_pp']:+.1f}", f"{nt_f['median_abs_diff_pp']:.1f}",
         f"{nt_f['loa_lower_pp']:+.1f} to {nt_f['loa_upper_pp']:+.1f}"],
        ["CRISPRoff, filtered arrays", f"{co_f['pearson_r']:+.3f}", f"{co_f['spearman_rho']:+.3f}",
         f"{co_f['mean_bias_pp']:+.1f}", f"{co_f['median_abs_diff_pp']:.1f}",
         f"{co_f['loa_lower_pp']:+.1f} to {co_f['loa_upper_pp']:+.1f}"],
        ["gain per CpG, pileup", f"{dp['pearson_r']:+.3f}", f"{dp['spearman_rho']:+.3f}",
         f"{dp['mean_bias_pp']:+.1f}", f"{dp['median_abs_diff_pp']:.1f}",
         f"{dp['loa_lower_pp']:+.1f} to {dp['loa_upper_pp']:+.1f}"]]))
    a(("fig", fig("eo3_scatter.png"),
       "<b>Figure 3.</b> Each point is one CpG. (A) control. (B) CRISPRoff. (C) the methylation gained "
       "at each CpG, EM-seq against nanopore. Dotted line: equality. Solid line: least squares fit."))
    a(("note", "How to read it. Points on the dotted line mean the two methods returned the same "
               "number at that CpG. Points above it mean nanopore read higher. In A the control sits "
               "in a tight cluster near zero with a handful of genuinely methylated CpGs at the "
               "upstream edge, which is why the rank correlation there is modest while the linear one "
               "is high: almost every CpG is near zero, so ranks among them are mostly noise. Panel C "
               "is the headline: the agreement survives subtraction of the baseline, so it is not "
               "driven by both methods simply seeing an unmethylated promoter."))

    a(("h2", "4. Which nanopore number to quote"))
    a(("p", "Three nanopore statistics are available at these CpGs, and they do not agree with each "
           "other. A pileup of every aligned read at a 0.7 call threshold gives a true fraction of "
           "methylated over called. The same pileup with no filtering keeps the low-confidence calls. "
           "The single-molecule arrays used in the earlier figures record only a confident methylated "
           "call, treat everything else as unmethylated and had already been filtered to drop fully "
           "unmethylated molecules, so every percentage from them is a floor estimate that is biased "
           "upward exactly where methylation is low."))
    a(("p", f"The direction of the bias flips between the two. Against EM-seq the pileup runs "
           f"{co_p['mean_bias_pp']:+.1f} points high under CRISPRoff, while the filtered arrays run "
           f"{co_f['mean_bias_pp']:+.1f} points low. In the control the arrays look closer to EM-seq "
           f"({nt_f['mean_bias_pp']:+.1f} against {nt_p['mean_bias_pp']:+.1f} points) but for the "
           "wrong reason: two opposing artefacts, the dropped molecules and the floor convention, "
           "happen to cancel."))
    a(("fig", fig("eo4_agreement.png"),
       "<b>Figure 4.</b> Bland-Altman agreement at the 91 matched CpGs. Circles: pileup of every read. "
       "Triangles: the filtered single-molecule arrays. Thick lines: mean bias. Thin lines: limits of "
       "agreement for the pileup."))
    a(("note", "How to read it. The horizontal axis is how methylated the CpG is, the vertical axis is "
               "how much the two methods differ there. A flat band near zero would be perfect "
               "agreement. What matters here is not the scatter but the two thick lines: they sit on "
               "opposite sides of zero, so the choice of nanopore statistic decides whether nanopore "
               "appears to read above or below EM-seq. Quote the pileup, and say which threshold."))

    a(("h2", "5. The editor footprint, measured twice"))
    a(("p", "The four CpGs under the CRISPRoff protospacer and PAM gain far less methylation than "
           "their neighbours. That observation came from the nanopore arrays, and the obvious worry "
           "was that it reflected something about nanopore calling in a stretch the editor complex "
           "had occupied. EM-seq, which shares no chemistry, no platform and no calling model with "
           "nanopore, sees the same dip."))
    a(("p", "The stronger control is the second editor. ZFPoff binds an overlapping but different "
           f"20 bp site, {Z['target_rel_to_TSS'][0]:+} to {Z['target_rel_to_TSS'][1]:+} from the TSS. "
           "Its own spared CpGs follow its own target, not CRISPRoff's. CpG_73, inside the "
           "zinc-finger target and outside the protospacer, is spared by ZFPoff and fully methylated "
           "by CRISPRoff. CpG_77, inside the CRISPRoff PAM and outside the zinc-finger target, is the "
           "mirror image."))
    a(("table", "<b>Table 2.</b> Methylation gained over the control at each CpG around the editor "
                "sites, EM-seq unless stated. A CpG is spared by the editor whose site covers it.",
       ["CpG", "position vs TSS", "under CRISPRoff site", "in ZFP target",
        "CRISPRoff gain, pp", "ZFPoff gain, pp", "CRISPRoff gain, nanopore, pp"],
       [[f"CpG_{r['cpg_index']}", f"{r['rel_to_TSS']:+}",
         "yes" if r["in_crisproff_footprint"] else "no",
         "yes" if r["in_zfp_target"] else "no",
         f"{r['crisproff_gain_pp']:.1f}", f"{r['zfpoff_gain_pp']:.1f}",
         f"{r['nanopore_crisproff_gain_pp']:.1f}"]
        for r in Z["per_cpg_gain_71_80"]]))
    a(("fig", fig("eo5_footprint.png"),
       "<b>Figure 5.</b> (A) Methylation gained at each CpG around the CRISPRoff target, by EM-seq "
       "(solid) and nanopore (hatched). (B) The same window by EM-seq for both editors."))
    a(("note", "How to read it. Every bar is one CpG, and taller means more methylation written there. "
               "In A the two chemistries dip together over the shaded CpGs, so the dip is in the DNA, "
               "not in the nanopore basecaller. In B the orange and blue bars drop in different "
               "places: each editor leaves a gap where its own protein sat. Note also that the "
               "CRISPRoff gap does not stop at the PAM. CpG_78 and CpG_79, at +58 and +61, are still "
               "depressed under CRISPRoff and fully methylated under ZFPoff, so the spared stretch "
               "runs to about +61 rather than ending at +57."))

    a(("h2", "6. Why the old comparison looked like a disagreement"))
    a(("p", "Two numbers were being compared that were never measurements of the same thing. The "
           f"nanopore window average covers 137 CpGs; {C['n_outside']} of them lie outside the "
           f"amplicon, and in the control those flanking CpGs average "
           f"{C['ont_nt_pileup_mean_outside']:.0f}% methylation against "
           f"{C['ont_nt_pileup_mean_inside']:.0f}% inside. Averaging them in raises the whole-window "
           "control figure by a factor of three, with no change in the underlying biology."))
    a(("fig", fig("eo6_what_changed.png"),
       "<b>Figure 6.</b> (A) Global percentages on the matched CpGs and, for nanopore, on the whole "
       "window. (B) Control methylation inside and outside the amplicon, nanopore."))
    a(("note", "How to read it. In A, compare the first two bars of each pair: those are the two "
               "chemistries on identical CpGs. The hatched third bar is the whole nanopore window, "
               "which is the number that used to be quoted against EM-seq. Panel B explains the gap "
               "in one picture."))
    a(("p", f"On matched CpGs the control reads {G['emseq_unweighted_mean_91']['NT']:.1f}% by EM-seq "
           f"and {G['ont_pileup_coverage_weighted_91']['NT']:.1f}% by nanopore, and CRISPRoff reads "
           f"{G['emseq_unweighted_mean_91']['CRISPRoff']:.1f}% against "
           f"{G['ont_pileup_coverage_weighted_91']['CRISPRoff']:.1f}%. The remaining gap under "
           "CRISPRoff is a real difference in level, not a coverage artefact, and it is the one thing "
           "in this comparison that still needs an explanation."))

    a(("h2", "7. What this changes in the manuscript"))
    a(("task", "The Results sentence that calls the CpG 20 to 110 range the EM-seq amplicon can now "
               "cite a derived coordinate map instead of an assumption, with the hg38 interval."))
    a(("task", "Figure 5L can carry the per-CpG comparison rather than four global bars, and the "
               "gain-versus-gain panel is a stronger orthogonal validation than any pair of averages."))
    a(("task", "The open item 'EM-seq's 91 positions have never been coordinate-mapped to the 137 "
               "nanopore CpGs' is closed, and with it the claim in the earlier write-up that the "
               "cross-platform correlation is essentially zero. That claim should be withdrawn "
               "explicitly, since it was published on the project page."))
    a(("task", "The footprint result gains an orthogonal chemistry and a second editor as controls, "
               "which answers the obvious reviewer question about nanopore calling under a bound "
               "protein."))
    a(("task", "Nanopore percentages quoted against EM-seq should come from a pileup with a stated "
               "threshold, not from the filtered arrays. The arrays remain the right input for the "
               "single-molecule analyses, where the question is about patterns within a read."))

    a(("h2", "8. What this does not settle"))
    a(("task", "The EM-seq per-library counts are not on this machine. The spreadsheet recorded in "
               "the page's commit, with methylated and unmethylated counts per position for all ten "
               "libraries, is the only source for replicate-level comparison, per-position Fisher "
               "tests and coverage weighting. Everything here uses the condition-level percentages "
               "already published on the page."))
    a(("task", "ZFPoff has no nanopore counterpart in T cells at Day 35, so the second editor appears "
               "in EM-seq alone. The ZFPoff primary T-cell material is in the freezer."))
    a(("task", "The amplicon length does not reconcile. The write-up and the page both say 1,341 bp, "
               f"but the first and last CpG are {M['amplicon_pos_last'] - M['amplicon_pos_first']:,} bp "
               "apart in the read's own numbering, so the amplicon is at least 1,450 bp as numbered. "
               "Worth checking against the primer design before either number goes into a methods "
               "section."))
    a(("task", f"The CRISPRoff level differs by {co_p['mean_bias_pp']:.0f} points between platforms at "
               "these CpGs. Candidate causes, none tested here: amplification bias in the amplicon, "
               "the nanopore call threshold, and the fact that nanopore reads whole molecules while "
               "the amplicon samples a 1.4 kb window of them."))
    a(("task", "The control nanopore libraries are shallow, around 200 molecules, and the EM-seq "
               "control libraries are the uneven ones, so the control comparison rests on the thinnest "
               "data on both sides."))

    a(("h2", "9. How it was done"))
    a(("p", "Nanopore reads for both conditions were piled up over chr1:206,583,000-206,590,000 of "
           "CHM13v2.0 with modkit 0.5.1, restricted to CpG motifs, strands combined, with an explicit "
           "0.7 call threshold so that both samples are filtered by the same rule rather than by a "
           "threshold estimated separately from each. A second pileup with no filtering is kept as a "
           "sensitivity check. Coordinates were converted to hg38 with the constant 734,704 offset "
           "that holds at both ends of all 137 CpGs."))
    a(("p", f"Depth at the matched CpGs is a median of {G['ont_pileup_median_depth']['NT']:.0f} calls "
           f"in the control and {G['ont_pileup_median_depth']['CRISPRoff']:.0f} under CRISPRoff, from "
           f"{G['ont_reads']['NT']} and {G['ont_reads']['CRISPRoff']} molecules in the filtered arrays. "
           "As a provenance check, the 137-value nanopore profiles published on the project page were "
           "reproduced from those arrays to within 0.005 percentage points, confirming which files the "
           "page was built from."))
    a(("p", "The analysis is <b>epiCode/analysis/emseq_ont_coordinates.py</b>, the figures "
           "<b>emseq_ont_figures.py</b> and this document <b>emseq_ont_report.py</b>. Outputs, "
           "including a one-row-per-CpG table that holds every number used here, are in "
           "<b>epiCode/analysis/data/emseq_ont/</b>."))

    a(("h2", "10. Terms used here"))
    a(("p", "<b>EM-seq.</b> Enzymatic methyl sequencing. Two enzymes convert unmethylated cytosine to "
           "uracil while leaving 5-methylcytosine intact, so after short-read sequencing the "
           "proportion of reads still reading C at a position is the methylation level. It replaces "
           "the bisulfite step with an enzymatic one, which is gentler on the DNA, and it is read out "
           "on a different instrument by a different chemistry from nanopore."))
    a(("p", "<b>Nanopore pileup.</b> Nanopore reads the native molecule and a model calls 5mC directly "
           "from the current trace. A pileup counts, at each CpG, how many reads were called "
           "methylated and how many canonical, giving a fraction comparable to EM-seq's."))
    a(("p", "<b>Call threshold.</b> The model reports a probability, not a verdict. A 0.7 threshold "
           "keeps calls where the winning option has at least that probability and discards the rest, "
           "so the fraction is computed over confident calls only. Raising the threshold cleans the "
           "data and shrinks the denominator."))
    a(("p", "<b>Floor estimate.</b> A percentage computed from arrays that record only confident "
           "methylated calls, counting everything else as unmethylated. It can only understate "
           "methylation, and it understates it least where methylation is high, so it compresses "
           "differences. When the array has also been filtered to remove fully unmethylated "
           "molecules, the floor estimate becomes an overestimate in near-zero conditions."))
    a(("p", "<b>Percentage point, pp.</b> The unit of a difference between two percentages. A move "
           "from 5% to 63% is 58 percentage points, not 58 percent."))
    a(("p", "<b>Bland-Altman.</b> A plot of the difference between two measurements against their "
           "mean, used when neither method is a gold standard. It separates a constant offset between "
           "methods from scatter, which a correlation coefficient cannot do."))
    a(("p", "<b>Protospacer, PAM and footprint.</b> The protospacer is the 20 bp the guide RNA pairs "
           "with; the PAM is the three bases the Cas protein needs next to it. Together they are the "
           "stretch the editor complex physically covers, which is where the methyltransferase cannot "
           "reach the DNA."))
    a(("p", "<b>CRISPRoff and ZFPoff.</b> Two fusion proteins that write methylation. CRISPRoff is "
           "targeted by a guide RNA and dead Cas9; ZFPoff is targeted by an engineered zinc-finger "
           "protein with no guide RNA. Here their targets overlap by 14 of 20 bp, which is what makes "
           "them a control for each other."))

    a(("h2", "References"))
    a(("p", "Vaisvila R, Ponnaluri VKC, Sun Z, et al. Enzymatic methyl sequencing detects DNA "
           "methylation at single-base resolution from picograms of DNA. <i>Genome Research</i> 2021; "
           "31(7): 1280-1289. doi:10.1101/gr.266551.120"))
    a(("p", "Simpson JT, Workman RE, Zuzarte PC, et al. Detecting DNA cytosine methylation using "
           "nanopore sequencing. <i>Nature Methods</i> 2017; 14(4): 407-410. doi:10.1038/nmeth.4184"))
    a(("p", "Nurk S, Koren S, Rhie A, et al. The complete sequence of a human genome. <i>Science</i> "
           "2022; 376(6588): 44-53. doi:10.1126/science.abj6987"))
    a(("p", "Nunez JK, Chen J, Pommier GC, et al. Genome-wide programmable transcriptional memory by "
           "CRISPR-based epigenome editing. <i>Cell</i> 2021; 184(9): 2503-2519.e17. "
           "doi:10.1016/j.cell.2021.03.025"))
    a(("p", "Bland JM, Altman DG. Statistical methods for assessing agreement between two methods of "
           "clinical measurement. <i>The Lancet</i> 1986; 327(8476): 307-310. "
           "doi:10.1016/S0140-6736(86)90837-8"))
    a(("p", "Oxford Nanopore Technologies. modkit, version 0.5.1. "
           "https://github.com/nanoporetech/modkit"))
    return B


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    bm.TITLE = "EM-seq and nanopore, CpG by CpG"
    bm.SUBTITLE = ("The Day 35 CD55 comparison on matched genomic coordinates, and what changes "
                   "once the amplicon is mapped onto the 137-CpG window")
    bm.BYLINE = "Michal Rozenwald · UC Berkeley · Streets & Urnov labs"
    bm.STATUS = "Day 35 T cells, one donor · CD55 promoter, hg38 chr1:207,320,601-207,322,019"
    C = content()
    print(f"building {STEM}.{{pdf,docx,pptx,md}} from {len(C)} blocks")
    bm.build_pdf(C, OUTDIR / f"{STEM}.pdf")
    bm.build_docx(C, OUTDIR / f"{STEM}.docx")
    bm.build_pptx(C, OUTDIR / f"{STEM}.pptx")
    bm.build_markdown(C, OUTDIR / f"{STEM}.md")


if __name__ == "__main__":
    main()
