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
FL = json.loads((DATA / "facts_emseq_libraries.json").read_text(encoding="utf-8"))
RDP = DATA / "facts_replicates_deep.json"
RD = json.loads(RDP.read_text(encoding="utf-8")) if RDP.exists() else None
DTP = DATA / "facts_days_thresholds.json"
DT = json.loads(DTP.read_text(encoding="utf-8")) if DTP.exists() else None
LPATH = DATA / "facts_lemon_comparison.json"
LM = json.loads(LPATH.read_text(encoding="utf-8")) if LPATH.exists() else None


def fig(name: str) -> str:
    return str(FIGS / name)


def content() -> list[tuple]:
    M, A, D, G, C, FP, Z = (F["mapping"], F["agreement"], F["delta"], F["global"],
                            F["coverage"], F["footprint"], F["zfpoff"])
    NR = FL.get("nanopore_replicates")
    NA = FL.get("nanopore_replicate_arrays")
    nt_p, co_p = A["NT"]["pileup_thr0.7"], A["CRISPRoff"]["pileup_thr0.7"]
    nt_f, co_f = A["NT"]["filtered_floor_arrays"], A["CRISPRoff"]["filtered_floor_arrays"]
    dp = D["pileup_thr0.7"]
    B = []
    a = B.append

    a(("h1", "EM-seq and nanopore, CpG by CpG"))

    a(("h2", "What this settles"))
    a(("p", "The Day 35 CD55 locus was read twice on the same donor. One readout converts "
           "unmethylated cytosine enzymatically, amplifies the promoter and sequences the converted "
           "product, so methylation arrives as a sequence difference. The other sequences native "
           "molecules and infers methylation from the raw current. Until now "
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

    a(("task", f"The published condition percentages hold up against the raw counts: "
               f"{FL['conditions']['control']['coverage_weighted_pct']:.2f}% in the control, "
               f"{FL['conditions']['CRISPRoff']['coverage_weighted_pct']:.2f}% for CRISPRoff and "
               f"{FL['conditions']['ZFPoff']['coverage_weighted_pct']:.2f}% for ZFPoff, recomputed "
               f"from {sum(v['total_calls'] for k, v in FL['conditions'].items() if k != 'published_pct'):,} "
               f"individual calls across the ten libraries."))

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
    a(("p", "The map was then confirmed by a second, independent route. The amplicon's own reference "
           f"sequence, {FL['amplicon']['length_bp']:,} bp of hg38 with every cytosine replaced by "
           "thymine in silico, sits on the shared drive beside the libraries. Applying the same "
           "conversion to the genome at the offset the fingerprint search found reproduces that "
           f"sequence at {FL['amplicon']['hg38_bases_matching']:,} of "
           f"{FL['amplicon']['n_bases']:,} bases, every one of them. The amplicon is therefore "
           f"hg38 chr1:{FL['amplicon']['hg38_start']:,}-{FL['amplicon']['hg38_end']:,}, and its 91 "
           "CpGs are the ones used throughout this document."))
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
           "had occupied. The EM-seq readout answers that worry directly: after enzymatic "
           "conversion, methylation is a C against a T in the sequence, with no modification model "
           "and no probability threshold anywhere in the path. It sees the same dip. The two "
           "readouts do share a sequencing platform, so this is independence from the 5mC caller "
           "rather than independence from nanopore altogether, and the caller is exactly what was "
           "in question."))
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

    a(("h2", "7. The experiment from its own counts"))
    a(("p", "Everything above used the condition-level percentages. The ten libraries are also "
           "available individually, each as a table of methylated and unmethylated read counts per "
           "position, which allows three things the percentages cannot support: a check that the "
           "published numbers follow from the data, a measure of how much the assay repeats, and a "
           "comparison with nanopore in which both sides carry a depth."))
    a(("table", "<b>Table 3.</b> The ten Day 35 libraries. Names read TYPE_N[tube].M, where N is the "
                "biological replicate and M the technical repeat. Non-CpG methylation is the "
                "conversion control: it should be near zero whatever the condition.",
       ["library", "condition", "CpG methylation", "median depth", "non-CpG methylation"],
       [[name.split("_barcode")[0], v["condition"], f"{v['cpg_methylation_pct']:.1f}%",
         f"{v['median_coverage']:,.0f}", f"{v['cph_methylation_pct']:.2f}%"]
        for name, v in sorted(FL["libraries"].items(),
                              key=lambda kv: (kv[1]["condition"], kv[1]["bio_rep"],
                                              kv[1]["tech_rep"]))]))
    a(("p", f"Pooled over libraries and weighted by coverage, the control reads "
           f"{FL['conditions']['control']['coverage_weighted_pct']:.2f}% "
           f"(95% interval {FL['conditions']['control']['ci95'][0]:.2f} to "
           f"{FL['conditions']['control']['ci95'][1]:.2f}), CRISPRoff "
           f"{FL['conditions']['CRISPRoff']['coverage_weighted_pct']:.2f}% and ZFPoff "
           f"{FL['conditions']['ZFPoff']['coverage_weighted_pct']:.2f}%. Those are the published "
           "figures to within a few hundredths of a point, so the summary numbers in circulation are "
           "sound. The per-position Fisher exact tests with Benjamini-Hochberg correction also "
           f"reproduce exactly: {FL['fisher']['CRISPRoff_vs_control']['n_significant_q05']} of 91 "
           f"positions for CRISPRoff against control, "
           f"{FL['fisher']['ZFPoff_vs_control']['n_significant_q05']} of 91 for ZFPoff against "
           f"control, and {FL['fisher']['CRISPRoff_vs_ZFPoff']['n_significant_q05']} of 91 between "
           "the two editors."))
    a(("fig", fig("eo7_libraries.png"),
       "<b>Figure 7.</b> (A) Coverage-weighted CpG methylation and median depth for each library. "
       "(B) Agreement between profiles of library pairs, split by whether the pair shares a tube or "
       "only a donor. (C) Non-CpG methylation, the conversion control."))
    a(("note", "How to read it. Panel A shows how uneven the control libraries are: the 1B pair sits "
               "at a median depth in the tens while everything else is in the hundreds or thousands, "
               "which is why the control is the weakest arm of the comparison on both platforms. "
               "Panel B is the number to keep in mind when judging any difference: repeating the "
               "measurement on the same material agrees to about "
               f"{FL['replicates']['technical']['median_abs_diff_pp']:.1f} percentage points per CpG, "
               "but two parallel cultures of the same donor differ by about "
               f"{FL['replicates']['biological']['median_abs_diff_pp']:.1f}. Panel C is a pass: "
               "conversion failure would show up as a tall bar here and does not."))
    a(("p", "That replicate spread sets the scale for the cross-platform comparison. In the control "
           f"the two platforms differ by a median of "
           f"{FL['vs_nanopore']['control']['median_diff_pp']:+.1f} percentage points, and "
           f"{FL['vs_nanopore']['control']['n_within_10pp']} of 91 CpGs agree within 10 points, so "
           "the disagreement is no larger than EM-seq's own biology-to-biology variation. Under "
           f"CRISPRoff the median difference is "
           f"{FL['vs_nanopore']['CRISPRoff']['median_diff_pp']:+.1f} points with "
           f"{FL['vs_nanopore']['CRISPRoff']['n_within_10pp']} of 91 within 10, which is a real "
           "offset rather than noise, though still only a little larger than the replicate spread."))
    a(("p", "The nanopore side has a second CRISPRoff run at Day 35 that had been aligned and then "
           "left alone, with no processed arrays and no EM-seq counterpart, since the EM-seq round "
           "covered biological replicates 1 and 3 and this is replicate 2. Piling it up with the "
           "same parameters makes it the nanopore answer to the replicate question. At the matched "
           f"CpGs the two runs read {NR['rep1_mean_pct']:.1f}% and {NR['rep2_mean_pct']:.1f}%, agree "
           f"at r = {NR['rep1_vs_rep2_pearson_r']:.3f} with a median difference of "
           f"{NR['rep1_vs_rep2_median_abs_diff_pp']:.1f} percentage points per CpG, and the "
           "A test rather than a correlation says the same: Fisher exact on the pileup counts at "
           "each of the 91 CpGs, corrected across them, finds no CpG where the two libraries "
           "differ at a 5% false discovery rate. The "
           f"footprint dip is {NR['rep2_footprint_dip_fold']:.1f}-fold in the new run against "
           f"{NR['rep1_footprint_dip_fold']:.1f}-fold in the old one. Against EM-seq the second run "
           f"reads {NR['rep2_vs_emseq_bias_pp']:+.1f} points, close to the first run's "
           f"{co_p['mean_bias_pp']:+.1f}, so the offset between the readouts is reproducible rather "
           "than a property of one library."))
    a(("p", "Both replicates also exist as processed single-molecule arrays, at the project's usual "
           f"0.7 call threshold: {NA['molecules']['rep1']} molecules for the first and "
           f"{NA['molecules']['rep2b']} for the second, against {NA['molecules']['control']} for the "
           "one Day 35 control run that serves them both. Read that way the two agree at r = "
           f"{NA['rep1_vs_rep2_floor_r']:.3f} with a median difference of "
           f"{NA['rep1_vs_rep2_floor_median_abs_diff_pp']:.1f} percentage points, and the gain over "
           f"the control is {NA['gain_over_control_mean_pp']['rep1']:+.0f} and "
           f"{NA['gain_over_control_mean_pp']['rep2b']:+.0f} points with gain profiles correlating "
           f"at r = {NA['gain_profiles_r']:.3f}. The footprint dip measured on the gain is "
           f"{NA['gain_dip_fold']['rep1']:.1f}-fold and {NA['gain_dip_fold']['rep2b']:.1f}-fold. "
           "Note that the arrays disagree between replicates about three times as much as the "
           "pileups do, which is the filtering showing through: a statistic that drops molecules "
           "varies more between libraries than one that counts every call."))
    a(("p", "These pileups were checked against work already in the project: a modkit differential "
           "methylation run comparing the two Day 35 replicates, made in November and untouched "
           "here. Over the "
           f"{RD['cross_check_modkit_dmr']['n_sites_shared']} sites the two analyses share, that "
           f"run reads {RD['cross_check_modkit_dmr']['rep1']['their_mean_pct']:.1f}% and "
           f"{RD['cross_check_modkit_dmr']['rep2']['their_mean_pct']:.1f}% for the two replicates "
           f"against {RD['cross_check_modkit_dmr']['rep1']['my_mean_pct']:.1f}% and "
           f"{RD['cross_check_modkit_dmr']['rep2']['my_mean_pct']:.1f}% here, correlating at r = "
           f"{RD['cross_check_modkit_dmr']['rep1']['pearson_r']:.4f} with a median difference of "
           f"{RD['cross_check_modkit_dmr']['rep1']['median_abs_diff_pp']:.1f} points per site. Its "
           f"replicate difference is {RD['cross_check_modkit_dmr']['replicate_difference_pp']['theirs']:+.1f} "
           f"points against {RD['cross_check_modkit_dmr']['replicate_difference_pp']['mine']:+.1f} "
           "here. The remaining gap is depth, "
           f"{RD['cross_check_modkit_dmr']['rep1']['their_mean_depth']:.0f} calls per site there "
           f"against {RD['cross_check_modkit_dmr']['rep1']['my_mean_depth']:.0f} here, because that "
           "run worked from a filtered read set. Nothing in that comparison contradicts anything "
           "in this document.")) if RD and RD.get("cross_check_modkit_dmr") else None
    a(("p", "Because the assay reads one strand, the nanopore pileup was also split by strand rather "
           "than summed, which tests whether the residual offset is a strand effect. It is not. At "
           "the matched CpGs the two nanopore strands agree with each other to a median of "
           f"{FL['strands']['control']['median_abs_strand_difference_pp']:.1f} percentage points in "
           f"the control and "
           f"{FL['strands']['CRISPRoff']['median_abs_strand_difference_pp']:.1f} under CRISPRoff, "
           f"with {FL['strands']['CRISPRoff']['n_cpgs_strand_difference_over_20pp']} CpGs differing "
           "by more than 20 points. Against EM-seq the top strand alone reads "
           f"{FL['strands']['CRISPRoff']['plus_vs_emseq_bias_pp']:+.1f} points under CRISPRoff and "
           f"the bottom strand {FL['strands']['CRISPRoff']['minus_vs_emseq_bias_pp']:+.1f}, so "
           "comparing like with like on strand changes the gap by about a point. Hemimethylation is "
           "not the explanation, and neither is the strand convention."))
    a(("fig", fig("eo8_counts.png"),
       "<b>Figure 8.</b> (A) EM-seq with its 95% confidence band from the pooled counts, nanopore "
       "overlaid. (B) The difference at each CpG against EM-seq's own biological replicate spread."))
    a(("note", "How to read it. In A the EM-seq band is narrow almost everywhere, because the "
               "amplicon is deep: where the two lines part, it is not EM-seq being uncertain. In B "
               "the grey band is how much two cultures of the same donor differ from each other. "
               "Control points sit inside it; CRISPRoff points sit mostly above it. That is the "
               "honest statement of the residual disagreement: small, systematic, and in one "
               "direction."))

    a(("p", "One more thing follows from the protocol paper, and it is about the footprint rather "
           "than the method. Christenson and colleagues profile CD55 with this same 1.43 kb "
           "amplicon and the same 91 CpGs in HEK293T cells, following CRISPRoff delivered as mRNA, "
           "and they report the same feature: methylation rises across the promoter but is depleted "
           "directly at the guide RNA site, which they attribute to the roughly 78 bp dCas9 "
           "footprint with a 20 bp strong interaction span, and which they name a glen. So the dip "
           "is now seen in two laboratories, two cell systems, two delivery routes and at two "
           "timepoints. What the data here add is the pair of readouts on one sample, the "
           "single-CpG geometry against the protospacer and PAM, and the second editor, which "
           "shows the gap tracking each editor's own site."))

    if RD:
        L = RD["ladder"]
        mo = RD["molecules"]
        a(("h2", "8. What moves a number, and by how much"))
        a(("p", "Every claim in this project is a difference between two methylation numbers, so the "
               "question behind all of them is which differences are real. Every pair of Day 35 "
               "measurements that exists was therefore compared on one scale, percentage points per "
               "CpG over the 91 CpGs both platforms measure, and sorted by what separates the two "
               "members of the pair."))
        a(("table", "<b>Table 4.</b> Sources of variation, smallest first. Each row is one kind of "
                    "difference; the value is the median across pairs of the median difference per "
                    "CpG.",
           ["what differs between the two measurements", "pairs", "median, pp", "range, pp"],
           [[k, str(v["n_pairs"]), f"{v['median_pp']:.1f}",
             f"{v['range_pp'][0]:.1f} to {v['range_pp'][1]:.1f}"] for k, v in L.items()]))
        a(("p", "The order is the result. Splitting one sequencing run in two moves a CpG by well "
               "under a point. Repeating EM-seq on the same tube moves it by about two. Two "
               "nanopore CRISPRoff libraries differ by about four, two cultures of the same donor "
               "by about six, and the two chemistries by about six. All of that sits below what the "
               "analyst decides: changing the nanopore call threshold from 0.7 to 0.995 moves a CpG "
               f"by a median of {L['same reads, two thresholds']['median_pp']:.0f} points, and "
               "choosing the filtered array over the pileup by "
               f"{L['same reads, two statistics']['median_pp']:.0f}. The processing choices are the "
               "largest single source of variation in this dataset, larger than the biology they "
               "are used to measure."))
        a(("p", "The molecules say the same thing in a different way. In the control, "
               f"{mo['control']['pct_molecules_under_10']:.0f}% of the "
               f"{mo['control']['n_molecules']} molecules carry under 10% methylation and not one "
               f"exceeds 50%. Under CRISPRoff, {mo['rep1']['pct_molecules_over_50']:.0f}% of "
               f"molecules in replicate 1 and {mo['rep2b']['pct_molecules_over_50']:.0f}% in "
               "replicate 2B are above 50%. Comparing the two replicate distributions rather than "
               f"their means gives a Kolmogorov-Smirnov statistic of "
               f"{mo['rep1_vs_rep2b']['ks_statistic']:.3f}, p = {mo['rep1_vs_rep2b']['ks_p']:.2f}: "
               "the second library has a slightly heavier tail of unedited molecules, which is "
               "where its lower mean comes from, and the difference sits at the edge of "
               "significance."))
        a(("fig", fig("eo10_replicates.png"),
           "<b>Figure 10.</b> (A) Every pair of Day 35 measurements, grouped by what differs "
           "between them; bars are medians. (B) Methylation per molecule, as cumulative "
           "distributions. (C) The three CRISPRoff measurements of the same locus."))
        a(("note", "How to read it. In A, lower is more reproducible. The two rightmost groups are "
                   "not experiments at all, they are decisions made at the keyboard, and they "
                   "dominate. That is the practical message of this document: state the threshold "
                   "and the statistic, and treat a per-CpG difference under about six points as "
                   "within the noise of the experiment unless it survives both replicate levels. B "
                   "shows why the control's mean is not a weak version of the edited one: the "
                   "distributions barely overlap, and the editing is close to all-or-nothing per "
                   "molecule. C is the reassurance that the three measurements trace the same "
                   "curve."))
        a(("p", "Two gaps in the design are visible from this table rather than argued. Nanopore has "
               "no second control library, because the Day 35 control is one sample sequenced in "
               "parts, and EM-seq has no second CRISPRoff culture, because that round covered "
               "biological replicates 1 and 3. Each platform is therefore blind to one arm, and the "
               "biological spread quoted above comes from the control and ZFPoff pairs on one side "
               "and the CRISPRoff pair on the other."))

    if DT:
        TC, DY, BD = DT["threshold_choice"], DT["days"], DT["between_days"]
        a(("h2", "9. Which threshold, and what the earlier days look like"))
        a(("p", "Two questions the project has to answer before any of these numbers go into a "
               "paper. Which nanopore threshold should be quoted when the comparison is against "
               "EM-seq, and does Day 35 say anything Day 6 did not."))
        a(("p", "The threshold can be decided rather than argued, because EM-seq is an outside "
               "standard. Each nanopore variant was compared to it at the 91 shared CpGs."))
        a(("table", "<b>Table 5.</b> Each nanopore variant against EM-seq at Day 35. Bias is "
                    "nanopore minus EM-seq. The last column is how many calls the threshold throws "
                    "away, for the pileups.",
           ["condition", "nanopore variant", "bias, pp", "r", "median difference, pp", "calls discarded"],
           [[cond, label, f"{v['bias_pp']:+.1f}", f"{v['pearson_r']:.3f}",
             f"{v['median_abs_diff_pp']:.1f}",
             (f"{v['calls_discarded_pct']:.0f}%" if "calls_discarded_pct" in v else "-")]
            for cond in ("control", "CRISPRoff") for label, v in TC[cond].items()]))
        a(("p", "In the control the two thresholds are interchangeable, because almost nothing is "
               "methylated and almost every call is confident. The edited condition decides it. At "
               "0.995 the filtered array falls "
               f"{abs(TC['CRISPRoff']['filtered array 0.995']['bias_pp']):.0f} points below EM-seq "
               f"while the pileup rises {TC['CRISPRoff']['pileup 0.995']['bias_pp']:.0f} points "
               "above it, and the pileup gets there by discarding "
               f"{TC['CRISPRoff']['pileup 0.995']['calls_discarded_pct']:.0f}% of its calls. The "
               "two statistics fail in opposite directions at the strict threshold, which is the "
               "signature of a threshold that is doing the deciding rather than the data: an "
               "ambiguous call counted as unmethylated drags the array down, and the same call "
               "discarded leaves the pileup enriched for confident methylation."))
        a(("p", f"At 0.7 both land within ten points of EM-seq, the pileup "
               f"{TC['CRISPRoff']['pileup 0.7']['bias_pp']:+.1f} and the array "
               f"{TC['CRISPRoff']['filtered array 0.7']['bias_pp']:+.1f}, and the correlations are "
               "the highest of any variant. So: <b>quote 0.7 for anything compared against EM-seq "
               "or against absolute methylation</b>. The 0.995 arrays remain reasonable where the "
               "question is about patterns within a molecule and only confident calls should count, "
               "but their levels are not comparable to another assay's."))
        a(("p", "On time, the control does not move: "
               f"{DY['day6']['control 0.7']['mean_pct_137']:.1f}% at Day 6, "
               f"{DY['day28']['control 0.7']['mean_pct_137']:.1f}% at Day 28 and "
               f"{DY['day35']['control 0.7']['mean_pct_137']:.1f}% at Day 35, with the Day 6 and "
               f"Day 35 profiles correlating at r = "
               f"{BD['control, Day 6 vs Day 35']['pearson_r']:.3f}. The edited condition climbs: the "
               f"gain over control is {DY['day6']['gain 0.7']['mean_pp']:+.0f} points at Day 6, "
               f"{DY['day28']['gain 0.7']['mean_pp']:+.0f} at Day 28 and "
               f"{DY['day35']['gain 0.7']['mean_pp']:+.0f} at Day 35. The shape is already fixed at "
               f"Day 6: the two gain profiles correlate at r = "
               f"{BD['gain profile, Day 6 vs Day 35']['pearson_r']:.3f} and differ by a near-constant "
               f"{BD['gain profile, Day 6 vs Day 35']['bias_pp']:+.0f} points. Methylation does not "
               "move to new CpGs between six days and five weeks; the same CpGs get more of it."))
        a(("p", "One thing does change, and it is the footprint. The dip at the editor site is "
               f"{DY['day6']['gain 0.7']['footprint_dip_fold']:.1f}-fold at Day 6, "
               f"{DY['day28']['gain 0.7']['footprint_dip_fold']:.1f}-fold at Day 28 and "
               f"{DY['day35']['gain 0.7']['footprint_dip_fold']:.1f}-fold at Day 35. The gap the "
               "editor leaves behind slowly fills in, which is what maintenance methylation would "
               "be expected to do once the editor is gone."))
        a(("fig", fig("eo11_days_thresholds.png"),
           "<b>Figure 11.</b> (A) Each nanopore variant's distance from EM-seq at Day 35. (B) The "
           "gain over control along the locus at Day 6 and Day 35, with the EM-seq gain for "
           "comparison; shading marks the protospacer and PAM. (C) The same two gains, one point "
           "per CpG."))
        a(("note", "How to read it. In A, bars near zero agree with EM-seq; the long bar is the "
                   "0.995 array, which is the variant to avoid for absolute levels. In B the two "
                   "nanopore curves run parallel, Day 35 above Day 6 almost everywhere, and both "
                   "dip at the shaded editor site. C says the same thing: the points sit on a line "
                   "parallel to equality, shifted up, rather than scattering. Day 28 is omitted "
                   "from the profiles because it has 12 edited and 24 control molecules, enough "
                   "for a level and not for a per-CpG curve."))
        a(("p", "Two cautions, one of them now settled. Day 28's numbers rest on a dozen "
               "molecules. And Day 6 is a different donor: the genotypes in the window say so, "
               "two positions homozygous at Day 6 on thousands of reads and heterozygous in every "
               "later library, and the lab record confirms that Day 6 is one donor while Day 28 "
               "and Day 35 are a second. The Day 6 to Day 35 comparison therefore crosses people, "
               "and the agreement between them is a reproducibility result rather than a time "
               "course. Everything in this document that compares EM-seq with nanopore is "
               "unaffected, because all of those libraries come from the Day 35 donor."))

    if LM:
        M2 = LM["mapping"]
        pa = LM["profile_agreement"]
        f2 = LM["footprint"]
        tc = LM["their_time_course"]
        a(("h2", "10. The same locus, in the protocol paper"))
        a(("p", "The protocol paper profiles CD55 too, in HEK293T cells, after CRISPRoff delivered "
               "as mRNA, over a time course from 4 to 72 hours. Two questions follow. Is it the same "
               "target? And does methylation land on the same CpGs in a cell line within three days "
               "as it does in primary T cells after five weeks?"))
        a(("p", "The first is settled exactly. Their figure labels CpG positions as distances from "
               f"their guide, and those labels fall on our CpG coordinates at exactly one offset, "
               f"{M2['labels_matched']} of {M2['labels_matched']} against "
               f"{M2['runner_up_hits']} for the nearest rival, every "
               f"{M2['labels_are_every_nth_cpg']}th CpG starting at "
               f"CpG_{M2['labelled_cpg_indices'][0]}. That offset puts their guide at "
               f"TSS{M2['sgrna_offset_from_tss']:+}, hg38 chr1:{M2['sgrna_hg38']:,}, which is the "
               "centre of the protospacer our own editor uses. Same site, same amplicon, same 91 "
               "CpGs."))
        a(("p", "The second needs their per-CpG values, which the preprint publishes only as a "
               "heatmap. Those values were therefore read back out of the figure: the colour bar was "
               "calibrated from its own tick marks and each cell converted by nearest colour. Every "
               "number from their side below is an estimate off a published picture, good to a few "
               "percentage points and no better, while ours come from counts."))
        a(("p", f"On that footing the two profiles agree in shape: across the 91 shared CpGs, their "
               f"72 hour profile against our Day 35 EM-seq gives r = "
               f"{pa['their_72h_vs_our_emseq_D35']['pearson_r']:.2f} "
               f"(p = {pa['their_72h_vs_our_emseq_D35']['pearson_p']:.0e}), and against our nanopore "
               f"pileup r = {pa['their_72h_vs_our_nanopore_D35']['pearson_r']:.2f}. The untreated "
               f"profiles agree a little better, r = "
               f"{pa['their_untreated_vs_our_control']['pearson_r']:.2f}, which is the unedited "
               "promoter looking the same in both cell types. Levels differ as expected for three "
               f"days against five weeks: their 72 hour mean is "
               f"{LM['their_global']['crisproff_72h_mean_pct']:.0f}% against our "
               f"{LM['our_global']['crisproff_d35_mean_pct']:.0f}%."))
        a(("p", f"The footprint matches closely. Measured the same way on the same CpGs, the dip is "
               f"{f2['their_dip_fold']:.1f}-fold in their data and {f2['our_dip_fold']:.1f}-fold in "
               f"ours, and the single least methylated CpG in that stretch is "
               f"CpG_{f2['their_lowest_cpg_in_window_66_86']} for them and "
               f"CpG_{f2['our_lowest_cpg_in_window_66_86']} for us, both inside the protospacer and "
               "PAM. A feature that survives a different cell type, a different delivery and a "
               "twelvefold difference in elapsed time is a property of the editor, not of either "
               "experiment."))
        a(("fig", fig("eo9_lemon_preprint.png"),
           "<b>Figure 9.</b> (A) The two CRISPRoff profiles on the same 91 CpGs; shading marks the "
           "protospacer and PAM. (B) The same data as a scatter, one point per CpG. (C) Their time "
           "course, split by distance from the guide."))
        a(("note", "How to read it. In A the two lines are different experiments, so their levels "
                   "need not match; what matters is that peaks and troughs fall at the same CpGs, "
                   "including the narrow gap at the editor site. B puts a number on that. C is the "
                   "part our data cannot show: methylation appears first within 200 bp of the guide, "
                   f"reaching {tc['mean_pct_within_200bp_of_guide']['12h']:.0f}% there at 12 hours "
                   f"against {tc['mean_pct_beyond_200bp']['12h']:.0f}% further out, and the gap "
                   f"narrows to {tc['mean_pct_within_200bp_of_guide']['72h']:.0f}% against "
                   f"{tc['mean_pct_beyond_200bp']['72h']:.0f}% by 72 hours as it spreads outward."))

    a(("h2", "11. What this changes in the manuscript"))
    a(("task", "The Results sentence that calls the CpG 20 to 110 range the EM-seq amplicon can now "
               "cite a derived coordinate map instead of an assumption, with the hg38 interval."))
    a(("task", "Figure 5L can carry the per-CpG comparison rather than four global bars, and the "
               "gain-versus-gain panel is a stronger orthogonal validation than any pair of averages."))
    a(("task", "The open item 'EM-seq's 91 positions have never been coordinate-mapped to the 137 "
               "nanopore CpGs' is closed, and with it the claim in the earlier write-up that the "
               "cross-platform correlation is essentially zero. That claim should be withdrawn "
               "explicitly, since it was published on the project page."))
    a(("task", "Cite Christenson and colleagues for the protocol and, separately, for their own "
               "observation of the depletion at the guide site in CD55 and CLTA. The manuscript "
               "should present our footprint result as the one with two readouts and two editors, "
               "not as the first report of the feature."))
    a(("task", "The footprint result gains a conversion-based readout and a second editor as "
               "controls, which answers the reviewer question about the 5mC caller. State the "
               "shared platform rather than claiming full platform independence."))
    a(("task", "The Results text calls the EM-seq arm deep short-read coverage. It is not short "
               "read. It is enzymatic conversion followed by targeted nanopore sequencing of the "
               f"amplicon, {FL['sequencing']['total_reads']:,} reads over the ten libraries, median "
               "read length in the hundreds of bases. The sentence needs rewriting and the protocol "
               "needs its citation."))
    a(("task", f"The amplicon length in the text is wrong. The product is "
               f"{FL['amplicon']['product_with_primers_bp']:,} bp including both primers, hg38 "
               f"chr1:{FL['amplicon']['hg38_start']:,}-{FL['amplicon']['hg38_end']:,}, with "
               f"{FL['amplicon']['insert_between_primers_bp']:,} bp between them, which is the "
               "1.43 kb the oligo table quotes. Neither figure is 1,341 bp."))
    a(("task", "The replicate structure is worth stating in the methods: technical repeats of the "
               f"same tube agree to {FL['replicates']['technical']['median_abs_diff_pp']:.1f} "
               "percentage points per CpG, parallel cultures of the same donor to "
               f"{FL['replicates']['biological']['median_abs_diff_pp']:.1f}. Any cross-platform or "
               "cross-editor difference smaller than that is not interpretable."))
    a(("task", "Nanopore percentages quoted against EM-seq should come from a pileup with a stated "
               "threshold, not from the filtered arrays. The arrays remain the right input for the "
               "single-molecule analyses, where the question is about patterns within a read."))

    a(("h2", "12. What this does not settle"))
    a(("task", "ZFPoff has no nanopore counterpart in T cells at Day 35, so the second editor appears "
               "in EM-seq alone. The ZFPoff primary T-cell material is in the freezer."))
    a(("task", f"The CRISPRoff level differs by {co_p['mean_bias_pp']:.0f} points between the two "
               "readouts at these CpGs. Candidate causes, none tested here: PCR bias in the "
               "amplified, converted template, incomplete conversion in the other direction, the "
               "0.7 threshold on the direct 5mC calls, and the fact that the direct readout sees "
               "whole native molecules while the amplicon samples 1.4 kb of them."))
    a(("task", "Both readouts of ours are nanopore, and so is the protocol paper's. A comparison "
               "against a short-read method at this locus would still be worth having; the protocol "
               "paper did that in Jurkat cells against whole-genome EM-seq, not in primary T cells."))
    a(("task", "The two readouts share a sequencing platform. Error modes of the pore and the "
               "basecaller at the level of sequence, such as homopolymer slippage, are common to "
               "both and cannot be excluded by this comparison. What the comparison does exclude is "
               "the 5mC modification model, which the converted readout never uses."))
    a(("task", "There is one Day 35 control run, shared by both CRISPRoff replicates, so the two "
               "estimates of the gain over control are not independent on the control side. The "
               "second replicate also has no EM-seq partner, since the EM-seq round covered "
               "biological replicates 1 and 3."))
    a(("task", "The control nanopore libraries are shallow, around 200 molecules, and the EM-seq "
               "control libraries are the uneven ones, so the control comparison rests on the thinnest "
               "data on both sides."))

    a(("h2", "13. How it was done"))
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
    a(("p", "The EM-seq side is LEMONmethyl-seq, the targeted long-read protocol of Christenson and "
           "colleagues, named for locus-enriched mapping of nucleotide methylation. Genomic DNA is "
           "converted with the NEBNext enzymatic methyl-seq conversion module, 200 ng of input with "
           "formamide denaturation: a TET enzyme oxidises 5-methylcytosine so that it survives, then "
           "APOBEC deaminates every unprotected cytosine to uracil. The CD55 promoter is then "
           "amplified from that converted template with KeyPo SE, a polymerase chosen in the paper "
           "for reading uracil-containing templates, at an annealing temperature of 60 degrees for "
           "35 cycles. The primers were designed on converted sequence with MethPrimer and carry no "
           f"cytosine on the strand each primes: forward {FL['amplicon']['primer_fwd']}, reverse "
           f"{FL['amplicon']['primer_rev']}. The product is sequenced on nanopore. The optional "
           "restriction digest before conversion, which the paper reports as a way to raise PCR "
           "yield, was not used for these libraries. Ten were barcoded and run together: three "
           "conditions, biological replicates 1 and 3, two technical repeats each, except CRISPRoff "
           "which has one tube."))
    a(("p", "Two properties of that protocol matter for reading the comparison. Methylation is "
           "recorded as a base, so nothing in the EM-seq path uses a modification model or a "
           "probability threshold; the paper bounds the resulting error with unmethylated lambda "
           "DNA, at a false positive rate of 0.057% with no difference between CpG and non-CpG "
           "contexts. And a single primer pair reads a single converted strand, which the authors "
           "list as a limitation of the method, so these percentages are top-strand only."))
    a(("p", f"The product is {FL['amplicon']['product_with_primers_bp']:,} bp including both 25-base "
           f"primers and {FL['amplicon']['insert_between_primers_bp']:,} bp between them. Reads were "
           "aligned with the minimap2 nanopore preset, as the protocol specifies, against the "
           "amplicon with every cytosine replaced by thymine, so a read still carrying C at a CpG "
           "counts as methylated there and "
           f"a T counts as unmethylated. The ten libraries hold {FL['sequencing']['total_reads']:,} "
           f"aligned reads, of which {FL['sequencing']['pct_reads_spanning_amplicon']:.0f}% span "
           "1,400 bases or more; most reads therefore cover part of the amplicon, and depth at a "
           "given CpG comes from many partly overlapping molecules."))
    a(("p", "Condition-level figures are pooled across libraries and weighted by coverage; "
           "confidence intervals are Wilson intervals on the pooled counts; per-position tests are "
           "Fisher exact with Benjamini-Hochberg correction across the 91 positions."))
    a(("p", "The nanopore arrays quoted as floor estimates come from "
           "<b>epiCausality/epiCode/analyze_ont_data/T2T_v2.0_mapped/T_cells/day_35/</b>, which holds "
           "the Day 35 control and both CRISPRoff replicates processed the same way, at mC 0.7 and "
           "mC 0.995 under filterMode10_NoFullyUnmeth. Only the 0.7 pair is used here. The copy of "
           "replicate 1 in this repository is identical to that one, checked value by value. One "
           "trap for anyone choosing files by name: the arrays under the control's "
           "<b>part1_21h_sequenced</b> and <b>part1_37h_sequenced</b> folders are named as if they "
           "were CRISPRoff, but they hold control data, correlating with the merged control at "
           "r = 0.999 and sitting 39 points below CRISPRoff."))
    a(("p", "The comparison with the protocol paper reads their published heatmap: the figure page "
           "is extracted from the PDF as an image, the colour bar calibrated from its tick marks, "
           "and each cell converted to a percentage by nearest colour, in "
           "<b>compare_lemon_preprint.py</b>. The decoded table is kept beside the facts file so the "
           "reading can be checked."))
    a(("p", "The analysis is <b>epiCode/analysis/emseq_ont_coordinates.py</b> and "
           "<b>emseq_libraries.py</b>, the figures "
           "<b>emseq_ont_figures.py</b> and this document <b>emseq_ont_report.py</b>. Outputs, "
           "including a one-row-per-CpG table that holds every number used here, are in "
           "<b>epiCode/analysis/data/emseq_ont/</b>."))

    a(("h2", "14. Terms used here"))
    a(("p", "<b>EM-seq.</b> Enzymatic methyl sequencing. Two enzymes, a TET and a deaminase, convert "
           "unmethylated cytosine to uracil and so to thymine, while 5-methylcytosine is protected "
           "and still reads as C. Methylation therefore becomes a difference in sequence, countable "
           "from reads, with no modification model involved. It replaces the bisulfite step with an "
           "enzymatic one, which is gentler on the DNA."))
    a(("p", "<b>Targeted long-read, in this experiment.</b> The converted DNA here was not sequenced "
           "on a short-read instrument. The CD55 promoter was amplified from converted DNA with a "
           "primer pair designed to contain no cytosine, and the product was sequenced on nanopore, "
           "the protocol of Christenson and colleagues. The alignments say so plainly: the reads "
           "carry nanopore identifiers and were mapped with the minimap2 nanopore preset onto a "
           "reference that is the amplicon with every cytosine replaced by thymine."))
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
    a(("p", "Christenson AE, Divekar NS, Lubin JP, Palma LG, Colias PJ, Pattali RK, Xu D, Hubbard A, "
           "Lin K, Phan NT, Moreno BD, Chasins SE, Liu SJ, Nunez JK. LEMONmethyl-seq: targeted "
           "long-read DNA methylation profiling reveals dynamics of CRISPR epigenome editing and "
           "endogenous DNA methylation patterns. <i>bioRxiv</i>, 25 February 2026. "
           "doi:10.64898/2026.02.24.707761. The protocol followed for the EM-seq arm here, and an "
           "independent report of the depletion at the guide site."))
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
    bm.STATUS = ("Day 35 T cells, one donor · CD55 amplicon, hg38 chr1:207,320,569-207,322,048, "
             "91 CpGs")
    C = content()
    print(f"building {STEM}.{{pdf,docx,pptx,md}} from {len(C)} blocks")
    bm.build_pdf(C, OUTDIR / f"{STEM}.pdf")
    bm.build_docx(C, OUTDIR / f"{STEM}.docx")
    bm.build_pptx(C, OUTDIR / f"{STEM}.pptx")
    bm.build_markdown(C, OUTDIR / f"{STEM}.md")


if __name__ == "__main__":
    main()
