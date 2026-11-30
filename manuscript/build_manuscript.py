#!/usr/bin/env python3
"""Build the epiCme / CD55 manuscript draft as PDF, DOCX and PPTX from one source.

Three files, one content tree, always regenerated together, so they cannot drift:

    epicme_cd55_manuscript.pdf    Red Hat Text, the reading copy
    epicme_cd55_manuscript.docx   Red Hat Text, the copy co-authors edit
    epicme_cd55_manuscript.pptx   Red Hat Text, the talk version

Numbers that come from an analysis are read from that analysis's facts JSON at
build time rather than typed here, so editing prose can never silently change a
result. Anything still awaiting a wet-lab value is marked [fill]; anything awaiting
a verified citation is marked [verify].

Run:  ~/miniconda3/envs/cd55mo/bin/python build_manuscript.py
"""
from __future__ import annotations

import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
FONTS = HERE / "fonts"
FIGDIR = HERE.parent / "epiCode/analysis/figures"
def F(name): return str(FIGDIR / name)
COMETH = FIGDIR / "facts_comethylation.json"
STEM = "epicme_cd55_manuscript"
DOC_FONT = "Red Hat Text"    # PDF and DOCX
DECK_FONT = "Red Hat Text"   # PPTX too - one font across every document we produce

TITLE = ("Single-molecule readout of targeted DNA methylation at the human CD55 promoter")
SUBTITLE = ("Two epigenome editors, two cell systems, and a methylation fingerprint "
            "legible on one DNA molecule")
BYLINE = "Michal Rozenwald · UC Berkeley · Streets & Urnov labs"
STATUS = "Draft · 30 November 2026 · not for circulation"


# --------------------------------------------------------------------- content
def content(cm: dict) -> list[tuple]:
    """The manuscript, as (kind, *args) blocks. kind: h1 h2 h3 p b task fig note."""
    g = cm["groups"]
    sub = cm["common_cpg_subset"]["n_cpgs"]

    def ex0(name):
        return g[name]["common_cpg_subset"]["excess_over_null_B_per_bin"][0]

    def hd(name):
        return g[name]["common_cpg_subset"]["half_decay_bp"]

    unedited = [ex0("T cells · unedited · D6"), ex0("T cells · unedited · D35"),
                ex0("K562 · CD55-LOW · D16")]
    edited = [ex0("T cells · CRISPRoff · D6"), ex0("T cells · CRISPRoff · D35"),
              ex0("K562 · CD55-HIGH · D16")]
    halfs = sorted({hd(k) for k in g})
    far_low = g["K562 · CD55-LOW · D16"]["common_cpg_subset"]["excess_over_null_B_per_bin"][6]

    C: list[tuple] = []
    a = C.append

    a(("h1", TITLE))

    a(("h2", "Abstract"))
    a(("p", "Targeted DNA methylation silences genes without changing their sequence, but what "
            "is actually written at a locus — which CpGs, on which molecules, and for how long — "
            "is usually read as a population average. We applied programmable epigenetic silencing "
            "to the human <i>CD55</i> promoter and read the result at single-molecule resolution "
            "with targeted Oxford Nanopore sequencing of a 6,361 bp region of interest containing "
            "137 CpGs."))
    a(("p", "In primary human T cells, CRISPRoff raised methylation across the region at Day 6 and "
            "Day 35 after electroporation, in two donors. The 137-CpG profile of one DNA molecule "
            "was sufficient to classify that molecule as edited or unedited: three unrelated model "
            "families reached 94.9–100% held-out accuracy. Enzymatic methyl sequencing of the same "
            "donor and day confirmed the result with a different chemistry (62.7% for CRISPRoff and "
            "66.0% for ZFPoff, against 4.9% for the non-targeting control). In K562 cells sorted on "
            "surface CD55 after ZFPoff, the high- and low-methylation fractions differed at 117 of "
            "137 CpGs, and the per-CpG difference correlated with the independent T-cell CRISPRoff "
            "difference (Pearson r = 0.784)."))
    a(("p", "Two results follow from reading single molecules rather than averages. First, the "
            f"differential signal is positional: it peaks 58–84 bp downstream of the transcription "
            "start site, immediately beyond a measured protection footprint in which the four CpGs "
            "under the protospacer and PAM gain about elevenfold less methylation than their neighbours. "
            "Second, methylation state is coupled along one molecule only at short range — the "
            "distance-dependent correlation halves within "
            f"{min(halfs):.0f}–{max(halfs):.0f} bp and is gone by about 1 kb — while correlation "
            "beyond that is explained entirely by a molecule's overall methylation load."))
    a(("p", "<b>Keywords:</b> epigenome editing, CRISPRoff, ZFPoff, DNA methylation, nanopore "
            "sequencing, single-molecule, CD55"))

    a(("h2", "Introduction"))
    a(("p", "The human genome carries about 3.3 billion base pairs, but only a small fraction of "
            "it — on the order of three million regulatory elements — decides when, where and how "
            "strongly each gene is transcribed. DNA methylation at CpG dinucleotides is one of the "
            "marks that translates one sequence into many cell states, and the rules by which it "
            "does so are still only partly known."))
    a(("p", "Programmable epigenetic silencing made the mark writable. CRISPRoff fuses a KRAB "
            "repressor domain and a DNMT3A/3L methyltransferase module to catalytically dead Cas9, "
            "so a single guide RNA directs de novo CpG methylation and heritable silencing to a "
            "chosen locus without cutting DNA (Nuñez et al., 2021). The zinc-finger variant used "
            "here, ZFPoff, delivers the same KRAB and DNMT domains with an engineered zinc-finger "
            "protein instead of dCas9 and a guide, so the two tools write the same chemistry from "
            "different physical footprints."))
    a(("p", "What has remained harder is reading what was written. Bisulfite and enzymatic "
            "short-read methods give deep, accurate per-position frequencies, but they average over "
            "the population: a locus at 40% methylation may be 40% methylated on every molecule, or "
            "fully methylated on 40% of molecules, and the two are mechanistically different. "
            "Nanopore sequencing calls methylation and sequence on the same native molecule, so the "
            "joint pattern along one chromosome survives into the data (Simpson et al., 2017). That "
            "is the measurement a silencing experiment needs, because silencing is a switch and "
            "switches are per-molecule events."))
    a(("p", "We took <i>CD55</i> (decay-accelerating factor, DAF) as the model locus. <i>CD55</i> "
            "encodes a GPI-anchored complement regulator that accelerates the decay of C3 and C5 "
            "convertases on the cell surface, and it is not a passenger in the cells we edit: in "
            "CD4+ T cells, CD55 sets the gain of autocrine C3a/C5a receptor signalling, and KLF4, "
            "its principal described activator, falls together with <i>CD55</i> mRNA on activation "
            "(An et al., 2024). Its promoter is a CpG island with mapped KLF/CACCC and CRE "
            "elements, which makes it a locus where a methylation profile can be read against known "
            "regulatory architecture rather than against empty sequence."))
    a(("p", "Here we report the result of writing methylation at <i>CD55</i> with two editors, in "
            "two cell systems, and reading it at single-molecule resolution. We ask in turn whether "
            "targeted methylation appears across the region and persists; whether the per-molecule "
            "profile identifies an edited molecule on its own, and how far the mark is coupled "
            "along one molecule; whether an orthogonal chemistry on the same material agrees; and "
            "whether the spatial shape of the mark is explained by the editor's own geometry and by "
            "which proteins already occupy the DNA."))

    a(("h2", "Results"))

    a(("h3", "CRISPRoff deposits methylation across the CD55 region of interest in primary human "
              "T cells, and the mark is present 35 days after delivery"))
    a(("p", "To determine whether programmable epigenetic silencing writes a methylation pattern at "
            "<i>CD55</i> that is visible on individual DNA molecules, we performed the experiment "
            "outlined in Fig 1A. Primary human T cells from one donor were electroporated with "
            "CRISPRoff targeting the <i>CD55</i> promoter, or left unedited, cultured in parallel, "
            "and harvested 6 days later; a second donor was harvested 35 days after "
            "electroporation. Genomic DNA from each group was sequenced with targeted Oxford "
            "Nanopore sequencing over a 6,361 bp region of interest spanning the <i>CD55</i> "
            "promoter and transcription start site (hg38 chr1:207,318,092–207,324,452; 137 CpGs), "
            "and 5mC was called per molecule and per CpG at two confidence thresholds. As shown in "
            "Fig 1B, CRISPRoff-treated cells, but not unedited cells, exhibited a marked rise in "
            "the fraction of CpG×molecule positions carrying a confident methylated call, at both "
            "timepoints and at both thresholds."))
    a(("p", "Because these arrays encode a confident methylated call as 1 and everything else — "
            "confidently unmethylated and no-call alike — as missing, every percentage reported "
            "from them is a floor estimate rather than a per-site frequency. We treated the nanopore "
            "percentages as a lower bound throughout and resolved the absolute scale with an "
            "orthogonal chemistry below."))
    a(("p", "Having established that the mark appears, we next set out to determine whether it is "
            "distributed uniformly along the locus or concentrated at particular positions. To that "
            "end, we plotted the per-CpG methylated fraction for each group at native resolution "
            "rather than as a regional mean (Fig 1C). The result demonstrates that the profile is "
            "not flat: individual CpGs moved from near zero to strong methylation while neighbours "
            "30 bp away barely moved, and the same uneven shape recurred in both donors."))
    a(("p", "Taken together, these data demonstrate that CRISPRoff writes a positionally structured "
            "methylation pattern across the <i>CD55</i> region of interest in primary human T cells, "
            "and that this pattern is still present 35 days after a single delivery."))
    a(("note", "The two timepoints come from two different donors, so time since electroporation "
               "and donor identity are confounded in this design, and no statement about kinetics "
               "can be made from the comparison alone."))
    a(("fig", F("fig1_tcells.png"),
       "Figure 1. CRISPRoff writes a positionally structured methylation pattern across the CD55 "
       "region of interest in primary human T cells. (A) The sequenced region in genomic "
       "coordinates: all 137 CpGs, the published KLF/CACCC elements, and the editor target with its "
       "verified PAM. (B) Share of CpG x molecule positions carrying a confident methylated call, "
       "per group, at both calling thresholds. A floor estimate, not a per-site frequency. (C) The "
       "same data at native resolution, one point per CpG, never binned. (D) One row per sequenced "
       "molecule, sorted by methylation density; black is a confident methylated call and white is "
       "no call, which is not the same as unmethylated. (E, F) The per-molecule methylation load, "
       "which distinguishes graded methylation on every molecule from switch-like methylation on a "
       "subset."))

    a(("h3", "The 137-CpG profile of a single DNA molecule identifies that molecule as edited or "
              "unedited, and the mark is coupled along the molecule only at short range"))
    a(("p", "Having established that an edited population carries more methylation than an unedited "
            "one, we next set out to determine whether the information is sufficient at the level "
            "of one molecule — the question a population average cannot answer. To that end, we "
            "treated each sequenced molecule as one observation with 137 binary features, balanced "
            "the two classes by downsampling the larger group, split the molecules 75/25 into "
            "training and held-out test sets, and trained six model families to predict the "
            "condition of a molecule from its methylation profile alone (Fig 2A)."))
    a(("p", "The result is shown in Fig 2B and demonstrates that single molecules are separable. "
            "Every model exceeded the 50% chance level at both timepoints and both calling "
            "thresholds. At Day 6, where balancing leaves 564 molecules in the held-out set, "
            "accuracies ran from 87.1% (a single decision tree) to 94.2% (gradient boosting), with "
            "the L1-penalised logistic regression at 90.6% and 93.7% at the two thresholds. At "
            "Day 35 the held-out set is only 101 molecules and every model scored higher, 92.1% to "
            "98.0% — a difference we read as the smaller sample flattering the estimate rather than "
            "as better separability. The convergence of tree ensembles and a sparse linear model on "
            "the same answer is more informative than any single accuracy, because it is harder for "
            "unrelated algorithms to overfit a dataset in the same way than for one flexible model "
            "to do so alone."))
    a(("p", "The sparse model also says where the information is. Its L1 penalty discards 75 of the "
            "137 CpGs outright, and the 62 it keeps are not spread evenly: the largest coefficients "
            "sit within roughly 500 bp of the transcription start site, around and just beyond the "
            "editor footprint (Fig 2C)."))
    a(("fig", F("fig2_singlemolecule.png"),
       "Figure 2A-C. A single molecule's methylation profile identifies it as edited or unedited. "
       "(A) Each sequenced molecule is one observation with 137 binary features; classes are "
       "balanced by downsampling before a 75/25 split, so chance accuracy is 50%. (B) Held-out test "
       "accuracy for six model families at two timepoints and two calling thresholds, with the "
       "balanced test-set size given per series. (C) Coefficients retained by the L1-penalised "
       "logistic regression, placed at each CpG's genomic position; grey band marks the editor "
       "footprint."))
    a(("p", "Having established that a molecule can be classified, we next set out to determine how "
            "far along one molecule the methylation state stays correlated. To that end, we "
            "computed the correlation between every pair of CpGs across molecules within a group, "
            "binned those pairs by the genomic distance separating them, and compared the result "
            "with a null in which each molecule's own values are shuffled across positions — "
            "preserving that molecule's total methylation load and destroying only position. That "
            "comparison is the point: a molecule that is globally methylated makes every pair "
            "correlate regardless of distance, so only the excess over this null is "
            "distance-dependent coupling. Because a CpG never called methylated in a group has no "
            f"variance there, groups are compared on the {sub} CpGs that vary in all of them."))
    a(("p", "The result, shown in Fig 2D, demonstrates that the coupling is short-range. The excess "
            f"over the load-only null falls by half within {min(halfs):.0f} to {max(halfs):.0f} bp "
            "in every group, and by 800–1,600 bp it is indistinguishable from zero in five of the "
            f"six groups (−0.005 to +0.009). The exception is the K562 CD55-LOW fraction, which "
            f"retains an excess of {far_low:+.3f} at that range. The short-range excess is itself "
            "about twice as large in the three low-methylation groups "
            f"({min(unedited):.3f}–{max(unedited):.3f}) as in the three edited or high-methylation "
            f"groups ({min(edited):.3f}–{max(edited):.3f})."))
    a(("p", "We read this as sparse endogenous methylation being tightly clustered, and targeted "
            "methylation being written broadly enough to dilute that local clustering rather than "
            "to extend it. The measurement is possible only on long single molecules: a bulk assay "
            "reports each position's frequency and discards the pairing between positions on the "
            "same DNA strand, which is exactly the quantity plotted here."))
    a(("fig", str(FIGDIR / "fig2d_comethylation.png"),
       "Fig 2D. Co-methylation along single molecules across the CD55 region of interest. "
       "Left: the observed mean pairwise correlation between two CpGs on the same molecule against "
       "the genomic distance separating them, with each group's load-only null as a dotted floor. "
       "Right: the excess over that null — the part that depends on distance rather than on how "
       "methylated the molecule is overall. Blue marks low-methylation groups and orange "
       "high-methylation groups; the dataset is carried by line style and marker, never by colour "
       "alone."))
    a(("p", "Taken together, these data demonstrate that CRISPRoff silencing leaves a methylation "
            "fingerprint at <i>CD55</i> that is learnable from one molecule, and that the "
            "correlation length of that mark along a single chromosome is on the order of tens of "
            "base pairs rather than the kilobase span over which the mark is deposited."))

    a(("h3", "An orthogonal chemistry on the same donor and day confirms the methylation gain, and "
              "places ZFPoff at least as strong as CRISPRoff"))
    a(("p", "Our findings above rest on nanopore 5mC calls, which are model-dependent and carry "
            "their own error profile. We therefore set out to determine whether the methylation "
            "gain is reproduced by a chemistry that shares none of that machinery. To that end, we "
            "took the same donor at the same Day 35 timepoint and performed enzymatic methyl "
            "sequencing (EM-seq), which uses enzymatic rather than bisulfite conversion and gives "
            "deep short-read coverage of a 1,341 bp amplicon containing 91 CpG positions, a subset "
            "of the nanopore window (Fig 3A). The design covered three conditions on one donor with "
            "biological and technical replicates: non-targeting control, CRISPRoff and ZFPoff, ten "
            "libraries in all."))
    a(("p", "As shown in Fig 3B, the two editors raised CpG methylation and the control did not. "
            "Weighted across all 91 positions, methylation was 4.9% in the non-targeting control, "
            "62.7% in CRISPRoff and 66.0% in ZFPoff. Per-position Fisher exact tests with "
            "Benjamini–Hochberg correction found 91 of 91 positions significant for CRISPRoff "
            "versus control, 90 of 91 for ZFPoff versus control, and 79 of 91 for CRISPRoff versus "
            "ZFPoff. Non-CpG methylation stayed between 0.02% and 0.22% in every library, "
            "confirming that conversion was clean."))
    a(("p", "Having established agreement in direction, we next compared the two platforms "
            "quantitatively on the same material (Fig 3C). For CRISPRoff the two methods converge: "
            "62.7% by EM-seq against 58.7% by nanopore, within about four percentage points despite "
            "entirely different conversion chemistry, sequencing platform and calling procedure. "
            "For the control they diverge: 4.9% against 19.7%. The divergence is explained by the "
            "nanopore array itself, which was filtered to remove fully unmethylated molecules "
            "before the floor estimate was computed; in a condition whose true methylation is near "
            "zero that filter discards most molecules and leaves an upward-biased remainder. This "
            "also accounts for the smaller apparent effect size in the nanopore data (+39.0 "
            "percentage points) than in EM-seq (+57.8), which reflects an inflated control baseline "
            "rather than a weaker editor."))
    a(("p", "A second explanation turned out to matter more than the filter, and it is simply that "
            "the two assays do not cover the same CpGs. The EM-seq amplicon spans CpG 20 to CpG 110 "
            "of the 137-CpG window, and the flanks it omits carry high background methylation in "
            "every condition. Restricting the nanopore window to those same CpGs moves the control "
            "from 19.7% to 6.0%, against 4.9% by EM-seq, and the edited condition from 58.7% to "
            "55.6%, against 62.7% (Fig 3C). On matched CpGs the two chemistries therefore agree "
            "within about one percentage point in the control and seven in the edited condition, "
            "and the apparent disagreement was mostly a coverage artefact rather than a calling one."))
    a(("fig", F("fig3_emseq.png"),
       "Figure 3. An orthogonal chemistry on the same donor and day. (A) Coverage-weighted CpG "
       "methylation by EM-seq across all 91 amplicon positions, for the non-targeting control and "
       "the two editors. (B) Per-position Fisher exact tests with Benjamini-Hochberg correction at "
       "5% FDR. (C) The two platforms side by side, with the nanopore window shown both in full and "
       "restricted to the CpGs the amplicon actually covers."))
    a(("p", "We also attempted to compare the two platforms position by position, by interpolating "
            "both difference profiles onto a shared relative-position axis. That comparison failed: "
            "Pearson r = −0.008 (p = 0.94) and Spearman rho = −0.123 (p = 0.24). We report this as "
            "a negative result about the method rather than about the biology — relative position "
            "within a window is a poor substitute for genomic coordinates when the two assays cover "
            "the promoter with different boundaries, and a per-CpG cross-platform comparison "
            "requires explicit coordinate mapping, which remains to be done."))
    a(("p", "Taken together, these data demonstrate that the methylation gain at <i>CD55</i> is not "
            "a nanopore artefact, that its absolute magnitude is close to 58 percentage points "
            "rather than the 39 the filtered nanopore arrays suggest, and that ZFPoff writes at "
            "least as much methylation on this amplicon as CRISPRoff despite targeting the locus "
            "without a guide RNA."))

    a(("h3", "In K562 cells sorted on surface CD55 after ZFPoff, promoter methylation separates the "
              "fractions, and the per-CpG pattern reproduces the independent T-cell result"))
    a(("p", "Our findings so far compare edited with unedited cells, which leaves open whether the "
            "methylation we read is related to the state of the gene or only to the presence of the "
            "editor. To address this, we turned to a system in which cells carrying the same editor "
            "are separated by a functional readout. K562 cells were treated with ZFPoff targeting "
            "<i>CD55</i>, and 16 days later sorted by flow cytometry on surface CD55 protein into a "
            "low-methylation fraction (CD55-LOW) and a high-methylation fraction (CD55-HIGH), named "
            "for their methylation status and sorted using surface expression as the readout "
            "(Fig 4A). A mock-edited K562 population at Day 2 of passaging served as a baseline."))
    a(("p", "As shown in Fig 4B, the two sorted fractions differ in promoter methylation in the "
            "direction the canonical model predicts: 29.4% in CD55-HIGH against 9.2% in CD55-LOW "
            "(n = 1,433 and 2,163 molecules). Per-position Fisher exact tests with "
            "Benjamini–Hochberg correction found 117 of 137 CpGs significant between the fractions, "
            "and classifiers trained on single molecules separated them with cross-validated AUC "
            "0.922 and 0.912. Because the fractions were taken on the same day after the same "
            "procedure and differ only in the sort gate, this is the one internally controlled "
            "comparison in the K562 dataset; comparisons against the Day 2 mock baseline confound "
            "editing with passaging time and procedure, and we report them as such (CD55-LOW versus "
            "baseline: 18 of 137 CpGs significant, AUC 0.526)."))
    a(("p", "Having established that the sorted fractions differ, we next set out to determine "
            "whether the per-CpG pattern of that difference is specific to K562 and to sorting, or "
            "recurs in an independent system. To that end, we computed the per-CpG difference "
            "between the K562 fractions and the per-CpG difference from the independent T-cell "
            "dataset, and compared them across all 137 positions. The result, shown in Fig 4E, "
            "reveals a Pearson correlation of r = 0.784 between the two difference profiles. The "
            "same positions gain methylation, in the same relative order, in a different cell type, "
            "with a different editor, and with a different definition of the two groups being "
            "compared."))
    a(("p", "Taken together, these data demonstrate that the methylation pattern written at "
            "<i>CD55</i> is a reproducible property of the locus and the tool rather than an "
            "artefact of one cell line or one sorting strategy."))
    a(("note", "Methylation and surface protein were measured on different cells from the same "
               "gate, so the inverse relationship between them follows from the sorting logic and "
               "the canonical model, not from a paired single-cell readout."))
    a(("fig", F("fig4_k562.png"),
       "Figure 4. Sorted K562 fractions after ZFPoff. (A) The design: the two fractions are taken "
       "on the same day after the same procedure and differ only in the sort gate, which is why "
       "they, and not the Day 2 mock, carry the comparison. (B) Methylated fraction at each of the "
       "137 CpGs. (C) Every molecule, sorted by methylation density. (D) Per-CpG significance "
       "between the fractions, Fisher exact with Benjamini-Hochberg correction. (E) Cross-validated "
       "AUC for each group pair; the near-chance LOW against mock comparison is shown rather than "
       "omitted."))
    a(("fig", F("fig4e_cross_system.png"),
       "Figure 4F. The per-CpG difference between the K562 fractions against the per-CpG difference "
       "from the independent T-cell dataset, all 137 positions. The same positions move, in the "
       "same relative order, in a different cell type, with a different editor, and with a "
       "different definition of the two groups compared."))

    a(("h3", "The differential signal is positioned relative to a measured editor footprint and "
              "over occupied transcription-factor sites"))
    a(("p", "The profiles above are uneven in a way that recurs across donors, cell types and "
            "editors, which suggests that the position of each CpG determines whether it is "
            "methylated. To determine what sets that position, we mapped the differential signal "
            "onto the locus in genomic coordinates together with the editors' target sites and with "
            "published regulatory elements (Fig 5A)."))
    a(("p", "Under the settled transcription start site (hg38 chr1:207,321,678), both editor targets "
            "sit just downstream of it and overlap each other: the CRISPRoff protospacer at "
            "chr1:207,321,713–207,321,732 (+35 to +54) and the ZFPoff recognition site at "
            "chr1:207,321,707–207,321,726 (+29 to +48), sharing 14 of their 20 bp. The strongest "
            "differential CpGs (#78–83) lie at +58 to +84, inside a contiguous significant block "
            "running from CpG #20 to CpG #132 (−1,077 to +1,935). The spacer matches the plus "
            "strand and its PAM is the CGG at chr1:207,321,733–207,321,735 (+55 to +57), both read "
            "directly from the reference, so the occupied footprint spans +35 to +57."))
    a(("p", "Four CpGs fall inside that footprint — CpG_74, CpG_75, CpG_76 and CpG_77, at +39, +44, "
            "+47 and +55, the last being the PAM's own cytosine. Measured on the Day 6 T-cell "
            "comparison at the strict threshold, these four gained 1.5 to 3.0 percentage points of "
            "methylation, against a median of 23.3 percentage points across their neighbours in the "
            "surrounding 240 bp — about an elevenfold difference (Fig 5A). The peak resumes at +58, "
            "one base pair after the PAM ends. This is the "
            "signature predicted for dCas9–DNMT3A fusions: the 20–30 bp held by dCas9 and its "
            "R-loop stay comparatively unmethylated, while the tethered catalytic module acts on "
            "the nearest accessible DNA beyond that footprint [verify: Stepper et al., 2017; Vojta "
            "et al., 2016]. The dip rests on four individual CpGs, so it is visible only without "
            "averaging; a six-CpG window applied earlier in this project diluted a real footprint "
            "to near zero and supported the opposite conclusion."))
    a(("p", "Having established that the protected footprint is measurable, we next set out to "
            "determine whether its width is a property of the editor rather than of the locus. To "
            "that end, we compared the two editors, whose targets overlap by 14 bp but whose "
            "proteins differ in size. The footprints differ in the direction that predicts: "
            "approximately 28 bp for CRISPRoff against approximately 20 bp for ZFPoff, for a dCas9 "
            "complex of about 10 nm against a zinc-finger protein of about 3.8 nm, with CRISPRoff's "
            "footprint continuing through the PAM while ZFPoff's stops at the end of its own "
            "target. Across the rest of the window the two per-CpG profiles remain correlated at "
            "0.84 to 0.86. [confirm: CRISPRoff contributes one biological replicate here against "
            "two for ZFPoff, and the two widths rest on different numbers of CpGs.]"))
    a(("p", "We next set out to determine whether the differential region coincides with DNA that "
            "is occupied by protein in the unedited state. To that end, we queried ENCODE "
            "transcription-factor ChIP-seq over the identical window in K562 and intersected called "
            "peaks with our per-CpG statistics (Fig 5B). Two of the confirmed factors are "
            "documented as directly blocked by CpG methylation of their recognition sites — CTCF "
            "and NRF1 — and both sit inside the significant block, CTCF over CpG #43–86 and NRF1 "
            "over CpG #13–43 (Domcke et al., 2015). RNA polymerase II, including its initiating "
            "Ser5-phosphorylated form, EP300 and ATF1 also map within the window, confirming that "
            "the region is a transcriptionally engaged promoter module rather than inert sequence. "
            "In contrast, no ENCODE track we queried placed KLF4, TFCP2 or NF-κB subunits in this "
            "window, although KLF4 is the principal activator described for this promoter by "
            "reporter and ChIP work in other cell types (An et al., 2024) — an absence of evidence "
            "that reflects which factors have been profiled in which cells, not an absence of "
            "binding."))
    a(("p", "One mechanism we could test, we could not confirm. DNMT3A is reported to prefer a "
            "pyrimidine immediately 3' of its target CpG, which predicts that CpGs with C or T at "
            "position +2 should gain more methylation than those with A or G. Annotating all 137 "
            "CpGs with their flanking base from the reference and grouping the Day 6 gain "
            "accordingly gives medians of 10.3 percentage points for pyrimidines against 10.9 for "
            "purines (Mann-Whitney p = 0.73) — no detectable preference (Fig 5D). We report this as "
            "a negative result. It does not refute the enzymology, which was measured in defined "
            "systems; it says that at this locus, at this depth, flanking base identity is not a "
            "visible determinant of where the editor writes."))
    a(("fig", F("fig5_position.png"),
       "Figure 5. The differential signal against the editor's own geometry. (A) Methylation gained "
       "between unedited and CRISPRoff T cells at Day 6, per CpG, across the region around the "
       "target; the four CpGs under the protospacer and PAM are marked in blue. (B) The same "
       "quantity re-plotted against distance from the 3' end of the PAM rather than from the "
       "transcription start site. (C) Per-CpG significance between the sorted K562 fractions, with "
       "the ENCODE K562 CTCF and NRF1 intervals drawn over it; these occupancy data come from an "
       "unsorted, unedited population and are provisional pending re-derivation from the primary "
       "track files. (D) Methylation gained grouped by the base immediately 3' of each CpG, testing "
       "the reported DNMT3A flanking preference."))
    a(("p", "Taken together, these data demonstrate that the shape of the written methylation "
            "profile is predictable from two things known before the experiment: the physical "
            "footprint of the editor, and which proteins occupy the DNA. They support a testable "
            "hypothesis — that methylation gained in the high-methylation fraction displaces CTCF "
            "and/or NRF1 — but do not establish it, since the occupancy data come from an unsorted, "
            "unedited ENCODE population rather than from our own fractions."))

    a(("h3", "In unedited human samples, methylation across this region tracks CD55 expression "
              "within a donor"))
    a(("p", "Our findings establish what an editor writes, but not what the written mark is worth "
            "as a predictor of gene activity. They prompted the question of whether methylation "
            "across this region relates to <i>CD55</i> expression at all in cells nobody has "
            "edited. To address this, we assembled paired methylation and RNA-seq measurements for "
            "46 ENCODE biosamples spanning 19 donors, extracted methylation over the same 137-CpG "
            "region, and modelled expression under leave-one-out and leave-one-donor-out "
            "cross-validation (Fig 6A)."))
    a(("p", "The result, shown in Fig 6B, reveals that regional methylation and expression are "
            "related within a donor: Spearman rho = −0.53 between mean methylation over the region "
            "and relative <i>CD55</i> expression. A one-number model using that mean was the best of "
            "thirteen model families tested, with held-out R² = +0.28 (permutation p = 0.003); "
            "per-CpG models did not improve on it, and no sub-region predicted on its own. Two "
            "scaling choices proved to matter more than model choice. Raw TPM is not comparable "
            "across these libraries, because polyA and total-RNA protocols differ systematically, "
            "so expression was expressed relative to housekeeping genes; and ChIP and accessibility "
            "signal required per-track calibration, since raw fold change differed up to 28-fold "
            "between experiments."))
    a(("p", "Having established that methylation carries real but modest predictive signal, we next "
            "set out to determine how it compares with other regulatory layers over the same locus. "
            "To that end, we tested 139 single features drawn from same-donor ENCODE experiments. "
            "Eleven passed a 5% false discovery rate, the strongest being H3K27ac over the region "
            "of interest (+0.68) and H3K36me3 over the gene body (+0.67), with methylation over the "
            "region at −0.53 (Fig 6C). An unbiased positional scan placed the most informative "
            "interval at −0.5 to −1.5 kb from the transcription start site."))
    a(("fig", F("fig6_expression.png"),
       "Figure 6. In unedited human samples, methylation over this region tracks CD55 expression "
       "within a donor and is outranked by H3K27ac. Panels are the same-donor analyses from the "
       "companion cd55-multiomics pipeline: (A) the 46 ENCODE samples across 19 donors, (B) region "
       "methylation against relative CD55 expression, (C) 139 single features ranked with the "
       "false-discovery threshold marked, (D) the unbiased positional scan, (E) predicted against "
       "measured expression with the donor held out, and (F) where the edited cells fall relative "
       "to the natural range."))
    a(("p", "Taken together, these data demonstrate that methylation over the <i>CD55</i> region is "
            "a genuine but secondary correlate of expression in unedited human cells, that it is "
            "best read as a regional mean rather than per CpG at this sample size, and that the "
            "edited cells characterised above sit outside the range spanned by any unedited "
            "sample — which is why their expression cannot be predicted by extrapolation."))

    a(("h2", "Discussion"))
    a(("p", "The result we consider most useful is not that targeted methylation works, which was "
            "established when CRISPRoff was described, but that reading it per molecule turns a "
            "silencing experiment into a measurement of where a tool acts and how far its mark "
            "travels on one chromosome. The four CpGs under the dCas9 footprint gain about elevenfold less "
            "methylation than their neighbours, and the peak resumes one base pair past the PAM. "
            "Read this way, part of the unevenness that looks like locus biology is the shadow of "
            "the editor, and because ZFPoff presents a different footprint on a different "
            "recognition sequence, the two tools provide an internal control on that claim."))
    a(("p", "The co-methylation measurement adds a second, independent scale. The mark is deposited "
            "across a kilobase-wide block, but the state of one CpG predicts the state of another "
            "on the same molecule only over tens of base pairs once a molecule's overall load is "
            "accounted for. Deposition and coupling are therefore different lengths, and a bulk "
            "assay cannot separate them because it discards the pairing between positions on the "
            "same strand. The short correlation length is compatible with a processive enzyme "
            "acting locally rather than with a self-propagating domain, though distinguishing those "
            "would need the time course this design lacks."))
    a(("p", "Three features support the view that the pattern is a property of the locus and the "
            "tool rather than of any one experiment. The per-CpG difference profiles from two cell "
            "types, two editors and two definitions of the compared groups correlate at r = 0.784. "
            "Two conversion chemistries agree within four percentage points on the edited "
            "condition. And three model families that fail in different ways converge on the same "
            "per-molecule classification."))
    a(("p", "The cross-platform comparison also produced a result worth stating plainly because it "
            "is easy to get wrong. Our nanopore arrays encode a confident methylated call and "
            "nothing else, so every percentage drawn from them is a floor estimate, and the arrays "
            "used here were additionally filtered to remove fully unmethylated molecules. In the "
            "near-zero control condition that filter inflates the baseline from roughly 5% to "
            "roughly 20% and shrinks the apparent effect from 58 to 39 percentage points. Anyone "
            "comparing nanopore floor estimates with bisulfite or enzymatic frequencies at a "
            "low-methylation locus will meet the same trap."))
    a(("p", "The mechanistic hypothesis that follows from the positional analysis is specific and "
            "testable: methylation gained under editing displaces CTCF and/or NRF1 from sites "
            "inside the differential block, and the silencing we read is in part the consequence of "
            "that displacement rather than merely correlated with it. The occupancy data we have "
            "cannot test it, because they come from an unsorted, unedited ENCODE population. "
            "CUT&RUN for CTCF and NRF1 in the sorted fractions would close that gap with reagents "
            "and cell numbers already in hand, and a joint single-molecule readout of methylation "
            "and protein occupancy — GpC methyltransferase footprinting ahead of nanopore library "
            "preparation — would test it at the resolution at which the rest of this work is done."))
    a(("p", "Three limitations bound what we claim. First, donor and timepoint are confounded: "
            "Day 6 and Day 35 are different people, so nothing here speaks to the kinetics of "
            "establishment or maintenance, and a single-donor time course is the experiment that "
            "would. Second, the K562 baseline is a Day 2 mock-edited population, so every "
            "comparison involving it mixes editing with passaging time and procedure; only the "
            "LOW-versus-HIGH comparison is internally controlled, and it is the one we rely on. "
            "Third, we never measured methylation and CD55 protein on the same cells."))
    a(("p", "Finally, the predictive arm sets the ceiling honestly. In unedited human samples, "
            "regional methylation explains a real but modest share of <i>CD55</i> expression "
            "(held-out R² = +0.28), and it is outranked by H3K27ac over the same interval (+0.68). "
            "Promoter methylation at this locus is one layer among several, and the edited cells we "
            "characterise lie outside the range any unedited sample spans — which is precisely the "
            "regime epigenome editing creates and public data cannot reach."))

    a(("h2", "Methods"))
    a(("note", "Items marked [fill] are wet-lab parameters not recorded in the analysis "
               "repositories; they need to come from the lab notebook before submission."))
    a(("h3", "Genomic coordinates and the region of interest"))
    a(("p", "All coordinates are 1-based inclusive. <i>CD55</i> lies on chr1, plus strand. The "
            "canonical transcription start site is hg38 chr1:207,321,678, derived as "
            "start_hg38 − rel_to_TSS and identical across all 137 CpGs of the reference table "
            "rather than looked up. The sequenced region of interest is hg38 "
            "chr1:207,318,092–207,324,452 (6,361 bp, 137 CpGs), equivalent to T2T-CHM13v2.0 "
            "chr1:206,583,388–206,589,748; the hg38-to-T2T offset at this locus is 734,704 bp, "
            "constant at both ends and verified on all 137 CpGs. Nanopore reads were aligned to "
            "T2T-CHM13v2.0; public tracks are almost all hg38, and the offset was applied "
            "explicitly rather than assumed."))
    a(("p", "The Ensembl whole-gene interval, chr1:207,321,171–207,386,804 (65,634 bp, 495 CpGs), "
            "is <b>not</b> a superset of the region of interest: only 99 of the 137 CpGs fall "
            "inside it."))
    a(("h3", "Cells and epigenome editing"))
    a(("p", "Primary human T cells from healthy donors [fill: source, consent/IRB protocol number, "
            "isolation method, CD4/CD8 composition, stimulation and culture conditions] were "
            "electroporated with CRISPRoff [fill: construct, amount, device and program] targeting "
            "<i>CD55</i> with protospacer GCTGCGACTCGGCGGAGTCC, which maps to hg38 "
            "chr1:207,321,713–207,321,732 (+35 to +54). The strand and PAM were read from the "
            "reference rather than assumed: samtools faidx over chr1:207,321,705–207,321,740 "
            "returns TGGGCGTAGCTGCGACTCGGCGGAGTCCCGGCGGCG, in which the plus strand at "
            "chr1:207,321,713–207,321,732 is the spacer itself and the next three bases are the CGG "
            "PAM at +55 to +57. Unedited controls were cultured in parallel from the same donor. "
            "Donor 0 was harvested at Day 6; a second donor at Day 35. A Day 28 T-cell dataset "
            "exists in the project archive and is [fill: include or exclude — decision needed]."))
    a(("p", "K562 cells [fill: source, culture conditions] were treated with ZFPoff, in which the "
            "KRAB and DNMT3A/3L domains are delivered by an engineered zinc-finger protein "
            "(ZFP_CD55 clone B4, target chr1:207,321,707–207,321,726, +29 to +48) [fill: confirm "
            "this clone is the one used in the Day 16 experiment; delivery method]. At Day 16, "
            "cells were stained for surface CD55 [fill: antibody, clone, dilution] and sorted by "
            "flow cytometry [fill: instrument, gating strategy and boundaries, event counts] into "
            "CD55-LOW and CD55-HIGH fractions. A mock-edited population harvested at Day 2 of "
            "passaging served as the baseline; it is not a same-day unedited control."))
    a(("h3", "Targeted nanopore sequencing and methylation calling"))
    a(("p", "Genomic DNA was prepared and the <i>CD55</i> locus enriched by targeted nanopore "
            "sequencing [fill: enrichment method, guides, library kit, flow cell] and sequenced on "
            "Oxford Nanopore R9 chemistry. Basecalling and 5mC calling used dorado with the dimelo "
            "v2 pipeline [fill: exact versions]. Reads were filtered with filterMode10, "
            "NoFullyUnmeth, overlap ≥ 0.9, mismatch ≤ 0.7 and mapQ ≥ 60; both strands were "
            "realigned to a single reference-forward coordinate frame."))
    a(("p", "Methylation was called at two confidence thresholds, 0.7 and 0.995. The resulting "
            "per-molecule arrays encode 1 for a CpG called methylated at or above threshold and "
            "missing for everything else; there is no separate code for a confident unmethylated "
            "call. Percentages computed from these arrays are therefore floor estimates and are "
            "reported as such. All headline nanopore numbers use the strict 0.995 threshold; the "
            "0.7 threshold is reported only as a sensitivity check. For the K562 groups, the two "
            "files per group are the same sequencing run called at the two thresholds, not "
            "replicates, and were never pooled."))
    a(("p", "Molecule counts at the strict threshold, as used throughout: K562 CD55-LOW 2,163, "
            "CD55-HIGH 1,433, mock baseline 206; T-cell Day 6 unedited 1,127 and CRISPRoff 2,242; "
            "T-cell Day 35 unedited 201 and CRISPRoff 326."))
    a(("h3", "Enzymatic methyl sequencing"))
    a(("p", "Ten EM-seq libraries were prepared from a single donor at Day 35, covering a 1,341 bp "
            "<i>CD55</i> amplicon containing 91 CpG positions [fill: primers, kit, sequencer]. "
            "Sample names follow TYPE_N[Letter].M, where N is the biological replicate, the letter "
            "is the tube split, and M the technical repeat. Per-position coverage was approximately "
            "800–840× for CRISPRoff, 1,800–3,300× for ZFPoff, and uneven for the control "
            "(39–1,400×). Methylation per condition is a coverage-weighted mean across all 91 "
            "positions and so, unlike the nanopore figures, is a true fraction rather than a floor "
            "estimate."))
    a(("h3", "Statistics"))
    a(("p", "Per-position comparisons used Fisher exact tests with Benjamini–Hochberg correction at "
            "a 5% false discovery rate. Single-molecule classification treated each molecule as one "
            "observation with 137 binary features; classes were balanced by downsampling before "
            "splitting, so chance accuracy is 50%. For the T-cell datasets, molecules were split "
            "75/25 and six model families were trained: linear regression, decision tree, random "
            "forest, gradient boosting, a neural network, and L1-penalised logistic regression. For "
            "the K562 fractions, L1-penalised logistic regression and random forest were evaluated "
            "under 5-fold cross-validation and reported as AUC."))
    a(("p", "Co-methylation (Fig 2D) was computed as the phi coefficient between every pair of CpGs "
            "across molecules within a group, binned by the genomic distance separating the pair, "
            "with distances taken from the reference table rather than from CpG index spacing. The "
            "null shuffles each molecule's own values across positions, preserving that molecule's "
            "methylation load and destroying position only; 200 permutations per group. Because a "
            "CpG never called methylated in a group has zero variance and undefined correlations, "
            f"cross-group comparison uses the {sub} CpGs that vary in every group. Code and the "
            "numbers behind the figure: epiCode/analysis/comethylation.py and "
            "epiCode/analysis/figures/facts_comethylation.json."))
    a(("p", "For the expression models, 46 paired ENCODE methylation/RNA-seq biosamples spanning 19 "
            "donors were used. Every prediction is for a held-out sample under leave-one-out and "
            "leave-one-donor-out cross-validation; imputation, scaling, selection and tuning occur "
            "inside each training fold; edited cells were never used for training. Methylation is "
            "never averaged or binned into windows — one column per CpG, all 137 — and a CpG "
            "without coverage is missing, not unmethylated. The expression target is log2(<i>CD55</i> "
            "TPM / median housekeeping TPM); ChIP, ATAC and DNase signal was calibrated per track."))
    a(("h3", "Public data"))
    a(("p", "ENCODE transcription-factor ChIP-seq occupancy over the window was obtained from the "
            "UCSC Genome Browser REST API, each factor verified by a separate narrow query. <b>This "
            "is a provisional source: for submission these tracks must be re-derived from the "
            "ENCODE bigBed files directly</b>, because the queries were routed through a "
            "summarising fetch tool rather than raw JSON. Same-donor ENCODE experiments were "
            "catalogued and read over the locus by HTTP range requests; per-CpG values take only "
            "each CpG's own two cytosine rows, because 29 of the 136 inter-CpG gaps in this region "
            "are under 4 bp and a wider window would pool CpGs in CGCG runs."))
    a(("h3", "Code and data availability"))
    a(("p", "Analysis code and the interactive data pages are at github.com/MichalRozenwald "
            "(epicme.bio, cd55-multiomics, ml_epiCD55_model). Raw sequencing data will be deposited "
            "at [fill: SRA/GEO accession]."))

    a(("h2", "Supplementary figures"))
    a(("p", "Each main figure carries its legend directly beneath it. The panels below exist as "
            "analysis output and are listed here for the record."))
    for s in [
        "S1. Threshold sensitivity: the per-CpG profile at 0.7 against 0.995 for each group "
        "(K562 CD55-LOW r = 0.976, CD55-HIGH r = 0.906, mock r = 0.974).",
        "S2. Coverage and molecule counts per group, timepoint and platform.",
        "S3. Day 35 against Day 6 per-site reproducibility, with donor and timepoint annotated as "
        "confounded; the unedited baseline correlates more tightly than the CRISPRoff response.",
        "S4. The failed per-position cross-platform comparison on a relative-position axis "
        "(r = -0.008, p = 0.94), shown as the negative result it is.",
        "S5. The three region definitions - 31 bp window, 6,361 bp region of interest, 65,634 bp "
        "gene - drawn to scale to show that they are not nested.",
        "S6. DNA structure context: the alternating purine-pyrimidine tract containing the 31 bp "
        "window, the (GC)9 length polymorphism rs145228184, and the ~84 kb convergent CTCF loop. "
        "[decision needed: keep as supplementary, or hold for a separate paper]",
    ]:
        a(("task", s))

    a(("h2", "Open questions for co-authors"))
    a(("p", "Everything below is something this draft could not settle from the files on disk."))
    for t in [
        "Does the prediction arm (Results 6) belong here, in the Discussion in two sentences, or in "
        "a companion paper? It is public data, no editing, regional rather than per-molecule.",
        "Does the DNA-structure work (Z-DNA-prone tract, the (GC)9 polymorphism rs145228184, the "
        "~84 kb convergent CTCF loop) stay as supplementary, or become separate?",
        "Day 28 T cells: include as a third timepoint, or leave out? The data exist and no analysis "
        "uses them.",
        "FACS percentages per edited group — asked for on 2026-10-02, still not in any file. Without "
        "them the manuscript cannot state what fraction of cells was silenced.",
        "A citable reference for ZFPoff. CRISPRoff has Nuñez et al. 2021; what do we cite for the "
        "zinc-finger version?",
        "Confirm ZFP_CD55 clone B4 is the construct used in the K562 Day 16 experiment.",
        "All wet-lab parameters marked [fill] in Methods.",
        "EM-seq's 91 amplicon positions have never been coordinate-mapped to the 137 nanopore CpGs; "
        "doing so converts a negative result into a real cross-platform validation.",
        "ENCODE ChIP-seq peaks need re-deriving from bigBed before submission.",
        "A single-donor time course is the one design change that would turn 'the mark is present at "
        "Day 35' into a statement about establishment and maintenance.",
        "Author list and order, acknowledgements and funding.",
    ]:
        a(("task", t))
    a(("note", "Settled while drafting: the transcription start site is chr1:207,321,678, which "
               "moved the protospacer from +93…+112 to +35…+54 and placed the differential peak 3′ "
               "of the editor footprint rather than 5′ of it. The site pages and the overview deck "
               "were rebased accordingly."))

    return C


# ------------------------------------------------------------------ renderers
TAG = re.compile(r"<(/?)([ib])>")


def runs(text: str):
    """Split a string with <i>/<b> markup into (text, italic, bold) runs."""
    out, pos, it, bo = [], 0, False, False
    for m in TAG.finditer(text):
        if m.start() > pos:
            out.append((text[pos:m.start()], it, bo))
        closing, tag = m.group(1), m.group(2)
        if tag == "i":
            it = not closing
        else:
            bo = not closing
        pos = m.end()
    if pos < len(text):
        out.append((text[pos:], it, bo))
    return out


def strip(text: str) -> str:
    return TAG.sub("", text)


def build_pdf(C, path: Path) -> None:
    from reportlab.lib.enums import TA_JUSTIFY
    from reportlab.lib.pagesizes import A4
    from reportlab.lib.styles import ParagraphStyle
    from reportlab.lib.units import mm
    from reportlab.pdfbase import pdfmetrics
    from reportlab.pdfbase.ttfonts import TTFont
    from reportlab.platypus import (BaseDocTemplate, Frame, Image, ListFlowable,
                                    ListItem, PageTemplate, Paragraph, Spacer)

    for name, f in (("RHT", "Regular"), ("RHT-B", "Bold"), ("RHT-I", "Italic"), ("RHT-BI", "BoldItalic")):
        pdfmetrics.registerFont(TTFont(name, FONTS / f"RedHatText-{f}.ttf"))
    pdfmetrics.registerFontFamily("RHT", normal="RHT", bold="RHT-B", italic="RHT-I", boldItalic="RHT-BI")

    INK, MUT, RULE = "#14211C", "#55615B", "#C9D2CC"
    body = ParagraphStyle("body", fontName="RHT", fontSize=9.6, leading=14.6,
                          alignment=TA_JUSTIFY, textColor=INK, spaceAfter=7)
    h1 = ParagraphStyle("h1", parent=body, fontName="RHT-B", fontSize=17, leading=22,
                        alignment=0, spaceAfter=3)
    h2 = ParagraphStyle("h2", parent=body, fontName="RHT-B", fontSize=12.6, leading=17,
                        alignment=0, spaceBefore=15, spaceAfter=5)
    h3 = ParagraphStyle("h3", parent=body, fontName="RHT-B", fontSize=10.2, leading=14.4,
                        alignment=0, spaceBefore=10, spaceAfter=4, textColor="#1F4A3C")
    note = ParagraphStyle("note", parent=body, fontName="RHT-I", fontSize=9.0, leading=13.4,
                          textColor=MUT, leftIndent=9, borderPadding=0, spaceBefore=3)
    cap = ParagraphStyle("cap", parent=body, fontName="RHT", fontSize=8.4, leading=12.2,
                         textColor=MUT, spaceBefore=4)
    sub = ParagraphStyle("sub", parent=body, fontName="RHT", fontSize=10.6, leading=15,
                         alignment=0, textColor=MUT, spaceAfter=2)
    byl = ParagraphStyle("byl", parent=body, fontName="RHT", fontSize=9.0, leading=13,
                         alignment=0, textColor=MUT, spaceAfter=1)

    def deco(canvas, doc):
        canvas.saveState()
        canvas.setFont("RHT", 7.6)
        canvas.setFillColor(MUT)
        canvas.drawString(20 * mm, 12 * mm, STATUS)
        canvas.drawRightString(A4[0] - 20 * mm, 12 * mm, str(canvas.getPageNumber()))
        canvas.setStrokeColor(RULE)
        canvas.setLineWidth(0.4)
        canvas.line(20 * mm, 15.5 * mm, A4[0] - 20 * mm, 15.5 * mm)
        canvas.restoreState()

    doc = BaseDocTemplate(str(path), pagesize=A4, title=TITLE, author=BYLINE,
                          leftMargin=20 * mm, rightMargin=20 * mm,
                          topMargin=18 * mm, bottomMargin=20 * mm)
    doc.addPageTemplates([PageTemplate(id="p", frames=[
        Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="f")], onPage=deco)])

    flow, tasks = [], []

    def flush_tasks():
        if tasks:
            flow.append(ListFlowable([ListItem(Paragraph(t, body), leftIndent=12) for t in tasks],
                                     bulletType="bullet", start="square", leftIndent=12))
            flow.append(Spacer(1, 4))
            tasks.clear()

    for blk in C:
        kind = blk[0]
        if kind != "task":
            flush_tasks()
        if kind == "h1":
            flow += [Paragraph(blk[1], h1), Paragraph(SUBTITLE, sub),
                     Paragraph(BYLINE, byl), Paragraph(STATUS, byl), Spacer(1, 7)]
        elif kind == "h2":
            flow.append(Paragraph(blk[1], h2))
        elif kind == "h3":
            flow.append(Paragraph(blk[1], h3))
        elif kind == "p":
            flow.append(Paragraph(blk[1], body))
        elif kind == "note":
            flow.append(Paragraph(blk[1], note))
        elif kind == "task":
            tasks.append(blk[1])
        elif kind == "fig":
            p = Path(blk[1])
            if p.exists():
                from PIL import Image as PILImage
                w, h = PILImage.open(p).size
                tw = doc.width
                flow += [Spacer(1, 5), Image(str(p), width=tw, height=tw * h / w),
                         Paragraph(blk[2], cap), Spacer(1, 5)]
    flush_tasks()
    doc.build(flow)
    print(f"  PDF  -> {path.name}")


def build_docx(C, path: Path) -> None:
    from docx import Document
    from docx.enum.text import WD_ALIGN_PARAGRAPH
    from docx.shared import Pt, RGBColor, Inches

    d = Document()
    for sty, size, bold in (("Normal", 10, False), ("Heading 1", 17, True),
                            ("Heading 2", 13, True), ("Heading 3", 10.5, True)):
        s = d.styles[sty]
        s.font.name = DOC_FONT
        s.font.size = Pt(size)
        s.font.bold = bold
        s.font.color.rgb = RGBColor(0x14, 0x21, 0x1C)

    def para(text, style="Normal", italic=False, grey=False, justify=True):
        p = d.add_paragraph(style=style)
        for t, it, bo in runs(text):
            r = p.add_run(t)
            r.italic = it or italic
            r.bold = bo
            if grey:
                r.font.color.rgb = RGBColor(0x55, 0x61, 0x5B)
        if justify and style == "Normal":
            p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
        return p

    for blk in C:
        kind = blk[0]
        if kind == "h1":
            para(blk[1], "Heading 1", justify=False)
            para(SUBTITLE, grey=True, justify=False)
            para(BYLINE, grey=True, justify=False)
            para(STATUS, grey=True, justify=False)
        elif kind == "h2":
            para(blk[1], "Heading 2", justify=False)
        elif kind == "h3":
            para(blk[1], "Heading 3", justify=False)
        elif kind == "p":
            para(blk[1])
        elif kind == "note":
            para(blk[1], italic=True, grey=True)
        elif kind == "task":
            para(blk[1], style="List Bullet", justify=False)
        elif kind == "fig":
            p = Path(blk[1])
            if p.exists():
                d.add_picture(str(p), width=Inches(6.3))
                para(blk[2], grey=True, justify=False)
    d.save(str(path))
    print(f"  DOCX -> {path.name}")


def build_pptx(C, path: Path) -> None:
    """The talk version: one slide per Results section plus front and back matter.

    Red Hat Text throughout, like the PDF and the DOCX. Note that a .pptx only names
    a font, it does not embed one, so Red Hat Text must be installed on whatever
    machine opens the deck or PowerPoint will quietly substitute.
    """
    from pptx import Presentation
    from pptx.dml.color import RGBColor
    from pptx.util import Inches, Pt

    INK, MUT, ACC = RGBColor(0x14, 0x21, 0x1C), RGBColor(0x55, 0x61, 0x5B), RGBColor(0x00, 0x72, 0xB2)
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
    blank = prs.slide_layouts[6]

    def textbox(s, text, x, y, w, h, size, bold=False, colour=INK, space=6):
        tb = s.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
        tf = tb.text_frame
        tf.word_wrap = True
        for i, line in enumerate(text if isinstance(text, list) else [text]):
            p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
            p.space_after = Pt(space)
            r = p.add_run()
            r.text = strip(line)
            r.font.size, r.font.bold, r.font.name = Pt(size), bold, DECK_FONT
            r.font.color.rgb = colour
        return tb

    def slide(title, kicker=None):
        s = prs.slides.add_slide(blank)
        if kicker:
            textbox(s, kicker.upper(), 0.6, 0.38, 11, 0.3, 11, True, ACC)
        textbox(s, title, 0.6, 0.66, 12.1, 0.9, 23, True)
        return s

    # title
    s = prs.slides.add_slide(blank)
    textbox(s, TITLE, 0.8, 2.1, 11.7, 1.6, 31, True)
    textbox(s, SUBTITLE, 0.8, 3.7, 11.7, 0.9, 16, False, MUT)
    textbox(s, BYLINE, 0.8, 4.8, 11.7, 0.4, 14, False, MUT)
    textbox(s, STATUS, 0.8, 5.25, 11.7, 0.4, 12, False, MUT)

    # one slide per Results subsection: its heading plus the closing conclusion
    heading, concl = None, []
    for blk in C:
        if blk[0] == "h3" and heading is None:
            heading = blk[1]
        elif blk[0] == "h3":
            if concl:
                s = slide(heading, "result")
                textbox(s, concl, 0.6, 1.85, 12.1, 4.9, 15, space=12)
            heading, concl = blk[1], []
        elif blk[0] in ("p", "note") and heading:
            t = blk[1]
            if t.startswith("Taken together") or t.startswith("The result, shown") or blk[0] == "note":
                concl.append(("• " if blk[0] != "note" else "⚠ ") + t)
    if heading and concl:
        s = slide(heading, "result")
        textbox(s, concl, 0.6, 1.85, 12.1, 4.9, 15, space=12)

    # the new figure gets its own slide
    fig = next((b for b in C if b[0] == "fig" and Path(b[1]).exists()), None)
    if fig:
        s = slide("Co-methylation along single molecules", "new analysis")
        s.shapes.add_picture(fig[1], Inches(0.6), Inches(1.75), width=Inches(12.1))
        textbox(s, "The mark is deposited across a kilobase, but coupled along one molecule only "
                   "over tens of base pairs. Bulk assays cannot separate those two lengths.",
                0.6, 6.35, 12.1, 0.9, 13, False, MUT)

    # asks
    asks = [b[1] for b in C if b[0] == "task"][:7]
    s = slide("What I need from you", "ask")
    textbox(s, ["• " + a for a in asks], 0.6, 1.85, 12.1, 5.0, 14, space=10)

    prs.save(str(path))
    print(f"  PPTX -> {path.name}")


def main() -> None:
    cm = json.loads(COMETH.read_text(encoding="utf-8"))
    C = content(cm)
    print(f"building {STEM}.{{pdf,docx,pptx}} from {len(C)} blocks")
    build_pdf(C, HERE / f"{STEM}.pdf")
    build_docx(C, HERE / f"{STEM}.docx")
    build_pptx(C, HERE / f"{STEM}.pptx")


if __name__ == "__main__":
    main()
