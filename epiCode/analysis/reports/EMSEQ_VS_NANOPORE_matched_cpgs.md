# EM-seq and nanopore, CpG by CpG

*The Day 35 CD55 comparison on matched genomic coordinates, and what changes once the amplicon is mapped onto the 137-CpG window*

Michal Rozenwald · UC Berkeley · Streets & Urnov labs · Day 35 T cells, one donor · CD55 promoter, hg38 chr1:207,320,601-207,322,019

## What this settles

The Day 35 CD55 locus was read twice on the same donor, by enzymatic methyl sequencing of an amplicon and by nanopore sequencing of native molecules. Until now the two could only be compared as global percentages, because the EM-seq table numbers its positions inside the read and the nanopore window numbers its CpGs 1 to 137, and nothing connected the two numberings. An earlier attempt to line the profiles up by relative position produced a correlation of essentially zero, which was reported honestly as a null result and left as an open task.

That task is now closed. The amplicon has been located in the genome from its own CpG spacing, every position has an hg38 coordinate, and the two chemistries can be compared at the CpGs they both measure.

- The 91 EM-seq positions are **CpG_20 to CpG_110** of the 137-CpG window, a contiguous run with no gaps: hg38 chr1:207,320,601 to 207,322,019, -1,077 to +340 bp from the TSS. The assumption the earlier figures ran on was right, and is now a derived fact.
- Per CpG, the two chemistries agree: Pearson r = 0.95 in the control and 0.89 under CRISPRoff, over 91 CpGs.
- The methylation *gained* at each CpG agrees as well, r = 0.92 (p = 1e-37). This is the measurement that previously came out null; the null was an artefact of the position axis, not a disagreement between methods.
- The editor footprint is reproduced by the orthogonal chemistry. The four CpGs under the CRISPRoff protospacer and PAM gain 17 percentage points by EM-seq against 94 points in their neighbours, a 5.5-fold dip, measured without nanopore.
- ZFPoff spares its own target and not CRISPRoff's. At CpG_77, inside the CRISPRoff PAM but outside the zinc-finger target, CRISPRoff adds 14 points and ZFPoff adds 96. The dip is where the protein sits, not a property of those CpGs.
- The old apparent disagreement in the control, 4.9% by EM-seq against 19.7% by nanopore, was two separate artefacts: the nanopore window includes 46 flanking CpGs that the amplicon never sees and that sit at 54% methylation, and the arrays used for that figure had been filtered to drop fully unmethylated molecules.

## 1. Where the amplicon is, and how it was found

The EM-seq table gives a methylation percentage at 91 positions numbered 33 to 1450 bp inside the read. Each position is the cytosine of a CpG, so the 91 numbers carry a spacing fingerprint that occurs in only one place in the genome. The analysis slides that fingerprint along the CHM13v2.0 reference across the ROI and 9 kb either side, in both orientations, and scores each candidate offset by how many of the 91 positions land on a real CpG.

One offset scores 91 of 91. The best rival scores 12. The map is therefore derived, not assumed, and the script refuses to continue if the best offset is not a perfect match or if any rival comes close.

@@FIG:/home/michalula/code/epicme.bio/epiCode/analysis/figures/eo1_map.png@@

***Figure 1.** (A) The 137 CpGs of the nanopore window as ticks, with the 91 the amplicon covers in orange, against the CpG island, the TSS and the CRISPRoff target. (B) The score of every candidate offset in the search.*

> How to read it. In A, each tick is one CpG; grey ticks are CpGs only nanopore sees. The amplicon is a single unbroken block in the middle of the window, covering the promoter and about a kilobase of upstream flank, and it contains the editor target. In B, one spike reaches the top and nothing else comes near it: that is what makes the coordinate map safe to build on.

## 2. The two chemistries along the locus

With coordinates in hand the profiles can simply be drawn on the same axis. They track each other CpG by CpG, including the sharp drop at the edge of the CpG island, the flat unmethylated promoter in the control, and the jagged pattern of partial methylation that CRISPRoff leaves behind.

@@FIG:/home/michalula/code/epicme.bio/epiCode/analysis/figures/eo2_profiles.png@@

***Figure 2.** Methylation at every CpG, Day 35, one donor. (A) non-targeting control. (B) CRISPRoff. Solid line with filled circles: nanopore pileup. Dashed line with open squares: EM-seq. Grey points: CpGs outside the amplicon, nanopore only.*

> How to read it. Follow the two lines of the same colour: where they overlap, the chemistries agree at that CpG. The grey points on either side are the part of the window EM-seq cannot reach, and they are the methylated part, which is why comparing whole-window averages to amplicon averages was never going to work. The jaggedness under CRISPRoff is real structure, not noise: both methods produce the same peaks and troughs at the same positions.

## 3. How well they agree, per CpG

Agreement is strong in both conditions and in both directions. The nanopore pileup reads a little higher than EM-seq, by +3.6 points in the control and +9.3 points under CRISPRoff. The gain at each CpG, which is the quantity the biology is about, agrees better than either level does.

| comparison | Pearson r | Spearman rho | bias, pp | median difference, pp | limits of agreement, pp |
| --- | --- | --- | --- | --- | --- |
| control, pileup | +0.953 | +0.476 | +3.6 | 2.7 | -4.2 to +11.4 |
| CRISPRoff, pileup | +0.893 | +0.882 | +9.3 | 8.1 | -13.1 to +31.7 |
| control, filtered arrays | +0.966 | +0.498 | +1.5 | 1.8 | -4.5 to +7.6 |
| CRISPRoff, filtered arrays | +0.909 | +0.919 | -7.1 | 9.0 | -28.8 to +14.7 |
| gain per CpG, pileup | +0.918 | +0.921 | +5.7 | 5.7 | -15.0 to +26.4 |

*Table 1. Agreement over the 91 matched CpGs. Bias is nanopore minus EM-seq. The limits of agreement are the bias plus or minus 1.96 standard deviations of the per-CpG difference.*

@@FIG:/home/michalula/code/epicme.bio/epiCode/analysis/figures/eo3_scatter.png@@

***Figure 3.** Each point is one CpG. (A) control. (B) CRISPRoff. (C) the methylation gained at each CpG, EM-seq against nanopore. Dotted line: equality. Solid line: least squares fit.*

> How to read it. Points on the dotted line mean the two methods returned the same number at that CpG. Points above it mean nanopore read higher. In A the control sits in a tight cluster near zero with a handful of genuinely methylated CpGs at the upstream edge, which is why the rank correlation there is modest while the linear one is high: almost every CpG is near zero, so ranks among them are mostly noise. Panel C is the headline: the agreement survives subtraction of the baseline, so it is not driven by both methods simply seeing an unmethylated promoter.

## 4. Which nanopore number to quote

Three nanopore statistics are available at these CpGs, and they do not agree with each other. A pileup of every aligned read at a 0.7 call threshold gives a true fraction of methylated over called. The same pileup with no filtering keeps the low-confidence calls. The single-molecule arrays used in the earlier figures record only a confident methylated call, treat everything else as unmethylated and had already been filtered to drop fully unmethylated molecules, so every percentage from them is a floor estimate that is biased upward exactly where methylation is low.

The direction of the bias flips between the two. Against EM-seq the pileup runs +9.3 points high under CRISPRoff, while the filtered arrays run -7.1 points low. In the control the arrays look closer to EM-seq (+1.5 against +3.6 points) but for the wrong reason: two opposing artefacts, the dropped molecules and the floor convention, happen to cancel.

@@FIG:/home/michalula/code/epicme.bio/epiCode/analysis/figures/eo4_agreement.png@@

***Figure 4.** Bland-Altman agreement at the 91 matched CpGs. Circles: pileup of every read. Triangles: the filtered single-molecule arrays. Thick lines: mean bias. Thin lines: limits of agreement for the pileup.*

> How to read it. The horizontal axis is how methylated the CpG is, the vertical axis is how much the two methods differ there. A flat band near zero would be perfect agreement. What matters here is not the scatter but the two thick lines: they sit on opposite sides of zero, so the choice of nanopore statistic decides whether nanopore appears to read above or below EM-seq. Quote the pileup, and say which threshold.

## 5. The editor footprint, measured twice

The four CpGs under the CRISPRoff protospacer and PAM gain far less methylation than their neighbours. That observation came from the nanopore arrays, and the obvious worry was that it reflected something about nanopore calling in a stretch the editor complex had occupied. EM-seq, which shares no chemistry, no platform and no calling model with nanopore, sees the same dip.

The stronger control is the second editor. ZFPoff binds an overlapping but different 20 bp site, +29 to +48 from the TSS. Its own spared CpGs follow its own target, not CRISPRoff's. CpG_73, inside the zinc-finger target and outside the protospacer, is spared by ZFPoff and fully methylated by CRISPRoff. CpG_77, inside the CRISPRoff PAM and outside the zinc-finger target, is the mirror image.

| CpG | position vs TSS | under CRISPRoff site | in ZFP target | CRISPRoff gain, pp | ZFPoff gain, pp | CRISPRoff gain, nanopore, pp |
| --- | --- | --- | --- | --- | --- | --- |
| CpG_71 | +20 | no | no | 94.2 | 94.9 | 85.5 |
| CpG_72 | +24 | no | no | 93.9 | 60.5 | 88.3 |
| CpG_73 | +31 | no | yes | 95.3 | 54.5 | 92.4 |
| CpG_74 | +39 | yes | yes | 17.1 | 39.9 | 24.1 |
| CpG_75 | +44 | yes | yes | 17.0 | 63.5 | 21.4 |
| CpG_76 | +47 | yes | yes | 42.9 | 51.8 | 37.2 |
| CpG_77 | +55 | yes | no | 14.2 | 96.1 | 37.4 |
| CpG_78 | +58 | no | no | 20.6 | 96.7 | 46.5 |
| CpG_79 | +61 | no | no | 26.7 | 96.8 | 75.1 |
| CpG_80 | +63 | no | no | 94.6 | 97.3 | 81.8 |

*Table 2. Methylation gained over the control at each CpG around the editor sites, EM-seq unless stated. A CpG is spared by the editor whose site covers it.*

@@FIG:/home/michalula/code/epicme.bio/epiCode/analysis/figures/eo5_footprint.png@@

***Figure 5.** (A) Methylation gained at each CpG around the CRISPRoff target, by EM-seq (solid) and nanopore (hatched). (B) The same window by EM-seq for both editors.*

> How to read it. Every bar is one CpG, and taller means more methylation written there. In A the two chemistries dip together over the shaded CpGs, so the dip is in the DNA, not in the nanopore basecaller. In B the orange and blue bars drop in different places: each editor leaves a gap where its own protein sat. Note also that the CRISPRoff gap does not stop at the PAM. CpG_78 and CpG_79, at +58 and +61, are still depressed under CRISPRoff and fully methylated under ZFPoff, so the spared stretch runs to about +61 rather than ending at +57.

## 6. Why the old comparison looked like a disagreement

Two numbers were being compared that were never measurements of the same thing. The nanopore window average covers 137 CpGs; 46 of them lie outside the amplicon, and in the control those flanking CpGs average 54% methylation against 8% inside. Averaging them in raises the whole-window control figure by a factor of three, with no change in the underlying biology.

@@FIG:/home/michalula/code/epicme.bio/epiCode/analysis/figures/eo6_what_changed.png@@

***Figure 6.** (A) Global percentages on the matched CpGs and, for nanopore, on the whole window. (B) Control methylation inside and outside the amplicon, nanopore.*

> How to read it. In A, compare the first two bars of each pair: those are the two chemistries on identical CpGs. The hatched third bar is the whole nanopore window, which is the number that used to be quoted against EM-seq. Panel B explains the gap in one picture.

On matched CpGs the control reads 4.4% by EM-seq and 7.6% by nanopore, and CRISPRoff reads 62.7% against 72.5%. The remaining gap under CRISPRoff is a real difference in level, not a coverage artefact, and it is the one thing in this comparison that still needs an explanation.

## 7. What this changes in the manuscript

- The Results sentence that calls the CpG 20 to 110 range the EM-seq amplicon can now cite a derived coordinate map instead of an assumption, with the hg38 interval.
- Figure 5L can carry the per-CpG comparison rather than four global bars, and the gain-versus-gain panel is a stronger orthogonal validation than any pair of averages.
- The open item 'EM-seq's 91 positions have never been coordinate-mapped to the 137 nanopore CpGs' is closed, and with it the claim in the earlier write-up that the cross-platform correlation is essentially zero. That claim should be withdrawn explicitly, since it was published on the project page.
- The footprint result gains an orthogonal chemistry and a second editor as controls, which answers the obvious reviewer question about nanopore calling under a bound protein.
- Nanopore percentages quoted against EM-seq should come from a pileup with a stated threshold, not from the filtered arrays. The arrays remain the right input for the single-molecule analyses, where the question is about patterns within a read.

## 8. What this does not settle

- The EM-seq per-library counts are not on this machine. The spreadsheet recorded in the page's commit, with methylated and unmethylated counts per position for all ten libraries, is the only source for replicate-level comparison, per-position Fisher tests and coverage weighting. Everything here uses the condition-level percentages already published on the page.
- ZFPoff has no nanopore counterpart in T cells at Day 35, so the second editor appears in EM-seq alone. The ZFPoff primary T-cell material is in the freezer.
- The amplicon length does not reconcile. The write-up and the page both say 1,341 bp, but the first and last CpG are 1,417 bp apart in the read's own numbering, so the amplicon is at least 1,450 bp as numbered. Worth checking against the primer design before either number goes into a methods section.
- The CRISPRoff level differs by 9 points between platforms at these CpGs. Candidate causes, none tested here: amplification bias in the amplicon, the nanopore call threshold, and the fact that nanopore reads whole molecules while the amplicon samples a 1.4 kb window of them.
- The control nanopore libraries are shallow, around 200 molecules, and the EM-seq control libraries are the uneven ones, so the control comparison rests on the thinnest data on both sides.

## 9. How it was done

Nanopore reads for both conditions were piled up over chr1:206,583,000-206,590,000 of CHM13v2.0 with modkit 0.5.1, restricted to CpG motifs, strands combined, with an explicit 0.7 call threshold so that both samples are filtered by the same rule rather than by a threshold estimated separately from each. A second pileup with no filtering is kept as a sensitivity check. Coordinates were converted to hg38 with the constant 734,704 offset that holds at both ends of all 137 CpGs.

Depth at the matched CpGs is a median of 233 calls in the control and 392 under CRISPRoff, from 202 and 326 molecules in the filtered arrays. As a provenance check, the 137-value nanopore profiles published on the project page were reproduced from those arrays to within 0.005 percentage points, confirming which files the page was built from.

The analysis is **epiCode/analysis/emseq_ont_coordinates.py**, the figures **emseq_ont_figures.py** and this document **emseq_ont_report.py**. Outputs, including a one-row-per-CpG table that holds every number used here, are in **epiCode/analysis/data/emseq_ont/**.

## 10. Terms used here

**EM-seq.** Enzymatic methyl sequencing. Two enzymes convert unmethylated cytosine to uracil while leaving 5-methylcytosine intact, so after short-read sequencing the proportion of reads still reading C at a position is the methylation level. It replaces the bisulfite step with an enzymatic one, which is gentler on the DNA, and it is read out on a different instrument by a different chemistry from nanopore.

**Nanopore pileup.** Nanopore reads the native molecule and a model calls 5mC directly from the current trace. A pileup counts, at each CpG, how many reads were called methylated and how many canonical, giving a fraction comparable to EM-seq's.

**Call threshold.** The model reports a probability, not a verdict. A 0.7 threshold keeps calls where the winning option has at least that probability and discards the rest, so the fraction is computed over confident calls only. Raising the threshold cleans the data and shrinks the denominator.

**Floor estimate.** A percentage computed from arrays that record only confident methylated calls, counting everything else as unmethylated. It can only understate methylation, and it understates it least where methylation is high, so it compresses differences. When the array has also been filtered to remove fully unmethylated molecules, the floor estimate becomes an overestimate in near-zero conditions.

**Percentage point, pp.** The unit of a difference between two percentages. A move from 5% to 63% is 58 percentage points, not 58 percent.

**Bland-Altman.** A plot of the difference between two measurements against their mean, used when neither method is a gold standard. It separates a constant offset between methods from scatter, which a correlation coefficient cannot do.

**Protospacer, PAM and footprint.** The protospacer is the 20 bp the guide RNA pairs with; the PAM is the three bases the Cas protein needs next to it. Together they are the stretch the editor complex physically covers, which is where the methyltransferase cannot reach the DNA.

**CRISPRoff and ZFPoff.** Two fusion proteins that write methylation. CRISPRoff is targeted by a guide RNA and dead Cas9; ZFPoff is targeted by an engineered zinc-finger protein with no guide RNA. Here their targets overlap by 14 of 20 bp, which is what makes them a control for each other.

## References

Vaisvila R, Ponnaluri VKC, Sun Z, et al. Enzymatic methyl sequencing detects DNA methylation at single-base resolution from picograms of DNA. *Genome Research* 2021; 31(7): 1280-1289. doi:10.1101/gr.266551.120

Simpson JT, Workman RE, Zuzarte PC, et al. Detecting DNA cytosine methylation using nanopore sequencing. *Nature Methods* 2017; 14(4): 407-410. doi:10.1038/nmeth.4184

Nurk S, Koren S, Rhie A, et al. The complete sequence of a human genome. *Science* 2022; 376(6588): 44-53. doi:10.1126/science.abj6987

Nunez JK, Chen J, Pommier GC, et al. Genome-wide programmable transcriptional memory by CRISPR-based epigenome editing. *Cell* 2021; 184(9): 2503-2519.e17. doi:10.1016/j.cell.2021.03.025

Bland JM, Altman DG. Statistical methods for assessing agreement between two methods of clinical measurement. *The Lancet* 1986; 327(8476): 307-310. doi:10.1016/S0140-6736(86)90837-8

Oxford Nanopore Technologies. modkit, version 0.5.1. https://github.com/nanoporetech/modkit
