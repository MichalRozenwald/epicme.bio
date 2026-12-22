# EM-seq and nanopore, CpG by CpG

*The Day 35 CD55 comparison on matched genomic coordinates, and what changes once the amplicon is mapped onto the 137-CpG window*

Michal Rozenwald · UC Berkeley · Streets & Urnov labs · Day 35 T cells, one donor · CD55 amplicon, hg38 chr1:207,320,569-207,322,048, 91 CpGs

## What this settles

The Day 35 CD55 locus was read twice on the same donor. One readout converts unmethylated cytosine enzymatically, amplifies the promoter and sequences the converted product, so methylation arrives as a sequence difference. The other sequences native molecules and infers methylation from the raw current. Until now the two could only be compared as global percentages, because the EM-seq table numbers its positions inside the read and the nanopore window numbers its CpGs 1 to 137, and nothing connected the two numberings. An earlier attempt to line the profiles up by relative position produced a correlation of essentially zero, which was reported honestly as a null result and left as an open task.

That task is now closed. The amplicon has been located in the genome from its own CpG spacing, every position has an hg38 coordinate, and the two chemistries can be compared at the CpGs they both measure.

- The 91 EM-seq positions are **CpG_20 to CpG_110** of the 137-CpG window, a contiguous run with no gaps: hg38 chr1:207,320,601 to 207,322,019, -1,077 to +340 bp from the TSS. The assumption the earlier figures ran on was right, and is now a derived fact.
- Per CpG, the two chemistries agree: Pearson r = 0.95 in the control and 0.89 under CRISPRoff, over 91 CpGs.
- The methylation *gained* at each CpG agrees as well, r = 0.92 (p = 1e-37). This is the measurement that previously came out null; the null was an artefact of the position axis, not a disagreement between methods.
- The editor footprint is reproduced by the orthogonal chemistry. The four CpGs under the CRISPRoff protospacer and PAM gain 17 percentage points by EM-seq against 94 points in their neighbours, a 5.5-fold dip, measured without nanopore.
- ZFPoff spares its own target and not CRISPRoff's. At CpG_77, inside the CRISPRoff PAM but outside the zinc-finger target, CRISPRoff adds 14 points and ZFPoff adds 96. The dip is where the protein sits, not a property of those CpGs.
- The old apparent disagreement in the control, 4.9% by EM-seq against 19.7% by nanopore, was two separate artefacts: the nanopore window includes 46 flanking CpGs that the amplicon never sees and that sit at 54% methylation, and the arrays used for that figure had been filtered to drop fully unmethylated molecules.
- The published condition percentages hold up against the raw counts: 4.89% in the control, 62.71% for CRISPRoff and 66.01% for ZFPoff, recomputed from 1,235,752 individual calls across the ten libraries.

## 1. Where the amplicon is, and how it was found

The EM-seq table gives a methylation percentage at 91 positions numbered 33 to 1450 bp inside the read. Each position is the cytosine of a CpG, so the 91 numbers carry a spacing fingerprint that occurs in only one place in the genome. The analysis slides that fingerprint along the CHM13v2.0 reference across the ROI and 9 kb either side, in both orientations, and scores each candidate offset by how many of the 91 positions land on a real CpG.

One offset scores 91 of 91. The best rival scores 12. The map is therefore derived, not assumed, and the script refuses to continue if the best offset is not a perfect match or if any rival comes close.

@@FIG:/home/michalula/code/epicme.bio/epiCode/analysis/figures/eo1_map.png@@

***Figure 1.** (A) The 137 CpGs of the nanopore window as ticks, with the 91 the amplicon covers in orange, against the CpG island, the TSS and the CRISPRoff target. (B) The score of every candidate offset in the search.*

The map was then confirmed by a second, independent route. The amplicon's own reference sequence, 1,480 bp of hg38 with every cytosine replaced by thymine in silico, sits on the shared drive beside the libraries. Applying the same conversion to the genome at the offset the fingerprint search found reproduces that sequence at 1,480 of 1,480 bases, every one of them. The amplicon is therefore hg38 chr1:207,320,569-207,322,048, and its 91 CpGs are the ones used throughout this document.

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

The four CpGs under the CRISPRoff protospacer and PAM gain far less methylation than their neighbours. That observation came from the nanopore arrays, and the obvious worry was that it reflected something about nanopore calling in a stretch the editor complex had occupied. The EM-seq readout answers that worry directly: after enzymatic conversion, methylation is a C against a T in the sequence, with no modification model and no probability threshold anywhere in the path. It sees the same dip. The two readouts do share a sequencing platform, so this is independence from the 5mC caller rather than independence from nanopore altogether, and the caller is exactly what was in question.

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

## 7. The experiment from its own counts

Everything above used the condition-level percentages. The ten libraries are also available individually, each as a table of methylated and unmethylated read counts per position, which allows three things the percentages cannot support: a check that the published numbers follow from the data, a measure of how much the assay repeats, and a comparison with nanopore in which both sides carry a depth.

| library | condition | CpG methylation | median depth | non-CpG methylation |
| --- | --- | --- | --- | --- |
| Coff_1.1 | CRISPRoff | 63.0% | 831 | 0.20% |
| Coff_1.2 | CRISPRoff | 62.4% | 828 | 0.21% |
| ZFP_1A.1 | ZFPoff | 67.3% | 2,321 | 0.22% |
| ZFP_1A.2 | ZFPoff | 67.6% | 2,046 | 0.14% |
| ZFP_3A.1 | ZFPoff | 62.9% | 1,531 | 0.09% |
| ZFP_3A.2 | ZFPoff | 65.8% | 3,304 | 0.22% |
| NT_1B.1 | control | 6.6% | 48 | 0.02% |
| NT_1B.2 | control | 3.1% | 39 | 0.04% |
| NT_3B.1 | control | 4.3% | 806 | 0.08% |
| NT_3B.2 | control | 5.2% | 1,323 | 0.09% |

*Table 3. The ten Day 35 libraries. Names read TYPE_N[tube].M, where N is the biological replicate and M the technical repeat. Non-CpG methylation is the conversion control: it should be near zero whatever the condition.*

Pooled over libraries and weighted by coverage, the control reads 4.89% (95% interval 4.80 to 4.98), CRISPRoff 62.71% and ZFPoff 66.01%. Those are the published figures to within a few hundredths of a point, so the summary numbers in circulation are sound. The per-position Fisher exact tests with Benjamini-Hochberg correction also reproduce exactly: 91 of 91 positions for CRISPRoff against control, 90 of 91 for ZFPoff against control, and 79 of 91 between the two editors.

@@FIG:/home/michalula/code/epicme.bio/epiCode/analysis/figures/eo7_libraries.png@@

***Figure 7.** (A) Coverage-weighted CpG methylation and median depth for each library. (B) Agreement between profiles of library pairs, split by whether the pair shares a tube or only a donor. (C) Non-CpG methylation, the conversion control.*

> How to read it. Panel A shows how uneven the control libraries are: the 1B pair sits at a median depth in the tens while everything else is in the hundreds or thousands, which is why the control is the weakest arm of the comparison on both platforms. Panel B is the number to keep in mind when judging any difference: repeating the measurement on the same material agrees to about 1.9 percentage points per CpG, but two parallel cultures of the same donor differ by about 5.7. Panel C is a pass: conversion failure would show up as a tall bar here and does not.

That replicate spread sets the scale for the cross-platform comparison. In the control the two platforms differ by a median of +2.4 percentage points, and 86 of 91 CpGs agree within 10 points, so the disagreement is no larger than EM-seq's own biology-to-biology variation. Under CRISPRoff the median difference is +8.0 points with 54 of 91 within 10, which is a real offset rather than noise, though still only a little larger than the replicate spread.

The nanopore side has a second CRISPRoff run at Day 35 that had been aligned and then left alone, with no processed arrays and no EM-seq counterpart, since the EM-seq round covered biological replicates 1 and 3 and this is replicate 2. Piling it up with the same parameters makes it the nanopore answer to the replicate question. At the matched CpGs the two runs read 72.0% and 70.3%, agree at r = 0.985 with a median difference of 2.1 percentage points per CpG, and the A test rather than a correlation says the same: Fisher exact on the pileup counts at each of the 91 CpGs, corrected across them, finds no CpG where the two libraries differ at a 5% false discovery rate. The footprint dip is 3.0-fold in the new run against 2.7-fold in the old one. Against EM-seq the second run reads +7.5 points, close to the first run's +9.3, so the offset between the readouts is reproducible rather than a property of one library.

Both replicates also exist as processed single-molecule arrays, at the project's usual 0.7 call threshold: 326 molecules for the first and 245 for the second, against 202 for the one Day 35 control run that serves them both. Read that way the two agree at r = 0.977 with a median difference of 6.4 percentage points, and the gain over the control is +50 and +44 points with gain profiles correlating at r = 0.978. The footprint dip measured on the gain is 3.0-fold and 3.6-fold. Note that the arrays disagree between replicates about three times as much as the pileups do, which is the filtering showing through: a statistic that drops molecules varies more between libraries than one that counts every call.

These pileups were checked against work already in the project: a modkit differential methylation run comparing the two Day 35 replicates, made in November and untouched here. Over the 284 sites the two analyses share, that run reads 74.6% and 73.9% for the two replicates against 75.2% and 73.6% here, correlating at r = 0.9961 with a median difference of 1.1 points per site. Its replicate difference is -0.7 points against -1.6 here. The remaining gap is depth, 139 calls per site there against 188 here, because that run worked from a filtered read set. Nothing in that comparison contradicts anything in this document.

Because the assay reads one strand, the nanopore pileup was also split by strand rather than summed, which tests whether the residual offset is a strand effect. It is not. At the matched CpGs the two nanopore strands agree with each other to a median of 2.8 percentage points in the control and 4.1 under CRISPRoff, with 2 CpGs differing by more than 20 points. Against EM-seq the top strand alone reads +9.8 points under CRISPRoff and the bottom strand +8.6, so comparing like with like on strand changes the gap by about a point. Hemimethylation is not the explanation, and neither is the strand convention.

@@FIG:/home/michalula/code/epicme.bio/epiCode/analysis/figures/eo8_counts.png@@

***Figure 8.** (A) EM-seq with its 95% confidence band from the pooled counts, nanopore overlaid. (B) The difference at each CpG against EM-seq's own biological replicate spread.*

> How to read it. In A the EM-seq band is narrow almost everywhere, because the amplicon is deep: where the two lines part, it is not EM-seq being uncertain. In B the grey band is how much two cultures of the same donor differ from each other. Control points sit inside it; CRISPRoff points sit mostly above it. That is the honest statement of the residual disagreement: small, systematic, and in one direction.

One more thing follows from the protocol paper, and it is about the footprint rather than the method. Christenson and colleagues profile CD55 with this same 1.43 kb amplicon and the same 91 CpGs in HEK293T cells, following CRISPRoff delivered as mRNA, and they report the same feature: methylation rises across the promoter but is depleted directly at the guide RNA site, which they attribute to the roughly 78 bp dCas9 footprint with a 20 bp strong interaction span, and which they name a glen. So the dip is now seen in two laboratories, two cell systems, two delivery routes and at two timepoints. What the data here add is the pair of readouts on one sample, the single-CpG geometry against the protospacer and PAM, and the second editor, which shows the gap tracking each editor's own site.

## 8. What moves a number, and by how much

Every claim in this project is a difference between two methylation numbers, so the question behind all of them is which differences are real. Every pair of Day 35 measurements that exists was therefore compared on one scale, percentage points per CpG over the 91 CpGs both platforms measure, and sorted by what separates the two members of the pair.

| what differs between the two measurements | pairs | median, pp | range, pp |
| --- | --- | --- | --- |
| one library, two slices | 1 | 0.7 | 0.7 to 0.7 |
| one tube, two EM-seq runs | 5 | 1.9 | 0.2 to 2.6 |
| two CRISPRoff libraries | 2 | 4.2 | 2.1 to 6.4 |
| two cultures, one donor | 8 | 5.7 | 0.2 to 12.4 |
| two chemistries | 3 | 6.0 | 2.7 to 8.1 |
| same reads, two statistics | 3 | 14.0 | 0.9 to 19.2 |
| same reads, two thresholds | 3 | 19.8 | 2.0 to 22.7 |

*Table 4. Sources of variation, smallest first. Each row is one kind of difference; the value is the median across pairs of the median difference per CpG.*

The order is the result. Splitting one sequencing run in two moves a CpG by well under a point. Repeating EM-seq on the same tube moves it by about two. Two nanopore CRISPRoff libraries differ by about four, two cultures of the same donor by about six, and the two chemistries by about six. All of that sits below what the analyst decides: changing the nanopore call threshold from 0.7 to 0.995 moves a CpG by a median of 20 points, and choosing the filtered array over the pileup by 14. The processing choices are the largest single source of variation in this dataset, larger than the biology they are used to measure.

The molecules say the same thing in a different way. In the control, 79% of the 202 molecules carry under 10% methylation and not one exceeds 50%. Under CRISPRoff, 75% of molecules in replicate 1 and 70% in replicate 2B are above 50%. Comparing the two replicate distributions rather than their means gives a Kolmogorov-Smirnov statistic of 0.113, p = 0.05: the second library has a slightly heavier tail of unedited molecules, which is where its lower mean comes from, and the difference sits at the edge of significance.

@@FIG:/home/michalula/code/epicme.bio/epiCode/analysis/figures/eo10_replicates.png@@

***Figure 10.** (A) Every pair of Day 35 measurements, grouped by what differs between them; bars are medians. (B) Methylation per molecule, as cumulative distributions. (C) The three CRISPRoff measurements of the same locus.*

> How to read it. In A, lower is more reproducible. The two rightmost groups are not experiments at all, they are decisions made at the keyboard, and they dominate. That is the practical message of this document: state the threshold and the statistic, and treat a per-CpG difference under about six points as within the noise of the experiment unless it survives both replicate levels. B shows why the control's mean is not a weak version of the edited one: the distributions barely overlap, and the editing is close to all-or-nothing per molecule. C is the reassurance that the three measurements trace the same curve.

Two gaps in the design are visible from this table rather than argued. Nanopore has no second control library, because the Day 35 control is one sample sequenced in parts, and EM-seq has no second CRISPRoff culture, because that round covered biological replicates 1 and 3. Each platform is therefore blind to one arm, and the biological spread quoted above comes from the control and ZFPoff pairs on one side and the CRISPRoff pair on the other.

## 9. Which threshold, and what the earlier days look like

Two questions the project has to answer before any of these numbers go into a paper. Which nanopore threshold should be quoted when the comparison is against EM-seq, and does Day 35 say anything Day 6 did not.

The threshold can be decided rather than argued, because EM-seq is an outside standard. Each nanopore variant was compared to it at the 91 shared CpGs.

| condition | nanopore variant | bias, pp | r | median difference, pp | calls discarded |
| --- | --- | --- | --- | --- | --- |
| control | filtered array 0.7 | +1.5 | 0.966 | 1.8 | - |
| control | filtered array 0.995 | -1.8 | 0.958 | 0.3 | - |
| control | pileup 0.7 | +3.6 | 0.953 | 2.7 | 5% |
| control | pileup 0.995 | +1.9 | 0.945 | 0.4 | 46% |
| control | pileup unfiltered | +5.2 | 0.944 | 4.1 | 0% |
| CRISPRoff | filtered array 0.7 | -7.1 | 0.909 | 9.0 | - |
| CRISPRoff | filtered array 0.995 | -31.5 | 0.776 | 30.6 | - |
| CRISPRoff | pileup 0.7 | +9.3 | 0.893 | 8.1 | 7% |
| CRISPRoff | pileup 0.995 | +15.1 | 0.861 | 13.6 | 51% |
| CRISPRoff | pileup unfiltered | +8.2 | 0.896 | 7.8 | 0% |

*Table 5. Each nanopore variant against EM-seq at Day 35. Bias is nanopore minus EM-seq. The last column is how many calls the threshold throws away, for the pileups.*

In the control the two thresholds are interchangeable, because almost nothing is methylated and almost every call is confident. The edited condition decides it. At 0.995 the filtered array falls 31 points below EM-seq while the pileup rises 15 points above it, and the pileup gets there by discarding 51% of its calls. The two statistics fail in opposite directions at the strict threshold, which is the signature of a threshold that is doing the deciding rather than the data: an ambiguous call counted as unmethylated drags the array down, and the same call discarded leaves the pileup enriched for confident methylation.

At 0.7 both land within ten points of EM-seq, the pileup +9.3 and the array -7.1, and the correlations are the highest of any variant. So: **quote 0.7 for anything compared against EM-seq or against absolute methylation**. The 0.995 arrays remain reasonable where the question is about patterns within a molecule and only confident calls should count, but their levels are not comparable to another assay's.

On time, the control does not move: 18.9% at Day 6, 18.6% at Day 28 and 19.7% at Day 35, with the Day 6 and Day 35 profiles correlating at r = 0.971. The edited condition climbs: the gain over control is +32 points at Day 6, +43 at Day 28 and +50 at Day 35. The shape is already fixed at Day 6: the two gain profiles correlate at r = 0.954 and differ by a near-constant +18 points. Methylation does not move to new CpGs between six days and five weeks; the same CpGs get more of it.

One thing does change, and it is the footprint. The dip at the editor site is 5.1-fold at Day 6, 4.2-fold at Day 28 and 3.0-fold at Day 35. The gap the editor leaves behind slowly fills in, which is what maintenance methylation would be expected to do once the editor is gone.

@@FIG:/home/michalula/code/epicme.bio/epiCode/analysis/figures/eo11_days_thresholds.png@@

***Figure 11.** (A) Each nanopore variant's distance from EM-seq at Day 35. (B) The gain over control along the locus at Day 6 and Day 35, with the EM-seq gain for comparison; shading marks the protospacer and PAM. (C) The same two gains, one point per CpG.*

> How to read it. In A, bars near zero agree with EM-seq; the long bar is the 0.995 array, which is the variant to avoid for absolute levels. In B the two nanopore curves run parallel, Day 35 above Day 6 almost everywhere, and both dip at the shaded editor site. C says the same thing: the points sit on a line parallel to equality, shifted up, rather than scattering. Day 28 is omitted from the profiles because it has 12 edited and 24 control molecules, enough for a level and not for a per-CpG curve.

Two cautions, one of them now settled. Day 28's numbers rest on a dozen molecules. And Day 6 is a different donor: the genotypes in the window say so, two positions homozygous at Day 6 on thousands of reads and heterozygous in every later library, and the lab record confirms that Day 6 is one donor while Day 28 and Day 35 are a second. The Day 6 to Day 35 comparison therefore crosses people, and the agreement between them is a reproducibility result rather than a time course. Everything in this document that compares EM-seq with nanopore is unaffected, because all of those libraries come from the Day 35 donor.

## 10. The same locus, in the protocol paper

The protocol paper profiles CD55 too, in HEK293T cells, after CRISPRoff delivered as mRNA, over a time course from 4 to 72 hours. Two questions follow. Is it the same target? And does methylation land on the same CpGs in a cell line within three days as it does in primary T cells after five weeks?

The first is settled exactly. Their figure labels CpG positions as distances from their guide, and those labels fall on our CpG coordinates at exactly one offset, 23 of 23 against 6 for the nearest rival, every 4th CpG starting at CpG_20. That offset puts their guide at TSS+43, hg38 chr1:207,321,721, which is the centre of the protospacer our own editor uses. Same site, same amplicon, same 91 CpGs.

The second needs their per-CpG values, which the preprint publishes only as a heatmap. Those values were therefore read back out of the figure: the colour bar was calibrated from its own tick marks and each cell converted by nearest colour. Every number from their side below is an estimate off a published picture, good to a few percentage points and no better, while ours come from counts.

On that footing the two profiles agree in shape: across the 91 shared CpGs, their 72 hour profile against our Day 35 EM-seq gives r = 0.58 (p = 1e-09), and against our nanopore pileup r = 0.57. The untreated profiles agree a little better, r = 0.71, which is the unedited promoter looking the same in both cell types. Levels differ as expected for three days against five weeks: their 72 hour mean is 46% against our 63%.

The footprint matches closely. Measured the same way on the same CpGs, the dip is 5.7-fold in their data and 5.5-fold in ours, and the single least methylated CpG in that stretch is CpG_74 for them and CpG_77 for us, both inside the protospacer and PAM. A feature that survives a different cell type, a different delivery and a twelvefold difference in elapsed time is a property of the editor, not of either experiment.

@@FIG:/home/michalula/code/epicme.bio/epiCode/analysis/figures/eo9_lemon_preprint.png@@

***Figure 9.** (A) The two CRISPRoff profiles on the same 91 CpGs; shading marks the protospacer and PAM. (B) The same data as a scatter, one point per CpG. (C) Their time course, split by distance from the guide.*

> How to read it. In A the two lines are different experiments, so their levels need not match; what matters is that peaks and troughs fall at the same CpGs, including the narrow gap at the editor site. B puts a number on that. C is the part our data cannot show: methylation appears first within 200 bp of the guide, reaching 19% there at 12 hours against 7% further out, and the gap narrows to 51% against 42% by 72 hours as it spreads outward.

## 11. What this changes in the manuscript

- The Results sentence that calls the CpG 20 to 110 range the EM-seq amplicon can now cite a derived coordinate map instead of an assumption, with the hg38 interval.
- Figure 5L can carry the per-CpG comparison rather than four global bars, and the gain-versus-gain panel is a stronger orthogonal validation than any pair of averages.
- The open item 'EM-seq's 91 positions have never been coordinate-mapped to the 137 nanopore CpGs' is closed, and with it the claim in the earlier write-up that the cross-platform correlation is essentially zero. That claim should be withdrawn explicitly, since it was published on the project page.
- Cite Christenson and colleagues for the protocol and, separately, for their own observation of the depletion at the guide site in CD55 and CLTA. The manuscript should present our footprint result as the one with two readouts and two editors, not as the first report of the feature.
- The footprint result gains a conversion-based readout and a second editor as controls, which answers the reviewer question about the 5mC caller. State the shared platform rather than claiming full platform independence.
- The Results text calls the EM-seq arm deep short-read coverage. It is not short read. It is enzymatic conversion followed by targeted nanopore sequencing of the amplicon, 38,036 reads over the ten libraries, median read length in the hundreds of bases. The sentence needs rewriting and the protocol needs its citation.
- The amplicon length in the text is wrong. The product is 1,480 bp including both primers, hg38 chr1:207,320,569-207,322,048, with 1,430 bp between them, which is the 1.43 kb the oligo table quotes. Neither figure is 1,341 bp.
- The replicate structure is worth stating in the methods: technical repeats of the same tube agree to 1.9 percentage points per CpG, parallel cultures of the same donor to 5.7. Any cross-platform or cross-editor difference smaller than that is not interpretable.
- Nanopore percentages quoted against EM-seq should come from a pileup with a stated threshold, not from the filtered arrays. The arrays remain the right input for the single-molecule analyses, where the question is about patterns within a read.

## 12. What this does not settle

- ZFPoff has no nanopore counterpart in T cells at Day 35, so the second editor appears in EM-seq alone. The ZFPoff primary T-cell material is in the freezer.
- The CRISPRoff level differs by 9 points between the two readouts at these CpGs. Candidate causes, none tested here: PCR bias in the amplified, converted template, incomplete conversion in the other direction, the 0.7 threshold on the direct 5mC calls, and the fact that the direct readout sees whole native molecules while the amplicon samples 1.4 kb of them.
- Both readouts of ours are nanopore, and so is the protocol paper's. A comparison against a short-read method at this locus would still be worth having; the protocol paper did that in Jurkat cells against whole-genome EM-seq, not in primary T cells.
- The two readouts share a sequencing platform. Error modes of the pore and the basecaller at the level of sequence, such as homopolymer slippage, are common to both and cannot be excluded by this comparison. What the comparison does exclude is the 5mC modification model, which the converted readout never uses.
- There is one Day 35 control run, shared by both CRISPRoff replicates, so the two estimates of the gain over control are not independent on the control side. The second replicate also has no EM-seq partner, since the EM-seq round covered biological replicates 1 and 3.
- The control nanopore libraries are shallow, around 200 molecules, and the EM-seq control libraries are the uneven ones, so the control comparison rests on the thinnest data on both sides.

## 13. How it was done

Nanopore reads for both conditions were piled up over chr1:206,583,000-206,590,000 of CHM13v2.0 with modkit 0.5.1, restricted to CpG motifs, strands combined, with an explicit 0.7 call threshold so that both samples are filtered by the same rule rather than by a threshold estimated separately from each. A second pileup with no filtering is kept as a sensitivity check. Coordinates were converted to hg38 with the constant 734,704 offset that holds at both ends of all 137 CpGs.

Depth at the matched CpGs is a median of 233 calls in the control and 392 under CRISPRoff, from 202 and 326 molecules in the filtered arrays. As a provenance check, the 137-value nanopore profiles published on the project page were reproduced from those arrays to within 0.005 percentage points, confirming which files the page was built from.

The EM-seq side is LEMONmethyl-seq, the targeted long-read protocol of Christenson and colleagues, named for locus-enriched mapping of nucleotide methylation. Genomic DNA is converted with the NEBNext enzymatic methyl-seq conversion module, 200 ng of input with formamide denaturation: a TET enzyme oxidises 5-methylcytosine so that it survives, then APOBEC deaminates every unprotected cytosine to uracil. The CD55 promoter is then amplified from that converted template with KeyPo SE, a polymerase chosen in the paper for reading uracil-containing templates, at an annealing temperature of 60 degrees for 35 cycles. The primers were designed on converted sequence with MethPrimer and carry no cytosine on the strand each primes: forward TGGGTTGATGGGTGTAGTAAATTAT, reverse ACACAACAAAAACCCCAAATACTAA. The product is sequenced on nanopore. The optional restriction digest before conversion, which the paper reports as a way to raise PCR yield, was not used for these libraries. Ten were barcoded and run together: three conditions, biological replicates 1 and 3, two technical repeats each, except CRISPRoff which has one tube.

Two properties of that protocol matter for reading the comparison. Methylation is recorded as a base, so nothing in the EM-seq path uses a modification model or a probability threshold; the paper bounds the resulting error with unmethylated lambda DNA, at a false positive rate of 0.057% with no difference between CpG and non-CpG contexts. And a single primer pair reads a single converted strand, which the authors list as a limitation of the method, so these percentages are top-strand only.

The product is 1,480 bp including both 25-base primers and 1,430 bp between them. Reads were aligned with the minimap2 nanopore preset, as the protocol specifies, against the amplicon with every cytosine replaced by thymine, so a read still carrying C at a CpG counts as methylated there and a T counts as unmethylated. The ten libraries hold 38,036 aligned reads, of which 8% span 1,400 bases or more; most reads therefore cover part of the amplicon, and depth at a given CpG comes from many partly overlapping molecules.

Condition-level figures are pooled across libraries and weighted by coverage; confidence intervals are Wilson intervals on the pooled counts; per-position tests are Fisher exact with Benjamini-Hochberg correction across the 91 positions.

The nanopore arrays quoted as floor estimates come from **epiCausality/epiCode/analyze_ont_data/T2T_v2.0_mapped/T_cells/day_35/**, which holds the Day 35 control and both CRISPRoff replicates processed the same way, at mC 0.7 and mC 0.995 under filterMode10_NoFullyUnmeth. Only the 0.7 pair is used here. The copy of replicate 1 in this repository is identical to that one, checked value by value. One trap for anyone choosing files by name: the arrays under the control's **part1_21h_sequenced** and **part1_37h_sequenced** folders are named as if they were CRISPRoff, but they hold control data, correlating with the merged control at r = 0.999 and sitting 39 points below CRISPRoff.

The comparison with the protocol paper reads their published heatmap: the figure page is extracted from the PDF as an image, the colour bar calibrated from its tick marks, and each cell converted to a percentage by nearest colour, in **compare_lemon_preprint.py**. The decoded table is kept beside the facts file so the reading can be checked.

The analysis is **epiCode/analysis/emseq_ont_coordinates.py** and **emseq_libraries.py**, the figures **emseq_ont_figures.py** and this document **emseq_ont_report.py**. Outputs, including a one-row-per-CpG table that holds every number used here, are in **epiCode/analysis/data/emseq_ont/**.

## 14. Terms used here

**EM-seq.** Enzymatic methyl sequencing. Two enzymes, a TET and a deaminase, convert unmethylated cytosine to uracil and so to thymine, while 5-methylcytosine is protected and still reads as C. Methylation therefore becomes a difference in sequence, countable from reads, with no modification model involved. It replaces the bisulfite step with an enzymatic one, which is gentler on the DNA.

**Targeted long-read, in this experiment.** The converted DNA here was not sequenced on a short-read instrument. The CD55 promoter was amplified from converted DNA with a primer pair designed to contain no cytosine, and the product was sequenced on nanopore, the protocol of Christenson and colleagues. The alignments say so plainly: the reads carry nanopore identifiers and were mapped with the minimap2 nanopore preset onto a reference that is the amplicon with every cytosine replaced by thymine.

**Nanopore pileup.** Nanopore reads the native molecule and a model calls 5mC directly from the current trace. A pileup counts, at each CpG, how many reads were called methylated and how many canonical, giving a fraction comparable to EM-seq's.

**Call threshold.** The model reports a probability, not a verdict. A 0.7 threshold keeps calls where the winning option has at least that probability and discards the rest, so the fraction is computed over confident calls only. Raising the threshold cleans the data and shrinks the denominator.

**Floor estimate.** A percentage computed from arrays that record only confident methylated calls, counting everything else as unmethylated. It can only understate methylation, and it understates it least where methylation is high, so it compresses differences. When the array has also been filtered to remove fully unmethylated molecules, the floor estimate becomes an overestimate in near-zero conditions.

**Percentage point, pp.** The unit of a difference between two percentages. A move from 5% to 63% is 58 percentage points, not 58 percent.

**Bland-Altman.** A plot of the difference between two measurements against their mean, used when neither method is a gold standard. It separates a constant offset between methods from scatter, which a correlation coefficient cannot do.

**Protospacer, PAM and footprint.** The protospacer is the 20 bp the guide RNA pairs with; the PAM is the three bases the Cas protein needs next to it. Together they are the stretch the editor complex physically covers, which is where the methyltransferase cannot reach the DNA.

**CRISPRoff and ZFPoff.** Two fusion proteins that write methylation. CRISPRoff is targeted by a guide RNA and dead Cas9; ZFPoff is targeted by an engineered zinc-finger protein with no guide RNA. Here their targets overlap by 14 of 20 bp, which is what makes them a control for each other.

## References

Christenson AE, Divekar NS, Lubin JP, Palma LG, Colias PJ, Pattali RK, Xu D, Hubbard A, Lin K, Phan NT, Moreno BD, Chasins SE, Liu SJ, Nunez JK. LEMONmethyl-seq: targeted long-read DNA methylation profiling reveals dynamics of CRISPR epigenome editing and endogenous DNA methylation patterns. *bioRxiv*, 25 February 2026. doi:10.64898/2026.02.24.707761. The protocol followed for the EM-seq arm here, and an independent report of the depletion at the guide site.

Vaisvila R, Ponnaluri VKC, Sun Z, et al. Enzymatic methyl sequencing detects DNA methylation at single-base resolution from picograms of DNA. *Genome Research* 2021; 31(7): 1280-1289. doi:10.1101/gr.266551.120

Simpson JT, Workman RE, Zuzarte PC, et al. Detecting DNA cytosine methylation using nanopore sequencing. *Nature Methods* 2017; 14(4): 407-410. doi:10.1038/nmeth.4184

Nurk S, Koren S, Rhie A, et al. The complete sequence of a human genome. *Science* 2022; 376(6588): 44-53. doi:10.1126/science.abj6987

Nunez JK, Chen J, Pommier GC, et al. Genome-wide programmable transcriptional memory by CRISPR-based epigenome editing. *Cell* 2021; 184(9): 2503-2519.e17. doi:10.1016/j.cell.2021.03.025

Bland JM, Altman DG. Statistical methods for assessing agreement between two methods of clinical measurement. *The Lancet* 1986; 327(8476): 307-310. doi:10.1016/S0140-6736(86)90837-8

Oxford Nanopore Technologies. modkit, version 0.5.1. https://github.com/nanoporetech/modkit
