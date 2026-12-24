# Single-molecule readout of targeted DNA methylation at the human CD55 promoter

*Two epigenome editors, two cell systems, and a methylation fingerprint legible on one DNA molecule*

Michal Rozenwald · UC Berkeley · Streets & Urnov labs · Draft · 23 December 2026 · not for circulation

## Abstract

Targeted DNA methylation silences genes without changing their sequence, but what is actually written at a locus — which CpGs, on which molecules, and for how long — is usually read as a population average. We applied programmable epigenetic silencing to the human *CD55* promoter and read the result at single-molecule resolution with targeted Oxford Nanopore sequencing of a 6,361 bp region of interest containing 137 CpGs.

In primary human T cells, CRISPRoff raised methylation across the region at Day 6 and Day 35 after electroporation, in two donors. The 137-CpG profile of one DNA molecule was sufficient to classify that molecule as edited or unedited: six unrelated model families reached 87.1–98.0% held-out accuracy. Enzymatic methyl sequencing of the same donor and day confirmed the result with a different chemistry (62.7% for CRISPRoff and 66.0% for ZFPoff, against 4.9% for the non-targeting control). In K562 cells sorted on surface CD55 after ZFPoff, the high- and low-methylation fractions differed at 117 of 137 CpGs, and the per-CpG difference correlated with the independent T-cell CRISPRoff difference (Pearson r = 0.819).

Two results follow from reading single molecules rather than averages. First, the differential signal is positional: it peaks 58–84 bp downstream of the transcription start site, immediately beyond a measured protection footprint in which the CpGs under the protospacer and PAM gain about 5-fold less methylation than their neighbours, a dip present in all 18 ways of counting the reads that we tested. Second, methylation state is coupled along one molecule only at short range — the distance-dependent correlation halves within 38–75 bp and is gone by about 1 kb — while correlation beyond that is explained entirely by a molecule's overall methylation load.

**Keywords:** epigenome editing, CRISPRoff, ZFPoff, DNA methylation, nanopore sequencing, single-molecule, CD55

## Introduction

The human genome carries about 3.3 billion base pairs, but only a small fraction of it — on the order of three million regulatory elements — decides when, where and how strongly each gene is transcribed. DNA methylation at CpG dinucleotides is one of the marks that translates one sequence into many cell states, and the rules by which it does so are still only partly known.

Programmable epigenetic silencing made the mark writable. CRISPRoff fuses a KRAB repressor domain and a DNMT3A/3L methyltransferase module to catalytically dead Cas9, so a single guide RNA directs de novo CpG methylation and heritable silencing to a chosen locus without cutting DNA (Nuñez et al., 2021). The zinc-finger variant used here, ZFPoff, delivers the same KRAB and DNMT domains with an engineered zinc-finger protein instead of dCas9 and a guide, so the two tools write the same chemistry from different physical footprints.

What has remained harder is reading what was written. Bisulfite and enzymatic short-read methods give deep, accurate per-position frequencies, but they average over the population: a locus at 40% methylation may be 40% methylated on every molecule, or fully methylated on 40% of molecules, and the two are mechanistically different. Nanopore sequencing calls methylation and sequence on the same native molecule, so the joint pattern along one chromosome survives into the data (Simpson et al., 2017). That is the measurement a silencing experiment needs, because silencing is a switch and switches are per-molecule events.

We took *CD55* (decay-accelerating factor, DAF) as the model locus. *CD55* encodes a GPI-anchored complement regulator that accelerates the decay of C3 and C5 convertases on the cell surface, and it is not a passenger in the cells we edit: in CD4+ T cells, CD55 sets the gain of autocrine C3a/C5a receptor signalling, and KLF4, its principal described activator, falls together with *CD55* mRNA on activation (An et al., 2024). Its promoter is a CpG island with mapped KLF/CACCC and CRE elements, which makes it a locus where a methylation profile can be read against known regulatory architecture rather than against empty sequence.

Here we report the result of writing methylation at *CD55* with two editors, in two cell systems, and reading it at single-molecule resolution. We ask in turn whether targeted methylation appears across the region and persists; whether the per-molecule profile identifies an edited molecule on its own, and how far the mark is coupled along one molecule; whether an orthogonal chemistry on the same material agrees; and whether the spatial shape of the mark is explained by the editor's own geometry and by which proteins already occupy the DNA.

## Results

### The write-read-learn framework silences CD55 in more than 90% of primary human T cells

To investigate the relationship between DNA methylation and gene expression, we developed the write-read-learn experimental framework, the outline of which is shown in Fig 1A. The first step introduces an artificial epigenetic perturbation with a CRISPRoff or ZFPoff silencer, which writes new epi-alleles. The second captures CpG methylation at single-molecule and single-base resolution with Cas9-targeted Oxford Nanopore sequencing, which reads the resulting signature. The third applies computational models to the methylation landscape across transcriptional states, which learns the features of the perturbation. Holding the gene and the cell type fixed keeps biological and technical variability low enough that a methylation state can be tied to a gene state directly, so we selected one model surface-marker gene, *CD55*, and one cell type, primary human T cells from a single healthy donor [fill: CD55 description and why this gene].

As shown in Fig 1C, cells treated with CRISPRoff, but not untreated cells, exhibited a marked change in CD55 abundance measured by flow cytometry; Fig 1B gives the construct, a Dnmt3A/L-dCas9-BFP-KRAB fusion. Over 90% of edited primary T cells lost surface CD55 relative to the untreated control (Fig 1C, compare the two histograms). This is consistent with the literature, in which *CD55* is highly expressed across immune cell types, and with the strong CD55 signal our own untreated T cells carry.

Taken together, these data demonstrate that a single delivery of CRISPRoff silences *CD55* at the protein level in the large majority of primary human T cells. Having established highly efficient epi-silencing, we next set out to determine and quantify the epigenomic signature of individual endogenous and artificially altered chromosomes.

@@FIG:/home/michalula/code/epicme.bio/manuscript/figures_experimental/mf1_framework_construct_facs.png@@

*Figure 1. The epiCme write-read-learn framework and efficient CD55 silencing. (A) The pipeline: a donor gives primary T cells, the cells are edited with epi-silencing machinery (write), the DNA is sequenced together with its methylation marks (read), and the CpG patterns of unedited and silenced cells are modelled (learn). (B) The CRISPRoff construct, Dnmt3A/L-dCas9-BFP-KRAB. (C) Flow cytometry of unedited against CRISPRoff-treated primary T cells at Day 6 post-electroporation, stained for surface CD55.*

> Two things in this figure still need Michal. The exact percentage inside each flow gate is not printed on the panel, so the manuscript says 'over 90%' rather than a number. And the colour coding is inconsistent with Fig 4B: here blue is untreated and red is CRISPRoff, there red is untreated and green is CRISPRoff.

### Cas9-targeted nanopore sequencing reads every CpG of the CD55 region on each individual DNA molecule

Having established that the editor works, we next set out to determine whether the methylation it writes can be read at the resolution of one chromosome rather than one population. To that end we applied nanopore Cas9-targeted sequencing (nCATS), in which Cas9 ribonucleoproteins cut either side of the locus so that adapters ligate preferentially to the region of interest, giving deep coverage of *CD55* without whole-genome sequencing and without amplification, so that 5mC is retained on the native strand (Fig 2A). As shown in Fig 2B, coverage over the locus is far above the genomic background in both the silenced and the unedited library.

The reads were then reduced to the quantity the rest of this work uses: one row per molecule, one column per CpG, 137 columns, no binning and no averaging (Fig 2C). Because every molecule is mapped to the same reference, the full base sequence is not needed for the methylation analysis, and the dataset becomes a matrix of 853 unedited and 853 silenced molecules. The encoding matters for every percentage reported below: a confident methylated call is stored as 1, and everything else, confidently unmethylated and no-call alike, is stored as missing.

@@FIG:/home/michalula/code/epicme.bio/manuscript/figures_experimental/mf2_ncats_coverage_matrix.png@@

*Figure 2A-C. Targeted nanopore sequencing of the CD55 locus. (A) The nCATS workflow, from Cas9 cutting and adapter ligation through the flow cell to basecalling with methylation. (B) Browser view of real CD55 coverage in CRISPRoff-silenced against unedited primary T cells. (C) The extracted single-molecule CpG matrix that the analysis uses, 853 unedited and 853 silenced molecules by 137 CpGs.*

Having established that a molecule can be classified, we next set out to determine how far along one molecule the methylation state stays correlated. To that end, we computed the correlation between every pair of CpGs across molecules within a group, binned those pairs by the genomic distance separating them, and compared the result with a null in which each molecule's own values are shuffled across positions — preserving that molecule's total methylation load and destroying only position. That comparison is the point: a molecule that is globally methylated makes every pair correlate regardless of distance, so only the excess over this null is distance-dependent coupling. Because a CpG never called methylated in a group has no variance there, groups are compared on the 59 CpGs that vary in all of them.

The result, shown in Fig 2D, demonstrates that the coupling is short-range. The excess over the load-only null falls by half within 38 to 75 bp in every group, and by 800–1,600 bp it is indistinguishable from zero in five of the six groups (−0.005 to +0.009). The exception is the K562 CD55-LOW fraction, which retains an excess of +0.063 at that range. The short-range excess is itself about twice as large in the three low-methylation groups (0.166–0.296) as in the three edited or high-methylation groups (0.106–0.114).

We read this as sparse endogenous methylation being tightly clustered, and targeted methylation being written broadly enough to dilute that local clustering rather than to extend it. The measurement is possible only on long single molecules: a bulk assay reports each position's frequency and discards the pairing between positions on the same DNA strand, which is exactly the quantity plotted here.

@@FIG:/home/michalula/code/epicme.bio/epiCode/analysis/figures/fig2d_comethylation.png@@

*Figure 2D. Co-methylation along single molecules across the CD55 region of interest. Left: the observed mean pairwise correlation between two CpGs on the same molecule against the genomic distance separating them, with each group's load-only null as a dotted floor. Right: the excess over that null — the part that depends on distance rather than on how methylated the molecule is overall. Blue marks low-methylation groups and orange high-methylation groups; the dataset is carried by line style and marker, never by colour alone.*

Taken together, these data demonstrate that the methylation written at *CD55* is deposited across roughly a kilobase but coupled along any one chromosome only over tens of base pairs, a separation of two length scales that a bulk assay cannot make because it discards the pairing between positions on the same strand.

### CRISPRoff deposits methylation across the CD55 region of interest in primary human T cells, and the mark is present 35 days after delivery

To determine whether programmable epigenetic silencing writes a methylation pattern at *CD55* that is visible on individual DNA molecules, we performed the experiment outlined in Fig 1A. Primary human T cells from one donor were electroporated with CRISPRoff targeting the *CD55* promoter, or left unedited, cultured in parallel, and harvested 6 days later; a second donor was harvested 35 days after electroporation. Genomic DNA from each group was sequenced with targeted Oxford Nanopore sequencing over a 6,361 bp region of interest spanning the *CD55* promoter and transcription start site (hg38 chr1:207,318,092–207,324,452; 137 CpGs), and 5mC was called per molecule and per CpG at two confidence thresholds. As shown in Fig 3D, CRISPRoff-treated cells, but not unedited cells, exhibited a marked rise in the fraction of CpG×molecule positions carrying a confident methylated call, at both timepoints and at both thresholds.

Because these arrays encode a confident methylated call as 1 and everything else — confidently unmethylated and no-call alike — as missing, every percentage reported from them is a floor estimate rather than a per-site frequency. We treated the nanopore percentages as a lower bound throughout and resolved the absolute scale with an orthogonal chemistry below.

Having established that the mark appears, we next set out to determine whether it is distributed uniformly along the locus or concentrated at particular positions. To that end, we plotted the per-CpG methylated fraction for each group at native resolution rather than as a regional mean (Fig 3E). The result demonstrates that the profile is not flat: individual CpGs moved from near zero to strong methylation while neighbours 30 bp away barely moved, and the same uneven shape recurred in both donors.

Taken together, these data demonstrate that CRISPRoff writes a positionally structured methylation pattern across the *CD55* region of interest in primary human T cells, and that this pattern is still present 35 days after a single delivery.

> The two timepoints come from two different donors, so time since electroporation and donor identity are confounded in this design, and no statement about kinetics can be made from the comparison alone.

@@FIG:/home/michalula/code/epicme.bio/manuscript/figures_experimental/mf3_day6_differential_fractions.png@@

*Figure 3A-B. The Day 6 methylation footprint. (A) Differential methylation, CRISPRoff minus unedited, across chr1:206,583,354-206,589,854 in T2T coordinates, which is chr1:207,318,058-207,324,558 in hg38. (B) Per-CpG methylated fraction for CRISPRoff and unedited primary T cells at Day 6, filtered at a 0.995 call threshold, all 137 CpGs.*

@@FIG:/home/michalula/code/epicme.bio/epiCode/analysis/figures/fig1_tcells.png@@

*Figure 3C-H. Per-CpG statistics behind the Day 6 footprint, extending panels A-B. CRISPRoff writes a positionally structured methylation pattern across the CD55 region of interest in primary human T cells. (C) The sequenced region in genomic coordinates: all 137 CpGs, the published KLF/CACCC elements, and the editor target with its verified PAM. (D) Share of CpG x molecule positions carrying a confident methylated call, per group, at both calling thresholds. A floor estimate, not a per-site frequency. (E) The same data at native resolution, one point per CpG, never binned. (F) One row per sequenced molecule, sorted by methylation density; black is a confident methylated call and white is no call, which is not the same as unmethylated. (G, H) The per-molecule methylation load, which distinguishes graded methylation on every molecule from switch-like methylation on a subset.*

Having established that an edited population carries more methylation than an unedited one, we next set out to determine whether the information is sufficient at the level of one molecule — the question a population average cannot answer. To that end, we treated each sequenced molecule as one observation with 137 binary features, balanced the two classes by downsampling the larger group, split the molecules 75/25 into training and held-out test sets, and trained six model families to predict the condition of a molecule from its methylation profile alone (Fig 3I).

The result is shown in Fig 3J and demonstrates that single molecules are separable. Every model exceeded the 50% chance level at both timepoints and both calling thresholds. At Day 6, where balancing leaves 564 molecules in the held-out set, accuracies ran from 87.1% (a single decision tree) to 94.2% (gradient boosting), with the L1-penalised logistic regression at 90.6% and 93.7% at the two thresholds. At Day 35 the held-out set is only 101 molecules and every model scored higher, 92.1% to 98.0% — a difference we read as the smaller sample flattering the estimate rather than as better separability. The convergence of tree ensembles and a sparse linear model on the same answer is more informative than any single accuracy, because it is harder for unrelated algorithms to overfit a dataset in the same way than for one flexible model to do so alone.

The sparse model also says where the information is. Its L1 penalty discards 75 of the 137 CpGs outright, and the 62 it keeps are not spread evenly: the largest coefficients sit within roughly 500 bp of the transcription start site, around and just beyond the editor footprint (Fig 3K).

| Model family | Day 6 · 0.7 | Day 6 · 0.995 | Day 35 · 0.7 | Day 35 · 0.995 |
| --- | --- | --- | --- | --- |
| Logistic regression | 93.8 | 91.8 | 98.0 | 97.0 |
| Sparse logistic regression (L1) | 93.7 | 90.6 | 98.0 | 95.0 |
| Decision tree | 90.0 | 87.1 | 92.1 | 93.1 |
| Random forest | 93.0 | 92.0 | 97.0 | 98.0 |
| Gradient boosting | 94.2 | 91.0 | 95.0 | 96.0 |
| Neural network (MLP) | 91.9 | 92.5 | 97.0 | 98.0 |

*Table 1. Held-out accuracy, per cent, for six model families predicting whether one sequenced molecule came from an edited or an unedited population, from its 137-CpG profile alone. Classes are balanced by downsampling before a 75/25 split, so chance is 50%. The two columns per timepoint are the two 5mC calling thresholds. The held-out set is 564 molecules at Day 6 and 101 at Day 35, which is why the Day 35 column reads higher. Values are read from facts_manuscript_figures.json at build time.*

@@FIG:/home/michalula/code/epicme.bio/epiCode/analysis/figures/fig2_singlemolecule.png@@

*Figure 3I-K. A single molecule's methylation profile identifies it as edited or unedited. (I) Each sequenced molecule is one observation with 137 binary features; classes are balanced by downsampling before a 75/25 split, so chance accuracy is 50%. (J) Held-out test accuracy for six model families at two timepoints and two calling thresholds, with the balanced test-set size given per series. (K) Coefficients retained by the L1-penalised logistic regression, placed at each CpG's genomic position; grey band marks the editor footprint.*

Taken together, these data demonstrate that CRISPRoff silencing leaves a methylation fingerprint at *CD55* that is written unevenly along the locus, that the uneven shape recurs in two donors, and that it is legible from the 137 CpGs of a single DNA molecule well enough for six unrelated model families to agree on the call.

### The written mark and the loss of surface CD55 both persist for 35 days and two restimulations

Having established the signature at a single timepoint, we next set out to determine whether it decays. To that end, primary T cells were followed for five weeks after one electroporation, with flow cytometry at Days 6, 11, 14, 19 before and after restimulation, and 35, and with targeted nanopore sequencing at Days 0, 6, 28 and 35 (Fig 4A). As shown in Fig 4B, CRISPRoff-treated cells stayed CD55-negative at every timepoint while untreated cells stayed positive, and two rounds of restimulation did not restore expression.

The single-molecule reads tell the same story at base resolution (Fig 4C), and the per-CpG footprints at Days 6, 28 and 35 are close to superimposable (Fig 4D): the positions that gain methylation early are the positions that still carry it five weeks later. The Day 35 minus Day 6 difference is small and mostly positive across the window at both calling thresholds, so the pattern consolidates slightly rather than eroding.

@@FIG:/home/michalula/code/epicme.bio/manuscript/figures_experimental/mf4abc_timecourse_facs_browser.png@@

*Figure 4A-C. The 35-day time course. (A) Schematic of the experiment [placeholder in the source draft; artwork still to be made]. (B) Flow cytometry of untreated against CRISPRoff-treated primary T cells at Days 6, 11, 14, 19 non-restimulated, 19 restimulated and 35. (C) Single-read CpG methylation browser plots for unedited cells and for CRISPRoff-silenced cells at Days 6 and 35 post-electroporation.*

@@FIG:/home/michalula/code/epicme.bio/manuscript/figures_experimental/mf4de_timecourse_footprints.png@@

*Figure 4D-E. (D) Per-CpG methylated fraction in CRISPRoff T cells at Days 6, 28 and 35 at a 70% call threshold, above the Day 35 minus Day 6 difference at 70% and at 99.5%. (E) Statistical analysis [placeholder in the source draft]. The Fisher exact tests with Benjamini-Hochberg correction that belong in this slot are already computed and are shown in Fig 3G; they need re-running per timepoint before this panel can be drawn.*

> Two panels of this figure do not exist yet. Panel A is a blue placeholder box reading 'Schematic of experiment', and panel E is a blue box reading 'Statistical analysis'. Panel F of the plan, Day 35 replicate 1 against replicate 2 from the same donor, has no artwork and no analysis in this repository.

Taken together, these data demonstrate that a single delivery of CRISPRoff produces a methylation pattern at *CD55* that is stable in both position and magnitude over 35 days and across two restimulations, and that silencing of the surface protein tracks it throughout.

### In K562 cells sorted on surface CD55 after ZFPoff, promoter methylation separates the fractions, and the per-CpG pattern reproduces the independent T-cell result

Our results so far rest on one editor in one cell type. We next set out to determine whether the same locus responds the same way to a different protein scaffold in a different cell background. CRISPRoff and ZFPoff share the Dnmt3A/L and KRAB effectors but differ in their DNA-binding module, a dCas9 ribonucleoprotein of about 10 nm against a zinc-finger protein of about 3.8 nm, and their target sites at *CD55* overlap by 14 of 20 bp. As shown in Fig 5A, ZFPoff also silences surface CD55 in K562 cells, and Fig 5B extends the five-week flow time course to both editors with an unstained control.

@@FIG:/home/michalula/code/epicme.bio/manuscript/figures_experimental/mf5_k562_zfpoff_facs.png@@

*Figure 5A. Efficient episilencing of CD55 in K562 cells with ZFPoff. The construct is Dnmt3A/L-ZFP-BFP-KRAB. Flow cytometry of non-treated against ZFPoff-treated K562, stained for surface CD55. The gate labels printed on the panel read CD55-negative 3.85 and CD55-positive 96.2; the panel does not state which histogram they describe, and the manuscript therefore makes no claim from them. [fill: per-sample gate percentages]*

@@FIG:/home/michalula/code/epicme.bio/manuscript/figures_experimental/mf5b_timecourse_four_groups.png@@

*Figure 5B. Time course of CD55 surface expression for unstained, ZFPoff, non-treated and CRISPRoff cells at Days 6, 11, 14, 19 non-restimulated, 19 restimulated and 35.*

@@FIG:/home/michalula/code/epicme.bio/manuscript/figures_experimental/mf5ab_outline_cross_system_995.png@@

*Figure 5C. Per-CpG methylated fraction for four groups on one axis: K562 ZFPoff-High, T cells CRISPRoff, T cells unedited and K562 unedited, at a 99.5% call threshold. The panel labelled 5A in the source draft is a blue placeholder box reading 'Experiment outline' and still needs artwork.*

@@FIG:/home/michalula/code/epicme.bio/manuscript/figures_experimental/mf5c_cross_system_70.png@@

*Figure 5C, continued. The same four groups at a 70% call threshold. Relaxing the threshold raises every series without changing their order or the shape of the profile, which is the point of showing both.*

> Michal's note in the source draft, kept here because it bounds the claim: the ZFPoff primary T-cell material from the same donor is in the freezer but has not been sequenced, so the editor comparison in T cells rests on flow cytometry, and the methylation comparison between editors crosses a cell-type boundary.

Our findings so far compare edited with unedited cells, which leaves open whether the methylation we read is related to the state of the gene or only to the presence of the editor. To address this, we turned to a system in which cells carrying the same editor are separated by a functional readout. K562 cells were treated with ZFPoff targeting *CD55*, and 16 days later sorted by flow cytometry on surface CD55 protein into a low-methylation fraction (CD55-LOW) and a high-methylation fraction (CD55-HIGH), named for their methylation status and sorted using surface expression as the readout (Fig 5D). A mock-edited K562 population at Day 2 of passaging served as a baseline.

As shown in Fig 5E, the two sorted fractions differ in promoter methylation in the direction the canonical model predicts: 29.4% in CD55-HIGH against 9.2% in CD55-LOW (n = 1,433 and 2,163 molecules). Per-position Fisher exact tests with Benjamini–Hochberg correction found 117 of 137 CpGs significant between the fractions, and classifiers trained on single molecules separated them with cross-validated AUC 0.922 and 0.912. Because the fractions were taken on the same day after the same procedure and differ only in the sort gate, this is the one internally controlled comparison in the K562 dataset; comparisons against the Day 2 mock baseline confound editing with passaging time and procedure, and we report them as such (CD55-LOW versus baseline: 18 of 137 CpGs significant, AUC 0.526).

Having established that the sorted fractions differ, we next set out to determine whether the per-CpG pattern of that difference is specific to K562 and to sorting, or recurs in an independent system. To that end, we computed the per-CpG difference between the K562 fractions and the per-CpG difference from the independent T-cell dataset, and compared them across all 137 positions. The result, shown in Fig 5I, reveals a Pearson correlation of r = 0.819 between the two difference profiles. The same positions gain methylation, in the same relative order, in a different cell type, with a different editor, and with a different definition of the two groups being compared.

> Methylation and surface protein were measured on different cells from the same gate, so the inverse relationship between them follows from the sorting logic and the canonical model, not from a paired single-cell readout.

@@FIG:/home/michalula/code/epicme.bio/epiCode/analysis/figures/fig4_k562.png@@

*Figure 5D-H. Sorted K562 fractions after ZFPoff. (D) The design: the two fractions are taken on the same day after the same procedure and differ only in the sort gate, which is why they, and not the Day 2 mock, carry the comparison. (E) Methylated fraction at each of the 137 CpGs. (F) Every molecule, sorted by methylation density. (G) Per-CpG significance between the fractions, Fisher exact with Benjamini-Hochberg correction. (H) Cross-validated AUC for each group pair; the near-chance LOW against mock comparison is shown rather than omitted.*

@@FIG:/home/michalula/code/epicme.bio/epiCode/analysis/figures/fig4e_cross_system.png@@

*Figure 5I. The per-CpG difference between the K562 fractions against the per-CpG difference from the independent T-cell dataset, all 137 positions. The same positions move, in the same relative order, in a different cell type, with a different editor, and with a different definition of the two groups compared.*

Taken together, these data demonstrate that the methylation pattern written at *CD55* is a reproducible property of the locus and the tool rather than an artefact of one cell line or one sorting strategy.

Our findings above rest on nanopore 5mC calls, which are model-dependent and carry their own error profile. We therefore set out to determine whether the methylation gain is reproduced by a chemistry that shares none of that machinery. To that end, we took the same donor at the same Day 35 timepoint and performed enzymatic methyl sequencing (EM-seq), which uses enzymatic rather than bisulfite conversion and reads a 1,480 bp amplicon containing 91 CpG positions, a subset of the nanopore window (Fig 5J). Conversion makes methylation a sequence difference, so the readout does not depend on the 5mC basecalling model or its threshold; the converted amplicon was itself sequenced on nanopore, so it is not independent of the platform. The design covered three conditions on one donor with biological and technical replicates: non-targeting control, CRISPRoff and ZFPoff, ten libraries in all.

As shown in Fig 5K, the two editors raised CpG methylation and the control did not. Weighted across all 91 positions, methylation was 4.9% in the non-targeting control, 62.7% in CRISPRoff and 66.0% in ZFPoff. Per-position Fisher exact tests with Benjamini–Hochberg correction found 91 of 91 positions significant for CRISPRoff versus control, 90 of 91 for ZFPoff versus control, and 79 of 91 for CRISPRoff versus ZFPoff. Non-CpG methylation stayed between 0.02% and 0.22% in every library, confirming that conversion was clean.

Having established agreement in direction, we next compared the two platforms quantitatively on the same material (Fig 5L). For CRISPRoff the two methods converge: 62.7% by EM-seq against 58.7% by nanopore, within about four percentage points despite entirely different conversion chemistry, sequencing platform and calling procedure. For the control they diverge: 4.9% against 19.7%. The divergence is explained by the nanopore array itself, which was filtered to remove fully unmethylated molecules before the floor estimate was computed; in a condition whose true methylation is near zero that filter discards most molecules and leaves an upward-biased remainder. This also accounts for the smaller apparent effect size in the nanopore data (+39.0 percentage points) than in EM-seq (+57.8), which reflects an inflated control baseline rather than a weaker editor.

A second explanation turned out to matter more than the filter, and it is simply that the two assays do not cover the same CpGs. The EM-seq amplicon spans CpG 20 to CpG 110 of the 137-CpG window, and the flanks it omits carry high background methylation in every condition. Restricting the nanopore window to those same CpGs moves the control from 19.7% to 6.0%, against 4.9% by EM-seq, and the edited condition from 58.7% to 55.6%, against 62.7% (Fig 5L). On matched CpGs the two chemistries therefore agree within about one percentage point in the control and seven in the edited condition, and the apparent disagreement was mostly a coverage artefact rather than a calling one.

@@FIG:/home/michalula/code/epicme.bio/epiCode/analysis/figures/fig3_emseq.png@@

*Figure 5J-L. An orthogonal chemistry on the same donor and day. (J) Coverage-weighted CpG methylation by EM-seq across all 91 amplicon positions, for the non-targeting control and the two editors. (K) Per-position Fisher exact tests with Benjamini-Hochberg correction at 5% FDR. (L) The two platforms side by side, with the nanopore window shown both in full and restricted to the CpGs the amplicon actually covers.*

We also attempted to compare the two platforms position by position, by interpolating both difference profiles onto a shared relative-position axis. That comparison failed: Pearson r = −0.008 (p = 0.94) and Spearman rho = −0.123 (p = 0.24). We report this as a negative result about the method rather than about the biology — relative position within a window is a poor substitute for genomic coordinates when the two assays cover the promoter with different boundaries, and a per-CpG cross-platform comparison requires explicit coordinate mapping, which remains to be done.

While this work was in preparation, Christenson, Xu, Lubin, Divekar and colleagues described the same assay and applied it to the same locus: a targeted long-read enzymatic methylation protocol, the same 1.43 kb *CD55* amplicon, the same 91 CpGs, in HEK293T cells 72 hours after CRISPRoff mRNA, with a guide centred at TSS+43 — inside our own protospacer (Christenson, Xu, Lubin, Divekar et al., 2026). They report the same depletion of methylation at the guide site and attribute it to the dCas9 footprint. We cite them for the feature and claim only what this work adds: two readouts on one sample, the single-CpG geometry against the protospacer and the PAM, and the ZFPoff control. Decoding their published per-CpG heatmap and comparing it with ours gives r = 0.58 against our Day 35 enzymatic profile and r = 0.57 against our nanopore profile, with footprint dips of 5.7-fold theirs against 5.5-fold ours — agreement across two cell types, two timepoints and two laboratories.

Taken together, these data demonstrate that the methylation gain at *CD55* is not a nanopore artefact, that its absolute magnitude is close to 58 percentage points rather than the 39 the filtered nanopore arrays suggest, and that ZFPoff writes at least as much methylation on this amplicon as CRISPRoff despite targeting the locus without a guide RNA.

### In unedited human samples, methylation across this region tracks CD55 expression within a donor

Our findings establish what an editor writes, but not what the written mark is worth as a predictor of gene activity. They prompted the question of whether methylation across this region relates to *CD55* expression at all in cells nobody has edited. To address this, we assembled paired methylation and RNA-seq measurements for 46 ENCODE biosamples spanning 19 donors, extracted methylation over the same 137-CpG region, and modelled expression under leave-one-out and leave-one-donor-out cross-validation (Fig 6A).

The result, shown in Fig 6B, reveals that regional methylation and expression are related within a donor: Spearman rho = −0.53 between mean methylation over the region and relative *CD55* expression. A one-number model using that mean was the best of thirteen model families tested, with held-out R² = +0.28 (permutation p = 0.003); per-CpG models did not improve on it, and no sub-region predicted on its own. Two scaling choices proved to matter more than model choice. Raw TPM is not comparable across these libraries, because polyA and total-RNA protocols differ systematically, so expression was expressed relative to housekeeping genes; and ChIP and accessibility signal required per-track calibration, since raw fold change differed up to 28-fold between experiments.

Having established that methylation carries real but modest predictive signal, we next set out to determine how it compares with other regulatory layers over the same locus. To that end, we tested 139 single features drawn from same-donor ENCODE experiments. Eleven passed a 5% false discovery rate, the strongest being H3K27ac over the region of interest (+0.68) and H3K36me3 over the gene body (+0.67), with methylation over the region at −0.53 (Fig 6C). An unbiased positional scan placed the most informative interval at −0.5 to −1.5 kb from the transcription start site.

Having established that regional methylation ranks below H3K27ac as a correlate of expression, we next set out to determine which individual CpGs carry that correlation, and whether they are the CpGs an editor writes. The two datasets permit a direct comparison, because the ENCODE samples and our nanopore libraries measure the same 137 cytosines: we therefore joined them on the hg38 coordinate of each CpG and computed, position by position, the between-sample mean and standard deviation of natural methylation, its Spearman correlation with relative *CD55* expression, and the methylation the editor added in Day 35 T cells (Fig 6G).

Natural methylation is not distributed evenly over the region. Across the samples that cover it, a median of 45 per CpG, the 72 CpGs of the promoter island average 0.6% methylation with a between-sample standard deviation of 2.2 percentage points, against 44% and 14.5 points for the 65 CpGs outside it (Mann-Whitney p = 2e-17). Variability rises with distance from the transcription start site (Spearman rho = +0.72 between a CpG's standard deviation and its distance), and the quietest positions of all are the six under the editor's own footprint, at 0.4% methylation with a standard deviation of 1.4 points. The island of this promoter is, in every human sample measured, unmethylated.

Consistent with that, only 4 of the 137 CpGs show a correlation between their own natural methylation and expression at a 5% false discovery rate, all 4 of them negative, the strongest at rho = -0.53. None lies inside the island and none inside the 31 bp window; they sit 2,669 and 746 bp upstream and 757 and 2,463 bp downstream of the start site (Fig 6H). Because the 46 samples come from 19 donors and are therefore not independent, we recomputed every correlation on one randomly chosen sample per donor, 200 times; the per-CpG values track the full-sample ones at rho = 0.85 and the four significant CpGs keep a median rho of -0.49. The regional correlation reported above is thus carried by the flanks of the region, not by the island.

The comparison also places the edited state on the natural scale. Over the island, the Day 35 CRISPRoff T cells reach 70.6% methylation against 3.0% in the matched unedited control, while the most methylated of the human samples reaches 2.8%. Taken CpG by CpG, 97 of the 137 positions end up above the highest value any unedited sample shows at that position, by a median of 40 percentage points, and 82 of the 91 CpGs of the enzymatic amplicon do. One caveat limits how far this can be read as targeting: the editor adds most where natural methylation is lowest (rho = -0.57 against the natural mean, -0.43 against the natural standard deviation), but that is largely headroom — a CpG at 90% cannot gain 50 points. Expressed as a fraction of the room available, the relation to natural variability falls to rho = -0.09. The editor does not seek out invariant CpGs; it fills the space the island leaves empty.

@@FIG:/home/michalula/code/epicme.bio/epiCode/analysis/figures/fig6_expression.png@@

*Figure 6. In unedited human samples, methylation over this region tracks CD55 expression within a donor and is outranked by H3K27ac. Panels are the same-donor analyses from the companion cd55-multiomics pipeline: (A) the 46 ENCODE samples across 19 donors, (B) region methylation against relative CD55 expression, (C) 139 single features ranked with the false-discovery threshold marked, (D) the unbiased positional scan, (E) predicted against measured expression with the donor held out, and (F) where the edited cells fall relative to the natural range.*

@@FIG:/home/michalula/code/epicme.bio/epiCode/analysis/figures/fig6gh_natural_vs_edited.png@@

*Figure 6G-I. Natural variation and the written mark on the same CpGs. The ENCODE samples and the Day 35 nanopore libraries measure the same 137 cytosines, so they can be compared position by position. (G) Per-CpG methylation in the unedited human samples, as a mean with its between-sample standard deviation, against the same CpGs in unedited and CRISPRoff-treated T cells; the shaded block is the UCSC CpG island and the narrow band the 31 bp window. Coverage varies by position, with a median of 45 samples per CpG. (H) Per-CpG Spearman correlation between natural methylation and relative CD55 expression; diamonds pass a 5% false discovery rate. (I) Mean methylation over the island, one point per human sample, against the unedited and edited T-cell values.*

Taken together, these data demonstrate that methylation over the *CD55* region is a genuine but secondary correlate of expression in unedited human cells; that the correlation is carried by CpGs on the flanks rather than by the promoter island, which is unmethylated in every sample measured and therefore cannot vary with expression; and that epigenome editing does not reproduce a state found in human tissue but creates one, carrying 97 of 137 CpGs past the maximum of the natural range. The silencing we characterise above is, in that precise sense, not a natural mode of *CD55* regulation being reactivated but a new state being written.

> Exploratory extension, written after the analysis above and corrected only within its own family of tests, so it is reported separately. The same-donor catalogue holds assays the models never used. Two give nothing: the Hi-C A/B compartment over the locus (12 samples, 8 donors) is unrelated to expression (rho = +0.25 at the promoter, interval spanning zero, and the locus sits at the A/B boundary rather than firmly in either), and RAMPAGE (17 samples) reaches rho = +0.58 over the region but does not survive correction. Two leads do stand out, both on ten samples or fewer: H3K9ac over the downstream flank at rho = +0.93 and H4K20me1 over the first intron at +0.90. And one caution: in the 7 samples with both assays, ATAC-seq and DNase-seq rank this promoter oppositely (rho = -0.79), because ATAC spans only 1.4-fold here against DNase's 3.1-fold; the accessibility layer of the companion analysis should therefore be read as a DNase result, not a generic one.

> Section 6 of the source draft points at a CS294 class project with Jeremy as the material for this figure. Those slides are kept in figures_experimental/ but are not used in the text, because they are built on synthetic data sampled from marginal distributions over 10 CpG sites and predict cell type rather than expression. The analysis reported above uses the real 137-CpG window over 46 ENCODE biosamples and supersedes them.

### The differential signal is positioned relative to a measured editor footprint and over occupied transcription-factor sites

The profiles above are uneven in a way that recurs across donors, cell types and editors, which suggests that the position of each CpG determines whether it is methylated. To determine what sets that position, we mapped the differential signal onto the locus in genomic coordinates together with the editors' target sites and with published regulatory elements (Fig 7C).

Under the settled transcription start site (hg38 chr1:207,321,678), both editor targets sit just downstream of it and overlap each other: the CRISPRoff protospacer at chr1:207,321,713–207,321,732 (+35 to +54) and the ZFPoff recognition site at chr1:207,321,707–207,321,726 (+29 to +48), sharing 14 of their 20 bp. The strongest differential CpGs (#78–83) lie at +58 to +84, inside a contiguous significant block running from CpG #20 to CpG #132 (−1,077 to +1,935). The spacer matches the plus strand and its PAM is the CGG at chr1:207,321,733–207,321,735 (+55 to +57), both read directly from the reference, so the occupied footprint spans +35 to +57.

Four CpGs fall inside that footprint — CpG_74, CpG_75, CpG_76 and CpG_77, at +39, +44, +47 and +55, the last being the PAM's own cytosine. Measured on the Day 6 T-cell comparison, these four gained far less methylation than their neighbours in the surrounding 240 bp. On the statistic the stored arrays use — quality-filtered reads at a 0.7 modification threshold, with uncalled positions counted as unmethylated — the gap is 5.1-fold at Day 6 and has narrowed to 3.0-fold by Day 35, the editor's shadow filling in once the editor is gone (Fig 7C). The dip is not an artefact of that choice. Re-derived under all 18 combinations of read set, call threshold and summary rule that the processing audit rebuilds from the aligned reads, every one of the 72 day-by-variant combinations shows a dip, from 2.2-fold to 14.0-fold. Counting only the positions that were actually called puts Day 6 at 3.5-fold, and raising the threshold to 0.995 puts it at 10.6-fold, which is why the statistic has to be stated with the number. What narrows between Day 6 and Day 35 is the footprint itself and not its surroundings: on counted calls the four footprint CpGs rise from +23.0 to +30.7 percentage points while the six neighbours hold at +81.5 and +83.6. The peak resumes at +58, one base pair after the PAM ends. This is the signature predicted for dCas9–DNMT3A fusions: the 20–30 bp held by dCas9 and its R-loop stay comparatively unmethylated, while the tethered catalytic module acts on the nearest accessible DNA beyond that footprint (Stepper et al., 2017; Vojta et al., 2016). The dip rests on four individual CpGs, so it is visible only without averaging; a six-CpG window applied earlier in this project diluted a real footprint to near zero and supported the opposite conclusion.

Having established that the protected footprint is measurable, we next set out to determine whether its width is a property of the editor rather than of the locus. To that end, we compared the two editors, whose targets overlap by 14 bp but whose proteins differ in size. The footprints differ in the direction that predicts: approximately 28 bp for CRISPRoff against approximately 20 bp for ZFPoff, for a dCas9 complex of about 10 nm against a zinc-finger protein of about 3.8 nm, with CRISPRoff's footprint continuing through the PAM while ZFPoff's stops at the end of its own target. Across the rest of the window the two per-CpG profiles remain correlated at 0.84 to 0.86. [confirm: CRISPRoff contributes one biological replicate here against two for ZFPoff, and the two widths rest on different numbers of CpGs.]

We next set out to determine whether the differential region coincides with DNA that is occupied by protein in the unedited state. To that end, we queried ENCODE transcription-factor ChIP-seq over the identical window in K562 and intersected called peaks with our per-CpG statistics (Fig 7E). Two of the confirmed factors are documented as directly blocked by CpG methylation of their recognition sites — CTCF and NRF1 — and both sit inside the significant block, CTCF over CpG #43–86 and NRF1 over CpG #13–43 (Domcke et al., 2015). RNA polymerase II, including its initiating Ser5-phosphorylated form, EP300 and ATF1 also map within the window, confirming that the region is a transcriptionally engaged promoter module rather than inert sequence.

A first pass over summarised ChIP-seq calls had suggested that several factors named in the CD55 literature are absent from this window. Re-deriving the calls from the primary interval files of four catalogues — ENCODE, ReMap, ChIP-Atlas and UniBind — overturned that. In K562 the region is bound by 390 distinct factors; its 500 bp bin holds 262 distinct ENCODE factors, more than any other bin in the surrounding 200 kb. SP1, CREB1 and TFCP2, reported absent in that first pass, all have peaks here. The exception is instructive: KLF4, the principal activator described for this promoter by reporter and ChIP work in other cell types (An et al., 2024), is expressed at 0.03 TPM in K562 and has never been assayed there, so this cell line cannot test that mechanism either way. Occupancy at a promoter of this density is therefore not evidence that any particular factor matters; the region is the kind of hyper-occupied element where presence is close to uninformative.

Having established that the region is densely occupied, we next set out to determine whether occupancy explains which CpGs resist the editor. Single molecules allow a test that bulk data do not: for every CpG on every partially methylated read we scored its own call against the mean of the CpGs within 200 bp on that same molecule, so that differences in how much methylation each molecule received cancel out, and a CpG that the deposited mark keeps missing scores negative. Over the 125 evaluable CpGs, no occupancy catalogue predicted protection: UniBind sites p = 0.12, consensus DNase footprints p = 0.31, and the number of ENCODE factors over a CpG rho = +0.10 (p = 0.27). A pre-specified test asking whether CpGs inside the core motif of a methylation-sensitive factor are protected returned p = 0.026 in the opposite direction and does not survive correction over the ten tests performed; we report it as failed. NRF1 in particular did not resist at the (GC)9 cluster, the site where in vitro methyl-SELEX data predict it most strongly. The one structure the score does find is the editor's own footprint: 3 of the 5 CpGs spanning the protospacer and PAM (CpG_73-CpG_77) score as protected, the deepest at -0.31. That doubles as the positive control showing the method can see a protein on DNA.

One mechanism we could test, we could not confirm. DNMT3A is reported to prefer a pyrimidine immediately 3' of its target CpG, which predicts that CpGs with C or T at position +2 should gain more methylation than those with A or G. Annotating all 137 CpGs with their flanking base from the reference and grouping the Day 6 gain accordingly gives medians of 10.3 percentage points for pyrimidines against 10.9 for purines (Mann-Whitney p = 0.73) — no detectable preference (Fig 7F). We report this as a negative result. It does not refute the enzymology, which was measured in defined systems; it says that at this locus, at this depth, flanking base identity is not a visible determinant of where the editor writes.

@@FIG:/home/michalula/code/epicme.bio/manuscript/figures_experimental/mf7a_ucsc_locus_10kb.png@@

*Figure 7A. The CD55 locus in the UCSC browser, chr1:207,317,650-207,328,549, 10,900 bp, with our own tracks added: the 6.5 kb region of interest and its 137 CpGs, the Day 6 CRISPRoff-against-unedited effect size, and the scaled differential signal, over GENCODE, consensus DNase I footprints and footprint motifs, SP1 and CTCF ChIP-seq, H3K4me1, H3K4me3 and H3K27ac, DNase-seq and total RNA-seq in T cells.*

@@FIG:/home/michalula/code/epicme.bio/manuscript/figures_experimental/mf7b_ucsc_zoom_109bp.png@@

*Figure 7B. The same locus at base resolution, chr1:207,321,032-207,321,140, 109 bp, with the differentially methylated positions, the consensus footprint index and the overlapping transcription-factor motifs highlighted.*

@@FIG:/home/michalula/code/epicme.bio/epiCode/analysis/figures/fig5_position.png@@

*Figure 7C-F. The differential signal against the editor's own geometry, extending the two browser views above. (C) Methylation gained between unedited and CRISPRoff T cells at Day 6, per CpG, across the region around the target; the four CpGs under the protospacer and PAM are marked in blue. (D) The same quantity re-plotted against distance from the 3' end of the PAM rather than from the transcription start site. (E) Per-CpG significance between the sorted K562 fractions, with the ENCODE K562 CTCF and NRF1 intervals drawn over it, re-derived from the primary interval files; these occupancy data come from an unsorted, unedited population. (F) Methylation gained grouped by the base immediately 3' of each CpG, testing the reported DNMT3A flanking preference.*

Having established what sits on this promoter, we next set out to determine whether human genetic variation acts on the same bases. To that end we took every GTEx single-tissue eQTL of *CD55* and placed it against the 137 CpGs, the editor's target and the 31 bp window (Fig 7G). 9 of the 712 variants fall inside the 6.5 kb region. None lies in the protospacer or the PAM, so the guide's target is not polymorphic in this population — which is worth knowing before anything built on this reagent is used in people. 2 sit on a CpG and destroy it: CpG 24 at -805 bp (C>A, an eQTL in 20 tissues, and a position the editor methylates by 55 percentage points); CpG 113 at +403 bp (G>T, an eQTL in 21 tissues, and a position the editor methylates by 72 percentage points). The first of those lies inside the 31 bp window itself.

The same five variants appear in our own material. The two donors behind the nanopore experiments differ at 5 positions inside the window, and 5 of the 5 are GTEx eQTLs of *CD55*. That is less surprising than it sounds, because variants a few kilobases apart are inherited together and only one of them need be causal; but it does mean the allele-specific methylation we measured in the unedited control sits on haplotypes that differ in *CD55* expression in the population, and it means a per-CpG measurement at CpG 24 is a single-allele measurement in any donor heterozygous there. Variants inside the region are not closer to our CpGs than positions drawn at random from it (median 11 bp against 32 bp, p = 0.10), so this is proximity, not enrichment.

The named motifs fall in the same frame. KLF4, the factor reported to drive this promoter through CACCC boxes, has 12 JASPAR matches across the region, of which 1 contains a CpG, none overlaps the editor's footprint and none lies in the 31 bp window. If KLF4 does drive *CD55*, methylation of the island would not displace it at most of its sites, because most of its sites have no CpG to methylate. SP1, named in the first description of this promoter, has 6 matches, 2 of them containing a CpG, and 1 of those falls inside the 31 bp window — the only motif of a named factor that does. We report the geometry and not a mechanism: JASPAR matches are predictions, and a match inside a window 31 bp wide is not rare enough to be evidence on its own.

@@FIG:/home/michalula/code/epicme.bio/epiCode/analysis/figures/fig7g_variants_motifs.png@@

*Figure 7G-I. Common human variants, the named motifs and the CpGs the editor writes, in one coordinate frame. (G) The methylation CRISPRoff adds at each of the 137 CpGs, with the two CpGs a GTEx eQTL variant destroys marked. (H) The eQTL variants inside the region, at the strength of their best tissue, with the five that also segregate between our own two donors marked. (I) JASPAR matches for the factors the CD55 literature names, coloured by whether the match contains a CpG. Green band: the CpG island. Orange: the 31 bp window. Violet: the protospacer and PAM.*

Taken together, these data demonstrate that one of the two determinants we tested predicts the shape of the written profile and the other does not. The physical footprint of the editor is written into the data at single-CpG resolution and reproduces across timepoints, editors and chemistries. Protein occupancy, measured by every public K562 catalogue we could obtain, does not predict which CpGs escape methylation, and no single bound factor accounts for *CD55* expression in that cell line either: across 565 ENCODE knockdown experiments covering 536 targets, none of the factors bound here changes *CD55* appreciably. The hypothesis these results leave standing is displacement rather than blocking — that methylation is written past bound factors and evicts them, rather than being excluded by them — and it is not testable with occupancy data from an unsorted, unedited population.

## Discussion

The result we consider most useful is not that targeted methylation works, which was established when CRISPRoff was described, but that reading it per molecule turns a silencing experiment into a measurement of where a tool acts and how far its mark travels on one chromosome. The four CpGs under the dCas9 footprint gain several-fold less methylation than their neighbours — 5.1-fold at Day 6, 3.0-fold by Day 35, a dip that survives all 18 ways of counting the reads at every timepoint — and the peak resumes one base pair past the PAM. Read this way, part of the unevenness that looks like locus biology is the shadow of the editor, and because ZFPoff presents a different footprint on a different recognition sequence, the two tools provide an internal control on that claim.

The co-methylation measurement adds a second, independent scale. The mark is deposited across a kilobase-wide block, but the state of one CpG predicts the state of another on the same molecule only over tens of base pairs once a molecule's overall load is accounted for. Deposition and coupling are therefore different lengths, and a bulk assay cannot separate them because it discards the pairing between positions on the same strand. The short correlation length is compatible with a processive enzyme acting locally rather than with a self-propagating domain, though distinguishing those would need the time course this design lacks.

Three features support the view that the pattern is a property of the locus and the tool rather than of any one experiment. The per-CpG difference profiles from two cell types, two editors and two definitions of the compared groups correlate at r = 0.819. Two conversion chemistries agree within four percentage points on the edited condition. And three model families that fail in different ways converge on the same per-molecule classification.

The cross-platform comparison also produced a result worth stating plainly because it is easy to get wrong. Our nanopore arrays encode a confident methylated call and nothing else, so every percentage drawn from them is a floor estimate, and the arrays used here were additionally filtered to remove fully unmethylated molecules. In the near-zero control condition that filter inflates the baseline from roughly 5% to roughly 20% and shrinks the apparent effect from 58 to 39 percentage points. Anyone comparing nanopore floor estimates with bisulfite or enzymatic frequencies at a low-methylation locus will meet the same trap.

The predictive and occupancy analyses converge on a point about what this locus is. Its promoter island is unmethylated in every one of the human samples we could assemble, it is among the most densely bound regions of the surrounding 200 kb, and neither the identity nor the amount of the factors bound there explains how much *CD55* a cell makes. Natural regulation of this gene appears to run through the flanks and through chromatin state rather than through methylation of the island itself. Epigenome editing is therefore not restoring a configuration the locus adopts in some tissue; it is imposing one that none of them shows. That is a reason the approach is informative — the perturbation is outside the natural range, so it is not confounded by whatever makes tissues differ — and a reason to be careful: nothing in the natural data licenses a prediction of how much silencing a given amount of written methylation will cause.

The mechanistic hypothesis that follows from the positional analysis is specific and testable: methylation gained under editing displaces CTCF and/or NRF1 from sites inside the differential block, and the silencing we read is in part the consequence of that displacement rather than merely correlated with it. Our single-molecule protection score sharpens the alternative it must beat. If bound factors shielded their own sites from the editor, those CpGs would resist methylation on the molecules that received it; they do not, in any catalogue we tested, while the editor's own footprint does. Blocking is therefore the less likely of the two, and displacement the hypothesis worth the experiment. The occupancy data we have cannot test it, because they come from an unsorted, unedited ENCODE population. CUT&RUN for CTCF and NRF1 in the sorted fractions would close that gap with reagents and cell numbers already in hand, and a joint single-molecule readout of methylation and protein occupancy — GpC methyltransferase footprinting ahead of nanopore library preparation — would test it at the resolution at which the rest of this work is done.

Three limitations bound what we claim. First, donor and timepoint are confounded: Day 6 and Day 35 are different people, so nothing here speaks to the kinetics of establishment or maintenance, and a single-donor time course is the experiment that would. Second, the K562 baseline is a Day 2 mock-edited population, so every comparison involving it mixes editing with passaging time and procedure; only the LOW-versus-HIGH comparison is internally controlled, and it is the one we rely on. Third, we never measured methylation and CD55 protein on the same cells.

Finally, the predictive arm sets the ceiling honestly. In unedited human samples, regional methylation explains a real but modest share of *CD55* expression (held-out R² = +0.28), and it is outranked by H3K27ac over the same interval (+0.68). Per CpG the ceiling is lower still: only 4 of 137 positions correlate with expression at a 5% false discovery rate, none of them in the island. Promoter methylation at this locus is one layer among several, and the edited cells we characterise lie, at 97 of 137 CpGs, above the highest value any unedited sample reaches — which is precisely the regime epigenome editing creates and public data cannot reach.

## Methods

> Items marked [fill] are wet-lab parameters not recorded in the analysis repositories; they need to come from the lab notebook before submission.

### Genomic coordinates and the region of interest

All coordinates are 1-based inclusive. *CD55* lies on chr1, plus strand. The canonical transcription start site is hg38 chr1:207,321,678, derived as start_hg38 − rel_to_TSS and identical across all 137 CpGs of the reference table rather than looked up. The sequenced region of interest is hg38 chr1:207,318,092–207,324,452 (6,361 bp, 137 CpGs), equivalent to T2T-CHM13v2.0 chr1:206,583,388–206,589,748; the hg38-to-T2T offset at this locus is 734,704 bp, constant at both ends and verified on all 137 CpGs. Nanopore reads were aligned to T2T-CHM13v2.0; public tracks are almost all hg38, and the offset was applied explicitly rather than assumed.

The Ensembl whole-gene interval, chr1:207,321,171–207,386,804 (65,634 bp, 495 CpGs), is **not** a superset of the region of interest: only 99 of the 137 CpGs fall inside it.

### Cells and epigenome editing

Primary human T cells from healthy donors [fill: source, consent/IRB protocol number, isolation method, CD4/CD8 composition, stimulation and culture conditions] were electroporated with CRISPRoff [fill: construct, amount, device and program] targeting *CD55* with protospacer GCTGCGACTCGGCGGAGTCC, which maps to hg38 chr1:207,321,713–207,321,732 (+35 to +54). The strand and PAM were read from the reference rather than assumed: samtools faidx over chr1:207,321,705–207,321,740 returns TGGGCGTAGCTGCGACTCGGCGGAGTCCCGGCGGCG, in which the plus strand at chr1:207,321,713–207,321,732 is the spacer itself and the next three bases are the CGG PAM at +55 to +57. Unedited controls were cultured in parallel from the same donor. Donor 0 was harvested at Day 6; a second donor at Day 35. A Day 28 T-cell dataset exists in the project archive and is [fill: include or exclude — decision needed].

K562 cells [fill: source, culture conditions] were treated with ZFPoff, in which the KRAB and DNMT3A/3L domains are delivered by an engineered zinc-finger protein (ZFP_CD55 clone B4, target chr1:207,321,707–207,321,726, +29 to +48) [fill: confirm this clone is the one used in the Day 16 experiment; delivery method]. At Day 16, cells were stained for surface CD55 [fill: antibody, clone, dilution] and sorted by flow cytometry [fill: instrument, gating strategy and boundaries, event counts] into CD55-LOW and CD55-HIGH fractions. A mock-edited population harvested at Day 2 of passaging served as the baseline; it is not a same-day unedited control.

### Targeted nanopore sequencing and methylation calling

Genomic DNA was prepared and the *CD55* locus enriched by targeted nanopore sequencing [fill: enrichment method, guides, library kit, flow cell] and sequenced on Oxford Nanopore R9 chemistry. Basecalling and 5mC calling used dorado with the dimelo v2 pipeline [fill: exact versions]. Reads were filtered with filterMode10, NoFullyUnmeth, overlap ≥ 0.9, mismatch ≤ 0.7 and mapQ ≥ 60; both strands were realigned to a single reference-forward coordinate frame.

Methylation was called at two confidence thresholds, 0.7 and 0.995. The resulting per-molecule arrays encode 1 for a CpG called methylated at or above threshold and missing for everything else; there is no separate code for a confident unmethylated call. Percentages computed from these arrays are therefore floor estimates and are reported as such. All headline nanopore numbers use the strict 0.995 threshold; the 0.7 threshold is reported only as a sensitivity check. For the K562 groups, the two files per group are the same sequencing run called at the two thresholds, not replicates, and were never pooled.

Molecule counts at the strict threshold, as used throughout: K562 CD55-LOW 2,163, CD55-HIGH 1,433, mock baseline 206; T-cell Day 6 unedited 1,127 and CRISPRoff 2,242; T-cell Day 35 unedited 201 and CRISPRoff 326.

### Enzymatic methyl sequencing

Ten EM-seq libraries were prepared from a single donor at Day 35, covering a 1,480 bp *CD55* amplicon containing 91 CpG positions. The amplicon was located by matching the in-silico converted reference to the genome, giving hg38 chr1:207,320,569-207,322,048; earlier drafts and the project website quote 1,341 bp, which is wrong. [fill: kit lot, sequencer run]. Sample names follow TYPE_N[Letter].M, where N is the biological replicate, the letter is the tube split, and M the technical repeat. Per-position coverage was approximately 800–840× for CRISPRoff, 1,800–3,300× for ZFPoff, and uneven for the control (39–1,400×). Methylation per condition is a coverage-weighted mean across all 91 positions and so, unlike the nanopore figures, is a true fraction rather than a floor estimate.

### Statistics

Per-position comparisons used Fisher exact tests with Benjamini–Hochberg correction at a 5% false discovery rate. Single-molecule classification treated each molecule as one observation with 137 binary features; classes were balanced by downsampling before splitting, so chance accuracy is 50%. For the T-cell datasets, molecules were split 75/25 and six model families were trained: linear regression, decision tree, random forest, gradient boosting, a neural network, and L1-penalised logistic regression. For the K562 fractions, L1-penalised logistic regression and random forest were evaluated under 5-fold cross-validation and reported as AUC.

Co-methylation (Fig 2D) was computed as the phi coefficient between every pair of CpGs across molecules within a group, binned by the genomic distance separating the pair, with distances taken from the reference table rather than from CpG index spacing. The null shuffles each molecule's own values across positions, preserving that molecule's methylation load and destroying position only; 200 permutations per group. Because a CpG never called methylated in a group has zero variance and undefined correlations, cross-group comparison uses the 59 CpGs that vary in every group. Code and the numbers behind the figure: epiCode/analysis/comethylation.py and epiCode/analysis/figures/facts_comethylation.json.

For the expression models, 46 paired ENCODE methylation/RNA-seq biosamples spanning 19 donors were used. Every prediction is for a held-out sample under leave-one-out and leave-one-donor-out cross-validation; imputation, scaling, selection and tuning occur inside each training fold; edited cells were never used for training. Methylation is never averaged or binned into windows — one column per CpG, all 137 — and a CpG without coverage is missing, not unmethylated. The expression target is log2(*CD55* TPM / median housekeeping TPM); ChIP, ATAC and DNase signal was calibrated per track.

### Public data

Occupancy over the window was derived from the primary interval files of four catalogues read by HTTP range request: ENCODE narrowPeak and bigBed, ReMap, ChIP-Atlas hg38 K-562, and UniBind 2022 K562. An earlier version of this analysis queried the UCSC REST API through a summarising fetch tool; that route under-reported binding by two orders of magnitude and its results have been withdrawn. Same-donor ENCODE experiments were catalogued and read over the locus by the same mechanism; per-CpG values take only each CpG's own two cytosine rows, because 29 of the 136 inter-CpG gaps in this region are under 4 bp and a wider window would pool CpGs in CGCG runs.

The natural-variation comparison uses 46 ENCODE biosamples across 19 donors for which whole-genome bisulfite sequencing and RNA-seq exist on the same donor. Chromatin and accessibility signal was calibrated per track as (signal − background) ÷ (reference − background), where background is the median 1 kb tile of that track in the window and reference the same track at ten housekeeping genes, because raw fold change differs up to 28-fold between experiments. Expression is log2 of CD55 TPM over the median housekeeping TPM, because raw TPM tracks library type rather than biology. The per-CpG join to the editing data is on the hg38 coordinate of each cytosine; correlations are Spearman, corrected by Benjamini-Hochberg over the 137 CpGs, and repeated on one randomly chosen sample per donor, 200 times, because samples from one donor are not independent.

The single-molecule protection score is defined per CpG per read, on reads whose own methylation lies strictly between 10% and 90%, as that CpG's call minus the mean call of the CpGs within 200 bp on the same read, with at least two such neighbours, bootstrapped over reads. Scoring within a molecule removes the need to normalise between molecules that received different amounts of methylation.

### Code and data availability

Analysis code and the interactive data pages are at github.com/MichalRozenwald (epicme.bio, cd55-multiomics, ml_epiCD55_model). Raw sequencing data will be deposited at [fill: SRA/GEO accession].

## Figure plan: the source drafts against this draft

This draft now follows the seven-figure plan in Michal’s own two drafts (*Results section FIGURES draft November 1_2026.pdf* and the September .docx, both in manuscript/results_section/). Panels she had already made are reproduced here; panels that existed only as a blue placeholder box are named as such; computed panels from this repository fill the analysis slots she had marked but not drawn. The table is the audit trail.

| Panel | Content | Where it comes from |
| --- | --- | --- |
| Fig 1A-C | Framework, CRISPRoff construct, Day 6 flow | Source draft |
| Fig 2A-C | nCATS scheme, coverage, single-molecule matrix | Source draft |
| Fig 2D | Co-methylation against genomic distance | Computed — new, not in the plan |
| Fig 3A-B | Day 6 differential methylation and per-CpG fractions | Source draft |
| Fig 3C-H | Region map, floor estimates, per-molecule load | Computed |
| Table 1 | Model accuracies, the slot marked “+Table 1” | Computed |
| Fig 3I-K | Single-molecule classifier and its sparse coefficients | Computed |
| Fig 4A | Time-course schematic | MISSING — blue placeholder box |
| Fig 4B-C | Five-week flow and single-read browser plots | Source draft |
| Fig 4D | Day 6, 28, 35 footprints and their differences | Source draft |
| Fig 4E | Statistical analysis of the time course | MISSING — blue placeholder; the tests exist (Fig 3G) but need re-running per timepoint |
| Fig 4F | Day 35 replicate 1 against replicate 2 | MISSING — no artwork, no analysis on disk |
| Fig 5A | ZFPoff silencing in K562 | Source draft (November PDF only) |
| Fig 5B | Four-group flow time course | Source draft (November PDF only) |
| Fig 5C | Four-group per-CpG fractions at two thresholds | Source draft |
| Fig 5D-H | Sorted K562 fractions, significance, AUC | Computed |
| Fig 5I | K562 against T-cell difference profiles | Computed |
| Fig 5J-L | EM-seq orthogonal chemistry | Computed — new, not in the plan |
| Fig 5, outline | ZFPoff and CRISPRoff drawn to scale | MISSING — blue placeholder box |
| Fig 6 | Expression across cell types from public data | Computed |
| Fig 7A-B | UCSC locus at 10.9 kb and at 109 bp | Source draft |
| Fig 7C-F | Editor footprint geometry, TF occupancy, flanking base | Computed |
| Fig 7, negative | Negative example | MISSING — blue placeholder box |

*Table 2. Every panel in the plan, where it now comes from, and what is still missing. “Source draft” means a panel Michal had already made. “Computed” means a panel built by epiCode/analysis/manuscript_figures.py in this repository.*

Four panels in the plan have no artwork at all, and all four are schematics or controls rather than data: the time-course schematic (4A), the time-course statistics panel (4E), the Day 35 replicate comparison (4F), and the editor size-comparison outline in Fig 5. A negative example for Fig 7 is also still a placeholder. Everything else in the plan now has a figure file behind it.

> Four numbers in this draft were recomputed rather than copied from the source drafts and the project website, and they disagree with the older values: classifier accuracy is 87-98% on 564 and 101 held-out molecules rather than 100% on about 270; the DNMT3A +2 pyrimidine preference is absent rather than present; the EM-seq amplicon is 1,480 bp, located against the genome, rather than 1,341 bp; and the editor-footprint dip is quoted on one statistic throughout (5.1-fold at Day 6, 3.0-fold at Day 35, quality-filtered reads at threshold 0.7 with uncalled positions counted as unmethylated), replacing three incompatible definitions that were in circulation, and checked against the other 17 processing variants, all of which show a dip as well. The recomputed values are the ones used throughout.

## Supplementary figures

Each main figure carries its legend directly beneath it. The panels below exist as analysis output and are listed here for the record.

- S1. Threshold sensitivity: the per-CpG profile at 0.7 against 0.995 for each group (K562 CD55-LOW r = 0.976, CD55-HIGH r = 0.906, mock r = 0.974).
- S2. Coverage and molecule counts per group, timepoint and platform.
- S3. Day 35 against Day 6 per-site reproducibility, with donor and timepoint annotated as confounded; the unedited baseline correlates more tightly than the CRISPRoff response.
- S4. The failed per-position cross-platform comparison on a relative-position axis (r = -0.008, p = 0.94), shown as the negative result it is.
- S5. The three region definitions - 31 bp window, 6,361 bp region of interest, 65,634 bp gene - drawn to scale to show that they are not nested.
- S6. DNA structure context: the alternating purine-pyrimidine tract containing the 31 bp window, the (GC)9 length polymorphism rs145228184, and the ~84 kb convergent CTCF loop. [decision needed: keep as supplementary, or hold for a separate paper]

## References

Every entry below was resolved against a source file in the project (<code>config/references.yaml</code>, <code>references.bib</code>), not typed from memory. Entries marked [verify] are cited in the text but have not yet been fetched and checked.

1. Nuñez JK, Chen J, Pommier GC, et al. Genome-wide programmable transcriptional memory by CRISPR-based epigenome editing. *Cell*. 2021. doi:10.1016/j.cell.2021.03.025
2. An F-Q, Zhou G, Harland MT, et al. KLF4 and CD55 expression and function depend on each other. *Front Immunol*. 2024;14:1290684. doi:10.3389/fimmu.2023.1290684
3. Simpson JT, Workman RE, Zuzarte PC, et al. Detecting DNA cytosine methylation using nanopore sequencing. *Nat Methods*. 2017. doi:10.1038/nmeth.4184
4. Vaisvila R, Ponnaluri VKC, Sun Z, et al. Enzymatic methyl sequencing detects DNA methylation at single-base resolution from picograms of DNA. *Genome Res*. 2021. doi:10.1101/gr.266551.120
5. Domcke S, Bardet AF, Adrian Ginno P, et al. Competition between DNA methylation and transcription factors determines binding of NRF1. *Nature*. 2015. doi:10.1038/nature16462
6. Hashimoto H, Wang D, Horton JR, et al. Structural basis for the versatile and methylation-dependent binding of CTCF to DNA. *Mol Cell*. 2017. doi:10.1016/j.molcel.2017.05.004
7. Wang H, Maurano MT, Qu H, et al. Widespread plasticity in CTCF occupancy linked to DNA methylation. *Genome Res*. 2012. doi:10.1101/gr.136101.111
8. Yin Y, Morgunova E, Jolma A, et al. Impact of cytosine methylation on DNA binding specificities of human transcription factors. *Science*. 2017;356:eaaj2239. doi:10.1126/science.aaj2239
9. Deaton AM, Bird A. CpG islands and the regulation of transcription. *Genes Dev*. 2011. doi:10.1101/gad.2037511
10. Jones PA. Functions of DNA methylation: islands, start sites, gene bodies and beyond. *Nat Rev Genet*. 2012. doi:10.1038/nrg3230
11. Ewulonu UK, Ravi L, Medof ME. Characterization of the decay-accelerating factor gene promoter region. *PNAS*. 1991;88:4675. doi:10.1073/pnas.88.11.4675
12. Post TW, Arce MA, Liszewski MK, et al. Structure of the gene for human complement protein decay accelerating factor. *J Immunol*. 1990;144:740. doi:10.4049/jimmunol.144.2.740
13. Thomas DJ, Lublin DM. Identification of 5′-flanking regions affecting the expression of the human decay accelerating factor gene. *J Immunol*. 1993;150:151. doi:10.4049/jimmunol.150.1.151
14. Liu Y, Fu W, Yang X, et al. The genetic and epigenetic regulation of CD55 and its pathway analysis in colon cancer. *Front Immunol*. 2023. doi:10.3389/fimmu.2022.947136
15. Cheng Y, Clayton A, Acemel RD, et al. Regulatory architecture of the RCA gene cluster captures an intragenic TAD boundary, CTCF-mediated chromatin looping. *Front Immunol*. 2022;13:901747. doi:10.3389/fimmu.2022.901747
16. Stergachis AB, Debo BM, Haugen E, et al. Single-molecule regulatory architectures captured by chromatin fiber sequencing. *Science*. 2020. doi:10.1126/science.aaz1646
17. Vollger MR, Korlach J, Eldred KC, et al. Synchronized long-read genome, methylome, epigenome, and transcriptome for resolving a Mendelian condition. 2023. doi:10.1101/2023.09.26.559521
18. Loyfer N, Magenheim J, Peretz A, et al. A DNA methylation atlas of normal human cell types. *Nature*. 2023. doi:10.1038/s41586-022-05580-6
19. The ENCODE Project Consortium. An integrated encyclopedia of DNA elements in the human genome. *Nature*. 2012. doi:10.1038/nature11247
20. The ENCODE Project Consortium, Abascal F, Acosta R, et al. Expanded encyclopaedias of DNA elements in the human and mouse genomes. *Nature*. 2020. doi:10.1038/s41586-020-2493-4
21. Dixon-Luinenburg O, Bajwa G, Vollger MR, et al. Epigenetic conditioning improves sequence-based modeling of gene regulation across cell types and alleles. 2026. doi:10.64898/2026.06.02.729723
22. Rauluseviciute I, Riudavets-Puig R, Blanc-Mathieu R, et al. JASPAR 2024: 20th anniversary of the open-access database of transcription factor binding profiles. *Nucleic Acids Res*. 2024. doi:10.1093/nar/gkad1059
23. Hammal F, de Langen P, Bergon A, et al. ReMap 2022: a database of human, mouse, Drosophila and Arabidopsis regulatory regions. *Nucleic Acids Res*. 2022. doi:10.1093/nar/gkab996
24. Pedregosa F, Varoquaux G, Gramfort A, et al. Scikit-learn: machine learning in Python. *JMLR*. 2011.
25. Tibshirani R. Regression shrinkage and selection via the lasso. *J R Stat Soc B*. 1996. doi:10.1111/j.2517-6161.1996.tb02080.x
26. Breiman L. Random forests. *Mach Learn*. 2001. doi:10.1023/A:1010933404324
27. Friedman JH. Greedy function approximation: a gradient boosting machine. *Ann Stat*. 2001. doi:10.1214/aos/1013203451
28. Wagner GP, Kin K, Lynch VJ. Measurement of mRNA abundance using RNA-seq data: RPKM measure is inconsistent among samples. *Theory Biosci*. 2012. doi:10.1007/s12064-012-0162-3
29. Stepper P, Kungulovski G, Jurkowska RZ, et al. Efficient targeted DNA methylation with chimeric dCas9-Dnmt3a-Dnmt3L methyltransferase. *Nucleic Acids Res*. 2017;45:1703-1713. doi:10.1093/nar/gkw1112
30. Vojta A, Dobrinić P, Tadić V, et al. Repurposing the CRISPR-Cas9 system for targeted DNA methylation. *Nucleic Acids Res*. 2016;44:5615-5628. doi:10.1093/nar/gkw159
31. Altemose N, Maslan A, Smith OK, et al. DiMeLo-seq: a long-read, single-molecule method for mapping protein-DNA interactions genome wide. *Nat Methods*. 2022;19:711-723. doi:10.1038/s41592-022-01475-6
32. Kreibich E, Kleinendorst R, Barzaghi G, et al. Single-molecule footprinting identifies context-dependent regulation of enhancers by DNA methylation. *Mol Cell*. 2023. doi:10.1016/j.molcel.2023.01.017
33. Dukatz M, Dittrich M, Stahl E, Adam S, et al. DNA methyltransferase DNMT3A forms interaction networks with the CpG site and flanking sequence elements. *J Biol Chem*. 2022. doi:10.1016/j.jbc.2022.102462
34. Christenson JK, Xu C, Lubin J-B, Divekar DP, et al. DNA methylation dynamics induced by CRISPR-based epigenome editing in human cells. 2026 (preprint). doi:10.64898/2026.02.24.707761
35. The GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. *Science*. 2020. doi:10.1126/science.aaz1776
36. Uhlén M, Fagerberg L, Hallström BM, et al. Tissue-based map of the human proteome. *Science*. 2015. doi:10.1126/science.1260419

### Still to settle before submission

- **[verify]** Christenson et al. 2026 is a preprint: check for a journal version before submission, and read the methods in full rather than from the abstract.
- **[verify]** Confirm with the lab which ZFPoff clone was used in the Day 16 K562 experiment, and cite the construct's own source.

> Naming check before submission: the framework is called epiCme throughout this draft; earlier material also used EpiCG and epiCausality. Pick one and apply it everywhere.

## Open questions for co-authors

Everything below is something this draft could not settle from the files on disk.

- Does the prediction arm (Results 6) belong here, in the Discussion in two sentences, or in a companion paper? It is public data, no editing, regional rather than per-molecule.
- Does the DNA-structure work (Z-DNA-prone tract, the (GC)9 polymorphism rs145228184, the ~84 kb convergent CTCF loop) stay as supplementary, or become separate?
- Day 28 T cells: include as a third timepoint, or leave out? The data exist and no analysis uses them.
- FACS percentages per edited group — asked for on 2026-10-02, still not resolved. The November draft narrowed it: the K562 ZFPoff panel prints gate labels (CD55-negative 3.85, CD55-positive 96.2) but does not say which histogram they belong to, and no T-cell panel prints a percentage at all. One number per group per timepoint would close this.
- Four planned panels have no artwork: the time-course schematic (Fig 4A), the time-course statistics panel (Fig 4E), the Day 35 replicate-against-replicate comparison (Fig 4F), and the ZFPoff-against-CRISPRoff size outline in Fig 5. Should I draw them, or are they coming from elsewhere?
- The ZFPoff primary T-cell material is in the freezer and unsequenced, by your own note in the draft. Until it is run, the editor comparison in T cells is flow only and the methylation comparison crosses a cell-type boundary. Is sequencing it in scope for this paper?
- Fig 1C and Fig 4B colour the same two conditions differently (blue/red against red/green). Which convention should hold across the paper?
- The CS294 class slides behind Section 6 use synthetic data over 10 CpG sites and predict cell type, not expression. I left them out of the text and used the real 46-biosample analysis instead. Confirm that is what you want.
- A citable reference for ZFPoff. CRISPRoff has Nuñez et al. 2021; what do we cite for the zinc-finger version?
- Confirm ZFP_CD55 clone B4 is the construct used in the K562 Day 16 experiment.
- All wet-lab parameters marked [fill] in Methods.
- EM-seq's 91 amplicon positions have never been coordinate-mapped to the 137 nanopore CpGs; doing so converts a negative result into a real cross-platform validation.
- ENCODE ChIP-seq peaks need re-deriving from bigBed before submission.
- A single-donor time course is the one design change that would turn 'the mark is present at Day 35' into a statement about establishment and maintenance.
- Author list and order, acknowledgements and funding.

> Reconciled 2026-12-06 against Michal’s own two drafts in manuscript/results_section/: this draft now follows her seven-figure plan, reproduces every panel she had already made, and fills the analysis slots she had marked. See ‘Figure plan’ above for the panel-by-panel audit.

> Settled while drafting: the transcription start site is chr1:207,321,678, which moved the protospacer from +93…+112 to +35…+54 and placed the differential peak 3′ of the editor footprint rather than 5′ of it. The site pages and the overview deck were rebased accordingly.
