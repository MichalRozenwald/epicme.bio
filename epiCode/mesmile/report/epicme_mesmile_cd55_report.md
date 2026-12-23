# Measured methylation sensitivity of transcription factors, applied to the CD55 promoter

*What the published meSMiLE-seq energy matrices predict about the CD55-LOW to CD55-HIGH methylation difference in K562*

Michal Rozenwald · UC Berkeley · Streets & Urnov labs · Internal analysis note · 23 December 2026

## In one page

Our K562 pages establish that CD55-HIGH cells carry more methylation at the CD55 promoter than CD55-LOW cells (50.4% against 16.5% mean across 137 CpGs, 121 of them differing at q &lt; 0.05). What that methylation does to protein binding has so far been argued from the literature: CTCF and NRF1 are known to be blocked by methylated CpG, both have ENCODE peaks here, so methylation might displace them. That is an inference, not a measurement.

Gralak and colleagues published something that can be measured against instead. Their assay, meSMiLE-seq, makes a transcription factor choose between methylated and unmethylated DNA competing in the same tube, and returns an energy matrix: a number per base per position, including for a methylated CpG. With such a matrix one can compute, for any genomic sequence, how much methylating a specific CpG should strengthen or weaken binding. This note applies their matrices to our window.

**The machinery reproduces their result.** Re-running their competition on a synthetic random library ranks the matrices in the same order as the classes the authors assigned by hand: Spearman rho = +0.847, and the separation between methylation-preferring and methylation-averse factors is perfect (AUC = 1.000, 13 against 11, no sign errors).

**At CD55 the predicted shifts are coherent and small.** Going from the CD55-LOW to the CD55-HIGH methylation state, the factors predicted to gain are the methylation-preferring ones (MBD1, ZNF445, ZNF23, ZHX2 and others; MBD1 most, at +0.95 log2) and those predicted to lose are CpG-averse zinc fingers (ZNF831 most, at -0.44). The largest effect is a factor of about two in occupancy, against a methylation change that is itself large. The methylation written here tilts the balance; it does not switch anything off.

**The strongest single contribution falls where our own data said it would.** Broken down CpG by CpG, the largest predicted effect is at CpG #78, +58 bp from the transcription start site, where methylation runs from 7.6% in CD55-LOW to 78.7% in CD55-HIGH. That is also the largest measured difference of all 137 CpGs, and it lies inside the #78&#8211;83 cluster our K562 page independently identified as the peak. The two maxima coincide although they were computed from different sources: the positions and the fractions come from our nanopore reads, the energies from someone else's published matrix.

**One factor lines up on every count.** Checked against the full K562 binding catalogue, seven of the 48 panel factors really do have a peak in this window, and **ZNF395** is measured methylation-averse, second of 43 by predicted loss, sited at +167 bp inside the significant cluster, and ChIP-ed there in two catalogues. That is the one to test at the bench. **One honest negative:** CTCF and NRF1 are not in the panel at all, so the assay cannot speak to them. And only 1 of 43 motifs has a site here that beats a dinucleotide-preserving shuffle, which is about what that many tests yield by chance. These are shifts at ordinary sites, not the discovery of a strong binding site.

## What the assay measures, and what we did with it

The usual way to test methylation sensitivity runs two experiments, one on methylated DNA and one on unmethylated, and compares them. meSMiLE-seq mixes the two libraries and lets them compete for the same protein at once, reading each molecule's status from a barcode rather than by bisulfite conversion. Bound DNA is captured in a microfluidic trap. The output is fitted with ProBound into a position-specific affinity matrix over six letters: A, C, G, T, plus *m* for a methylated cytosine and *g* for the guanine paired with a methylated cytosine on the other strand.

Each matrix entry is a contribution to the negative binding free energy in units of RT, so a site's score is the sum of its bases' entries and its relative affinity is the exponential of that sum. For a site *s* and a CpG *c* inside it, the energetic cost or benefit of methylating that one CpG is ddG(s,c) = [*m* + *g*] &#8722; [C + G]. Multiplying it by the change in methylation we measured at that CpG gives the predicted shift in binding. Summing affinities over the whole window in each methylation state, and taking the log of the ratio, gives the per-factor numbers quoted above.

> Of the 101 matrices the authors released, only 43 carry the *m*/*g* alphabet at all; the rest come from the classical SMiLE-seq part of the paper and say nothing about methylation. Everything here uses the 43.

**One choice on our side of the data.** Each of our three K562 groups was called at two methylation-call cutoffs, 0.7 and 0.995. These are the same molecules scored at two confidence levels rather than two replicates, so one has to be chosen and they must not be pooled. Everything here uses the looser 0.7, which calls more cytosines methylated and therefore reports higher absolute methylation. Repeating the whole analysis at 0.995 roughly halves every percentage but leaves the shape of the profile intact: the per-CpG difference between the fractions correlates r = 0.95 between the two cutoffs, the ratio between CD55-HIGH and CD55-LOW is 3.05x against 3.19x, and CpG #78 is the largest difference at 0.7 and the third largest at 0.995. The absolute numbers in this note depend on that choice; none of its conclusions do.

## Control: the matrices reproduce the authors' own classification

Before pointing the matrices at a locus, they have to be shown to behave. We emulated the assay's own competition on 400,000 bp of synthetic random DNA &#8212; scoring every site twice, once with all CpGs methylated and once with none, and taking the ratio of total affinity &#8212; and compared the result with the classification in the paper's Supplementary Data 5, which the computation never saw.

@@FIG:/home/michalula/code/epicme.bio/epiCode/mesmile/report/figures/fig1_validation.png@@

***Figure 1.** Recomputed methylation preference against the classes the authors assigned by hand.*

> How to read Figure 1: each mark is one matrix. Horizontally, how much better it binds methylated than unmethylated DNA, on a log2 scale, with zero meaning no preference. Vertically, the class the paper's authors gave it. Orange triangles are the classes that should sit right of zero and blue circles the ones that should sit left; grey squares are factors the paper found unaffected, or whose motif has no CpG to methylate. If the recomputation works, no triangle appears on the left and no circle on the right. None does. MBD1, whose protein domain exists to read methylated CpG, and CXXC4, which reads only unmethylated CpG, land at opposite ends, as they must.

## The prediction at CD55

The window is the same one used throughout the project, chr1:207,318,092&#8211;207,324,450 on GRCh38, with the CD55 transcription start site at 207,321,678. Both strands were scanned with each matrix, affinities were summed in the CD55-LOW and CD55-HIGH methylation states measured in our own sorted fractions, and the ratio taken.

@@FIG:/home/michalula/code/epicme.bio/epiCode/mesmile/report/figures/fig2_cd55_ranked.png@@

***Figure 2.** Predicted change in occupancy of the CD55 window between the two methylation states, one bar per matrix.*

> How to read Figure 2: one bar per matrix, sorted from the largest predicted loss at the top to the largest gain at the bottom. Bars extending left (blue, solid) mean the methylation gained in CD55-HIGH should push that factor off; bars extending right (orange, hatched) mean it should pull the factor on. The text beside each bar is the class the paper assigned, so agreement between bar direction and label is the thing to look for. Note the axis: even the largest bar is about one log2 unit, a doubling, which is a tilt in equilibrium, not a switch. The coherence is the result here &#8212; every one of the six largest gains is a methylation-preferring factor, and the losses are CpG-averse zinc fingers &#8212; not any single bar.

## Which CpGs carry the effect

A per-factor total hides where the change happens. For each matrix's best site we therefore split the predicted shift into the individual CpGs inside it, each contributing its own energy times its own measured change in methylation.

@@FIG:/home/michalula/code/epicme.bio/epiCode/mesmile/report/figures/fig3_percpg_track.png@@

***Figure 3.** Measured methylation difference and predicted per-CpG contributions, on the same coordinates.*

> How to read Figure 3: both panels share a horizontal axis, the position relative to the CD55 transcription start site, marked by the dashed line; the pale band is the significant CpG cluster from the K562 page. The top panel is what we measured: how much more methylated each CpG is in CD55-HIGH than in CD55-LOW, with grey bars for CpGs where the difference is not significant. The bottom panel is what the matrices predict from it: each mark is one CpG inside one factor's best site, drawn below zero as a blue circle if methylation should weaken that factor's binding and above zero as an orange triangle if it should strengthen it. The two panels come from independent sources, so what matters is whether the activity in the lower panel lines up with the peak in the upper one. It does.

The largest contribution belongs to ZNF831 at CpG #78, where a ddG of -1.73 meets a methylation change of 71.1%. The clearest gain is TET2, which is mechanistically what one would hope for: TET2 is the demethylase, and a model that reads a methylated CpG as better binding is a model of an enzyme finding its substrate.

@@FIG:/home/michalula/code/epicme.bio/epiCode/mesmile/report/figures/fig4_ddg_vs_delta.png@@

***Figure 4.** The two independent ingredients of every predicted contribution.*

> How to read Figure 4: each mark is again one CpG inside one factor's best site. The horizontal axis is ours &#8212; how much that CpG's methylation changes between the sorted fractions. The vertical axis is theirs &#8212; the energy change from methylating it, below zero (blue circles) for weaker binding and above (orange triangles) for stronger. A contribution is the product of the two, so the grey curves join points of equal predicted effect and the labelled marks in the far corners are the ones that matter. A point can be extreme on one axis and irrelevant: a large energy at a CpG that does not change, or a large change at a CpG the protein does not care about, both sit near a low curve.

## Which of these factors actually binds here

A prediction from a matrix means something only for a factor that binds this stretch in these cells at all. The K562 binding catalogue assembled in the cd55-multiomics project &#8212; 770 ENCODE ChIP-seq experiments, ChIP-Atlas K-562 and ReMap 2022, 388 factors with a peak in this window &#8212; puts 7 of the 48 panel factors here.

| Factor | meSMiLE-seq class | Catalogues | Peaks | Our prediction, LOW to HIGH |
| --- | --- | --- | --- | --- |
| POU5F1 | methyl plus | ENCODE, ReMap | 2 | -0.003 |
| PRDM10 | little effect | ENCODE, ReMap, ChIP-Atlas | 7 | -0.012 |
| RFX5 | methyl plus | ENCODE, ReMap | 3 | +0.085 |
| ZNF133 | weak methyl plus | ENCODE | 1 | +0.035 |
| ZNF18 | weak methyl plus | ReMap | 2 | +0.054 |
| ZNF263 | little effect | ReMap, ChIP-Atlas | 2 | -0.047 |
| ZNF395 | methyl minus | ENCODE, ChIP-Atlas | 5 | -0.340 |

*Table 1. Panel factors with a real ChIP-seq peak in the CD55 window.*

> How to read Table 1: this is the intersection of two sets that were built for different reasons &#8212; the factors whose methylation sensitivity meSMiLE-seq measured, and the factors with a genuine K562 peak over our window. ZNF395 is the row that matters: measured methylation-averse, the second-largest predicted loss of the 43, its best site at +167 bp inside the significant cluster, and three ENCODE peaks there plus ChIP-Atlas confirmation. RFX5 is the mirror case on the methylation-preferring side. Note what the table cannot show: a peak is 200&#8211;600 bp wide, so it does not place the factor on the exact site the matrix found.

> A correction to the first version of this note, which reported no overlap at all. That followed from the 19-factor list curated on our ChIP-seq page through the summarising UCSC API &#8212; a list that page itself flags as needing to be rechecked against the raw files. The full catalogue gives seven factors, not zero.

## What this does not show

1. **It is an in vitro prediction transferred onto a genome.** The matrices were measured on naked DNA. The authors themselves note that methylation sensitivity does not guarantee the same behaviour in a cell, where chromatin, cofactors and competition with methyl-binding proteins intervene. Their own cell-level validation is in HEK293 and HEK293T; there is no K562 experiment anywhere in the paper.
2. **No strong site.** 1 of 43 motifs beats a dinucleotide-preserving shuffle at p &lt; 0.05, which is roughly the chance expectation for that many tests. Everything here concerns sites of ordinary quality.
3. **Methylation is averaged over molecules.** The formula takes the fraction of methylated molecules in the population, whereas a protein encounters one molecule in one state. Our nanopore reads would support the per-molecule calculation; it has not been done.
4. **CpGs are treated as independent.** The predicted score is linear in each CpG's methylation, with no interaction between neighbouring CpGs in a site.
5. **Short motifs saturate.** CXXC4 and TET2 are six base pairs long and reach their perfect consensus somewhere in 6 kb by chance alone. Their rows need that discount.
6. **Expression was not checked.** Whether these factors are present in K562 at all is unverified, and a factor with a perfect site and no expression is irrelevant.

> One discrepancy inside the source paper is worth recording, since it affects any count quoted from it. The abstract says 11 factors prefer methylated DNA; the results section says 14. Supplementary Data 5 resolves it: 6 'methyl plus' plus 8 'weak methyl plus' make 14, and 7 plus 6 make the 13 on the averse side. The 11 appears to be the subset the authors validated in cells. This analysis uses the table throughout.

## What to do next

1. **Redo the calculation per molecule.** Replace the population-average fraction with the actual nanopore reads, giving a distribution of predicted affinities instead of one number, and allowing the question of whether CD55-HIGH contains a subpopulation of molecules where a site is genuinely lost. This removes the largest caveat above.
2. **Filter the candidates by expression in K562** using ENCODE RNA-seq, before any bench work.
3. **CUT&amp;RUN on the sorted fractions** for the surviving candidates. This is also what the existing CTCF and NRF1 hypothesis lacks, since the ENCODE catalogue was generated on an unsorted population.
4. **Use the assay as an external test for MethylSeqNet.** meSMiLE-seq measures the sign and size of the effect of methylating a CpG, which is what a methylation-conditioned sequence model claims to predict. A probe set built from the released matrices &#8212; 78 sequence pairs differing only in their methylation mask &#8212; is in the repository with a scoring protocol.

## Definitions and concepts

**Energy matrix (PSAM).** A position-specific affinity matrix. Where an ordinary motif matrix holds letter frequencies, this one holds contributions to binding energy, so scores add up across positions and relative affinities can be compared and multiplied.

**ddG, the change in binding free energy.** The difference in binding free energy between two versions of the same site. Here, between a CpG being methylated and not. Negative, in the sign convention used throughout, means methylation makes binding worse.

**mLib and uLib.** The methylated and unmethylated random-DNA libraries. The point of the assay is that they are mixed and compete at once rather than being tested one after the other.

**The *m* / *g* alphabet.** An extension of A, C, G, T in which *m* is a methylated cytosine and *g* is the guanine opposite one on the other strand. CpG methylation is symmetric, so in real DNA the two only occur as the adjacent pair *mg*.

**methyl plus / methyl minus.** The paper's classes for a factor preferring or avoiding methylated DNA, each with a 'weak' grade. Separate classes cover factors with no measurable effect and factors whose motif contains no CpG.

**Occupancy.** The sum of relative affinities over every position in the window. It treats a factor as seeing a whole stretch of DNA rather than one site, so weak sites contribute too.

**Dinucleotide-preserving shuffle.** A randomisation of the window that keeps every dinucleotide frequency, used as the background for judging whether a site is better than chance. Preserving dinucleotides matters in a CpG-rich promoter, where an ordinary shuffle would make any CpG-containing motif look significant.

**CD55-LOW / CD55-HIGH.** K562 cells sorted on CD55 surface protein 16 days after ZFPoff editing. The comparison between them is the only one in our K562 data matched for day and procedure.

## Sources

1. Gralak A. J. *et al.* Identification of methylation-sensitive human transcription factors using meSMiLE-seq. *Nature Communications* 17, 7771 (2026). doi:10.1038/s41467-026-71387-y. Open access as PMC13444138.
2. Released matrices and code: github.com/DeplanckeLab/meSMiLEseq; archived at Zenodo 10.5281/zenodo.19097460. Raw assay data: ArrayExpress E-MTAB-14597 (meSMiLE-seq) and E-MTAB-14598 (SMiLE-seq).
3. Rube H. T. *et al.* Prediction of protein-ligand binding affinity from sequencing data with interpretable machine learning (ProBound). *Nature Biotechnology* 40, 1520-1527 (2022).
4. Yin Y. *et al.* Impact of cytosine methylation on DNA binding specificities of human transcription factors. *Science* 356, eaaj2239 (2017).
5. Domcke S. *et al.* Competition between DNA methylation and transcription factors determines binding of NRF1. *Nature* 528, 575-579 (2015).
6. Altschul S. F. and Erikson B. W. Significance of nucleotide sequence alignments: a method for random sequence permutation that preserves dinucleotide and codon usage. *Molecular Biology and Evolution* 2, 526-538 (1985).
7. Our own inputs: K562 ZFPoff Day 16 sorted fractions, dimelo_v2 single-molecule calls at the 0.7 threshold; ENCODE factor lists as curated on the project's ChIP-seq page.

> Reproducibility: every figure and number in this note is regenerated by *epiCode/mesmile/run_all.sh* followed by scripts 07 to 09, from the released matrices and our own methylation calls. The result tables are in *epiCode/mesmile/results/* and the checks in *epiCode/mesmile/tests/*.
