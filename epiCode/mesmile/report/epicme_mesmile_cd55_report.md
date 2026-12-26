# Measured methylation sensitivity of transcription factors, applied to the CD55 promoter

*What the published meSMiLE-seq energy matrices predict about the CD55-LOW to CD55-HIGH methylation difference in K562*

Michal Rozenwald · UC Berkeley · Streets & Urnov labs · Internal analysis note · 24 December 2026

## In one page

Our K562 pages establish that CD55-HIGH cells carry more methylation at the CD55 promoter than CD55-LOW cells (50.4% against 16.5% mean across 137 CpGs, 121 of them differing at q &lt; 0.05). What that methylation does to protein binding has so far been argued from the literature: CTCF and NRF1 are known to be blocked by methylated CpG, both have ENCODE peaks here, so methylation might displace them. That is an inference, not a measurement.

Gralak and colleagues published something that can be measured against instead. Their assay, meSMiLE-seq, makes a transcription factor choose between methylated and unmethylated DNA competing in the same tube, and returns an energy matrix: a number per base per position, including for a methylated CpG. With such a matrix one can compute, for any genomic sequence, how much methylating a specific CpG should strengthen or weaken binding. This note applies their matrices to our window.

**The machinery reproduces their result.** Re-running their competition on a synthetic random library ranks the matrices in the same order as the classes the authors assigned by hand: Spearman rho = +0.847, and the separation between methylation-preferring and methylation-averse factors is perfect (AUC = 1.000, 13 against 11, no sign errors).

**At CD55 the predicted shifts are coherent.** Going from the CD55-LOW to the CD55-HIGH methylation state, the factors predicted to gain are the methylation-preferring ones (MBD1, ZNF445, ZNF23, ZHX2 and others) and those predicted to lose are CpG-averse zinc fingers (ZNF831 most). The methylation written here tilts the balance rather than switching anything off.

**Scoring molecules rather than an average changes the size of that, and shows it to be uneven.** Fed the fraction of molecules methylated at each CpG, the model puts MBD1's gain at +0.95 log2; scored on each of the 3,605 nanopore reads separately it is +1.60, and averaging understates every motif in the same direction. More to the point, the molecules are spread 1.3 to 4.4 times wider than independent CpGs would give, and 21% to 29% of CD55-HIGH molecules are indistinguishable from CD55-LOW ones. The editing did not land the same way on every molecule.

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

## Scored on every molecule, not on an average one

Everything to this point feeds the model the fraction of molecules methylated at each CpG. A protein sees no fraction: it meets one molecule in one state. That was the largest caveat this note carried, and it is now computed. Each of the 2,170 CD55-LOW and 1,435 CD55-HIGH nanopore reads is scored on its own CpG states, so the answer is a distribution rather than a number.

@@FIG:/home/michalula/code/epicme.bio/epiCode/mesmile/report/figures/fig5_per_molecule_decomposition.png@@

***Figure 5.** Three estimates of the same quantity: one averaged molecule, molecules scored separately with their correlations broken, and the real molecules.*

> How to read Figure 5: one row per factor. The grey tick is the number in Table 1 and in Figure 2 &#8212; average the methylation, then score once. The hollow circle scores every molecule separately, but only after each CpG column has been permuted independently, which keeps every CpG's own rate and destroys the combinations a molecule carries. The filled circle is the real molecules. The gap from tick to hollow circle is the price of averaging; from hollow to filled, what co-methylation along a molecule is worth.

**Averaging understates the effect, and most where the effect is largest.** MBD1 reads +0.95 averaged and **+1.60** per molecule; ZHX2 +0.38 against +0.85. Losses shrink slightly the other way. The direction is the same for every motif, because the exponential of a mean lies below the mean of the exponentials.

Where the correction comes from is the part worth keeping. For MBD1, +0.56 of the +0.66 total comes from scoring molecules at all and only +0.10 from co-methylation. So this is not methylation travelling in blocks along the DNA; it is the nonlinearity itself. Affinities are what must be averaged, not methylation states.

@@FIG:/home/michalula/code/epicme.bio/epiCode/mesmile/report/figures/fig6_per_molecule_spread.png@@

***Figure 6.** Predicted occupancy of individual molecules, for the six factors that move most.*

> How to read Figure 6: one panel per factor, the distribution across individual molecules, grey for CD55-LOW and coloured for CD55-HIGH. Zero is a fully unmethylated window. The note on each panel is how much wider the real molecules are spread than the same molecules would be with their CpG combinations shuffled apart. What to look for is the part of the CD55-HIGH distribution still sitting on top of the grey one.

**The average hides the spread entirely.** Molecules are spread 1.3 to 4.4 times wider than independent CpGs would give. And for every moving factor a group of CD55-HIGH molecules sits at zero, indistinguishable from CD55-LOW: counted against the central 90% of the CD55-LOW distribution, 21% to 29% of them, across the 10 motifs whose predicted change clears 0.1 log2. The shift is not uniform, and the editing did not land the same way on every molecule &#8212; which a single number cannot say.

> Two measures were written and discarded before the ones above. A distribution-overlap statistic and a share-below-a-quantile both looked decisive until they were run on factors that do not move: CAMTA1 shifts by 0.008 and scored like MBD1 at 1.6, because its molecules sit within 0.005 of each other. A two-component Gaussian mixture by BIC then preferred two components for all 43 motifs, movers and non-movers alike, because a molecule's score is a sum of a few discrete contributions and is lumpy by construction. It is reported here as uninformative rather than quietly dropped. The surviving numbers assume nothing about the shape of the distribution.

> A caveat in the input, which cannot be fixed downstream: the single-molecule matrices hold 1 for a methylated call and nothing else, with no separate code for covered but unmethylated. A CpG a read does not span is therefore counted as unmethylated. Reads were filtered at 0.9 overlap with the region, so this is mostly the flanks, but every estimate is biased the same way, towards too little methylation.

## Which of these factors actually binds here

A prediction from a matrix means something only for a factor that binds this stretch in these cells at all. The K562 binding catalogue assembled in the cd55-multiomics project &#8212; 770 ENCODE ChIP-seq experiments, ChIP-Atlas K-562 and ReMap 2022, 388 factors with a peak in this window &#8212; puts 7 of the 48 panel factors here.

A factor with no peak needs its own reading, because an empty row means two opposite things. Checked against every source available &#8212; ENCODE, ReMap and ChIP-Atlas for K562, the full ChIP-Atlas hg38 experiment list across all cell types, and CD55 binding in 1,312 lines &#8212; the 48 panel factors split four ways: 7 have a peak here, 7 were assayed in K562 and have none, which is a real negative, 18 were never assayed in K562 but have been ChIP-ed elsewhere, and 16 have never been ChIP-ed in any human cell type, so no evidence about them can exist. MBD1 and ZNF445, the two largest predicted gains, are in the second group: looked for in K562, not found here.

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

## A second method on the same locus: footprints with ChIP-seq

All of the above is prediction from matrices measured in vitro. Ella's parallel analysis predicts nothing: she took ENCODE K562 ChIP-seq peaks and intersected them with DNase footprints from the nonredundant TF motif mapping database, which places a site to the nucleotide instead of somewhere inside a peak hundreds of base pairs wide, and laid the same 137-CpG methylation over it. Fourteen factors came out: CREB3L1, E2F1, EGR1, FOXK2, KLF1, MAX, MXI1, NR2C2, NRF1, SP1, TAF1, THAP1, YY1 and ZFX.

It reaches exactly where the matrices cannot. None of her fourteen has a meSMiLE-seq model, so nothing in this note speaks to any of them, and the overlap between the two panels is zero. The two methods meet at the locus, not at the factor. Six of hers do appear in the wider set of factors that bind here with a methylation call from the literature: NRF1, SP1, MAX, YY1, E2F1 and CREB3L1.

**NRF1 is her result worth carrying here.** Of the fourteen it holds the only site in the 30 bp differentially methylated region. This note and the project's ChIP-seq page both name NRF1 as a candidate for methylation blocking binding, on the strength of Domcke et al. 2015 and with no matrix to check it against; her observation is independent and points the same way. SP1, THAP1/YY1 and TAF1 sit at the methylation peaks, and MXI1/MAX is the only complex found on a methyl footprint.

> The limitation is hers and worth repeating: the method shows every candidate position for a factor with a called peak in the area, but a peak hundreds of base pairs wide does not place binding at that exact base. The motif supplies the resolution and the peak supplies the confirmation, and their coincidence is not proof. One thing to put to her: CTCF is not among the fourteen, although it has 20 footprint-backed UniBind sites and 19 ENCODE peaks in this window, which on those terms makes it the best-supported factor here after JUN. Since CTCF is half of the standing hypothesis, it is worth knowing which step dropped it.

Her figures are on the project page rather than reproduced here, since the manuscript is unpublished: epicme.bio and tellmemore.bio, mesmile-cd55.html.

## Our own T cells: where the methylation sits, and where the proteins sit

The K562 work above asks what methylation does to binding. The reverse question is answerable from our own nanopore reads: given where the factors are known to sit, is the methylation arranged around them? Four T-cell libraries over the same 137 CpGs carry it &#8212; unedited and CRISPRoff cells at day 6 and at day 35 &#8212; and the factor positions come from T-cell experiments rather than K562 ones: 24 UniBind sites over 9 factors (a motif match inside a T-cell ChIP peak) and 267 ChIP-Atlas peaks over 64 antigens, from Jurkat, CD4+ and CD8+ T cells, DND-41, CUTLL1, MOLT-4, Loucy, PF-382, Th1, Th17, Treg, thymus and PBMC.

@@FIG:/home/michalula/code/epicme.bio/epiCode/mesmile/report/figures/fig7_tcell_window.png@@

***Figure 7.** The window in T cells: two hills of methylation, a valley between them, and every mapped factor inside the valley.*

> How to read Figure 7: the top panel is one point per CpG, the fraction of reads calling it methylated &#8212; blue circles unedited, orange triangles after CRISPRoff, with the lines a Gaussian smoothing in base pairs so that CpG density does not set the scale. The cream bands are hills, meaning stretches where that smoothed profile sits above its own median across the window. The grey band is the CpG island and the dashed line the transcription start site. The lower panel puts each source of factor positions on its own row, at the same horizontal scale, so a row can be read straight up into the profile above it.

**At the scale of the locus the answer is immediate.** Unedited T cells carry 3.1% methylation across the 820 bp CpG island and 36.4% outside it; at day 35 it is 2.2% against 39.1%. The window is two hills with a valley between them: -3,561 to -1,351 bp with a crest of 87.9%, and +1,869 to +2,764 bp cresting at 65.7%. Not one of the 14 CpGs under a T-cell UniBind site lands on a hill, and neither does any of the 95 under a ChIP-Atlas T-cell peak centre: every one of them is in the valley. Factors and methylation occupy different parts of this locus, and the boundary is sharp.

**At the scale of a single protein the question needs methylation to be there at all.** A footprint is a CpG left unmethylated while the same molecule's neighbours within 200 bp are methylated. In the valley of unedited T cells there is nothing for a bound protein to keep off: across the island CpGs the whole range of that statistic is 0.07 at day 6, against 0.67 once CRISPRoff has written methylation in. That is a limit of the measurement and not a negative result, and it is worth stating plainly, because a footprint analysis run there would return zero for a reason that has nothing to do with any protein. Two places remain where the question can be put: outside the island, where these cells are naturally methylated and no editing is involved, and inside the island after CRISPRoff.

| Library | Reads | Molecules 10-90% methylated | CpG island | Outside the island | Footprint measurable in the island |
| --- | --- | --- | --- | --- | --- |
| D6 unedited | 1,134 | 1,058 | 3.1% | 36.4% | no, 3% methylation |
| D6 CRISPRoff | 2,282 | 2,092 | 38.5% | 45.3% | yes |
| D35 unedited | 202 | 198 | 2.2% | 39.1% | no, 3% methylation |
| D35 CRISPRoff | 326 | 323 | 55.7% | 62.0% | yes |

*Table 2. The four T-cell libraries, and where a footprint can be measured in each.*

@@FIG:/home/michalula/code/epicme.bio/epiCode/mesmile/report/figures/fig8_tcell_aggregate.png@@

***Figure 8.** The two tests, as the individual CpGs that go into them.*

> How to read Figure 8: each dot is one CpG and the black bar is the group mean; the count under each column is how many CpGs it holds, which is the first thing to look at. Positive means the CpG is less methylated than its own molecular neighbourhood &#8212; protected. The left panel is outside the island, where methylation is natural; the right panel is inside it, where only the CRISPRoff libraries have any.

**Outside the island one track looked like real protection, and footprints called in the right cells remove it.** The 7 CpGs that fall inside a DNase footprint there are less methylated than their own flanks on the same molecule in all four libraries: +0.032 in unedited day 6, +0.049 in unedited day 35, +0.100 in CRISPRoff day 6 and +0.159 in CRISPRoff day 35. The size follows how much methylation is available to exclude &#8212; 36.4%, 39.1%, 45.3%, 62.0% respectively &#8212; which is what a protein occluding the DNA would produce and what a numerical artefact would not. Against a null that matches CpGs on how many neighbours they have and how far they are from the editing target, p = 0.071, 0.029, 0.0033 and 0.0024; correcting across the six site sets tested gives q = 0.36, 0.18, 0.026 and 0.019.

**Then the same test with T-cell footprints.** Those footprints are Vierstra's calls in K562, so the claim being tested was that a position protected in one cell type is protected here too. It is not. Every released ENCODE DNase-seq experiment in a T-lineage biosample that publishes called footprints &#8212; 428 experiments over 37 biosamples, 4,536 footprints across this window at a median width of 15 bp &#8212; covers 19 of the CpGs outside the island rather than 7, and the contrast is -0.019 in unedited day 6, -0.015 in unedited day 35, -0.026 in CRISPRoff day 6 and +0.013 in CRISPRoff day 35 (p = 0.58 and 0.65 for the two edited libraries). Three of the four run the opposite way to the K562 result. Nor is it K562 chromatin that carries it: ENCODE's own K562 footprint calls, 13 experiments at this locus, give -0.009 in CRISPRoff day 6 (p = 0.69). The lead belonged to one published footprint set, not to T-cell chromatin.

> Why the test cannot be pushed harder. A footprint called in a single experiment is noise, so the panel was also collapsed into consensus tracks at a quarter and at half of the 428 experiments. Outside the island neither threshold leaves a single CpG: not one base out there is called a footprint in even a quarter of them. Every consensus block the T-cell panel does agree on lies inside the CpG island, which is where this score cannot run because there is no methylation to be excluded from. So the honest summary is not that T-cell factors fail to protect their sites outside the island; it is that outside the island, in T cells, there are no reproducible footprints here to test.

> What the K562 paragraph is not. The four libraries share the same seven CpGs, so this is one comparison measured four times, not four independent confirmations; the four p-values are not multiplied. Seven CpGs is few. And the footprints are Vierstra's DNase data in K562, not in T cells &#8212; which is exactly what the next paragraph tests, and the reason this one is reported as a lead that did not survive.

@@FIG:/home/michalula/code/epicme.bio/epiCode/mesmile/report/figures/fig9_tcell_footprints.png@@

***Figure 9.** Footprint depth at every CpG after CRISPRoff, against where the factors sit.*

> How to read Figure 9: one point per CpG, how much less methylated it is than its own neighbours within 200 bp on the same molecule, with the 95% bootstrap interval over molecules behind it. Orange triangles are the CpGs whose dip survives the bootstrap; grey circles are the rest, including the many that run the other way. The lower panel is the same factor rows as Figure 7.

**Inside the island after CRISPRoff the sign is the opposite, and it cannot be trusted.** The 13 island CpGs under a T-cell UniBind site come out *more* methylated than their own flanks, by -0.185 at day 6 and -0.177 at day 35 (matched null p = 0.014 and 0.036; q = 0.12 and 0.22). Taken at face value that would say bound factors here attract the editor rather than block it. They do not sit far enough from it to tell: all thirteen lie between 4 and 176 bp from the CRISPRoff protospacer, so the comparison is confounded with the geometry of where CRISPRoff writes, and dropping the CpGs near the target leaves too few to test. The honest reading is that this particular question is not answerable in an edited sample at this locus.

@@FIG:/home/michalula/code/epicme.bio/epiCode/mesmile/report/figures/fig10_tcell_factors.png@@

***Figure 10.** Left: protection against how much methylation there is to exclude. Right: the same statistic factor by factor.*

> How to read Figure 10: on the left, one point per library, placed by how methylated that library is outside the island; the rising orange line is the gradient described above and the flat blue one is the motif-site comparison that does not show it. On the right, each row is one factor's CpGs inside the island, with the number of CpGs in brackets, after CRISPRoff. Rows to the right of zero are protected, to the left over-methylated. The two blue rows, CTCF and REST, are the only T-cell UniBind factors with three or more CpGs, and both sit on top of the protospacer.

## Where CRISPRoff did not write, and what sits there

CRISPRoff methylates the island, but not evenly, and the gaps are the most informative part of the profile. Taking the methylation each CpG gained, at day 6 and again at day 35, and asking where that gain falls more than 0.10 below the mean of the CpGs within 200 bp at *both* time points, gives 20 CpGs in 6 places. The read depth makes these safe to look at: the largest standard error on any gain quoted here is 0.031.

@@FIG:/home/michalula/code/epicme.bio/epiCode/mesmile/report/figures/fig11_tcell_island_zoom.png@@

***Figure 11.** The CpG island at base resolution: what each CpG gained at day 6 and at day 35, the dips, and every binding site underneath.*

> How to read Figure 11: each lollipop is one CpG; the blue circle is its methylation before editing, the orange triangle after, and the grey stem between them is what CRISPRoff added. The hatched band is the protospacer. Shaded columns are the dips, numbered along the top, cream where the dip is on the target and blue where it is not. The lower panel is every binding site in the same window, one row per source; a site is drawn solid if it falls inside a dip and pale otherwise, and the solid ones are named.

**The first dip is dCas9 itself.** The five CpGs at +39 to +58 bp &#8212; the protospacer and four base pairs past it &#8212; gain 0.11 at day 6 and 0.24 at day 35, against 0.38 in the surrounding 200 bp and 0.59 at the mirror-image position on the other side of the target. The protein is holding the DNA its own methyltransferase would have to reach. This is the expected result and it is the thing to subtract before looking at anything else.

@@FIG:/home/michalula/code/epicme.bio/epiCode/mesmile/report/figures/fig12_tcell_dip_zoom.png@@

***Figure 12.** The two dips that matter, at base resolution, with every factor named.*

> How to read Figure 12: above, the methylation each CpG gained, light bars for day 6 and dark for day 35; the dashed blue line is the average gain at the same distance from the target on the other side, which is the control for the editor simply reaching less far. Below, every binding site in that window with its factor named, coloured by where the site comes from. The count in the corner is how many further factors have a JASPAR motif inside a DNase footprint there, too many to name.

**The second dip is not the target.** Eight CpGs from +114 to +208 bp gain 0.16 and 0.27, against 0.43 at the matching distance upstream. Across the whole 60 to 210 bp band the asymmetry is the same: 0.44 upstream against 0.23 downstream at day 6 (9 CpGs against 12), and 0.64 against 0.35 at day 35. Distance from the target does not explain it.

What is there. A **REST** site, called in T cells themselves &#8212; UniBind in CD4+ T cells and Jurkat &#8212; sitting at the upstream edge of the dip. An **ERG** site beside it. Four of our own meSMiLE panel's best sites, including **ZNF395** at +167, which is the one factor in the whole panel where measured methylation aversion, a predicted loss and demonstrated binding at this locus all meet, and **TET2**, a demethylase. And 20 further factors with a JASPAR motif inside a DNase footprint, dominated by a dense NFKB1/RELA/MAZ/PATZ1/ZNF148 cluster. Any of those could hold the position; this says which to test, not which is right.

**It is not a T-cell peculiarity.** The same stretch in K562 edited with ZFPoff &#8212; a different cell type, a different effector protein, aimed within twenty base pairs of the same place &#8212; gains 0.43 against 0.56 at its mirror. Smaller than in T cells, same direction. Whatever is there belongs to the locus rather than to one experiment.

| Dip | From the TSS | CpGs | Gain D6 / D35 | Mirror D6 | K562 ZFPoff / mirror | Named sites inside it |
| --- | --- | --- | --- | --- | --- | --- |
| 1 | -437 | 1 | 0.23 / 0.39 | 0.24 | 0.26 / 0.36 | K562: WT1; panel: FAM200B, TTF1 |
| 2 | -393 to -374 | 2 | 0.17 / 0.40 | 0.15 | 0.39 / 0.25 | K562: BHLHE40, E2F6, MAX, MITF, MXI1, REST, TFDP1, THAP1; panel: TTF1 |
| 3 | -204 to -156 | 3 | 0.28 / 0.48 | 0.37 | 0.46 / 0.50 | T cells: REST; K562: CREB1, FOXK2, JUN, KLF16, NR2F2, NR2F6, PLAG1, SPI1, ZNF263 |
| on the target | +39 to +58 | 5 | 0.11 / 0.24 | 0.59 | 0.48 / 0.61 | T cells: CTCF; K562: CTCF, CTCFL, NFE2L2; panel: ZNF831, ZNF8 |
| 5 | +114 to +208 | 8 | 0.16 / 0.27 | 0.43 | 0.43 / 0.56 | T cells: REST; K562: ERG; panel: TET2, ZBTB46, ZNF395, ZNF777 |
| 6 | +297 | 1 | 0.12 / 0.27 | 0.23 | 0.21 / 0.54 | K562: E2F6 |

*Table 3. Every dip, what it gains against its mirror, and what sits in it.*

> How to read Table 3: the mirror column is the average gain at the same distance from the protospacer on the opposite side, within 30 bp. A dip whose gain is close to its mirror is explained by distance from the target and means nothing; dips 1 and 2 are in that position and are listed only so that the ones that are not can be judged against them. The named sites are UniBind calls and our own panel's best sites; the JASPAR motifs inside DNase footprints are in *results/tcell_dip_annotation.tsv*, which lists every site in every dip.

**The competing explanation is a nucleosome, and public data can separate the two.** A stretch of a hundred or so base pairs beginning about 110 bp into the transcript is where the +1 nucleosome normally sits, and DNMT3A reaches nucleosomal DNA less easily than free DNA. Our own reads cannot tell a nucleosome from a bound protein, because both are only DNA the enzyme did not reach. Public data can, from two directions. MNase-seq measures nucleosomes outright: a nucleosome protects its own 147 bp from digestion, so signal piles up on it and a nucleosome-free stretch reads low. ATAC and DNase measure the opposite property, how easily an enzyme cuts, and a bound transcription factor and a nucleosome differ there too &#8212; a factor sits inside an accessible stretch and leaves a narrow footprint in it. ENCODE has only two MNase-seq experiments, K562 and GM12878, and none in any T cell, so we read both of those and 14 T-cell ATAC-seq, 1 T-cell DNase-seq and 4 T-cell H3K4me3 tracks over the window, the T-cell tracks all on GRCh38.

**There is no nucleosome there.** The nucleosome signal reads exactly zero across the gap in both cell types &#8212; a run of 201 bp, +32 to +232 from the start site in K562 and 204 bp, +22 to +225 in GM12878 &#8212; while the nucleosomal maximum near this promoter sits upstream, at -376 in K562 and -386 in GM12878. Two cell types put the same boundaries within a dozen base pairs of each other. A zero is worth no more than the data behind it, so it was audited before being believed. These files do mark absent data: each carries 200 NaN bases in this window, in 3 runs at -2745, -1302, -1187, and the gap is not one of them. And the sequence underneath is not a blind spot: every 36-mer and every 50-mer over the zero run is uniquely alignable (minimum alignability 1.000 and 1.000 against 13% of the wider window below 1). That control earns its place, because this window does contain stretches where no read can land and they behave exactly as the gap does: of the 6 zero runs at least 40 bp long, the other 5 sit in sequence with alignability between 0.00 and 0.98, and those are the runs the two cell types share base for base. The gap is the only long one in uniquely alignable sequence.

**How far that goes, and no further.** These tracks are shallow &#8212; 5 reads at the highest point in the whole window &#8212; and an MNase fragment is about 150 bp, so a 200 bp run of zero is a couple of fragments that did not land. Scored against every equally wide stretch of the window in which a read could have landed, the gap is as empty as 108 of 4,710 of them (p = 0.023 in K562, p = 0.024 in GM12878). So: unusual, not unanswerable. The honest reading is that no nucleosome is detectable there, on the only nucleosome data that exists for this locus, and that deeper data could still overturn it.

@@FIG:/home/michalula/code/epicme.bio/epiCode/mesmile/report/figures/fig15_nucleosome.png@@

***Figure 15.** The gap against nucleosomes, open chromatin and the +1 nucleosome mark.*

> How to read Figure 15: on the left, each track is scaled to its own maximum so the shapes can be compared, because the assays have no common unit &#8212; open chromatin in T cells (blue, circles) peaks upstream of the start site and collapses just after it, the nucleosome signal (black, squares) peaks further upstream still and falls to zero across the gap, H3K4me3 (orange, triangles) peaks downstream of the gap, and the grey bars are the methylation CRISPRoff added at each CpG. The shaded column is the gap and the hatched band the protospacer. The three traces disagree about the gap on purpose: that disagreement is the result. On the right, the same data as a test: one point per island CpG, how open that base is against how much methylation the editor managed to add there, with the gap's own CpGs marked.

**It is not open DNA either.** Over the gap, open chromatin runs at 0.19 of its value at the mirror position in ATAC (median over 14 libraries, below the mirror in 14 of 14) and 0.11 in DNase; only 18% of same-width windows inside this island score lower. H3K4me3, the mark carried by the +1 nucleosome, runs at 2.16 of its mirror value but summits +304 bp from the start site &#8212; downstream of the gap rather than over it, which with the MNase places the first nucleosome past the gap, not in it. So the stretch is nucleosome-free and still closed.

**And accessibility predicts where the editor wrote.** Across the island's CpGs, how much methylation CRISPRoff added tracks how accessible that base is: Spearman rho = +0.33, significant in 14 of 14 ATAC libraries. That could be geometry rather than chromatin, since the editor is anchored in the accessible part of the promoter, so distance from the protospacer was ranked out of both sides: the correlation is unchanged at +0.34, significant in 14 of 14. H3K4me3 runs the other way, -0.31, significant in 4 of 4. The editor wrote on open DNA and failed on closed DNA, and the gap is the closed part.

> What the nucleosome measurement is and is not. It is the only direct one available: nucleosome occupancy at base resolution, in two cell types, agreeing. It is also the only hg19 data used anywhere in this note, lifted by a constant offset of 173,345 bp with no indel inside the block; it dates from 2011; and it is K562 and GM12878, not T cells, because no MNase-seq exists for any T cell. The bridge between the cell types is the gap itself: it reproduces in K562 under a different effector, so the stretch the nucleosome map covers is the stretch in question. The accessibility tracks are the right cell type and the wrong measurement; the nucleosome tracks are the right measurement and the wrong cell type. Neither is quietly dropped.

**What this leaves.** The gap is protected from Tn5, from DNase I and from DNMT3A, and yields no nucleosomal fragment. Three enzymes of different sizes and chemistries are kept off roughly two hundred base pairs that carry no nucleosome. That is not the signature of a histone octamer, and it is not the signature of free DNA either; it is what a large, stably bound non-histone occupant looks like. The named candidates in the stretch therefore stand rather than fall &#8212; the REST site called in T cells, the ERG site, our own panel's ZNF395 site, and the NFKB1/RELA/MAZ motif cluster &#8212; and REST in particular is a reasonable fit, since it recruits a corepressor complex far larger than its own footprint. The experiment is unchanged and is now a test of the leading explanation rather than the weaker one: ChIP or CUT&amp;RUN for REST in edited and unedited cells, with MNase in the same cells as the control that this analysis had to borrow from another cell type.

## What this does not show

1. **It is an in vitro prediction transferred onto a genome.** The matrices were measured on naked DNA. The authors themselves note that methylation sensitivity does not guarantee the same behaviour in a cell, where chromatin, cofactors and competition with methyl-binding proteins intervene. Their own cell-level validation is in HEK293 and HEK293T; there is no K562 experiment anywhere in the paper.
2. **No strong site.** 1 of 43 motifs beats a dinucleotide-preserving shuffle at p &lt; 0.05, which is roughly the chance expectation for that many tests. Everything here concerns sites of ordinary quality.
3. **Methylation is averaged over molecules.** The formula takes the fraction of methylated molecules in the population, whereas a protein encounters one molecule in one state. Our nanopore reads would support the per-molecule calculation; it has not been done.
4. **CpGs are treated as independent.** The predicted score is linear in each CpG's methylation, with no interaction between neighbouring CpGs in a site.
5. **Short motifs saturate.** CXXC4 and TET2 are six base pairs long and reach their perfect consensus somewhere in 6 kb by chance alone. Their rows need that discount.
6. **Expression was not checked.** Whether these factors are present in K562 at all is unverified, and a factor with a perfect site and no expression is irrelevant.
7. **A footprint cannot be measured where there is no methylation.** The CD55 CpG island in unedited T cells is 2 to 3% methylated, so the single-molecule footprint test returns nothing there for a reason that has nothing to do with binding. Only the flanks, and the island after CRISPRoff, carry enough methylation to test at all.
8. **The T-cell footprint result rests on seven CpGs**, called from DNase data in K562 rather than in T cells, and the inside-island result is confounded with the position of the CRISPRoff protospacer.

> One discrepancy inside the source paper is worth recording, since it affects any count quoted from it. The abstract says 11 factors prefer methylated DNA; the results section says 14. Supplementary Data 5 resolves it: 6 'methyl plus' plus 8 'weak methyl plus' make 14, and 7 plus 6 make the 13 on the averse side. The 11 appears to be the subset the authors validated in cells. This analysis uses the table throughout.

## What to do next

1. **Explain the molecules that did not move.** The per-molecule pass says a fifth to two fifths of CD55-HIGH molecules carry no methylation at a given factor's sites. Whether that is one unedited subpopulation shared across factors, or a different set of molecules each time, is answerable from the same reads and decides whether this is incomplete editing or position-specific resistance.
2. **Find what occupies +114 to +208.** The stretch carries no nucleosome in either cell type with a nucleosome map, yet three enzymes cannot reach it, which points at a bound complex rather than chromatin. ChIP or CUT&amp;RUN for REST in edited and unedited cells is the first test, with ERG and ZNF395 behind it; MNase in the same T cells would remove the one cross-cell-type step this argument still takes.
3. **Get DNase or ATAC footprints in these T cells.** The one positive signal in our own reads &#8212; CpGs under a footprint being less methylated than their flanks, by more as more methylation is available &#8212; currently borrows its footprint positions from K562 and rests on seven CpGs. T-cell footprints would both widen the test and make it about the right cell type.
4. **Ask Ella which step drops CTCF** from her fourteen, given its 20 footprint-backed sites here. CTCF is half of the standing hypothesis.
5. **CUT&amp;RUN on the sorted fractions, starting with ZNF395.** It is the one factor where measured methylation aversion, a predicted loss and demonstrated binding here all meet. This is also what the existing CTCF and NRF1 hypothesis lacks, since the ENCODE catalogue was generated on an unsorted population.
6. **Use the assay as an external test for MethylSeqNet.** meSMiLE-seq measures the sign and size of the effect of methylating a CpG, which is what a methylation-conditioned sequence model claims to predict. A probe set built from the released matrices &#8212; 78 sequence pairs differing only in their methylation mask &#8212; is in the repository with a scoring protocol.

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
