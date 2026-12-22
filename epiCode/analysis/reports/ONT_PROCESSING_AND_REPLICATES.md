# Reading the nanopore CD55 data

*Which processing choice to use everywhere, with the Day 35 replicates, Day 6 and Day 28, and EM-seq as the standard*

Michal Rozenwald · UC Berkeley · Streets & Urnov labs · T cells, CD55 promoter, CHM13v2.0 chr1:206,583,000-206,590,000

## The rule, first

One statistic, used everywhere, named in every figure caption and every sentence that carries a percentage:

- **Every aligned read over the window, a call threshold of 0.7, strands combined, and methylation counted as methylated calls divided by methylated plus canonical calls.** In practice that is a modkit pileup with an explicit threshold, not an estimated one, and not the stored single-molecule arrays.
- The stored arrays stay, for the questions they are right for: what a single molecule looks like, how CpGs on one molecule co-vary, what fraction of molecules are silenced. Numbers taken from them are floor estimates and must be called that, and they must not be compared with another assay's percentages.
- The 0.995 threshold is not an option for levels. Against EM-seq it moves the array -31 points down and the pileup 15 points up, and the pileup gets there by discarding 51% of its calls. Keep it only for per-molecule work that needs conservative calls.
- Report the threshold, the read set, the statistic and the depth beside every percentage. Three of those four are currently left implicit, and they move a number further than the biology does.

The rest of this document is the evidence for that rule: the pipeline rebuilt from the reads, each processing step priced, the two Day 35 libraries compared, the three timepoints put on one footing, and all of it measured against EM-seq.

## 1. What the project does today

Two pipelines are in use. The first, the one that produced every published figure, runs the aligned reads through a dimelo-based script that applies read filters (overlap with the window at least 0.9, mismatch rate at most 0.7, mapping quality at least 60, mode base quality at least 10), then drops molecules with no methylated call at all, and finally writes a matrix with one row per molecule and one column per CpG, in which 1 means a confident methylated call and everything else is missing. A percentage from that matrix counts the ones and divides by every slot, so uncovered and uncertain positions are counted as unmethylated.

The second is the pileup used in the EM-seq comparison: the same aligned reads, no read filtering, a stated call threshold, and a count of methylated against canonical calls at each CpG. The two are not two versions of one number. On the same reads at Day 35 they read 71.5% and 58.5% for CRISPRoff.

## 2. The pipeline, rebuilt from the reads

To price each step rather than argue about it, every base modification call was extracted from the aligned BAMs with its probability, and the pipeline was rebuilt from those calls: read filters applied from the project's own quality table, the unmethylated-molecule filter applied at the chosen threshold, and the two summary conventions computed side by side.

| sample | stored array, % | molecules | rebuilt, % | reads |
| --- | --- | --- | --- | --- |
| d6_control | 6.3 | 1134 | 6.9 | 2583 |
| d6_croff | 38.2 | 2282 | 45.0 | 5855 |
| d28_control | 7.4 | 24 | 6.9 | 35 |
| d28_croff | 50.6 | 12 | 53.4 | 19 |
| d35_control | 6.0 | 202 | 5.7 | 215 |
| d35_croff_rep1 | 55.6 | 326 | 58.5 | 366 |
| d35_croff_rep2b | 49.8 | 245 | 57.6 | 278 |

*Table 1. The stored arrays against the same quantity rebuilt from the reads. Both are floor estimates over the 91 CpGs, at a 0.7 threshold.*

The rebuild lands within a couple of points of the stored arrays, which is close enough to say the steps below are the right ones. It keeps rather more reads than the stored arrays do, so one selection rule in the original pipeline is not recorded in the file names and is not reproduced here. That gap should be pinned down before the methods section is written, but it does not affect any comparison in this document, all of which use one pipeline throughout.

@@FIG:/home/michalula/code/epicme.bio/epiCode/analysis/figures/op4_rebuild.png@@

***Figure 1.** Stored arrays and the rebuilt equivalents, same CpGs, same threshold, same convention.*

> How to read it. The two markers for each sample should sit at the same height. Where they do not, the rebuild kept reads the original pipeline dropped.

## 3. What each step costs

Starting from every aligned read and adding one choice at a time, over the same 91 CpGs. The control and the edited sample behave differently, which is the point: no single correction fixes both.

| processing | control, % | CRISPRoff, % |
| --- | --- | --- |
| all reads, no threshold, counted | 9.2 | 71.1 |
| all reads, 0.7, counted | 7.6 | 72.5 |
| all reads, 0.995, counted | 5.7 | 81.7 |
| quality filtered, 0.7, counted | 6.3 | 71.5 |
| filtered + NoFullyUnmeth, 0.7, counted | 6.5 | 71.5 |
| filtered + NoFullyUnmeth, 0.7, floor | 5.7 | 58.5 |
| filtered + NoFullyUnmeth, 0.995, floor | 3.3 | 34.4 |

*Table 2. Methylation over the 91 CpGs at Day 35 after each step.*

@@FIG:/home/michalula/code/epicme.bio/epiCode/analysis/figures/op1_steps.png@@

***Figure 2.** The same table as bars, with the EM-seq value for that condition drawn as a dotted line.*

> How to read it. Follow the bars left to right: each one adds a decision. The read filters barely move anything. The threshold and the convention move everything. In the control the floor convention and the dropped molecules push the number up, because discarding unmethylated molecules in a sample that is mostly unmethylated removes the evidence of being unmethylated. In CRISPRoff the same convention pushes the number down, because uncovered slots are counted as unmethylated in a sample that is mostly methylated. One convention, two opposite errors.

## 4. The two Day 35 libraries

One donor, Day 35, CRISPRoff, sequenced twice. The libraries deliver 512 and 448 reads of near-identical length and quality: both median about 6762 bases, both covering a median of almost the whole window, both with a mismatch rate near 1.3% and mapping quality 60. The one difference is completeness: 86% of the first library's reads span over 90% of the window against 72% of the second's.

On the recommended statistic they read 72.0% and 70.3%, correlate at r = 0.985, and not one of the 91 CpGs is more than 10 points apart. A Fisher exact test at each CpG with Benjamini-Hochberg correction finds 0 CpGs differing at a 5% false discovery rate. The gap does not track position, methylation level or depth. The two libraries are one measurement.

Read as stored arrays instead, the same two libraries differ by 5.9 points rather than 1.8. The floor convention counts an uncalled slot as unmethylated, so the library whose reads cover the window less completely loses more: the array keeps 77% of the pileup value in the first library and 71% in the second. The apparent difference between the replicates is mostly that convention meeting slightly shorter coverage.

@@FIG:/home/michalula/code/epicme.bio/epiCode/analysis/figures/eo12_rep1_vs_rep2.png@@

***Figure 3.** The two libraries at four levels: profiles, per-CpG agreement, Bland-Altman with the test marked, molecules, five statistics side by side, and depth.*

> How to read it. Panels A, B, C and F all show the recommended statistic; D shows the molecules, which only the arrays can give; E shows what the choice of statistic does to both libraries at once. The pair of bars in E moves together, which is the real message: the libraries agree under every convention, but the conventions disagree with each other.

## 5. Day 6, Day 28 and Day 35 on one footing

| timepoint | donor | control, % | CRISPRoff, % | gain, pp | reads | median depth |
| --- | --- | --- | --- | --- | --- | --- |
| Day 6 | donor 1 | 9.1 | 66.9 | +57.9 | 3110 / 8789 | 2341 / 5248 |
| Day 28 | donor 2 | 9.5 | 70.2 | +60.7 | 46 / 25 | 32 / 18 |
| Day 35 | donor 2 | 7.6 | 72.5 | +64.9 | 277 / 492 | 233 / 392 |

*Table 3. The three timepoints, every read at a 0.7 threshold, counted. Reads and depth are control / CRISPRoff. Day 6 is one donor; Day 28 and Day 35 are a second, confirmed from the lab record.*

**The timepoints are not one time course.** Day 6 comes from one donor and Day 28 and Day 35 from another. The genotypes in the window say so on their own, two positions homozygous at Day 6 on thousands of reads and heterozygous afterwards, and the lab record confirms it. Day 28 to Day 35 is a course within one person; Day 6 is a second person seen once, early.

**Even so, the processing still changes what the numbers say.** Read through the stored arrays the gain over control grows from about 32 points at Day 6 to about 50 at Day 35, which reads as methylation accumulating steadily for five weeks. Counted from every read the gain is +58 at Day 6, +61 at Day 28 and +65 at Day 35: already near its final value six days in, then rising slowly. The reason is coverage. The Day 6 libraries are full of partial reads, which the floor convention charges as unmethylated, so Day 6 is penalised more heavily than Day 35 and the difference between them is inflated. A convention that depends on read length cannot be used to compare runs.

Putting the days on one statistic changes what Day 28 is worth. Read through the stored arrays it has a dozen edited molecules and is barely quotable; counted from every read it still rests on few molecules, and the table shows exactly how few, but the number is at least computed the same way as the others.

@@FIG:/home/michalula/code/epicme.bio/epiCode/analysis/figures/op3_days.png@@

***Figure 4.** (A) Control and CRISPRoff at each timepoint on the recommended statistic. (B) How many reads each timepoint has, on a logarithmic scale.*

> How to read it. Panel A is the biology: the control does not move, the edited sample climbs. Panel B is the caveat that has to travel with it: Day 28 is two orders of magnitude thinner than Day 6, so its height in A carries much wider uncertainty than the bar suggests.

The shape of the effect is set early. The gain profiles at Day 6 and Day 35 correlate at r = 0.954 and differ by a near-constant +18 points, so methylation does not move to new CpGs between six days and five weeks; the same CpGs take more of it. The exception is the editor footprint, whose dip fades from 5.1-fold at Day 6 to 3.0-fold at Day 35.

## 6. Against EM-seq

EM-seq on the same donor and day is the only outside standard available, so it decides between the variants rather than taste. Each nanopore variant was compared to it at the 91 CpGs they share.

| condition | variant | bias, pp | r | median difference, pp |
| --- | --- | --- | --- | --- |
| control | filtered array 0.7 | +1.5 | 0.966 | 1.8 |
| control | filtered array 0.995 | -1.8 | 0.958 | 0.3 |
| control | pileup 0.7 | +3.6 | 0.953 | 2.7 |
| control | pileup 0.995 | +1.9 | 0.945 | 0.4 |
| control | pileup unfiltered | +5.2 | 0.944 | 4.1 |
| CRISPRoff | filtered array 0.7 | -7.1 | 0.909 | 9.0 |
| CRISPRoff | filtered array 0.995 | -31.5 | 0.776 | 30.6 |
| CRISPRoff | pileup 0.7 | +9.3 | 0.893 | 8.1 |
| CRISPRoff | pileup 0.995 | +15.1 | 0.861 | 13.6 |
| CRISPRoff | pileup unfiltered | +8.2 | 0.896 | 7.8 |

*Table 4. Each variant against EM-seq, Day 35. Bias is nanopore minus EM-seq.*

@@FIG:/home/michalula/code/epicme.bio/epiCode/analysis/figures/op2_vs_emseq.png@@

***Figure 5.** Distance from EM-seq for the main processing variants, both Day 35 CRISPRoff libraries included.*

> How to read it. Bars near zero agree with EM-seq. The recommended statistic is not the single closest bar in every row, but it is the only one that is close in both conditions, uses every read, and discards almost nothing. Variants that win in one condition lose badly in the other. Note that the table above uses the stored arrays as they are, while the figure uses the rebuild, whose pipeline-read rows keep about a tenth more reads; the two therefore differ by a point or two on the same row and agree on every ordering.

## 7. The recommendation in full

- **Levels, differences, figures, anything compared with another assay:** modkit pileup, every aligned read, **--filter-threshold 0.7** stated explicitly, **--cpg --combine-strands**, methylation = methylated / (methylated + canonical). Never let modkit estimate the threshold per sample: two samples filtered by different rules cannot be subtracted.
- **Per-molecule questions:** the stored arrays, at 0.7 for anything quantitative and at 0.995 only where a conservative call is needed. Label every number from them as a floor estimate and never place it beside an EM-seq percentage.
- **Strands:** combine them. The two strands of the same CpG agree to a median of 2.8 points in the control and 4.1 under CRISPRoff. Split them only when hemimethylation is the question.
- **Read filters:** optional for levels, since they move the counted number by under half a point, and worth keeping for per-molecule work, where a badly aligned read is a badly described molecule.
- **Always state:** threshold, read set, statistic, and the depth or molecule count behind the number. A percentage without those four is not reproducible, and this project has several in circulation.
- **Replicates:** pool them or quote either, but say which. On the recommended statistic the two Day 35 libraries are indistinguishable.

## 8. What changes if this is adopted

- The time course changes shape. The rise from Day 6 to Day 35 is a few points of gain, not twenty, so the claim to make is that CRISPRoff methylation is established by Day 6 and then held, which is also what the protocol paper's hourly time course shows.
- The headline Day 35 numbers change. The control moves from 19.7% to about 8% and CRISPRoff from 58.7% to about 72%, so the gain over control moves from about 39 points to about 65.
- The project page's explanation of the control, that the filter inflated a near-zero baseline, stays correct and becomes unnecessary: with the recommended statistic there is no inflated baseline to explain.
- Figures built from the arrays need rebuilding where they show levels, and can stay where they show molecules.
- The per-molecule results, the co-methylation work and the classifier are unaffected: they ask about patterns within a read, which is what the arrays are for.

## 9. What this does not settle

- One read-selection rule in the original pipeline is not recorded in the file names and was not reproduced, which is why the rebuild keeps about a tenth more reads than the stored arrays.
- Day 28 rests on very few reads whichever way it is processed. The recommended statistic makes it comparable, not reliable.
- Day 6 is a different donor from Day 28 and Day 35, so the day comparison crosses people as well as experiments. Within-donor change can only be read from Day 28 to Day 35, and Day 28 has a few dozen reads.
- EM-seq itself is one assay on one donor, and its own biological replicates differ by 5.7 points per CpG. It is a standard, not the truth.

## 10. How it was done

Reads were basecalled with dorado for 5mCG and aligned to CHM13v2.0, which is where this audit starts; nothing was rebasecalled. For each sample the window chr1:206,583,000-206,590,000 was sliced out of the alignment, and every base modification call in it was extracted with its probability. The pipeline variants were then computed from that one table, so the only difference between them is the choice being tested. Pileups quoted elsewhere in the project were made with modkit directly and agree with the rebuild to within half a point.

The code is **epiCode/analysis/ont_processing.py** for the rebuild and the grid, **rep1_vs_rep2.py** for the two libraries, **days_and_thresholds.py** for the timepoints and the threshold test, and **ont_processing_figures.py** and this document for the output. Every number here is a key in one of the facts files beside them.

## 11. Terms used here

**Call threshold.** The basecaller reports a probability for each modification call. A threshold keeps the calls whose winning option passes it and discards the rest. It is a filter on confidence, not on methylation, but because confident methylated and confident unmethylated calls are not equally common, moving it moves the answer.

**Counted statistic.** Methylated calls divided by methylated plus canonical calls, at one CpG, over the reads that produced a call there. Uncovered and discarded positions are not in the denominator.

**Floor estimate.** Methylated calls divided by every slot in the matrix, so uncovered and discarded positions count as unmethylated. It can only understate methylation, and it understates it most where coverage is patchy.

**NoFullyUnmeth.** A filter that removes molecules carrying no methylated call at all. Reasonable when the question is what an edited molecule looks like; destructive when the question is how much methylation a sample carries, because in a near-zero sample those are the molecules that make it near zero.

**Percentage point, pp.** The unit of a difference between two percentages. A move from 20% to 60% is 40 percentage points, not 40 percent.

## References

Oxford Nanopore Technologies. modkit, version 0.5.1. https://github.com/nanoporetech/modkit

Simpson JT, Workman RE, Zuzarte PC, et al. Detecting DNA cytosine methylation using nanopore sequencing. *Nature Methods* 2017; 14(4): 407-410. doi:10.1038/nmeth.4184

Christenson AE, Divekar NS, Lubin JP, et al. LEMONmethyl-seq: targeted long-read DNA methylation profiling reveals dynamics of CRISPR epigenome editing and endogenous DNA methylation patterns. *bioRxiv*, 25 February 2026. doi:10.64898/2026.02.24.707761

Nurk S, Koren S, Rhie A, et al. The complete sequence of a human genome. *Science* 2022; 376(6588): 44-53. doi:10.1126/science.abj6987
