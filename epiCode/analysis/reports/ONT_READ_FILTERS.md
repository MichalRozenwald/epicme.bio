# Which read filters change the answer

*The six tests the array pipeline applies, priced one at a time, against EM-seq and across Days 6, 28 and 35*

Michal Rozenwald · UC Berkeley · Streets & Urnov labs · T cells, CD55 promoter, CHM13v2.0 chr1:206,583,354-206,589,854, 137 CpGs, 91 of them shared with EM-seq

## The short answer

The array pipeline applies six tests to a read before that read is allowed into a methylation number. Applied one at a time to the same reads, four of the six remove nothing that the others have not already removed. The two that do the work are the mode base quality and the requirement that a read span the window from end to end, and between them they discard a quarter of the Day 35 reads and three quarters of the Day 6 reads.

- **How much the filters matter depends entirely on how methylation is then summarised.** On the counted convention, throwing away 30% of the Day 35 CRISPRoff reads moves the answer by 1.0 percentage points. On the floor convention the same reads move it by 4.8 points, and at Day 6 by 16.3.
- **Filtering is largely a repair for the floor convention, not a correction to the biology.** The floor counts an uncalled position as unmethylated, so it rewards you for deleting the reads with gaps in them. The counted convention never had that problem, which is why filtering barely moves it.
- **So the recommendation stands, and now rests on something firmer: report a counted percentage at a 0.7 threshold.** Not because it is closest to EM-seq in absolute value, which it is not, but because it is the only variant whose value does not depend on which filters happened to be switched on.

> This revises one line in the previous processing report, which recommended the counted pileup partly on the grounds that it tracked EM-seq better. On the properly rebuilt filter cascade that is no longer true for the edited condition: counted runs +8.3 points above EM-seq and floor -4.2 below it. The recommendation is the same; the reason for it is different, and the offset must now be quoted whenever the counted number is.

## Where the filters come from

They are not in a configuration file. They are set in the notebook that builds the per-molecule arrays, <code>epiCausality/.../day_35/croff/replica_1/analyze_single_reads/20251109_exact_filtered_reads.ipynb</code>, and the quantities they test are computed in <code>epiCode/utils/funcs_check_quality_bams.py</code> and applied in <code>funcs_extract_mC_profiles_from_BAMs.py</code>. Two of the six are not visible in the file names the pipeline writes, which is why they were missing from the earlier audit.

| Test | Threshold | Where it is set |
| --- | --- | --- |
| Mapping quality | at least 60 | threshold_mapping_qualities |
| Mode base quality | at least 10 | threshold_mode_base_qualities |
| Fraction of the window aligned | at least 0.9 | threshold_fraction_overlap_aligned |
| Fraction of the read mismatching | at most 0.7 | threshold_fraction_mismatches |
| Read spans the window end to end | yes | keep_full_coverage_reads_only, remove_reads_that_dont_fully_cover_region |
| Read carries a methylated call | at least one | NoFullyUnmeth |

*Table 1. The six tests, with the parameter that sets each one. The window is CHM13v2.0 chr1:206583354-206589854, 6,500 bp, 137 CpGs, of which 91 lie inside the EM-seq amplicon.*

The two that were invisible are the last two. **Spanning** is stricter than the 0.9 overlap it sits next to: a read can cover 95% of the window and still start inside it. **NoFullyUnmeth** is not a threshold at all but a consequence of how the matrix is built, since a read with no methylated position contributes no rows and therefore disappears.

### The metrics were re-derived, not trusted

Every metric was recomputed from the aligned BAMs with the definitions copied out of the project's own code, and then checked against the tables the project saved. Across all seven samples and 15,100 reads, mapping quality, the aligned fraction and the mismatch count agree exactly, read for read. Mode base quality agreed once the tie rule was matched: where two quality values are equally common, SciPy returns the smaller, and so now does this. The Day 6 and Day 28 tables were written before the mode-base-quality column existed, so that filter could not be checked from them at all; it can be now.

## Which filter actually removes anything

@@FIG:/home/michalula/code/epicme.bio/epiCode/analysis/figures/of2_cost.png@@

*Figure 1. Left: for each sample, the share of reads removed by each filter, applied in the pipeline's own order, with the surviving count at the right. The two filters that remove no read in any sample, the mismatch test and NoFullyUnmeth, are left out of the bars. Right: the same cascade for Day 35 CRISPRoff, one filter at a time removed from the full set, showing what each contributes that the others do not.*

> **How to read Figure 1.** In the left panel a long coloured bar means an expensive filter. In the right panel a bar of zero means that filter is redundant: everything it would have removed is already gone. Only two bars on the right are not zero.

Of the six tests, the mismatch test and NoFullyUnmeth remove nothing anywhere. A read would need to mismatch over 70% of its own length to fail the first, and in a window whose flanks are methylated in every condition there is no read without a methylated call to fail the second. Mapping quality and the aligned fraction remove reads only because they are applied before the spanning test; dropped from the full set, neither changes the count by a single read. The cascade is, in effect, two filters wearing six names.

| Sample | Reads over the window | Reads kept | Kept, % | Costliest filter |
| --- | --- | --- | --- | --- |
| Day 6 control | 3,539 | 1,423 | 40 | mode base quality |
| Day 6 CRISPRoff | 10,130 | 2,635 | 26 | mode base quality |
| Day 28 control | 53 | 29 | 55 | mode base quality |
| Day 28 CRISPRoff | 28 | 13 | 46 | mode base quality |
| Day 35 control | 290 | 218 | 75 | mode base quality |
| Day 35 CRISPRoff | 510 | 358 | 70 | mode base quality |
| Day 35 CRISPRoff rep 2B | 444 | 271 | 61 | aligned fraction |

*Table 2. Reads surviving the full cascade, at a 0.7 call threshold. The last column is the single most expensive filter for that sample.*

The cost is wildly uneven. Day 35 keeps three reads in four; Day 6 CRISPRoff keeps one in four. Mode base quality is the reason, and it is a property of the sequencing run rather than of the biology, so the filter silently reweights the time course.

## What the filters do to the number

@@FIG:/home/michalula/code/epicme.bio/epiCode/analysis/figures/of1_cascade.png@@

*Figure 2. The cascade applied step by step at Day 35, control on the left and CRISPRoff on the right. Top: reads surviving each step. Bottom: methylation over the 91 CpGs of the EM-seq amplicon, under both summary conventions, at the same steps.*

> **How to read Figure 2.** Follow the two lines in the bottom panels from left to right. A flat line means the filters do not matter for that convention. The dark line is flat; the coloured one is not.

At Day 35 CRISPRoff the counted value walks from 72.0% to 71.0% while the read count falls from 510 to 358. The floor value walks the other way, from 53.7% to 58.5%, because each discarded read was contributing empty slots that the floor was reading as unmethylated. The two conventions respond to filtering in opposite directions, which is worth stating plainly: a filter that improves one makes the other worse.

@@FIG:/home/michalula/code/epicme.bio/epiCode/analysis/figures/of3_spread.png@@

*Figure 3. Every sample, at a 0.7 threshold. The dot is the value on all reads, the dash the value after the full cascade, the shaded bar the range covered along the way, and the number the distance travelled.*

> **How to read Figure 3.** Short bars mean the answer is insensitive to filtering. Compare the grey bar with the orange one in each pair; the grey ones are short everywhere.

The counted convention moves by at most 2.9 percentage points in any sample. The floor convention moves by up to 16.3, and the largest moves are in the edited samples, which are the ones the biological claims rest on.

## Against the orthogonal chemistry

EM-seq measured the same donor at the same Day 35 over the same 91 CpGs, with a different chemistry: 4.4% in the control and 62.7% under CRISPRoff, a gain of 58.3 percentage points. It is not a gold standard, but it is an independent one, and it is the only external check available here.

@@FIG:/home/michalula/code/epicme.bio/epiCode/analysis/figures/of4_vs_emseq.png@@

*Figure 4. Every combination of read set, call threshold and summary convention at Day 35, plotted as its distance from the EM-seq value for the same condition. Dark bars are the counted convention, orange bars the floor. The percentage printed beside each bar is the nanopore value itself.*

> **How to read Figure 4.** Nearer the vertical line is nearer EM-seq. The control panel is almost a straight line, so the control cannot discriminate between the variants; the CRISPRoff panel is where they separate.

| Variant | Control, % | Bias, pp | CRISPRoff, % | Bias, pp | r, CRISPRoff |
| --- | --- | --- | --- | --- | --- |
| All reads, 0.7, counted | 8.0 | +3.6 | 72.0 | +9.3 | 0.893 |
| Full cascade, 0.7, counted | 6.7 | +2.3 | 71.0 | +8.3 | 0.893 |
| All reads, 0.7, floor | 5.9 | +1.5 | 53.7 | -9.0 | 0.907 |
| Full cascade, 0.7, floor | 5.5 | +1.0 | 58.5 | -4.2 | 0.911 |
| Full cascade, 0.995, counted | 5.6 | +1.2 | 76.7 | +14.0 | 0.860 |
| Full cascade, 0.995, floor | 2.5 | -1.9 | 34.4 | -28.3 | 0.791 |

*Table 3. The four variants in circulation, at Day 35, against EM-seq. Bias is the mean nanopore minus EM-seq difference over the 91 CpGs; r is the per-CpG Pearson correlation.*

Three things follow. First, the control is uninformative: every variant lands within a few points of EM-seq because there is almost nothing to measure. Second, under editing the counted convention runs high and the floor runs low, and the filtered floor is nearer in absolute value. Third, the 0.995 threshold is indefensible for levels under either convention, and that conclusion is unchanged: it costs -28.3 points on the floor and +14.0 on the counted.

The per-CpG correlation barely separates the variants at all: every one of them reproduces the shape of the EM-seq profile to within a few hundredths of r. What changes between them is the level, not the pattern. Any claim about which CpGs move is safe under all of these choices; any claim about how much they move is not.

## Why this matters for the time course

@@FIG:/home/michalula/code/epicme.bio/epiCode/analysis/figures/of5_days.png@@

*Figure 5. The difference between CRISPRoff and control at each timepoint, computed four ways from the same reads. The dotted line is the EM-seq gain at Day 35.*

> **How to read Figure 5.** Compare the three bars within each group. A group whose bars rise steeply says methylation accumulated between Day 6 and Day 35; a flat group says it did not. The two leftmost groups and the two rightmost groups disagree about that.

Read on the counted convention, the editing gain is 55, 62 and 64 percentage points at Days 6, 28 and 35. Read on the unfiltered floor it is 28, 38 and 48. The first is a mark that is already near its ceiling at Day 6 and consolidates slightly; the second is a mark that grows by two thirds over five weeks. They are the same reads.

- The apparent climb from Day 6 to Day 35 is mostly an artefact of the floor convention interacting with coverage, and the filters only partly repair it. Day 6 was sequenced far more deeply and loses three quarters of its reads to the filters, Day 35 loses a quarter, so the repair is itself uneven across the timepoints.

> Separately from any of this: Day 6 is a different donor from Days 28 and 35, confirmed from the lab record and visible in the genotypes at five heterozygous positions. The three timepoints are not one person's time course, whichever convention is used.

## The stored arrays cannot be reproduced exactly

With the filters now fully known, the rebuild should land on the stored per-molecule arrays. It does not, in either read count or value.

| Sample | Molecules stored | Reads rebuilt | Stored floor, % | Rebuilt floor, % | Difference, pp |
| --- | --- | --- | --- | --- | --- |
| Day 6 control | 1,134 | 1,423 | 6.3 | 6.4 | +0.1 |
| Day 6 CRISPRoff | 2,282 | 2,635 | 38.2 | 50.5 | +12.3 |
| Day 28 control | 24 | 29 | 7.4 | 5.8 | -1.6 |
| Day 28 CRISPRoff | 12 | 13 | 50.6 | 55.9 | +5.2 |
| Day 35 control | 202 | 218 | 6.0 | 5.5 | -0.5 |
| Day 35 CRISPRoff | 326 | 358 | 55.6 | 58.5 | +2.9 |
| Day 35 CRISPRoff rep 2B | 245 | 271 | 49.8 | 57.5 | +7.8 |

*Table 4. The stored arrays against the same quantity rebuilt from the reads with the full cascade at a 0.7 threshold, over the 91 CpGs.*

Five of the seven sit within a few points, with the rebuild keeping 8 to 25% more reads. Two do not. The Day 6 CRISPRoff array reads 12 points below anything the rebuild produces at any combination of these filters, and the Day 35 replicate 2B array reads 8 points below. Those two cannot be explained by read selection, and the most likely causes are a different source BAM or an older version of the extraction code. Until that is resolved, numbers quoted from those two arrays should be treated as unverified.

## What to do

- **Quote a counted percentage at threshold 0.7, over all aligned reads, strands combined.** In practice a modkit pileup with an explicit threshold. State the threshold in the caption. It is the one number that does not change when somebody reruns the pipeline with a different filter set.
- **Quote the offset with it.** Against EM-seq on matched CpGs this convention runs +3.6 points in the control and +9.3 under CRISPRoff. The gap is real and probably reflects 5mC overcalling by the R9 model at high methylation; it is not a reason to prefer a convention whose own bias happens to cancel it.
- **Keep the arrays for per-molecule questions only**: what one molecule looks like, how CpGs co-vary along it, what fraction of molecules are silenced. Never compare a floor estimate with another assay's percentage.
- **Drop four of the six filters, or keep them and say so.** The mismatch test and NoFullyUnmeth remove nothing; mapping quality and the aligned fraction remove nothing once spanning is required. Keeping them is harmless but it disguises how few decisions are actually being made.
- **Reconsider mode base quality at 10.** It is the most expensive filter by far, it removes three quarters of the Day 6 CRISPRoff reads, it is applied unevenly across the timepoints, and on the counted convention it changes the Day 35 answer by under one percentage point. If it stays, it must be applied identically to every sample that enters a comparison.
- **Regenerate the Day 6 CRISPRoff and Day 35 replicate 2B arrays**, or stop using them. They do not reproduce.

## How this was computed

Three scripts, all in <code>epiCode/analysis/</code>, each writing its numbers to a file so that no figure or sentence here carries a typed value:

1. <code>ont_read_qc.py</code> recomputes every per-read metric from the aligned BAMs with the project's own definitions and writes <code>data/emseq_ont/ont_read_qc.csv</code>. Validated against the project's saved tables, read for read.
2. <code>ont_filters_compare.py</code> applies the filters cumulatively and one-left-out, crossed with three call thresholds and both summary conventions, and writes <code>ont_filter_ladder.csv</code>, <code>ont_filter_per_cpg.csv</code> and <code>facts_ont_filters.json</code>.
3. <code>ont_filters_figures.py</code> draws the five figures; <code>ont_filters_report.py</code> builds this document.

Methylation calls come from <code>modkit extract calls</code> run over the region of interest on the same aligned BAMs the arrays were built from, so the comparison is between summarisation choices and nothing else. Basecalling and alignment are unchanged throughout: dorado with <code>dna_r9.4.1_e8_sup@v3.3</code> and <code>--modified-bases 5mCG</code>, trimmed with the SQK-CS9109 kit setting, aligned to CHM13v2.0 with <code>dorado aligner</code>, exactly as in the project's own <code>20251012_script_t2t_v2_align.bash</code>.

## Definitions

**Counted percentage.** Methylated calls divided by methylated plus canonical calls, over the calls that survive the probability threshold. A true fraction of the positions actually measured. This is what a modkit pileup reports.

**Floor estimate.** Methylated calls divided by every slot in the read-by-CpG matrix, so an uncovered or discarded position counts as unmethylated. It can only understate methylation, and it understates it most where coverage is patchy. This is what the stored arrays give, because they encode 1 for methylated and nothing at all for everything else.

**Call threshold.** The probability a 5mC call must reach to be used. Calls below it are discarded on the counted convention and read as unmethylated on the floor, which is why the threshold and the convention cannot be chosen independently.

**Mode base quality.** The most common per-base quality value in a read. A read-level proxy for basecalling quality; on R9 data it is close to bimodal, which is why a threshold of 10 removes whole classes of reads rather than a smooth tail.

**Spanning.** The read starts at or before the window and ends at or after it. Stricter than requiring a given fraction of the window to be aligned, because a read can cover most of a window from the inside.

**Percentage point, pp.** The unit of a difference between two percentages. A move from 20% to 60% is 40 percentage points, not 40 per cent.

## References

Oxford Nanopore Technologies. modkit, version 0.5.1. https://github.com/nanoporetech/modkit

Oxford Nanopore Technologies. dorado. https://github.com/nanoporetech/dorado

Simpson JT, Workman RE, Zuzarte PC, et al. Detecting DNA cytosine methylation using nanopore sequencing. *Nature Methods* 2017; 14(4): 407-410. doi:10.1038/nmeth.4184

Christenson AE, Divekar NS, Lubin JP, et al. LEMONmethyl-seq: targeted long-read DNA methylation profiling reveals dynamics of CRISPR epigenome editing and endogenous DNA methylation patterns. *bioRxiv*, 25 February 2026. doi:10.64898/2026.02.24.707761

Nurk S, Koren S, Rhie A, et al. The complete sequence of a human genome. *Science* 2022; 376(6588): 44-53. doi:10.1126/science.abj6987
