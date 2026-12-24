# Day 35 EM-seq and nanopore, on matched CpGs

What is in this directory, where it came from, and what is deliberately not here.

## The EM-seq side

The experiment's primary tables live on the lab's shared Drive folder for the Day 35
EM-seq run, not in this repository. Ten libraries, one tab-separated file each, named
`TYPE_N[tube].M_barcodeNN.tsv` with columns `Pos`, `Methylated`, `Unmethylated`,
`Percent_Methylation`, `C_Type`. The same folder holds the per-barcode FASTQ and BAM
files, the IGV screenshot, the conditions description, and the amplicon reference
`converted_CD55_AEC_Amplicon.fasta`, which is hg38 with every cytosine replaced by
thymine in silico.

A local mirror of the small files sits outside git at
`/home/michalula/data/EM_seq_CD55_drive/` (`tsv/`, `reference/`, and the summary
workbook `CD55_MISHA_RESULTS_05_13_26.xlsx`). Ask Michal for the Drive link; it is
not recorded here because this repository is public.

`emseq_per_library_cpg.csv`, the per-library per-position counts, is **gitignored**
for the same reason: it is unpublished primary data. Regenerate it by running
`emseq_libraries.py` against the mirror. What is committed instead is the pooled,
condition-level table and the summaries in `facts_emseq_libraries.json`.

## The nanopore side

Day 35 runs live outside git, under `/home/michalula/data/cas9_nanopore/data/`, each
basecalled with dorado `dna_r9.4.1_e8_sup@v3.3` for 5mCG and aligned to CHM13v2.0:

| condition | run folder | alignment used here | note |
|---|---|---|---|
| non-targeting control | `20251003_nCATS_T_NT_Day35` | `merged_2libraries/5mCG/to_t2t_v2_0/sort_align_*.bam` | 12,614 chr1 reads; equals `part1_37h` plus `reloaded_library`. `part1_21h` is an earlier slice of the same sample, so these are parts of one biological sample, not replicates |
| CRISPRoff, replicate 1 | `20250908_nCATs_T_CRoff_Day_35` | `5mCG/to_t2t_v2_0/sort_align_*.bam` | the replicate the EM-seq CRISPRoff libraries were made from |
| CRISPRoff, replicate 2 | `20251028_D35_repl2B_CRoff_Tcel_1368ngDNA` | `all_2libs/5mCG/to_t2t_v2_0/sort_align_*.bam` | aligned long ago, never processed into arrays, no EM-seq partner; added here as `day35_CRISPRoff_rep2_thr0.7.bed` |

`make_pileups.sh` regenerates `day35_{NT,CRISPRoff}_{thr0.7,nofilter}.bed` from the
first two. Both conditions use an explicit 0.7 call threshold so that they are
filtered by the same rule; the unfiltered pass is a sensitivity check, and
`*_bystrand.bed` repeats the 0.7 pass without combining strands, because the EM-seq
assay reads one strand only.

### Which processed arrays, and which threshold

The canonical processed arrays, **both CRISPRoff replicates and the control**, live in
`epiCausality/epiCode/analyze_ont_data/T2T_v2.0_mapped/T_cells/day_35/`:

| condition | folder | molecules |
|---|---|---|
| control | `unedited/merged_2libraries/dimelo_v2_output/` | 202 |
| CRISPRoff replicate 1 | `croff/replica_1/analyze_single_reads/dimelo_v2_output/` | 326 |
| CRISPRoff replicate 2B | `croff/replica_2b/analyze_single_reads/dimelo_v2_output/` | 245 |

This repository and `tellmemore` carry only replicate 1 and the control, under
`epiCode/epiEditData/T_cells/Day_35/`; that copy is identical to the one above,
checked value by value.

**A naming trap.** Under the control, the arrays in `part1_21h_sequenced/` and
`part1_37h_sequenced/` are named `day35_CRoff_Tcells` but contain control data: they
correlate with the merged control at r = 0.999 and sit 39 points below CRISPRoff.
Pick those files by folder, never by name.

Each condition has **two** thresholds:

- `mC0.7` ... used here, and the one the project page's figures were built from
- `mC0.995` ... present beside it, not used in this comparison

Both carry `filterMode10_NoFullyUnmeth_ovrlap0.9_mismat0.7_mapQ60`, so fully
unmethylated molecules were dropped before the array was written. That is why every
percentage taken from them is a floor estimate, and why the pileups above exist.

### The six filters behind an array, and what each costs

Found 2026-12-23 in the project's own notebook,
`epiCausality/.../day_35/croff/replica_1/analyze_single_reads/20251109_exact_filtered_reads.ipynb`,
with the metrics defined in `epiCode/utils/funcs_check_quality_bams.py` and applied in
`funcs_extract_mC_profiles_from_BAMs.py`. Two of the six never appear in a file name,
which is why the earlier audit could not account for every read:

| test | threshold | parameter |
|---|---|---|
| mapping quality | at least 60 | `threshold_mapping_qualities` |
| mode base quality | at least 10 | `threshold_mode_base_qualities` |
| fraction of the window aligned | at least 0.9 | `threshold_fraction_overlap_aligned` |
| fraction of the read mismatching | at most 0.7 | `threshold_fraction_mismatches` |
| read spans the window end to end | yes | `keep_full_coverage_reads_only` |
| read carries a methylated call | at least one | `NoFullyUnmeth` |

`fraction_overlap_aligned` is `read.get_overlap(start, end) / (end - start)` over
`chr1:206583354-206589854`; `fraction_mismatches` is mismatched aligned bases over the
*whole read*, not over the window. Spanning is stricter than the 0.9 overlap beside it.

Priced one at a time by `ont_filters_compare.py`: **four of the six remove nothing** the
others have not already removed. Mode base quality and spanning do all the work, and
mode base quality alone discards three quarters of the Day 6 CRISPRoff reads against a
quarter of the Day 35 reads. On the counted convention this moves the answer by under
1 pp; on the floor convention by up to 16 pp, in the opposite direction. Report:
`../../reports/ONT_READ_FILTERS.pdf`.

**Two stored arrays do not reproduce.** Rebuilt from the same reads with the full
cascade, five of seven samples land within a few points of the saved `.npy`. Day 6
CRISPRoff sits 12 pp below any rebuild and Day 35 replicate 2B 8 pp below; read
selection cannot explain either. Treat numbers from those two as unverified until the
arrays are regenerated.

## The amplicon, verified

hg38 chr1:207,320,569-207,322,048, 1,480 bp. The reference file matches the genome at
1,480 of 1,480 bases after the same C to T conversion, at the offset found
independently by the CpG-spacing fingerprint search in `emseq_ont_coordinates.py`.
Its 91 CpGs are CpG_20 to CpG_110 of the 137-CpG nanopore window, a contiguous run,
hg38 chr1:207,320,601-207,322,019, -1,077 to +340 bp from the TSS.

The figure of 1,341 bp that appears in the manuscript draft and on the project page
is wrong.

## Order to run things in

1. `make_pileups.sh`
2. `emseq_ont_coordinates.py` builds the coordinate map and the per-CpG comparison
3. `emseq_libraries.py` adds the per-library layer and the count-based comparison
4. `emseq_ont_figures.py` draws eo1 to eo8
5. `emseq_ont_report.py` writes the PDF, DOCX and PPTX into `../../reports/`

Every number quoted in the report is a key in `facts_emseq_ont.json` or
`facts_emseq_libraries.json`; none is typed into the prose.

## Every sample the explorer can open

`ont_roi_extract.bash` is the one place that records which aligned BAM each sample
comes from; `ont_read_qc.py` turns those into one row per read, and
`export_explorer_data.py` packs them for `docs/data-explorer.html`.

| key | cells | arm | reads in the window |
|---|---|---|---|
| `d6_control`, `d6_croff` | T cells, donor 1 | unedited / CRISPRoff | 3 539 / 10 130 |
| `d28_control`, `d28_croff` | T cells, donor 2 | unedited / CRISPRoff | 53 / 28 |
| `d35_control`, `d35_croff_rep1`, `d35_croff_rep2b` | T cells, donor 2 | unedited / CRISPRoff ×2 | 290 / 510 / 444 |
| `k562_unedited` | K562, day 2 | unedited | 358 |
| `k562_zfpoff_low`, `k562_zfpoff_high` | K562, day 16 | ZFPoff, sorted CD55-LOW / CD55-HIGH | 3 965 / 2 921 |
| `gm12878_deepctcf` | GM12878 | unedited, public DiMeLo-seq | 45 |

LOW and HIGH follow the convention of the K562 page: they name the **methylation**
level, read out by CD55 on the cell surface, so HIGH is the more methylated fraction.

Two things about GM12878 are worth keeping in mind, because neither is visible in the
numbers themselves. It is aligned to CHM13 **v1.0**, which runs exactly 169 bp ahead of
v2.0 across this window — the scripts shift it back so it lands on the same 137 CpGs —
and it was basecalled by a different model, so its call probabilities are not on our
scale. Its reads also carry no base qualities (the mode base quality filter cannot be
applied) and its aligner caps mapping quality at 40 where ours caps at 60, so a
`mapQ >= 60` filter removes all of them on a difference of scale rather than of quality.

Four ENCODE whole-genome bisulphite tracks are packed alongside as per-CpG references
for unedited cells: primary T cells, GM12878, K562 and HepG2. They all cover the full
137 CpGs; median coverage runs from 8x (HepG2) to 43x (T cells).
