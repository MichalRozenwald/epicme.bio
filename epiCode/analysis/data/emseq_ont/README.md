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
