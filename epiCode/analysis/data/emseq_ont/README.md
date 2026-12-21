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

`make_pileups.sh` regenerates `day35_{NT,CRISPRoff}_{thr0.7,nofilter}.bed` from the
two Day 35 BAMs with modkit. Both conditions use an explicit 0.7 call threshold so
that they are filtered by the same rule; the unfiltered pass is a sensitivity check.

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
