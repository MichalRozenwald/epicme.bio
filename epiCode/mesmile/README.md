# meSMiLE-seq ddG matrices applied to the CD55 promoter

Gralak et al. published energy matrices for 48 transcription factors measured
against methylated and unmethylated DNA competing in the same tube
([Nat Commun 17:7771, 2026](https://www.nature.com/articles/s41467-026-71387-y),
open access as [PMC13444138](https://pmc.ncbi.nlm.nih.gov/articles/PMC13444138/),
matrices in [DeplanckeLab/meSMiLEseq](https://github.com/DeplanckeLab/meSMiLEseq)).

This directory re-uses those matrices on our own locus. The site page built from it
is [`docs/mesmile-cd55.html`](../../docs/mesmile-cd55.html).

The question it answers: our [K562 page](../../docs/k562.html) found that CD55-HIGH
cells are hypermethylated relative to CD55-LOW at this promoter, and the
[ChIP-seq page](../../docs/k562-chipseq.html) proposed CTCF and NRF1 as the
factors methylation might displace — but that proposal rested on literature claims.
The manuscript likewise places the differential methylation over transcription-factor
sites using ENCODE ChIP-seq peaks, which come from an unsorted, unedited K562
population and are flagged there as provisional. These matrices make the same kind
of claim measurable: for each motif with a methylation-aware affinity model, does the
methylation we measure strengthen or weaken binding at this locus?

Nothing here is in the manuscript, and none of these numbers has been checked against
a second method.

## What came out of it

**The machinery reproduces the paper.** Emulating the mLib-vs-uLib competition on a
400 kb synthetic random library, our recomputed preference ranks the matrices in the
same order as the authors' hand-assigned classes: Spearman ρ = **+0.847**
(p = 1.6 × 10⁻¹², n = 42), **AUC = 1.000** separating methyl-plus (n = 13) from
methyl-minus (n = 11) with no sign errors. MBD1 and CXXC4, the paper's positive and
negative controls, land at opposite ends.

**Only 43 of 101 released matrices are methylation-aware.** The rest carry only
A/C/G/T and come from the classical SMiLE-seq part of the paper. Everything here
uses the 43.

**At CD55 the predicted shifts are coherent but small.** The six largest predicted
gains going from the CD55-LOW to the CD55-HIGH methylation state all belong to
methylation-preferring classes (MBD1, ZNF445, ZNF23, ZHX2, RFX5, TET2); the losses
are CpG-averse zinc fingers (ZNF831, ZNF395, ZNF8, FAM200B, ZBTB46, CXXC4, ZNF777).
Magnitudes are |log2FC| ≤ 0.42 because methylation changes only partly (9% → 29%
mean) — a shift in equilibrium, not a switch.

**The strongest per-CpG contribution lands on CpG #78, +58 bp from the TSS** —
inside the #78–83 cluster the K562 page independently found as the peak of
LOW-vs-HIGH difference. CpG #78 itself is third of 137 by that difference
(4% → 63%; #82 and #79 are marginally larger, both from the same cluster), so the
prediction points into the measured peak rather than at its single maximum. The CpG
positions come from our nanopore data and the ddG from the published matrix, so the
agreement was not built in.

**Zero overlap with ENCODE at this locus.** None of the 48 TFs with a meSMiLE-seq
model has a curated ENCODE peak over this window, so the assay says nothing directly
about CTCF or NRF1. What it adds is a disjoint candidate list whose methylation
sensitivity is measured rather than assumed, and which nobody has ChIP-ed here.

**What is not shown.** No motif in the panel has a convincingly strong site in this
window: 1 of 43 beat a dinucleotide-preserving shuffle at p < 0.05 (ZBTB5,
p = 0.045, 2.6 kb from the TSS), which is about what 43 tests produce by chance.
These are predicted shifts at sites of moderate quality. The matrices are in vitro,
scored here against population-average methylation, treating CpGs as independent,
and expression in K562 was not checked.

## Running it

```bash
bash run_all.sh [WORKDIR]
```

Fetches the matrices and the paper's supplementary classification, scores the
window, validates, and rebuilds the page. Needs `samtools`, `git`, `curl`, `unzip`
and a Python with numpy/pandas/scipy (`MESMILE_PYTHON` overrides the interpreter,
`HG38` the reference). Downloads land in `WORKDIR`; nothing from them is executed.

```bash
bash tests/test_all.sh      # correctness checks, no network needed
```

The report — `report/epicme_mesmile_cd55_report.{pdf,docx,pptx,md}` — is built by the
same run, in Red Hat Text, from one content tree, so the three formats cannot drift.
Note that the report font carries no Greek glyphs, so the prose writes `ddG` and
`rho`; the figures use DejaVu and keep the symbols.

## Layout

| path | what it is |
|---|---|
| `mesmile_lib.py` | the scoring core: PSAM loading, both-strand scanning in the 6-letter alphabet, ddG of methylating a CpG, dinucleotide-preserving shuffle |
| `01_per_cpg_methylation.py` | per-CpG methylation in CD55-LOW / CD55-HIGH / baseline from the dimelo_v2 single-molecule matrices, with Fisher tests and BH-FDR |
| `02_scan_psam.py` | scans the window, writes motif sensitivity, best sites, per-CpG ddG and per-TF occupancy |
| `03_validate_classification.py` | emulates mLib vs uLib on a random library and tests the result against Supplementary Data 5 |
| `04_crossref_encode.py` | overlap with the ENCODE factors curated for this window; ranked candidate table |
| `05_export_site_and_benchmark.py` | the page's JSON, and the methylation benchmark probes |
| `06_build_page.py` | assembles `docs/mesmile-cd55.html` from template + data + translations |
| `07_report_figures.py` | the four report figures, plus `facts_report.json` so no number is typed twice |
| `08_check_figures_cvd.py` | simulates deuteranopia, protanopia, tritanopia and greyscale on the figures |
| `09_build_report.py` | the report as PDF, DOCX and PPTX, Red Hat Text, from one content tree |
| `report/` | the built report and its figures |
| `site/` | page template and the RU/EN translation files |
| `psam/` | the 101 released matrices, vendored (MIT) so the analysis runs offline |
| `results/` | the output tables (see below) |
| `data/benchmark/` | probe set for a methylation-conditioned sequence model |
| `tests/` | correctness checks for the scoring core, the tables and the built page |

### results/

| file | contents |
|---|---|
| `library_validation.tsv` | per-motif mLib/uLib preference next to the paper's class — the control |
| `cd55_candidates.tsv` | the main table: predicted occupancy change at CD55 per motif, with site, class and background p |
| `per_cpg_tf_ddg.tsv` | CpG × TF: ddG of methylating that CpG, and its contribution to the LOW→HIGH shift |
| `per_cpg_methylation.tsv` | the 137 CpGs with hg38 coordinates, per-group methylation, Fisher p and BH q |
| `motif_sensitivity.tsv` | each matrix's intrinsic CpG sensitivity, consensus and extended consensus |
| `window_hits.tsv` | top 3 sites per motif with coordinates, strand, scores in every methylation state |
| `tf_occupancy.tsv` | affinity sums per methylation state and the log2 ratios between them |
| `overlap_summary.txt` | the ENCODE cross-reference, in words |

## Method notes

A PSAM entry is `-ddG/RT`: larger means stronger binding, a site's score is the sum
of its bases' entries, and relative affinity is `exp(score)`. A methylated CpG uses
`m` for the methylated C and `g` for the G pairing with a methylated C on the other
strand; because CpG methylation is symmetric the same substitution applies on both
strands, which is what the strand-symmetry test checks. For a site *s* and a CpG *c*
inside it, `ddG(s,c) = [m + g] − [C + G]`, and with measured methylation fractions
`f_c` the expected score is `score_unmeth(s) + Σ_c f_c · ddG(s,c)`. Window occupancy
is `Σ_s exp(score(s))` over both strands, so weak sites contribute too.

Two approximations are deliberate and limit what the numbers mean: CpGs are treated
as independent, and a population-average methylation fraction stands in for the
per-molecule state a protein actually encounters. Our nanopore reads would support
the per-molecule version; it is not done here.

Note on the paper's own counts: the abstract says 11 methylation-preferring factors
and the results say 14. Supplementary Data 5 gives 6 `methyl plus` + 8
`weak methyl plus` = 14, and 7 + 6 = 13 on the minus side, matching both. The 11
appears to be the subset validated in cells. This code uses the table throughout.

## Data provenance

- Matrices: `DeplanckeLab/meSMiLEseq`, `Motifs/psam` (MIT). Fetched, not vendored.
- Classification: Supplementary Data 5 of the paper (CC BY), sheet
  `Classification by methylation`, saved as `data/mesmile_classification.tsv`.
- Methylation: our K562 ZFPoff Day 16 sorted fractions, dimelo_v2 single-molecule
  matrices at the `mC0.995` threshold, from `epiCode/epiEditData/K562/`.
- CpG coordinates: `epiCode/epiEditData/CD55_info/` (136 of the 137 padded positions
  map onto a real CpG in the window; the coordinate column is 1-based for the C).
- ENCODE factor lists: the curated `DATA` block of `docs/k562-chipseq.html`.
- Raw assay data, if ever needed: ArrayExpress `E-MTAB-14597` (meSMiLE-seq) and
  `E-MTAB-14598` (SMiLE-seq).

A difference worth knowing about: this code uses the `mC0.995` methylation-call
threshold for all three groups, giving mean methylation of 9.2% (LOW), 29.4% (HIGH)
and 7.4% (baseline), and 117 of 137 CpGs significant at q < 0.05. The existing
`docs/k562.html` page reports 12.9% / 39.9% / 14.8% and 119 significant CpGs because
it pools the `mC0.7` and `mC0.995` files as if they were two replicates. The
direction and the location of the signal are the same either way, but the absolute
percentages on that page and on this one will not match.
