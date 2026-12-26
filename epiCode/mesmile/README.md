# meSMiLE-seq ddG matrices applied to the CD55 promoter

Gralak et al. published energy matrices for 48 transcription factors measured
against methylated and unmethylated DNA competing in the same tube
([Nat Commun 17:7771, 2026](https://www.nature.com/articles/s41467-026-71387-y),
open access as [PMC13444138](https://pmc.ncbi.nlm.nih.gov/articles/PMC13444138/),
matrices in [DeplanckeLab/meSMiLEseq](https://github.com/DeplanckeLab/meSMiLEseq)).

This directory re-uses those matrices on our own locus and builds
[`mesmile-cd55.html`](../../docs/mesmile-cd55.html), published to `tellmemore/docs`
(the live site, tellmemore.bio) and to this repository's `docs/` (its backup), so
neither copy is ever the stale one.

The page carries both the write-up and the model. The matrices and the window
sequence load from `data/mesmile_model.js` and the page scans both strands in
JavaScript, so its `#model` section is live: the methylation state can be slid
from CD55-LOW to CD55-HIGH or set CpG by CpG, and every factor's predicted
occupancy, best site and per-CpG ddG update as you go. Two figures show the
factors themselves rather than only their numbers. The window figure is a single
SVG: the measured CpG methylation on top and, flush beneath it on the same axis,
one row per factor carrying the site the matrix finds and, in neutral grey, the
ChIP-seq peak measured there. One drawing rather than two means the alignment is
structural instead of depending on two paddings staying in step. Rows follow the
sort selector, can be reversed, and can be dragged into any order; the x axis
zooms with Ctrl (or Cmd) plus the wheel — the wheel alone still scrolls the page —
and moves along the DNA four ways: the arrow buttons, the arrow keys when the
figure has focus, dragging the methylation track, and an overview strip that
appears once zoomed, showing where the view sits in the whole window and taking a
click or a drag to go elsewhere.

An empty lane is ambiguous, so every row carries a badge saying why it is empty,
decided by `12_export_assay_evidence.py` from every source available: ENCODE,
ReMap and ChIP-Atlas for K562, the full ChIP-Atlas hg38 experiment list across all
cell types, and CD55 binding across 1,312 lines. Of the 48: **7** have a peak here
(`peak`), **7** were assayed in K562 and have none (`none`, a real negative, also
drawn as a dashed lane), **18** were never assayed in K562 but have been ChIP-ed
elsewhere (`other` — 11 of them do bind CD55 in some other cell type), and **16**
have never been ChIP-ed in any human cell type (`—`), so no evidence about them
can exist. An italic name means it is essentially unexpressed in
K562. Of the 7 with a peak, two should not be read as binding: POU5F1's peak is
not significant (q* = 0.7) and the factor sits at 0.21 TPM, and ZNF133's q* is
−0.4. Against that, MBD1 and ZNF445 — the first and second largest predicted
gains — have been assayed here and show no peak.

A second band under the panel holds the 51 factors that bind this window and whose
methylation sensitivity is known from the literature but which have no ddG matrix
— CTCF, SP1, NRF1, CREB1 and the rest. They are drawn with their measured peaks
and nothing else, because without a matrix there is nothing to predict. Leaving
them off, as the first version did, made the locus look as though it held only the
48 assayed factors; 388 factors have a peak here. The second
figure is a motif card for the selected factor: the energy logo, the ddG of
methylating a CpG at each position, and the genomic sequence of its best site with
the currently methylated CpGs marked, on one grid. Blue and orange stay reserved
for the prediction, so a measured peak can never be read as a predicted gain. Because a second
implementation is how two implementations drift, the exported model also carries
the occupancy the Python scan gets in four states; the page recomputes those at
load and warns if it cannot reproduce them (it currently agrees to 2 × 10⁻⁶ in log
occupancy).

These were two pages until the write-up and the explorer were merged — they are
one analysis of one dataset, and splitting them duplicated the caveats. The old
`mesmile-explorer.html` URL stays as a redirect into `mesmile-cd55.html#model`.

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
are CpG-averse zinc fingers (ZNF831, ZNF395, FAM200B, ZNF8, ZBTB46, ZNF777).
Magnitudes are |log2FC| ≤ 0.95 (MBD1 +0.95, ZNF831 −0.44) against a mean methylation
change of 16.5% → 50.4% — a shift in equilibrium, not a switch.

**The strongest per-CpG contribution lands on CpG #78, +58 bp from the TSS** —
which is also the largest measured LOW-vs-HIGH difference of all 137 CpGs
(7.6% → 78.7%), inside the #78–83 cluster the K562 page independently found as the
peak. The two maxima coincide although they were computed independently: the
positions and fractions come from our nanopore data, the ddG from the published
matrix.

**Seven of the 48 panel factors really do bind here, and one lines up on every
count.** Against the full K562 binding catalogue assembled in `cd55-multiomics`
(770 ENCODE ChIP-seq experiments, ChIP-Atlas K-562, ReMap 2022; 388 factors with a
peak in the window), the panel overlaps on POU5F1, PRDM10, RFX5, ZNF133, ZNF18,
ZNF263 and ZNF395. **ZNF395** is the one to test: measured *methyl minus*, second
of 43 by predicted loss, best site at +167 bp inside the significant cluster, and
three ENCODE peaks here plus ChIP-Atlas confirmation. RFX5 is the mirror case —
*methyl plus*, predicted gain, site at −76 bp, peaks in ENCODE and ReMap. CTCF and
NRF1 are still absent from the panel, so the assay says nothing about them.

An earlier version of this README and of the page claimed the overlap was zero.
That came from the 19-factor list curated on the site's ChIP-seq page through the
summarising UCSC API — a list that page itself flags as needing to be rechecked
against raw bigBed. `data/encode_panel_overlap.json` now holds the real
intersection, and a test asserts it is computed against the full catalogue.

**What is not shown.** No motif in the panel has a convincingly strong site in this
window: 1 of 43 beat a dinucleotide-preserving shuffle at p < 0.05 (ZBTB5,
p = 0.045, 2.6 kb from the TSS), which is about what 43 tests produce by chance.
These are predicted shifts at sites of moderate quality. The matrices are in vitro,
scored here against population-average methylation, treating CpGs as independent,
and expression in K562 was not checked.

## Per molecule

`13_per_molecule.py` scores every nanopore read on its own instead of feeding the
model a population average, which was the page's largest stated caveat. 2,170
CD55-LOW and 1,435 CD55-HIGH molecules, each with its own CpG states.

Averaging understates the effect systematically, and most where it is largest:
MBD1 is +0.95 by population average and **+1.60** per molecule, ZHX2 +0.38 against
+0.85; losses shrink slightly the other way. Almost all of that correction comes
from scoring molecules at all rather than from co-methylation — the comparison
against a null that permutes each CpG column independently (keeping every CpG's
rate, breaking the combinations) puts co-methylation at +0.10 of MBD1's +0.66.

And the average hides the spread entirely. Real molecules are 1.1–4.4x more spread
out than that null, and for every moving factor **21–43% of CD55-HIGH molecules
are indistinguishable from CD55-LOW ones** — the editing did not land the same way
on every molecule. Figures 5 and 6 on the page show both. The report (PDF, DOCX and the deck) carries
the same, with its one-page summary rewritten around it.

"Movers" means the 10 motifs whose predicted change clears 0.1 log2. Ranking by
magnitude and taking a fixed number instead let ZNF18 in at +0.08, where 58% of
molecules look like LOW simply because the factor responds to nothing — which
would have padded the range to 21-58%.

Two notes on method. A two-component mixture test is useless here: the
distributions are sums of a few discrete contributions and the test prefers two
components for all 43 motifs, including ones that do not move, so it is reported
as uninformative rather than used. And the input matrices code only "methylated"
and NaN, so a CpG a read does not span counts as unmethylated — every estimate is
biased towards too little methylation.

The sparse per-read scorer is a third implementation of the same model; it is
cross-checked against `mesmile_lib.score_all_sites` and agrees to 2e-15 in log
occupancy.

## Ella's section

The page also carries Ella's parallel analysis (`site/media/ella/`, figures 7A-7E
from her unpublished writeup, `~/code/Ella/TFs/`). She took ENCODE K562 ChIP-seq
peaks and intersected them with DNase footprints from the nonredundant TF motif
database, placing 14 factors to the nucleotide rather than inside a peak, and laid
our own 137-CpG methylation on top. It reaches what the matrices cannot: there is
no meSMiLE-seq model for CTCF, NRF1 or SP1, and NRF1 turns out to hold the only
site in the 30 bp differentially methylated region — independent support for the
hypothesis on the ChIP-seq page. Her own caveat is on the page too: a called peak
does not place binding at that exact base.

## T cells: hills, footprints and where the factors sit

`15_tcell_footprints.py` turns the question around. Instead of asking what
methylation does to binding, it asks how the methylation in our own T-cell
nanopore reads is arranged around the places where factors are known to sit. Four
libraries over the same 137 CpGs — unedited and CRISPRoff, day 6 and day 35 — and
factor positions taken from T-cell experiments rather than K562 ones: UniBind
sites (a motif match inside a T-cell ChIP peak) and ChIP-Atlas peaks from Jurkat,
CD4+ and CD8+ T cells, DND-41, CUTLL1, MOLT-4, Loucy, PF-382, Th1, Th17, Treg,
thymus and PBMC, sliced out of the catalogues the `cd55-multiomics` project
assembled.

Two scales, two different answers.

At the scale of the locus the profile is two hills of methylation with a valley
between them, and not one CpG under a T-cell factor site lands on a hill. The
island is 3 % methylated in unedited cells against 36 % outside it.

At the scale of a single protein, the footprint statistic — this CpG against its
own neighbours within 200 bp *on the same molecule*, over molecules that are 10 to
90 % methylated — needs methylation to be there at all. In the unedited island
there is none to exclude, so the test is not applicable rather than negative, and
the script says so by reporting the span of the statistic alongside it. Where it
does apply, outside the island, the seven CpGs under a DNase footprint come out
protected in all four libraries and more strongly the more methylation surrounds
them. Inside the island after CRISPRoff the sign reverses, but every one of those
CpGs lies within 176 bp of the protospacer, so that result is confounded with the
editor's own geometry and is published as such.

Three nulls are reported for every comparison: a circular shift of the whole site
set around the window (is this *place* special), a free permutation of the scores
across CpGs (is this *set* special), and a permutation restricted to CpGs matched
on neighbour count and distance to the protospacer (the two ways a site could look
protected without a protein). `16_tcell_figures.py` draws figures 7 to 10.

## Where the editor missed

`17_tcell_dips.py` asks the opposite question of the same reads: not where the
methylation is, but where CRISPRoff failed to put it. A dip is a CpG whose gain
falls more than 0.10 below the mean of its neighbours within 200 bp, at day 6 and
at day 35 both. Twenty CpGs in six places qualify.

Each dip gets a mirror control — the average gain at the same distance from the
protospacer on the other side — because the obvious confound is simply that the
editor reaches less far. One dip is the protospacer itself, the five CpGs dCas9
is sitting on, which gain 0.11 against 0.59 at their mirror. Two more are
explained by the mirror and are kept in the table so the rest can be judged
against them.

The one worth the next experiment is +114 to +208 from the TSS: 0.16 against 0.43
at its mirror, the same asymmetry across the whole 60-210 bp band, and the same
direction in K562 edited with ZFPoff rather than CRISPRoff. In it sit a REST site
called in CD4+ T cells and Jurkat, an ERG site, four of our own panel's best
sites including ZNF395 and TET2, and twenty more factors with a JASPAR motif
inside a DNase footprint. It is not a nucleosome: ENCODE's two MNase-seq
experiments, the only nucleosome maps that exist for any human cell at this
locus, read exactly zero across it in both K562 (+32 to +232) and GM12878 (+22
to +225), over sequence where every 36-mer and 50-mer is uniquely alignable, and
in files that mark genuinely absent data as NaN elsewhere in the same window.
The stretch is nucleosome-free and still closed to Tn5, to DNase I and to
DNMT3A, which points at a bound complex rather than chromatin.
`18_tcell_dip_figures.py` draws figures 11 and 12; `20_nucleosome_check.py` and
`21_nucleosome_figure.py` do the nucleosome work and figure 15.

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
| `10_export_explorer.py` | the model itself — sequence, 43 PSAMs, measured methylation, the validation rows and the binding overlap — for the page to recompute from |
| `12_export_assay_evidence.py` | the four-way assay state per panel factor, from the K562 tables, the full ChIP-Atlas hg38 experiment list and the cross-cell-type binding catalogue |
| `11_export_binding_overlap.py` | the binding evidence from `cd55-multiomics`: the panel's peaks and their intervals, each panel factor's assay state, K562 expression and peak quality, and the factors with only a literature call |
| `13_per_molecule.py` | predicted occupancy of every nanopore read on its own, against a column-shuffled null |
| `14_per_molecule_figures.py` | figures 5 and 6, the decomposition and the spread across molecules |
| `15_tcell_footprints.py` | T-cell methylation hills, the single-molecule footprint statistic, T-lineage TF site tracks, and the enrichment test against three nulls |
| `16_tcell_figures.py` | figures 7 to 10: the window, the CpGs each test rests on, the footprint track, and the two results |
| `17_tcell_dips.py` | where CRISPRoff failed to methylate, with a mirror control for distance from the target, a K562 replication, and every binding site in each gap |
| `18_tcell_dip_figures.py` | figures 11 and 12: the island at base resolution, and the two dips zoomed with every factor named |
| `report/` | the built report and its figures |
| `site/` | page template, the RU/EN translation files, `data/mesmile_model.js` and the redirect stub for the old explorer URL |
| `psam/` | the 101 released matrices, vendored (MIT) so the analysis runs offline |
| `results/` | the output tables (see below) |
| `data/benchmark/` | probe set for a methylation-conditioned sequence model |
| `tests/` | correctness checks for the scoring core, the tables and the built page; `preview_figures.mjs` rasterises the page's own SVG so the figures can be looked at |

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
| `per_molecule.tsv` | per-motif population average, column-shuffled and real-molecule occupancy, and the spread against the null |
| `tcell_per_cpg.tsv` | the 137 CpGs in four T-cell libraries, with the smoothed profile, hill membership and distance to the protospacer |
| `tcell_footprints.tsv` | footprint depth per CpG per library, with 95 % bootstrap intervals over molecules |
| `tcell_tf_sites.tsv` | every TF site used, with its track, factor, cell type and source |
| `tcell_enrichment.tsv` | the footprint-versus-site test for every library, site set and region, with all three nulls and BH q |
| `tcell_enrichment_methylation.tsv` | the same test run on the methylation level rather than the footprint |
| `tcell_per_tf.tsv` | footprint depth and methylation gained under each T-cell factor's CpGs |
| `tcell_facts.json` | the numbers the page and the report quote |
| `tcell_dips.tsv` | per-CpG methylation gained at each time point, its binomial error, the local dip score and the mirror control |
| `tcell_dip_clusters.tsv` | the six dips, what each gains against its mirror and in K562, and what sits in it |
| `tcell_dip_annotation.tsv` | one row per binding site overlapping a dip, with its source |
| `tcell_dip_facts.json` | the dip numbers the page and the report quote |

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

- Matrices: `DeplanckeLab/meSMiLEseq`, `Motifs/psam` (MIT), vendored in `psam/`;
  `MESMILE_REFETCH=1` pulls a fresh copy instead.
- Classification: Supplementary Data 5 of the paper (CC BY), sheet
  `Classification by methylation`, saved as `data/mesmile_classification.tsv`.
- Methylation: our K562 ZFPoff Day 16 sorted fractions, dimelo_v2 single-molecule
  matrices at the `mC0.7` threshold, from `epiCode/epiEditData/K562/`.
- CpG coordinates: `epiCode/epiEditData/CD55_info/` (136 of the 137 padded positions
  map onto a real CpG in the window; the coordinate column is 1-based for the C).
- ENCODE factor lists: the curated `DATA` block of `docs/k562-chipseq.html`.
- Raw assay data, if ever needed: ArrayExpress `E-MTAB-14597` (meSMiLE-seq) and
  `E-MTAB-14598` (SMiLE-seq).
- Binding catalogue: `cd55-multiomics/data/tfk562` (ENCODE K562, ChIP-Atlas K-562,
  ReMap 2022), summarised for this directory into `data/encode_panel_overlap.json`.

### The methylation-call threshold

Each of the three K562 groups has two `.npy` files, one called at `mC0.7` and one at
`mC0.995`. These are the same molecules scored at two confidence levels, **not two
replicates**, so exactly one must be used. This code uses `mC0.7`
(`MESMILE_THRESHOLD=0.995` switches it) and reports mean methylation of 16.5% (LOW),
50.4% (HIGH) and 14.8% (baseline), with 121 of 137 CpGs significant at q < 0.05.

How much the choice matters, measured rather than assumed:

| | `mC0.7` (used here) | `mC0.995` | pooled, as `docs/k562.html` does it |
|---|---|---|---|
| LOW | 16.5% | 9.2% | 12.9% |
| HIGH | 50.4% | 29.4% | 39.9% |
| baseline | 14.8% | 7.4% | 11.1% (page shows 14.8%) |
| HIGH / LOW | 3.05× | 3.19× | 3.10× |
| significant CpGs | 121 | 117 | 119 |
| largest difference | CpG #78 | CpG #82 | CpG #82 |
| molecules, LOW | 2,170 | 2,163 | 4,333 |

The per-CpG difference between the fractions correlates r = 0.95 (Spearman 0.96)
between the two cutoffs and 7 of the top 10 CpGs are shared, so the profile is a
property of the data rather than of the threshold.

`docs/k562.html` currently reports 12.9% / 39.9% / 14.8% and 119 significant CpGs.
Those reproduce exactly by stacking both cutoffs as if they were replicates: its
LOW and HIGH come from the pooled column above, its baseline from the `mC0.7` file
alone, so the page mixes the two conventions. Pooling counts every molecule twice,
which inflates n from 2,170 to 4,333 and makes its Fisher p-values
anticonservative. That page has not been changed yet.
