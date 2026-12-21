# Methylation benchmark for a sequence-to-function model

A methylation-conditioned sequence model takes DNA plus a methylation state and
predicts something about function. meSMiLE-seq measures one narrow, crisp instance
of the same question — whether methylating a particular CpG strengthens or weakens
one TF's grip on one site — in vitro, with the answer expressed as an energy. That
makes it usable as an external test set: nothing in it comes from genomic training
data, so a model cannot have memorised it from the same source.

## What a probe is

One probe is the unmethylated consensus of a released ProBound matrix, placed in the
middle of a random 93 bp flank on each side (≈200 bp total). The two members of a
pair are **the same sequence**; they differ only in which CpGs are marked methylated.
In the methylated member, the CpGs inside the site are methylated and the flanking
CpGs are not; in the unmethylated member, nothing is. So the contrast isolates
methylation of the binding site from everything else.

The expected answer comes from the released matrix, not from us:

```
expected_ddg = Σ over CpGs in the site of [ m + g ] − [ C + G ]
```

positive = methylation should strengthen binding, negative = weaken it.

## Files

| file | contents |
|---|---|
| `probes.tsv` | one row per probe: ids, the site, which offsets are methylated, `expected_ddg_meth_minus_unmeth`, `expected_sign`, and the direction in words |
| `probes.fa` | the probe sequences, keyed by `probe_id` |
| `methylation_masks.tsv` | per probe, the two masks: empty for the unmethylated member, the methylated C offsets (0-based, within the probe) for the methylated member |

78 probes over 26 matrices: 3 independent flank draws per matrix, seeded, so the set
is reproducible. 18 probes expect a gain on methylation, 60 a loss. Only matrices
whose unmethylated consensus actually contains a CpG get probes — the other 17 of
the 43 methylation-aware matrices have no CpG to methylate in their preferred site.

## How to score a model

For every probe, run the model twice — once with the unmethylated mask, once with
the methylated one — and take the difference in its prediction.

- **Sign accuracy**: how often the sign of the model's difference matches
  `expected_sign`. The honest baseline is not 50%: the set is 60/18 in favour of
  losses, so always predicting "weaker" scores 77%. Report accuracy per direction,
  or balance the set, rather than quoting the raw number.
- **Rank agreement**: Spearman correlation between the model's difference and
  `expected_ddg_meth_minus_unmeth`, across probes. This is the stronger test, since
  it asks for graded sensitivity rather than a binary call.
- **Replicate consistency**: the three flank draws per matrix share an expected
  value, so the spread across them measures how much the model's answer depends on
  context it should be ignoring.

## What this does and does not test

It tests whether a model's methylation channel carries the direction and the
gradation of a measured protein–DNA energy effect. It does **not** test whether that
effect happens in a cell: there is no chromatin here, no competition with
methyl-binding proteins, no cofactors, and the flanks are random rather than
genomic. A model built to predict cell-type-specific function could legitimately
disagree with a probe and still be right about the genome.

Two further caveats. The expected values come from the same matrices used to build
the probes, so this measures agreement with ProBound's fit to the assay, not with
the assay's raw counts — for that, the sequencing data are at ArrayExpress
`E-MTAB-14597`. And the sites are each matrix's own optimum, which is a favourable
regime; weak and degenerate sites are where a model is more likely to differ, and
they are not represented.

Built by `../../05_export_site_and_benchmark.py` from the matrices in
`DeplanckeLab/meSMiLEseq`. Source paper: Gralak et al., *Nature Communications* 17,
7771 (2026), doi:10.1038/s41467-026-71387-y.
