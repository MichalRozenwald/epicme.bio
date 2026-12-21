# meSMiLE-seq PSAM scan of the CD55 promoter

Rescued 2026-12-21 from a session scratchpad, which a reboot or cleanup can wipe.
The scripts were already here; the inputs and outputs were not.

## What this asks

The manuscript places the differential methylation over transcription-factor
sites using ENCODE ChIP-seq peaks, which come from an unsorted, unedited K562
population and are flagged as provisional. This asks the question directly
instead: for each motif with a methylation-aware affinity model, does the
methylation we measure strengthen or weaken binding at this locus?

## Pieces

| Path | What it is |
|---|---|
| `01_per_cpg_methylation.py` | per-CpG fractions for K562 CD55-LOW vs CD55-HIGH, ZFPoff Day 16, at the 0.995 threshold |
| `02_scan_psam.py` | scores the window with ProBound PSAMs on the extended alphabet, where `m` is a methylated C and `g` its partner G |
| `psam/` | 101 PSAM matrices from DeplanckeLab/meSMiLEseq |
| `work/per_cpg.tsv`, `work/cd55_window.fa` | the scan's inputs as actually used |
| `out/motif_sensitivity.tsv` | intrinsic CpG-methylation sensitivity per PSAM |
| `out/window_hits.tsv` | each PSAM's best sites in the window |
| `out/per_cpg_tf_ddg.tsv` | CpG by TF, the ddG of methylating that CpG inside the best site |
| `out/tf_occupancy.tsv` | per-TF occupancy in each methylation state, with log2 fold change |

## What the scan found

43 motifs score an occupancy in the window. Ranked by log2 fold change between
the CD55-HIGH and CD55-LOW methylation states:

- **MBD1 gains the most, +0.42.** A methyl-CpG binding domain protein should gain
  when methylation rises, so this is the control the scan passes rather than a
  discovery.
- ZNF445 +0.25, ZNF23 +0.22 and ZHX2 +0.17 also gain.
- **ZNF831 loses the most, −0.32**, then ZNF395 −0.21, ZNF8 −0.16, FAM200B −0.14.

Every effect is under half a log2 unit. Read plainly, the methylation written
here does not switch any of these factors off; it tilts the balance. That is a
weaker claim than the ChIP-seq overlap in the manuscript implies, and it is
measured rather than inferred.

## Not done

- No figure. The four tables have never been plotted.
- CTCF and NRF1, the two factors the manuscript names, are not in the 101 PSAMs,
  so this scan cannot speak to them.
- Nothing here is in the manuscript, and the numbers above have not been checked
  against a second method.
