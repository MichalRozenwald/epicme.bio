#!/usr/bin/env bash
# Nanopore methylation at the CD55 ROI, Day 35 T cells, as coverage-weighted fractions.
#
# Both conditions are piled up with identical parameters and an EXPLICIT call
# threshold. Without --filter-threshold, modkit estimates a threshold separately
# from each sample, so the two conditions would be filtered by different rules and
# their difference would carry that choice. The no-filtering pass is kept as a
# sensitivity check: it keeps every call, including the low-confidence ones.
#
# Output columns used downstream (bedMethyl): 10 Nvalid, 11 percent, 12 Nmod,
# 13 Ncanonical, 16 Nfail, 18 Nnocall.
set -euo pipefail

REF=/home/michalula/data/ref_genomes/t2t_v2_0/chm13v2.0.fa
REGION=chr1:206583000-206590000          # the 137-CpG ROI plus a margin, CHM13v2.0
MODKIT=${MODKIT:-$HOME/.cargo/bin/modkit}
OUT=$(cd "$(dirname "$0")" && pwd)

NT=/home/michalula/data/cas9_nanopore/data/20251003_nCATS_T_NT_Day35/merged_2libraries/5mCG/to_t2t_v2_0/sort_align_t2t_v2_0_trim_20251003_Day_35_Unedit_Tcells_nCATs_2Libs.dna_r9.4.1_e8_sup@v3.3.5mCG.bam
CO=/home/michalula/data/cas9_nanopore/data/20250908_nCATs_T_CRoff_Day_35/5mCG/to_t2t_v2_0/sort_align_t2t_v2_0_trim_20250908_Day35_CROFF_Tcells_2Libraries_Minion_R9.dna_r9.4.1_e8_sup@v3.3.5mCG.bam

for pair in "NT:$NT" "CRISPRoff:$CO"; do
  name=${pair%%:*}; bam=${pair#*:}
  "$MODKIT" pileup "$bam" "$OUT/day35_${name}_thr0.7.bed" \
      --cpg --combine-strands --ref "$REF" --region "$REGION" \
      --filter-threshold 0.7 --threads 8 --suppress-progress 2> "$OUT/day35_${name}_thr0.7.log"
  "$MODKIT" pileup "$bam" "$OUT/day35_${name}_nofilter.bed" \
      --cpg --combine-strands --ref "$REF" --region "$REGION" \
      --no-filtering --threads 8 --suppress-progress 2> "$OUT/day35_${name}_nofilter.log"
  echo "$name: $(wc -l < "$OUT/day35_${name}_thr0.7.bed") CpGs"
done
