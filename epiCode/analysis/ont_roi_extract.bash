#!/usr/bin/env bash
# Cut every nanopore sample down to the CD55 window and pull its per-read 5mC calls.
#
# Everything downstream of this script — the per-read QC table, the filter comparison,
# the report and the website's explorer — reads only these two files per sample, so this
# is the one place that records which aligned BAM each sample actually comes from.
#
# All ten samples are basecalled with dorado (dna_r9.4.1_e8_sup@v3.3, --modified-bases
# 5mCG), trimmed with the SQK-CS9109 setting and aligned to CHM13v2.0, as in the
# project's own 20251012_script_t2t_v2_align.bash.
#
# Outputs, per sample, in /home/michalula/data/ont_roi_calls:
#   <sample>.roi.bam(.bai)   reads overlapping the window
#   <sample>.calls.tsv       modkit extract calls, one row per read per CpG
#
# Already-present outputs are kept, so re-running only fills in what is missing.
#
# Run:  bash epiCode/analysis/ont_roi_extract.bash
set -euo pipefail

REGION="chr1:206583354-206589854"          # CHM13v2.0, the window the project's notebook uses
REF="/home/michalula/data/ref_genomes/t2t_v2_0/chm13v2.0.fa"
OUT="/home/michalula/data/ont_roi_calls"
D="/home/michalula/data/cas9_nanopore/data"
MODKIT="${MODKIT:-$HOME/.cargo/bin/modkit}"

mkdir -p "$OUT"

# sample<TAB>aligned BAM
read -r -d '' SAMPLES <<TSV || true
d6_control	$D/20241226_MR_nCATs_TcellsPrES_unedit_P2R9/passed_fast5/5mCG/to_t2t_v2_0/sort_align_t2t_v2_0_trim_20241226_MR_nCATs_TcellsPrES_unedit_P2R9_passed.dna_r9.4.1_e8_sup@v3.3.5mCG.bam
d6_croff	$D/20241226_MR_nCATs_TPrES_CROFF90prD6_P2R9/pod5_converted_basecall/5mCG/to_t2t_v2_0/sort_align_t2t_v2_0_trim_20241226_MR_nCATs_TPrES_CROFF90prD6_P2R9.dna_r9.4.1_e8_sup@v3.3.5mCG.bam
d28_control	$D/20250721_nCATs_Tcells_UNEDITED_Day28/merged_outputs/5mCG/to_t2t_v2_0/sort_align_t2t_v2_0_trim_20250721_nCATs_Tcells_UNEDITED_Day28_minion_merged_flowcells_output.dna_r9.4.1_e8_sup@v3.3.5mCG.bam
d28_croff	$D/20250721_nCATs_Tcells_CROFF_Day28/mergered_outputs/5mCG/to_t2t_v2_0/sort_align_t2t_v2_0_trim_20250721_Day28_CROFF_T_cells_minion_merged_flowcells_output.dna_r9.4.1_e8_sup@v3.3.5mCG.bam
d35_control	$D/20251003_nCATS_T_NT_Day35/merged_2libraries/5mCG/to_t2t_v2_0/sort_align_t2t_v2_0_trim_20251003_Day_35_Unedit_Tcells_nCATs_2Libs.dna_r9.4.1_e8_sup@v3.3.5mCG.bam
d35_croff_rep1	$D/20250908_nCATs_T_CRoff_Day_35/5mCG/to_t2t_v2_0/sort_align_t2t_v2_0_trim_20250908_Day35_CROFF_Tcells_2Libraries_Minion_R9.dna_r9.4.1_e8_sup@v3.3.5mCG.bam
d35_croff_rep2b	$D/20251028_D35_repl2B_CRoff_Tcel_1368ngDNA/all_2libs/5mCG/to_t2t_v2_0/sort_align_t2t_v2_0_trim_2libs_20251028_D35_repl2B_CRoff_Tcel.dna_r9.4.1_e8_sup@v3.3.5mCG.bam
k562_unedited	$D/20241127_Cas9_K562unedited_day2_R9_minion/post_seq_basecall/5mCG/to_t2t_v2_0/sort_align_t2t_v2_0_trim_20241127_MR_Cas9_K562unedited_day2_R9min_converted_fast5.dna_r9.4.1_e8_sup@v3.3.5mCG.bam
k562_zfpoff_low	$D/20241226_nCATs_K562_ZFPOFFpostSort_LOW70/pod5_converted_basecall/5mCG/to_t2t_v2_0/sort_align_t2t_v2_0_trim_20241226_nCATs_K562_ZFPOFFpostSort_LOW70_R9min_converted_fast5.dna_r9.4.1_e8_sup@v3.3.5mCG.bam
k562_zfpoff_high	$D/20241226_nCATS_K562_ZFPOFFpostSort_HIGH/pod5_converted_basecall/5mCG/to_t2t_v2_0/sort_align_t2t_v2_0_trim_20241226_nCATS_K562_ZFPOFFpostSort_HIGH_R9min_converted_fast5.dna_r9.4.1_e8_sup@v3.3.5mCG.bam
TSV

while IFS=$'\t' read -r name bam; do
  [ -n "$name" ] || continue
  if [ ! -f "$bam" ]; then
    echo "!! $name: source BAM not found, skipped"
    continue
  fi
  if [ ! -f "$OUT/$name.roi.bam" ]; then
    echo ":: $name  cutting the window"
    samtools view -b "$bam" "$REGION" > "$OUT/$name.roi.bam" < /dev/null
    samtools index "$OUT/$name.roi.bam" < /dev/null
  fi
  if [ ! -f "$OUT/$name.calls.tsv" ]; then
    echo ":: $name  extracting calls"
    # modkit drains stdin, which would swallow the rest of the sample list
    "$MODKIT" extract calls --cpg --ref "$REF" --region "$REGION" \
      --log-filepath "$OUT/$name.extract.log" \
      "$OUT/$name.roi.bam" "$OUT/$name.calls.tsv" < /dev/null
  fi
  printf '%-18s %6s reads in the window\n' "$name" "$(samtools view -c "$OUT/$name.roi.bam" < /dev/null)"
done <<< "$SAMPLES"
