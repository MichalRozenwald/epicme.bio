#!/usr/bin/env bash
# Rebuild everything in epiCode/mesmile from scratch: fetch the published matrices
# and the paper's supplementary classification, score our CD55 window against them,
# validate the machinery, and rebuild docs/mesmile-cd55.html.
#
#   bash run_all.sh [WORKDIR]
#
# WORKDIR holds the downloads and intermediates (default: a temp dir). Everything
# the repository keeps is written to results/, data/ and docs/.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
WORK="${1:-$(mktemp -d)}"
PY="${MESMILE_PYTHON:-/home/michalula/miniconda3/envs/cd55mo/bin/python}"
REF="${HG38:-/home/michalula/data/ref_genomes/hg38.fa}"

# Which methylation-call cutoff to read from the dimelo_v2 matrices, 0.7 or 0.995.
# The two files per group are the same molecules scored at two confidence levels,
# not replicates, so one is chosen and they are never pooled.
THRESHOLD="${MESMILE_THRESHOLD:-0.7}"

# CD55 promoter window, same on every K562 page of the site (GRCh38)
CHROM=chr1; WIN_START=207318092; WIN_END=207324450

mkdir -p "$WORK/download" "$WORK/out" "$HERE/results" "$HERE/data/benchmark"
echo "workdir: $WORK"

# ---------------------------------------------------------------- 0. inputs --
# The matrices are vendored in psam/ (MIT, from DeplanckeLab/meSMiLEseq) so the
# analysis runs offline. Set MESMILE_REFETCH=1 to pull a fresh copy instead.
PSAM="$HERE/psam"
if [ "${MESMILE_REFETCH:-0}" = "1" ] || [ ! -d "$PSAM" ]; then
  echo "== fetching the released PSAM matrices"
  rm -rf "$WORK/download/repo"
  git clone --depth 1 --filter=blob:none --sparse \
      https://github.com/DeplanckeLab/meSMiLEseq.git "$WORK/download/repo"
  git -C "$WORK/download/repo" sparse-checkout set Motifs
  PSAM="$WORK/download/repo/Motifs/psam"
fi
echo "   matrices: $PSAM ($(ls "$PSAM" | wc -l) files)"

if [ ! -f "$HERE/data/mesmile_classification.tsv" ]; then
  echo "== fetching the paper's supplementary files (open access, CC BY)"
  mkdir -p "$WORK/download/supp"
  curl -sS -o "$WORK/download/supp/supp.zip" \
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13444138/supplementaryFiles"
  ( cd "$WORK/download/supp" && unzip -oq supp.zip )
  "$PY" -I - "$WORK/download/supp/41467_2026_71387_MOESM9_ESM.xlsx" \
            "$HERE/data/mesmile_classification.tsv" <<'PYEOF'
import sys, pandas as pd
d = pd.ExcelFile(sys.argv[1]).parse('Classification by methylation', header=0)
d.columns = ['tf', 'dbd', 'classification', 'misc']
d.dropna(subset=['tf']).to_csv(sys.argv[2], sep='\t', index=False)
PYEOF
fi

echo "== extracting the window sequence from $REF"
samtools faidx "$REF" "$CHROM:$WIN_START-$WIN_END" > "$WORK/cd55_window.fa"

echo "== extracting the ENCODE factor lists curated on the ChIP-seq page"
sed -n '/^const DATA = {/p' "$HERE/../../docs/k562-chipseq.html" \
  | sed 's/^const DATA = //; s/;[[:space:]]*$//' > "$WORK/encode_window.json"
cp "$WORK/encode_window.json" "$HERE/data/encode_cd55_window.json"

# ------------------------------------------------------------- 1. analysis --
echo "== 01 per-CpG methylation, CD55-LOW vs CD55-HIGH (threshold mC$THRESHOLD)"
"$PY" -I "$HERE/01_per_cpg_methylation.py" "$WORK/per_cpg.tsv" "$THRESHOLD"

echo "== 02 scanning the window with the ddG matrices"
"$PY" -I "$HERE/02_scan_psam.py" --psam-dir "$PSAM" --fasta "$WORK/cd55_window.fa" \
  --win-start "$WIN_START" --per-cpg "$WORK/per_cpg.tsv" --out-dir "$WORK/out" \
  --n-shuffle 200 --top-per-tf 3

echo "== 03 do the matrices reproduce the paper's own classes?"
"$PY" -I "$HERE/03_validate_classification.py" --psam-dir "$PSAM" \
  --classification "$HERE/data/mesmile_classification.tsv" \
  --out "$WORK/out/library_validation.tsv" --length 400000

echo "== 04 cross-reference against ENCODE at this locus"
"$PY" -I "$HERE/04_crossref_encode.py" --occupancy "$WORK/out/tf_occupancy.tsv" \
  --hits "$WORK/out/window_hits.tsv" --validation "$WORK/out/library_validation.tsv" \
  --classification "$HERE/data/mesmile_classification.tsv" \
  --encode-json "$WORK/encode_window.json" --out-dir "$WORK/out"

echo "== 05 export the site data and build the benchmark probes"
"$PY" -I "$HERE/05_export_site_and_benchmark.py" --psam-dir "$PSAM" \
  --out-dir "$WORK/out" --per-cpg "$WORK/per_cpg.tsv" \
  --encode-json "$WORK/encode_window.json" \
  --bench-dir "$HERE/data/benchmark"

echo "== 13 predicted binding on each molecule, not on an average"
"$PY" -I "$HERE/13_per_molecule.py" --psam-dir "$PSAM" --fasta "$WORK/cd55_window.fa" \
  --win-start "$WIN_START" --per-cpg "$WORK/per_cpg.tsv" --threshold "$THRESHOLD" \
  --out "$HERE/results/per_molecule.tsv"

echo "== 14 per-molecule figures"
"$PY" -I "$HERE/14_per_molecule_figures.py" --table "$HERE/results/per_molecule.tsv" \
  --npz "$HERE/results/per_molecule_distributions.npz" --out-dir "$HERE/report/figures"
cp "$HERE/report/figures/fig5_per_molecule_decomposition.png" \
   "$HERE/report/figures/fig6_per_molecule_spread.png" "$HERE/site/media/permol/"

echo "== 15 T-cell methylation hills, single-molecule footprints and TF locations"
cp "$WORK/out/window_hits.tsv" "$HERE/results/" 2>/dev/null || true
cp "$WORK/per_cpg.tsv" "$HERE/results/per_cpg_methylation.tsv"
MESMILE_THRESHOLD="$THRESHOLD" "$PY" -I -W ignore "$HERE/15_tcell_footprints.py"

echo "== 16 T-cell figures"
"$PY" -I "$HERE/16_tcell_figures.py" --results "$HERE/results" \
  --out-dir "$HERE/report/figures"
cp "$HERE/report/figures/fig7_tcell_window.png" \
   "$HERE/report/figures/fig8_tcell_aggregate.png" \
   "$HERE/report/figures/fig9_tcell_footprints.png" \
   "$HERE/report/figures/fig10_tcell_factors.png" "$HERE/site/media/tcell/"

echo "== 17 where CRISPRoff did not methylate, and what sits there"
MESMILE_THRESHOLD="$THRESHOLD" "$PY" -I -W ignore "$HERE/17_tcell_dips.py"

echo "== 18 zoomed views of the dips"
"$PY" -I -W ignore "$HERE/18_tcell_dip_figures.py" --results "$HERE/results" \
  --out-dir "$HERE/report/figures"
cp "$HERE/report/figures/fig11_tcell_island_zoom.png" \
   "$HERE/report/figures/fig12_tcell_dip_zoom.png" "$HERE/site/media/tcell/"

# 20 reads ENCODE signal over the window. The extracted profiles are cached in
# data/nucleosome/, so a rerun is offline unless MESMILE_REFETCH asks for fresh ones.
echo "== 20 is the gap a nucleosome? ENCODE accessibility and H3K4me3 over the window"
REFETCH=""; [ "${MESMILE_REFETCH:-0}" = "1" ] && REFETCH="--refetch"
"$PY" -I -W ignore "$HERE/20_nucleosome_check.py" $REFETCH ||   echo "   20 skipped: no network, keeping the committed profiles"

echo "== 23 does the MNase zero survive a look at how it was measured"
"$PY" -I -W ignore "$HERE/23_nucleosome_audit.py" ||   echo "   23 skipped: no network, keeping the committed audit"

echo "== 21 the nucleosome figure"
"$PY" -I -W ignore "$HERE/21_nucleosome_figure.py" --results "$HERE/results" \
  --out-dir "$HERE/report/figures"
cp "$HERE/report/figures/fig15_nucleosome.png" "$HERE/site/media/tcell/"

echo "== 19 the dip data the page pans over"
MESMILE_THRESHOLD="$THRESHOLD" "$PY" -I -W ignore "$HERE/19_export_dip_explorer.py"

# --------------------------------------------------------------- 2. publish --
cp "$WORK/out"/*.tsv "$WORK/out/overlap_summary.txt" "$HERE/results/"
cp "$WORK/per_cpg.tsv" "$HERE/results/per_cpg_methylation.tsv"
cp "$WORK/cd55_window.fa" "$HERE/results/cd55_window_hg38.fa"

# The binding catalogue lives in the sibling project; when it is not checked out,
# the committed overlap is used as is rather than silently going stale or empty.
TFK562="${TFK562_DIR:-/home/michalula/code/cd55-multiomics/data/tfk562}"
if [ -d "$TFK562" ]; then
  echo "== 11 which panel factors actually have a ChIP-seq peak here"
  "$PY" -I "$HERE/11_export_binding_overlap.py" --tfk562-dir "$TFK562" \
    --classification "$HERE/data/mesmile_classification.tsv" \
    --catalogue "$TFK562/tf_catalogue.csv" \
    --sensitivity "${TFK562%/data/tfk562}/config/tf_methyl_sensitivity.csv" \
    --out "$HERE/data/encode_panel_overlap.json"
else
  echo "== 11 and 12 skipped: $TFK562 not found, keeping the committed evidence"
fi

if [ -d "$TFK562" ]; then
  echo "== 12 has anyone ever looked for each factor here, and where"
  "$PY" -I "$HERE/12_export_assay_evidence.py" --tfk562-dir "$TFK562" \
    --tfatlas-dir "${TFK562%/tfk562}/tfatlas" \
    --classification "$HERE/data/mesmile_classification.tsv" \
    --overlap "$HERE/data/encode_panel_overlap.json" \
    --out "$HERE/data/assay_evidence.json"
fi

echo "== 10 exporting the model the page recomputes from"
"$PY" -I "$HERE/10_export_explorer.py" --psam-dir "$PSAM" \
  --fasta "$WORK/cd55_window.fa" --win-start "$WIN_START" \
  --per-cpg "$WORK/per_cpg.tsv" --results "$HERE/results" \
  --classification "$HERE/data/mesmile_classification.tsv" \
  --overlap "$HERE/data/encode_panel_overlap.json" \
  --evidence "$HERE/data/assay_evidence.json" \
  --out "$HERE/site/data/mesmile_model.js"

# One page: the write-up and the live model are the same material, so they are the
# same document. The old explorer URL stays as a redirect into its #model section.
echo "== 06 building the site page"
"$PY" -I "$HERE/06_build_page.py" --template "$HERE/site/mesmile-cd55.template.html" \
  --en "$HERE/site/i18n_en.json" --ui "$HERE/site/i18n_ui.json" \
  --out "$WORK/mesmile-cd55.html"
cp "$HERE/site/mesmile-explorer.redirect.html" "$WORK/mesmile-explorer.html"

# tellmemore is the live site (tellmemore.bio); epicme.bio is its backup. Both get
# the same pages, so whichever is published is never the stale one.
SITE_DIRS="${MESMILE_SITE_DIRS:-$HERE/../../docs /home/michalula/code/tellmemore/docs}"
for d in $SITE_DIRS; do
  if [ ! -d "$d" ]; then echo "   skipping missing site dir $d"; continue; fi
  mkdir -p "$d/data" "$d/media/ella" "$d/media/permol" "$d/media/tcell"
  cp "$WORK/mesmile-cd55.html" "$WORK/mesmile-explorer.html" "$d/"
  cp "$HERE/site/data/mesmile_model.js" "$HERE/site/data/mesmile_dips.js" "$d/data/"
  cp "$HERE"/site/media/ella/*.png "$d/media/ella/"
  cp "$HERE"/site/media/permol/*.png "$d/media/permol/"
  cp "$HERE"/site/media/tcell/*.png "$d/media/tcell/"
  echo "   published to $d"
done

# ---------------------------------------------------------------- 3. report --
echo "== 07 report figures"
"$PY" -I "$HERE/07_report_figures.py" --results "$HERE/results" --data "$HERE/data" \
  --out-dir "$HERE/report/figures"

echo "== 08 colourblind and greyscale check on the figures"
"$PY" -I "$HERE/08_check_figures_cvd.py" "$HERE/report/figures"

echo "== 09 report as PDF, DOCX and PPTX"
"$PY" -I "$HERE/09_build_report.py"

echo
echo "done. results/, data/, report/ and docs/mesmile-cd55.html are up to date."
