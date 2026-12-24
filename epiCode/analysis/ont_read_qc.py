#!/usr/bin/env python3
"""Per-read quality metrics for every nanopore sample, by the project's own definitions.

The project filters reads before it builds the per-molecule arrays. The thresholds are
in the notebook that makes the arrays
(epiCausality/.../day_35/croff/replica_1/analyze_single_reads/20251109_exact_filtered_reads.ipynb)
and the metrics behind them in epiCode/utils/funcs_check_quality_bams.py. The project
saved one table per sample, but the Day 6 and Day 28 tables predate the mode-base-quality
column, so that filter could never be applied to them. This recomputes every metric for
every sample the same way, so the filters can be compared on equal terms.

Metrics, copied from count_indels_and_mismatches():

  mapping_qualities          BAM MAPQ
  mode_base_qualities        the most common base quality in the read (scipy mode)
  fraction_overlap_aligned   read.get_overlap(start, end) / (end - start)
  fraction_mismatches        mismatched aligned bases / read length
  spans_region               read starts at or before the region and ends at or after it,
                             which is keep_full_coverage_reads_only in the notebook

The mismatch count here fetches the reference span once per read instead of once per
base; it is the same number, computed faster.

Inputs   /home/michalula/data/ont_roi_calls/<sample>.roi.bam  (ont_roi_extract.bash)
         /home/michalula/data/ref_genomes/t2t_v2_0/chm13v2.0.fa
Output   epiCode/analysis/data/emseq_ont/ont_read_qc.csv

Run:  ~/miniconda3/envs/cd55mo/bin/python epiCode/analysis/ont_read_qc.py
"""
from __future__ import annotations

import csv
from collections import Counter
from pathlib import Path

import pysam

HERE = Path(__file__).resolve().parent
OUT = HERE / "data" / "emseq_ont"
BAMS = Path("/home/michalula/data/ont_roi_calls")
REF = Path("/home/michalula/data/ref_genomes/t2t_v2_0/chm13v2.0.fa")
REF_V1 = Path("/home/michalula/data/ref_genomes/t2t_v1_0/chm13.draft_v1.0.fasta")

# The window the project's own notebook uses, verbatim.
CHROM, START, END = "chr1", 206583354, 206589854

# sample -> (reference, how far that reference's coordinates run ahead of CHM13v2.0)
# Everything of ours is aligned to v2.0. The public GM12878 run is aligned to CHM13 v1.0,
# which sits exactly 169 bp ahead across this window, so it is read in its own
# coordinates and written out in ours.
SAMPLES = [
    ("d6_control", REF, 0), ("d6_croff", REF, 0),
    ("d28_control", REF, 0), ("d28_croff", REF, 0),
    ("d35_control", REF, 0), ("d35_croff_rep1", REF, 0), ("d35_croff_rep2b", REF, 0),
    ("k562_unedited", REF, 0), ("k562_zfpoff_low", REF, 0), ("k562_zfpoff_high", REF, 0),
    ("gm12878_deepctcf", REF_V1, 169),
]

FIELDS = ["sample", "read_name_str", "read_lengths", "mapping_qualities",
          "mode_base_qualities", "num_overlap_aligned_bases", "fraction_overlap_aligned",
          "num_mismatches", "fraction_mismatches", "reference_start", "reference_end",
          "spans_region", "is_reverse"]


def metrics(sample: str, fa: pysam.FastaFile, shift: int = 0) -> list[dict]:
    """shift is how far this BAM's reference runs ahead of CHM13v2.0 in this window."""
    start, end = START + shift, END + shift
    rows = []
    with pysam.AlignmentFile(str(BAMS / f"{sample}.roi.bam"), "rb") as bam:
        for read in bam.fetch(CHROM, start, end):
            if read.is_unmapped or read.query_sequence is None:
                continue
            if read.is_secondary or read.is_supplementary:
                continue
            qseq = read.query_sequence.upper()
            qlen = read.query_length or len(qseq)
            quals = read.query_qualities
            # scipy.stats.mode breaks ties on the smallest value; match it exactly
            if quals is None:
                mode_q = ""
            else:
                c = Counter(quals)
                top = max(c.values())
                mode_q = min(q for q, n in c.items() if n == top)

            overlap = read.get_overlap(start, end) or 0

            # mismatches over the whole read, reference fetched once
            ref = fa.fetch(CHROM, read.reference_start, read.reference_end).upper()
            off = read.reference_start
            mism = 0
            for qpos, rpos in read.get_aligned_pairs(matches_only=True):
                b, rb = qseq[qpos], ref[rpos - off]
                if b != rb and b in "ACGT" and rb in "ACGT":
                    mism += 1

            rows.append({
                "sample": sample,
                "read_name_str": read.query_name,
                "read_lengths": qlen,
                "mapping_qualities": read.mapping_quality,
                "mode_base_qualities": mode_q,
                "num_overlap_aligned_bases": overlap,
                "fraction_overlap_aligned": overlap / (END - START),
                "num_mismatches": mism,
                "fraction_mismatches": mism / qlen if qlen else "",
                "reference_start": read.reference_start - shift,
                "reference_end": read.reference_end - shift,
                "spans_region": int(read.reference_start <= start and read.reference_end >= end),
                "is_reverse": int(read.is_reverse),
            })
    return rows


def main() -> None:
    refs: dict[Path, pysam.FastaFile] = {}
    all_rows: list[dict] = []
    for s, ref, shift in SAMPLES:
        if not (BAMS / f"{s}.roi.bam").exists():
            print(f"  {s}: no ROI bam, skipped")
            continue
        if ref not in refs:
            refs[ref] = pysam.FastaFile(str(ref))
        rows = metrics(s, refs[ref], shift)
        all_rows += rows
        print(f"  {s:18s} {len(rows):6d} reads over {CHROM}:{START}-{END}")
    for fa in refs.values():
        fa.close()

    OUT.mkdir(parents=True, exist_ok=True)
    with (OUT / "ont_read_qc.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(all_rows)
    print(f"\nwrote {OUT / 'ont_read_qc.csv'}  ({len(all_rows)} reads)")


if __name__ == "__main__":
    main()
