#!/usr/bin/env python3
"""Pack the allele-resolved CD55 nanopore data for the browser.

Every library is phased by the same majority vote over heterozygous variants that
allele_analysis.py uses, so the haplotypes on the page are the haplotypes in the
report. Each read then contributes one byte per CpG: the probability that the CpG
is methylated scaled to 0-254, or 255 where the read has no call there. The page
recovers the pipeline with

    p = byte / 254
    kept       = max(p, 1 - p) >= threshold
    methylated = p > 0.5

which is what modkit does with --filter-threshold, so the slider on the page and
the numbers in the report agree.

Also packed: the EM-seq per-CpG percentages for the same locus, the variant table
with the per-sample genotypes that separate the two donors, and the length of the
(GC)n/(CA)n repeat on each read, which is a second, independent phasing marker.

Outputs  docs/data/allele_molecules.js   in epicme.bio and in tellmemore

Run:  ~/miniconda3/envs/cd55mo/bin/python epiCode/analysis/export_alleles_browser.py
"""
from __future__ import annotations

import base64, csv, json
from collections import defaultdict
from pathlib import Path

import numpy as np
import pysam

import allele_analysis as AA

HERE = Path(__file__).resolve().parent
DATA = HERE / "data" / "emseq_ont"
BAMS = Path("/home/michalula/data/ont_roi_calls")
SITES = [Path("/home/michalula/code/epicme.bio/docs"), Path("/home/michalula/code/tellmemore/docs")]

T2T_TO_HG38 = 734_704
TSS_T2T, TSS_HG38 = 206_586_974, 207_321_678
CHROM = "chr1"
NOCALL = 255
REPEAT = (206_586_160, 206_586_240)     # (GC)n + (CA)n tract, rs145228184
RPT_CTRL = (206_586_900, 206_586_980)   # same length, unique sequence
LANDMARKS = {
    "protospacer": [206_587_009, 206_587_028],
    "pam":         [206_587_029, 206_587_031],
    "peak":        [206_587_032, 206_587_060],   # differential CpGs 78-83
    "island":      [206_586_495, 206_587_315],
    "repeat":      list(REPEAT),
    "snp_main":    206_586_630,
}
SAMPLES = {
    "d6_control":      ("Day 6 · unedited",            6,  "control",   1),
    "d6_croff":        ("Day 6 · CRISPRoff",           6,  "CRISPRoff", 1),
    "d28_control":     ("Day 28 · unedited",          28,  "control",   2),
    "d28_croff":       ("Day 28 · CRISPRoff",         28,  "CRISPRoff", 2),
    "d35_control":     ("Day 35 · unedited",          35,  "control",   2),
    "d35_croff_rep1":  ("Day 35 · CRISPRoff rep 1",   35,  "CRISPRoff", 2),
    "d35_croff_rep2b": ("Day 35 · CRISPRoff rep 2B",  35,  "CRISPRoff", 2),
}


def load_cpgs():
    rows = sorted(csv.DictReader((DATA / "ont_all_137_cpgs.csv").open()),
                  key=lambda r: int(r["cpg_index"]))
    cpgs = {"index": [int(r["cpg_index"]) for r in rows],
            "rel": [int(r["rel_to_TSS"]) for r in rows],
            "hg38": [int(r["hg38_start"]) for r in rows],
            "t2t": [int(r["hg38_start"]) - T2T_TO_HG38 for r in rows],
            "in_amplicon": [int(r["in_emseq_amplicon"]) for r in rows]}
    pos_index = {}
    for i, r in enumerate(rows):
        t = int(r["hg38_start"]) - T2T_TO_HG38
        pos_index[t] = i
        pos_index[t + 1] = i
    return cpgs, pos_index, len(rows)


def load_emseq(n, cpgs):
    by_idx = {int(r["cpg_index"]): r for r in csv.DictReader((DATA / "emseq_vs_ont_per_cpg.csv").open())}
    out = {}
    for key, col in (("control", "emseq_nt_pct"), ("crisproff", "emseq_crisproff_pct"),
                     ("zfpoff", "emseq_zfpoff_pct")):
        out[key] = [round(float(by_idx[i][col]), 2) if i in by_idx and by_idx[i][col] else None
                    for i in cpgs["index"]]
    return out


def load_probs(sample, pos_index):
    """read id -> {cpg slot: P(5mC)}, keeping the more confident strand at each CpG."""
    per_read = defaultdict(dict)
    with (BAMS / f"{sample}.calls.tsv").open() as fh:
        head = fh.readline().rstrip("\n").split("\t")
        c = {k: head.index(k) for k in ("read_id", "ref_position", "call_prob", "call_code")}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            slot = pos_index.get(int(f[c["ref_position"]]) + 1)
            if slot is None:
                continue
            prob = float(f[c["call_prob"]])
            p_meth = prob if f[c["call_code"]] == "m" else 1.0 - prob
            prev = per_read[f[c["read_id"]]].get(slot)
            if prev is None or abs(p_meth - 0.5) > abs(prev - 0.5):
                per_read[f[c["read_id"]]][slot] = p_meth
    return per_read


def consumed(read, lo, hi):
    """Query bases aligned to the 1-based inclusive reference interval [lo, hi]."""
    n, inside = 0, False
    for qpos, rpos in read.get_aligned_pairs(matches_only=False):
        if rpos is not None:
            inside = (lo - 1) <= rpos <= (hi - 1)
        if inside and qpos is not None:
            n += 1
    return n


def read_geometry(sample):
    """read id -> (start, end, is_reverse, repeat length, control length)."""
    geo = {}
    with pysam.AlignmentFile(str(BAMS / f"{sample}.roi.bam"), "rb") as fh:
        for read in fh.fetch(CHROM):
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                continue
            spans_rpt = read.reference_start <= REPEAT[0] - 1 and read.reference_end >= REPEAT[1]
            spans_ctl = read.reference_start <= RPT_CTRL[0] - 1 and read.reference_end >= RPT_CTRL[1]
            geo[read.query_name] = (
                read.reference_start + 1, read.reference_end, int(read.is_reverse),
                consumed(read, *REPEAT) if spans_rpt else -1,
                consumed(read, *RPT_CTRL) if spans_ctl else -1)
    return geo


def main():
    cpgs, pos_index, n = load_cpgs()
    out = {"window": {"chrom": CHROM, "tss_t2t": TSS_T2T, "tss_hg38": TSS_HG38,
                      "offset": T2T_TO_HG38},
           "cpgs": cpgs,
           "landmarks": LANDMARKS,
           "repeat_ref_len": REPEAT[1] - REPEAT[0] + 1,
           "variants": [{"t2t": p, "hg38": p + T2T_TO_HG38, "ref": a, "alt": b,
                         "rel": p - TSS_T2T} for p, a, b in AA.VARIANTS],
           "emseq": load_emseq(n, cpgs),
           "samples": {}}

    for key, (label, day, condition, donor) in SAMPLES.items():
        bam = BAMS / f"{key}.roi.bam"
        if not bam.exists():
            print(f"  (skipped {key}, no BAM)")
            continue
        alleles = {}
        for pos, ref, alt in AA.VARIANTS:
            for rid, base in AA.pileup_alleles(bam, pos, ref).items():
                if base in (ref, alt):
                    alleles.setdefault(rid, {})[pos] = base
        assign, info = AA.phase(alleles, AA.VARIANTS)
        probs = load_probs(key, pos_index)
        geo = read_geometry(key)

        names = sorted(r for r in assign if r in probs and r in geo)
        rec = {"label": label, "day": day, "condition": condition, "donor": donor,
               "n_reads": len(names), "phasing": info,
               "hap": [], "start": [], "end": [], "rev": [], "nvar": [],
               "rpt": [], "rptctl": [], "vars": []}
        buf = bytearray()
        for name in names:
            st, en, rev, rpt, rctl = geo[name]
            rec["hap"].append(assign[name])
            rec["start"].append(st - TSS_T2T)
            rec["end"].append(en - TSS_T2T)
            rec["rev"].append(rev)
            rec["nvar"].append(len(alleles.get(name, {})))
            rec["rpt"].append(rpt)
            rec["rptctl"].append(rctl)
            rec["vars"].append("".join(alleles.get(name, {}).get(p, ".") for p, _, _ in AA.VARIANTS))
            row = bytearray([NOCALL]) * n
            for slot, p_meth in probs[name].items():
                row[slot] = int(round(max(0.0, min(1.0, p_meth)) * 254))
            buf += row
        rec["calls"] = base64.b64encode(bytes(buf)).decode("ascii")
        out["samples"][key] = rec
        h1 = sum(1 for h in rec["hap"] if h == 1)
        print(f"  {key:16s} {len(names):5d} phased reads  hap1 {h1:5d}  hap2 {len(names)-h1:5d}  "
              f"{len(rec['calls'])/1024:7.0f} KB")

    js = ("/* Generated by epiCode/analysis/export_alleles_browser.py — do not edit by hand.\n"
          "   Allele-resolved CD55 nanopore reads for Day 6, 28 and 35: per-read haplotype,\n"
          "   per-CpG 5mC probabilities, read geometry and (GC)n repeat length, plus the\n"
          "   EM-seq per-CpG percentages for the same locus. See allele-specific.html. */\n"
          "window.ALLELES = " + json.dumps(out, separators=(",", ":")) + ";\n")
    for site in SITES:
        if not site.exists():
            print(f"  (skipped {site}, not present)")
            continue
        (site / "data").mkdir(exist_ok=True)
        path = site / "data" / "allele_molecules.js"
        path.write_text(js, encoding="utf-8")
        print(f"wrote {path}  ({len(js)/1024:.0f} KB)")


if __name__ == "__main__":
    main()
