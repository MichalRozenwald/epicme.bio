#!/usr/bin/env python3
"""Pack the Day 35 reads into one file the website can open.

The explorer page lets a reader move the filters and the call threshold and watch
the numbers move, so the browser needs the data one level below a percentage: every
read with its quality metrics, and every 5mC call with its probability. Nothing is
pre-summarised here; the page computes the same quantities as ont_filters_compare.py.

Layout of the file written (a plain <script> so it also works from file://):

  window.D35 = {
    window:  {chrom, start, end, tss_hg38, offset},
    cpgs:    {index[], rel[], hg38[], in_amplicon[]},        137 entries
    emseq:   {control[], crisproff[], zfpoff[]},             91 values, NaN elsewhere
    samples: {
      <key>: {
        label, condition,
        n_reads,
        q[], m[], o[], x[], s[], rev[], start[], end[],      one entry per read
        calls: "<base64>",                                   n_reads x 137 bytes
        mask:  "<base64>"                                    1 bit per slot
      }
    }
  }

Nanopore modification probabilities are 8-bit to begin with: the ML tag holds a bin
0-255 and modkit reports its centre, (bin + 0.5) / 256. Each byte of `calls` is that
bin for the probability of methylation, so nothing is lost; `mask` carries one bit per
read-by-CpG slot saying whether there is a call there at all, which frees all 256 byte
values for real data. Storing a coarser probability would misplace calls at a strict
threshold, where the whole question is which side of 0.995 a call falls on.

The page recovers the pipeline with
    p          = (byte + 0.5) / 256
    kept       = max(p, 1 - p) >= threshold
    methylated = p > 0.5
which is what modkit does with --filter-threshold.

Inputs   epiCode/analysis/data/emseq_ont/ont_read_qc.csv       (ont_read_qc.py)
         /home/michalula/data/ont_roi_calls/<sample>.calls.tsv
         epiCode/analysis/data/emseq_ont/ont_all_137_cpgs.csv
         epiCode/analysis/data/emseq_ont/emseq_vs_ont_per_cpg.csv
Outputs  docs/data/day35_molecules.js   in epicme.bio and in tellmemore

Run:  ~/miniconda3/envs/cd55mo/bin/python epiCode/analysis/export_day35_browser.py
"""
from __future__ import annotations

import base64
import csv
import json
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / "data" / "emseq_ont"
CALLS = Path("/home/michalula/data/ont_roi_calls")
SITES = [HERE.parent.parent / "docs",
         Path("/home/michalula/code/tellmemore/docs")]

CHROM, START, END = "chr1", 206583354, 206589854
T2T_TO_HG38 = 734704
TSS_HG38 = 207321678

SAMPLES = {
    "control": ("d35_control", "Day 35 · unedited control", "control"),
    "croff1": ("d35_croff_rep1", "Day 35 · CRISPRoff replicate 1", "CRISPRoff"),
    "croff2": ("d35_croff_rep2b", "Day 35 · CRISPRoff replicate 2B", "CRISPRoff"),
}


def load_cpgs():
    rows = sorted(csv.DictReader((DATA / "ont_all_137_cpgs.csv").open()),
                  key=lambda r: int(r["cpg_index"]))
    cpgs = {
        "index": [int(r["cpg_index"]) for r in rows],
        "rel": [int(r["rel_to_TSS"]) for r in rows],
        "hg38": [int(r["hg38_start"]) for r in rows],
        "in_amplicon": [int(r["in_emseq_amplicon"]) for r in rows],
    }
    pos_index = {int(r["hg38_start"]) - T2T_TO_HG38: i for i, r in enumerate(rows)}
    return cpgs, pos_index, len(rows)


def load_emseq(n, cpgs):
    by_idx = {int(r["cpg_index"]): r
              for r in csv.DictReader((DATA / "emseq_vs_ont_per_cpg.csv").open())}
    out = {"control": [], "crisproff": [], "zfpoff": []}
    for i in cpgs["index"]:
        r = by_idx.get(i)
        out["control"].append(round(float(r["emseq_nt_pct"]), 2) if r else None)
        out["crisproff"].append(round(float(r["emseq_crisproff_pct"]), 2) if r else None)
        out["zfpoff"].append(round(float(r["emseq_zfpoff_pct"]), 2) if r else None)
    return out


def load_qc(sample):
    out = {}
    for r in csv.DictReader((DATA / "ont_read_qc.csv").open()):
        if r["sample"] != sample:
            continue
        out[r["read_name_str"]] = r
    return out


def load_calls(sample, pos_index):
    per_read = defaultdict(dict)
    with (CALLS / f"{sample}.calls.tsv").open() as fh:
        head = fh.readline().rstrip("\n").split("\t")
        c = {k: head.index(k) for k in ("read_id", "ref_position", "call_prob", "call_code")}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            p = int(f[c["ref_position"]]) + 1
            slot = pos_index.get(p, pos_index.get(p - 1))
            if slot is None:
                continue
            prob = float(f[c["call_prob"]])
            p_meth = prob if f[c["call_code"]] == "m" else 1.0 - prob
            # back to the ML bin the probability came from: modkit reports (bin+0.5)/256
            b = min(255, max(0, int(round(p_meth * 256 - 0.5))))
            prev = per_read[f[c["read_id"]]].get(slot)
            if prev is None or abs(b - 127.5) > abs(prev - 127.5):
                per_read[f[c["read_id"]]][slot] = b
    return per_read


def main() -> None:
    cpgs, pos_index, n = load_cpgs()
    out = {
        "window": {"chrom": CHROM, "start": START, "end": END,
                   "tss_hg38": TSS_HG38, "offset": T2T_TO_HG38},
        "cpgs": cpgs,
        "emseq": load_emseq(n, cpgs),
        "samples": {},
    }

    for key, (sample, label, condition) in SAMPLES.items():
        qc = load_qc(sample)
        per_read = load_calls(sample, pos_index)
        names = [r for r in qc if r in per_read]
        names.sort()

        rec = {"label": label, "condition": condition, "n_reads": len(names),
               "q": [], "m": [], "o": [], "x": [], "s": [], "rev": [],
               "start": [], "end": []}
        buf = bytearray()
        mask = bytearray((len(names) * n + 7) // 8)
        for name in names:
            r = qc[name]
            rec["q"].append(int(float(r["mapping_qualities"])))
            rec["m"].append(int(float(r["mode_base_qualities"])))
            rec["o"].append(round(float(r["fraction_overlap_aligned"]), 4))
            rec["x"].append(round(float(r["fraction_mismatches"]), 4))
            rec["s"].append(int(r["spans_region"]))
            rec["rev"].append(int(r["is_reverse"]))
            rec["start"].append(int(r["reference_start"]) - START)
            rec["end"].append(int(r["reference_end"]) - START)
            base = len(rec["q"]) - 1
            row = bytearray(n)
            for slot, b in per_read[name].items():
                row[slot] = b
                idx = base * n + slot
                mask[idx >> 3] |= 1 << (idx & 7)
            buf += row
        rec["calls"] = base64.b64encode(bytes(buf)).decode("ascii")
        rec["mask"] = base64.b64encode(bytes(mask)).decode("ascii")
        out["samples"][key] = rec
        print(f"  {key:8s} {len(names):5d} reads  "
              f"{len(rec['calls']) / 1024:.0f} KB of calls")

    js = ("/* Generated by epiCode/analysis/export_day35_browser.py — do not edit by hand.\n"
          "   Day 35 CD55 nanopore reads (control, CRISPRoff rep 1, CRISPRoff rep 2B) with\n"
          "   their per-read quality metrics and per-CpG 5mC probabilities, plus the EM-seq\n"
          "   per-CpG percentages for the same donor and day. See day35-explorer.html. */\n"
          "window.D35 = " + json.dumps(out, separators=(",", ":")) + ";\n")

    for site in SITES:
        if not site.exists():
            print(f"  (skipped {site}, not present)")
            continue
        (site / "data").mkdir(exist_ok=True)
        path = site / "data" / "day35_molecules.js"
        path.write_text(js, encoding="utf-8")
        print(f"wrote {path}  ({len(js) / 1024:.0f} KB)")


if __name__ == "__main__":
    main()
