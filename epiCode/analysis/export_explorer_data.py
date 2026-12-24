#!/usr/bin/env python3
"""Pack every nanopore sample into files the explorer page can open.

The page lets a reader move the read filters and the 5mC call threshold and watch the
numbers move, so the browser needs the data one level below a percentage: every read
with its quality metrics, and every call with its probability. Nothing is pre-summarised;
the page computes the same quantities as ont_filters_compare.py.

Eleven samples at single-read resolution are far too much to hand a browser at once —
Day 6 alone is fourteen thousand reads — so the samples are packed into one file per
dataset group and the page loads a group only when it is asked for. The small shared
part (the CpG grid and the EM-seq profile) sits in its own file and always loads.

Files written under docs/data/explorer/ in both sites:

  common.js        window, the 137 CpGs, EM-seq and public WGBS per-CpG percentages
  tcells_d35.js    Day 35 control and the two CRISPRoff replicates
  tcells_days.js   Day 6 and Day 28, both arms
  k562.js          K562 unedited and ZFPoff sorted low and high
  gm12878.js       GM12878, unedited          (written only if that sample is present)

Each sample holds, per read, its quality metrics and two base64 blocks:

  calls   one byte per read per CpG: the ML bin for the probability of methylation
  mask    one bit  per read per CpG: whether there is a call there at all

Nanopore modification probabilities are 8-bit to begin with — the ML tag holds a bin
0-255 and modkit reports its centre, (bin + 0.5) / 256 — so the byte loses nothing, and
the mask frees all 256 byte values for real data. The page recovers the pipeline with

    p          = (byte + 0.5) / 256
    kept       = max(p, 1 - p) >= threshold
    methylated = p > 0.5

which is what modkit does with --filter-threshold. A coarser probability would misplace
calls at a strict threshold, where the whole question is which side of 0.995 a call is on.

Labels, colours and grouping live in the page, not here: this writes measurements only.

Inputs   epiCode/analysis/data/emseq_ont/ont_read_qc.csv          (ont_read_qc.py)
         /home/michalula/data/ont_roi_calls/<sample>.calls.tsv    (ont_roi_extract.bash)
         epiCode/analysis/data/emseq_ont/ont_all_137_cpgs.csv
         epiCode/analysis/data/emseq_ont/emseq_vs_ont_per_cpg.csv
Outputs  docs/data/explorer/*.js   in epicme.bio and in tellmemore

Run:  ~/miniconda3/envs/cd55mo/bin/python epiCode/analysis/export_explorer_data.py
"""
from __future__ import annotations

import base64
import csv
import gzip
import json
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / "data" / "emseq_ont"
CALLS = Path("/home/michalula/data/ont_roi_calls")
SITES = [HERE.parent.parent / "docs",
         Path("/home/michalula/code/tellmemore/docs")]

CHROM, START, END = "chr1", 206583354, 206589854     # CHM13v2.0
T2T_TO_HG38 = 734704
TSS_HG38 = 207321678

# pack name -> [(page key, sample, reference shift against CHM13v2.0)]
# GM12878 comes from a public whole-genome run aligned to CHM13 v1.0, which sits 169 bp
# ahead of v2.0 across this window; its calls are shifted back so every sample lands on
# the same 137 CpGs.
# Public whole-genome bisulphite tracks from ENCODE, as a per-CpG reference for
# unedited cells. They carry no single molecules, so the page draws them the way it
# draws EM-seq: one profile, unaffected by the read filters or the call threshold.
WGBS = {
    "wgbs_tcell":   ("/home/michalula/data/BS_data/T_primary_ENCSR663MXB/T_primary_ENCFF355UVU.bed"),
    "wgbs_gm12878": ("/home/michalula/data/BS_data/GM12878_ENCSR890UQO/GM12878_ENCFF279HCL.bed"),
    "wgbs_k562":    ("/home/michalula/data/BS_data/K562_EENCFF867JRG/K562_EENCFF867JRG.bed"),
    "wgbs_hepg2":   ("/home/michalula/data/BS_data/HepG2_ENCSR786DCL/HepG2_2_ENCFF369YQW.bed"),
}

PACKS = {
    "tcells_d35": [("d35_control", "d35_control", 0),
                   ("d35_croff1", "d35_croff_rep1", 0),
                   ("d35_croff2", "d35_croff_rep2b", 0)],
    "tcells_days": [("d6_control", "d6_control", 0),
                    ("d6_croff", "d6_croff", 0),
                    ("d28_control", "d28_control", 0),
                    ("d28_croff", "d28_croff", 0)],
    "k562": [("k562_unedited", "k562_unedited", 0),
             ("k562_low", "k562_zfpoff_low", 0),
             ("k562_high", "k562_zfpoff_high", 0)],
    "gm12878": [("gm12878", "gm12878_deepctcf", 169)],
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


def load_emseq(cpgs):
    by_idx = {int(r["cpg_index"]): r
              for r in csv.DictReader((DATA / "emseq_vs_ont_per_cpg.csv").open())}
    out = {"control": [], "crisproff": [], "zfpoff": []}
    for i in cpgs["index"]:
        r = by_idx.get(i)
        out["control"].append(round(float(r["emseq_nt_pct"]), 2) if r else None)
        out["crisproff"].append(round(float(r["emseq_crisproff_pct"]), 2) if r else None)
        out["zfpoff"].append(round(float(r["emseq_zfpoff_pct"]), 2) if r else None)
    return out


def load_wgbs(path, cpgs):
    """One coverage-weighted percentage per CpG, both strands pooled.

    ENCODE bedMethyl gives one row per cytosine, 0-based: the plus-strand C of a CpG
    sits one before our 1-based position and the minus-strand C sits on it.
    """
    want = {}
    for i, h in enumerate(cpgs["hg38"]):
        want[h - 1] = i      # plus strand
        want[h] = i          # minus strand
    meth = [0.0] * len(cpgs["hg38"])
    cov = [0] * len(cpgs["hg38"])
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            if not line.startswith("chr1\t"):
                continue
            f = line.rstrip("\n").split("\t")
            i = want.get(int(f[1]))
            if i is None:
                continue
            n, pct = int(f[9]), float(f[10])
            meth[i] += n * pct
            cov[i] += n
    return {"pct": [round(meth[i] / cov[i], 2) if cov[i] else None
                    for i in range(len(cov))],
            "cov": cov}


def load_qc(sample):
    return {r["read_name_str"]: r
            for r in csv.DictReader((DATA / "ont_read_qc.csv").open())
            if r["sample"] == sample}


def load_calls(sample, pos_index, shift):
    per_read = defaultdict(dict)
    path = CALLS / f"{sample}.calls.tsv"
    with path.open() as fh:
        head = fh.readline().rstrip("\n").split("\t")
        c = {k: head.index(k) for k in ("read_id", "ref_position", "call_prob", "call_code")}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            p = int(f[c["ref_position"]]) + 1 - shift     # extract calls is 0-based
            slot = pos_index.get(p, pos_index.get(p - 1))
            if slot is None:
                continue
            prob = float(f[c["call_prob"]])
            p_meth = prob if f[c["call_code"]] in ("m", "Z") else 1.0 - prob
            b = min(255, max(0, int(round(p_meth * 256 - 0.5))))
            prev = per_read[f[c["read_id"]]].get(slot)
            # a CpG is read on both strands; keep the more decided of the two calls
            if prev is None or abs(b - 127.5) > abs(prev - 127.5):
                per_read[f[c["read_id"]]][slot] = b
    return per_read


def pack_sample(sample, pos_index, n, shift):
    qc = load_qc(sample)
    per_read = load_calls(sample, pos_index, shift)
    names = sorted(r for r in qc if r in per_read)

    rec = {"n_reads": len(names), "q": [], "m": [], "o": [], "x": [],
           "s": [], "rev": [], "start": [], "end": []}
    buf = bytearray()
    mask = bytearray((len(names) * n + 7) // 8)
    for i, name in enumerate(names):
        r = qc[name]
        rec["q"].append(int(float(r["mapping_qualities"])))
        # The public GM12878 run carries no per-base qualities, so the mode base
        # quality filter cannot be applied to it at all. -1 says "not measured"; the
        # page shows the filter as unavailable rather than quietly passing every read.
        mq = r["mode_base_qualities"]
        rec["m"].append(int(float(mq)) if mq != "" else -1)
        rec["o"].append(round(float(r["fraction_overlap_aligned"]), 4))
        rec["x"].append(round(float(r["fraction_mismatches"]), 4))
        rec["s"].append(int(r["spans_region"]))
        rec["rev"].append(int(r["is_reverse"]))
        rec["start"].append(int(r["reference_start"]) - START)
        rec["end"].append(int(r["reference_end"]) - START)
        row = bytearray(n)
        for slot, b in per_read[name].items():
            row[slot] = b
            idx = i * n + slot
            mask[idx >> 3] |= 1 << (idx & 7)
        buf += row
    rec["calls"] = base64.b64encode(bytes(buf)).decode("ascii")
    rec["mask"] = base64.b64encode(bytes(mask)).decode("ascii")
    return rec


def write(js: str, name: str) -> None:
    for site in SITES:
        if not site.exists():
            print(f"  (skipped {site}, not present)")
            continue
        out = site / "data" / "explorer"
        out.mkdir(parents=True, exist_ok=True)
        (out / name).write_text(js, encoding="utf-8")
    print(f"  {name:16s} {len(js) / 1024:8.0f} KB")


HEAD = ("/* Generated by epiCode/analysis/export_explorer_data.py "
        "— do not edit by hand. */\n"
        "window.EXPL = window.EXPL || {samples:{}, packs:{}};\n")


def main() -> None:
    cpgs, pos_index, n = load_cpgs()

    wgbs = {}
    for key, path in WGBS.items():
        if not Path(path).exists():
            print(f"  (no WGBS file for {key})")
            continue
        wgbs[key] = load_wgbs(path, cpgs)
        got = sum(1 for v in wgbs[key]["pct"] if v is not None)
        print(f"    {key:14s} {got:3d}/{n} CpGs, median coverage "
              f"{sorted(wgbs[key]['cov'])[n // 2]}x")

    common = {"window": {"chrom": CHROM, "start": START, "end": END,
                         "tss_hg38": TSS_HG38, "offset": T2T_TO_HG38},
              "cpgs": cpgs, "n": n, "emseq": load_emseq(cpgs), "wgbs": wgbs}
    write(HEAD + "Object.assign(window.EXPL, " +
          json.dumps(common, separators=(",", ":")) + ");\n", "common.js")

    for pack, members in PACKS.items():
        samples = {}
        for key, sample, shift in members:
            if not (CALLS / f"{sample}.calls.tsv").exists():
                print(f"  (no calls for {sample}, left out of {pack})")
                continue
            samples[key] = pack_sample(sample, pos_index, n, shift)
            print(f"    {key:14s} {samples[key]['n_reads']:6d} reads")
        if not samples:
            continue
        js = (HEAD + "Object.assign(window.EXPL.samples, " +
              json.dumps(samples, separators=(",", ":")) + ");\n" +
              f"window.EXPL.packs[{json.dumps(pack)}] = true;\n")
        write(js, f"{pack}.js")


if __name__ == "__main__":
    main()
