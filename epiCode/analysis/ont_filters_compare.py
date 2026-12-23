#!/usr/bin/env python3
"""What each read filter does to the answer.

The project's per-molecule arrays are built in
epiCausality/.../day_35/croff/replica_1/analyze_single_reads/20251109_exact_filtered_reads.ipynb,
which keeps a read only if it clears five separate tests and then drops reads with no
methylated call at all. The tests are applied together, so their individual cost has
never been visible. This applies them one at a time, in the notebook's own order, and
again leaving each one out of the full set, and reads off the methylation percentage
after every step.

Filters, exactly as the notebook sets them:

  mapq        mapping quality at least 60
  modeq       mode base quality at least 10          (threshold_mode_base_qualities)
  overlap     at least 0.9 of the 6,500 bp window covered by aligned bases
  mismatch    at most 0.7 of the read mismatching    (never binds in practice)
  span        read starts at or before the window and ends at or after it
              (keep_full_coverage_reads_only / remove_reads_that_dont_fully_cover_region)
  nofullyunmeth   at least one methylated call in the window at the current threshold

Crossed with the two other choices the project makes:

  threshold   none, 0.7, 0.995 on the 5mC call probability
  summary     counted = methylated / (methylated + canonical), over calls that survive
              floor   = methylated / (reads x CpGs), uncalled slots read as unmethylated,
                        which is what the stored arrays do

Reported over the 91 CpGs the EM-seq amplicon covers, so every number can be held
against the orthogonal chemistry, and over all 137 CpGs of the window.

Inputs   epiCode/analysis/data/emseq_ont/ont_read_qc.csv      (ont_read_qc.py)
         /home/michalula/data/ont_roi_calls/<sample>.calls.tsv
         epiCode/analysis/data/emseq_ont/ont_all_137_cpgs.csv
         epiCode/analysis/data/emseq_ont/emseq_conditions_cpg.csv
Outputs  epiCode/analysis/data/emseq_ont/ont_filter_ladder.csv
         epiCode/analysis/data/emseq_ont/ont_filter_per_cpg.csv
         epiCode/analysis/data/emseq_ont/facts_ont_filters.json

Run:  ~/miniconda3/envs/cd55mo/bin/python epiCode/analysis/ont_filters_compare.py
"""
from __future__ import annotations

import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "data" / "emseq_ont"
CALLS = Path("/home/michalula/data/ont_roi_calls")

CHROM, START, END = "chr1", 206583354, 206589854
T2T_TO_HG38 = 734704

DONOR = {6: "donor 1", 28: "donor 2", 35: "donor 2"}
SAMPLES = {
    "d6_control": (6, "control"),
    "d6_croff": (6, "CRISPRoff"),
    "d28_control": (28, "control"),
    "d28_croff": (28, "CRISPRoff"),
    "d35_control": (35, "control"),
    "d35_croff_rep1": (35, "CRISPRoff"),
    "d35_croff_rep2b": (35, "CRISPRoff rep 2B"),
}
PAIRS = [("d6_control", "d6_croff", 6), ("d28_control", "d28_croff", 28),
         ("d35_control", "d35_croff_rep1", 35)]

CUT = {"mapq": 60, "modeq": 10, "overlap": 0.9, "mismatch": 0.7}
ORDER = ["mapq", "modeq", "overlap", "mismatch", "span", "nofullyunmeth"]
LABEL = {
    "mapq": "mapping quality at least 60",
    "modeq": "mode base quality at least 10",
    "overlap": "at least 0.9 of the window aligned",
    "mismatch": "at most 0.7 of the read mismatching",
    "span": "read spans the window end to end",
    "nofullyunmeth": "read has at least one methylated call",
}
THRESHOLDS = {"none": 0.0, "0.7": 0.7, "0.995": 0.995}


# ------------------------------------------------------------------ inputs
def load_cpgs():
    rows = list(csv.DictReader((OUT / "ont_all_137_cpgs.csv").open()))
    rows.sort(key=lambda r: int(r["cpg_index"]))
    t2t = [int(r["hg38_start"]) - T2T_TO_HG38 for r in rows]
    idx = [int(r["cpg_index"]) for r in rows]
    rel = np.array([int(r["rel_to_TSS"]) for r in rows])
    in91 = np.array([int(r["in_emseq_amplicon"]) == 1 for r in rows])
    return t2t, idx, rel, in91, {p: i for i, p in enumerate(t2t)}


def load_qc() -> dict:
    """sample -> read -> dict of booleans, one per filter (nofullyunmeth added later)."""
    out = defaultdict(dict)
    for r in csv.DictReader((OUT / "ont_read_qc.csv").open()):
        out[r["sample"]][r["read_name_str"]] = {
            "mapq": float(r["mapping_qualities"]) >= CUT["mapq"],
            "modeq": float(r["mode_base_qualities"]) >= CUT["modeq"],
            "overlap": float(r["fraction_overlap_aligned"]) >= CUT["overlap"],
            "mismatch": float(r["fraction_mismatches"]) <= CUT["mismatch"],
            "span": r["spans_region"] == "1",
        }
    return out


def load_calls(sample: str, pos_index: dict) -> dict:
    """read id -> {cpg slot: (probability, is_methylated)}."""
    per_read = defaultdict(dict)
    with (CALLS / f"{sample}.calls.tsv").open() as fh:
        header = fh.readline().rstrip("\n").split("\t")
        c = {k: header.index(k) for k in ("read_id", "ref_position", "call_prob", "call_code")}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            p = int(f[c["ref_position"]]) + 1           # extract calls is 0-based
            slot = pos_index.get(p, pos_index.get(p - 1))
            if slot is None:
                continue
            prob = float(f[c["call_prob"]])
            prev = per_read[f[c["read_id"]]].get(slot)
            if prev is None or prob > prev[0]:
                per_read[f[c["read_id"]]][slot] = (prob, f[c["call_code"]] == "m")
    return per_read


# ------------------------------------------------------------------ summary
def summarise(per_read, keep, thr, n_slots, in91):
    mod = np.zeros(n_slots)
    canon = np.zeros(n_slots)
    n_reads = 0
    for rid, calls in per_read.items():
        if keep is not None and rid not in keep:
            continue
        n_reads += 1
        for s, (p, m) in calls.items():
            if p >= thr:
                if m:
                    mod[s] += 1
                else:
                    canon[s] += 1
    valid = mod + canon
    counted = np.where(valid > 0, 100 * mod / np.maximum(valid, 1), np.nan)
    floor = 100 * mod / max(n_reads, 1)
    res = {"n_reads": n_reads, "counted_per_cpg": counted, "floor_per_cpg": floor}
    for tag, sel in (("91", in91), ("137", np.ones_like(in91))):
        res[f"counted_{tag}"] = float(np.nanmean(counted[sel])) if np.any(valid[sel] > 0) else float("nan")
        res[f"floor_{tag}"] = float(np.mean(floor[sel]))
        res[f"depth_{tag}"] = float(np.median(valid[sel]))
    return res


def keepset(flags, per_read, thr, drop=(), only=()):
    """Reads passing the named filters. `only` restricts to a prefix of the cascade."""
    want = [f for f in (only or ORDER) if f not in drop]
    out = set()
    for rid, calls in per_read.items():
        fl = flags.get(rid)
        if fl is None:
            continue
        ok = all(fl[f] for f in want if f != "nofullyunmeth")
        if ok and "nofullyunmeth" in want:
            ok = any(m for p, m in calls.values() if p >= thr)
        if ok:
            out.add(rid)
    return out


# ------------------------------------------------------------------ main
def main() -> None:
    t2t, idx, rel, in91, pos_index = load_cpgs()
    n = len(t2t)
    qc = load_qc()

    cond = list(csv.DictReader((OUT / "emseq_conditions_cpg.csv").open()))
    emseq = {c: np.array([float(r[f"{c}_pct"]) for r in cond]) for c in ("control", "CRISPRoff")}
    emseq_mean = {c: float(np.mean(v)) for c, v in emseq.items()}

    calls = {s: load_calls(s, pos_index) for s in SAMPLES if (CALLS / f"{s}.calls.tsv").exists()}

    rows, percpg = [], {}
    facts = {"window": f"{CHROM}:{START}-{END}", "cpgs": n, "cpgs_in_amplicon": int(in91.sum()),
             "cuts": CUT, "order": ORDER, "labels": LABEL,
             "emseq_mean_91": emseq_mean, "variants": {}, "ladder": {}, "leave_one_out": {},
             "samples": {}}

    for s, per_read in calls.items():
        day, condition = SAMPLES[s]
        flags = qc[s]
        facts["samples"][s] = {"day": day, "condition": condition, "donor": DONOR[day],
                               "reads_over_window": len(flags),
                               "reads_with_calls": len(per_read)}

        for thr_name, thr in THRESHOLDS.items():
            # cumulative ladder
            for k in range(len(ORDER) + 1):
                stage = "all reads" if k == 0 else f"+ {LABEL[ORDER[k - 1]]}"
                keep = None if k == 0 else keepset(flags, per_read, thr, only=ORDER[:k])
                r = summarise(per_read, keep, thr, n, in91)
                rows.append({"sample": s, "day": day, "condition": condition,
                             "donor": DONOR[day], "mode": "cumulative", "step": k,
                             "stage": stage, "threshold": thr_name,
                             "n_reads": r["n_reads"],
                             "counted_91": r["counted_91"], "floor_91": r["floor_91"],
                             "counted_137": r["counted_137"], "floor_137": r["floor_137"],
                             "median_depth_91": r["depth_91"]})
                if k == len(ORDER) and thr_name == "0.7":
                    percpg[f"{s}|full cascade|0.7|counted"] = r["counted_per_cpg"]
                    percpg[f"{s}|full cascade|0.7|floor"] = r["floor_per_cpg"]
                if k == 0 and thr_name == "0.7":
                    percpg[f"{s}|all reads|0.7|counted"] = r["counted_per_cpg"]
                    percpg[f"{s}|all reads|0.7|floor"] = r["floor_per_cpg"]

            # leave one out of the full cascade
            for f in ORDER:
                keep = keepset(flags, per_read, thr, drop=(f,))
                r = summarise(per_read, keep, thr, n, in91)
                rows.append({"sample": s, "day": day, "condition": condition,
                             "donor": DONOR[day], "mode": "leave-one-out", "step": -1,
                             "stage": f"full cascade without: {LABEL[f]}",
                             "threshold": thr_name, "n_reads": r["n_reads"],
                             "counted_91": r["counted_91"], "floor_91": r["floor_91"],
                             "counted_137": r["counted_137"], "floor_137": r["floor_137"],
                             "median_depth_91": r["depth_91"]})

    # ---- the four variants that matter, against EM-seq, Day 35
    def variant(s, keep_mode, thr_name):
        thr = THRESHOLDS[thr_name]
        keep = None if keep_mode == "all reads" else keepset(qc[s], calls[s], thr)
        return summarise(calls[s], keep, thr, n, in91)

    for s in ("d35_control", "d35_croff_rep1"):
        cname = "control" if "control" in s else "CRISPRoff"
        for keep_mode in ("all reads", "full cascade"):
            for thr_name in THRESHOLDS:
                for summ in ("counted", "floor"):
                    r = variant(s, keep_mode, thr_name)
                    v = r[f"{summ}_per_cpg"][in91]
                    e = emseq[cname]
                    ok = ~np.isnan(v)
                    bias = float(np.mean(v[ok] - e[ok]))
                    rr = float(np.corrcoef(v[ok], e[ok])[0, 1]) if ok.sum() > 2 else float("nan")
                    facts["variants"][f"{s}|{keep_mode}|{thr_name}|{summ}"] = {
                        "n_reads": r["n_reads"], "mean_pct": float(np.nanmean(v)),
                        "emseq_mean_pct": float(np.mean(e)),
                        "bias_pp": bias, "pearson_r": rr,
                        "median_abs_diff_pp": float(np.nanmedian(np.abs(v[ok] - e[ok]))),
                    }

    # ---- the editing gain under each variant, per day
    for c, k, day in PAIRS:
        if c not in calls or k not in calls:
            continue
        for keep_mode in ("all reads", "full cascade"):
            for thr_name in THRESHOLDS:
                for summ in ("counted", "floor"):
                    a = variant(c, keep_mode, thr_name)
                    b = variant(k, keep_mode, thr_name)
                    facts["ladder"][f"day{day}|{keep_mode}|{thr_name}|{summ}"] = {
                        "control_pct": a[f"{summ}_91"], "croff_pct": b[f"{summ}_91"],
                        "gain_pp": b[f"{summ}_91"] - a[f"{summ}_91"],
                        "control_reads": a["n_reads"], "croff_reads": b["n_reads"],
                    }

    # ---- what each filter costs, in reads, at threshold 0.7
    for s in calls:
        flags, per_read = qc[s], calls[s]
        base = len(per_read)
        cost = {}
        kept = set(per_read)
        for f in ORDER:
            before = len(kept)
            kept = keepset(flags, per_read, 0.7, only=ORDER[:ORDER.index(f) + 1])
            cost[f] = {"removed": before - len(kept), "left": len(kept)}
        facts["leave_one_out"][s] = {"reads_with_calls": base, "per_filter": cost}

    OUT.mkdir(parents=True, exist_ok=True)
    with (OUT / "ont_filter_ladder.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    with (OUT / "ont_filter_per_cpg.csv").open("w", newline="") as fh:
        keys = sorted(percpg)
        w = csv.writer(fh)
        w.writerow(["cpg_index", "rel_to_TSS", "in_emseq_amplicon"] + keys)
        for i in range(n):
            w.writerow([idx[i], rel[i], int(in91[i])]
                       + [("" if np.isnan(percpg[k][i]) else round(float(percpg[k][i]), 2))
                          for k in keys])

    (OUT / "facts_ont_filters.json").write_text(json.dumps(facts, indent=1), encoding="utf-8")
    print(f"wrote {OUT/'ont_filter_ladder.csv'} ({len(rows)} rows), "
          f"{OUT/'ont_filter_per_cpg.csv'}, {OUT/'facts_ont_filters.json'}")


if __name__ == "__main__":
    main()
