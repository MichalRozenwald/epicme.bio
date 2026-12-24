#!/usr/bin/env python3
"""Does the editor footprint survive every processing choice, or only one?

The manuscript quotes the footprint dip as a single fold-change per day, taken
from the stored arrays. But the project already knows that read set, call
threshold and summary rule move a methylation percentage by up to twenty points
(see ont_processing.py), so a single number invites the question of whether the
dip is a property of the DNA or of the pipeline.

This re-derives the dip under every one of the 18 processing variants already
rebuilt from the BAMs, using the manuscript's own definition:

    dip = median gain over CpG_71,72,73,78,79,80  /  median gain over CpG_74..77

where gain is CRISPRoff minus control in percentage points, CpG_74..77 are the
four CpGs under the protospacer and PAM (+39, +44, +47, +55 from the TSS), and
the six neighbours are the three CpGs on each side.

The point is not to produce a better number than the manuscript's. It is to say
how many of the 18 defensible ways of counting still show a dip, so the claim can
be stated as robust rather than as one number that happens to be large.

Inputs
  data/emseq_ont/ont_processing_per_cpg.csv   per-CpG values, all 18 variants
  data/emseq_ont/ont_processing_grid.csv      read counts per sample

Outputs
  data/emseq_ont/footprint_dip_robustness.csv
  data/emseq_ont/facts_footprint_robustness.json

Run:  ~/miniconda3/envs/cd55mo/bin/python epiCode/analysis/footprint_robustness.py
"""
from __future__ import annotations

import csv
import json
import statistics as st
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / "data" / "emseq_ont"

# The manuscript's own definition, copied from days_and_thresholds.py
FOOTPRINT = [74, 75, 76, 77]
NEIGHBOURS = [71, 72, 73, 78, 79, 80]

# CRISPRoff / control pairs. day35r2 is the second Day 35 CRISPRoff library
# against the same control, so it is a library replicate, not a donor replicate.
PAIRS = [("day6", "d6_control", "d6_croff"),
         ("day28", "d28_control", "d28_croff"),
         ("day35", "d35_control", "d35_croff_rep1"),
         ("day35_rep2b", "d35_control", "d35_croff_rep2b")]


def main() -> None:
    rows = list(csv.DictReader((DATA / "ont_processing_per_cpg.csv").open()))
    by_cpg = {int(r["cpg_index"]): r for r in rows}
    rel = {int(r["cpg_index"]): int(r["rel_to_TSS"]) for r in rows}

    missing = [c for c in FOOTPRINT + NEIGHBOURS if c not in by_cpg]
    if missing:
        raise SystemExit(f"per-CpG table is missing CpG {missing}")

    reads = {}
    for r in csv.DictReader((DATA / "ont_processing_grid.csv").open()):
        if r["read_set"] == "all reads" and r["threshold"] == "0.7":
            reads[r["sample"]] = int(r["n_reads"])

    variants = sorted({tuple(c.split("|")[1:]) for c in rows[0] if "|" in c})

    out, facts = [], {}
    for read_set, thr, summary in variants:
        for day, ctl, cro in PAIRS:
            ck, ek = f"{ctl}|{read_set}|{thr}|{summary}", f"{cro}|{read_set}|{thr}|{summary}"
            if ck not in by_cpg[74] or ek not in by_cpg[74]:
                continue
            gain = {c: float(by_cpg[c][ek]) - float(by_cpg[c][ck])
                    for c in FOOTPRINT + NEIGHBOURS}
            m_fp = st.median(gain[c] for c in FOOTPRINT)
            m_nb = st.median(gain[c] for c in NEIGHBOURS)
            out.append({
                "day": day, "read_set": read_set, "threshold": thr, "summary": summary,
                "n_reads_control": reads.get(ctl, ""), "n_reads_croff": reads.get(cro, ""),
                "footprint_median_gain_pp": round(m_fp, 2),
                "neighbour_median_gain_pp": round(m_nb, 2),
                "dip_fold": round(m_nb / m_fp, 3) if m_fp > 0 else "",
            })

    folds = [r["dip_fold"] for r in out if r["dip_fold"] != ""]
    per_day = {}
    for day, _, _ in PAIRS:
        f = [r["dip_fold"] for r in out if r["day"] == day and r["dip_fold"] != ""]
        if f:
            per_day[day] = {"n_variants": len(f), "min_fold": min(f), "max_fold": max(f),
                            "median_fold": round(st.median(f), 2)}

    named = [r for r in out
             if r["read_set"] == "all reads" and r["threshold"] == "0.7"
             and r["summary"] == "counted"]
    stored = [r for r in out
              if r["read_set"] == "filtered, NoFullyUnmeth" and r["threshold"] == "0.7"
              and r["summary"] == "floor"]

    def detail(rs):
        return {r["day"]: {"fold": r["dip_fold"],
                           "footprint_pp": r["footprint_median_gain_pp"],
                           "neighbour_pp": r["neighbour_median_gain_pp"]} for r in rs}

    strict = [r for r in out
              if r["read_set"] == "filtered, NoFullyUnmeth" and r["threshold"] == "0.995"
              and r["summary"] == "floor"]

    facts = {
        "definition": {
            "footprint_cpgs": FOOTPRINT,
            "footprint_rel_to_tss": [rel[c] for c in FOOTPRINT],
            "neighbour_cpgs": NEIGHBOURS,
            "statistic": "median neighbour gain / median footprint gain, in pp",
        },
        "n_variants_tested": len(out),
        "n_variants_showing_a_dip": sum(1 for f in folds if f > 1),
        "fold_range": {"min": min(folds), "max": max(folds)},
        "per_day": per_day,
        "counted_statistic": {
            "label": "every aligned read, counted calls at a 0.7 threshold",
            "by_day": detail(named),
        },
        "stored_array_statistic": {
            "label": ("quality-filtered reads at a 0.7 threshold, uncalled positions "
                      "counted as unmethylated"),
            "by_day": detail(stored),
        },
        "strict_floor_statistic": {
            "label": ("quality-filtered reads at a 0.995 threshold, uncalled positions "
                      "counted as unmethylated"),
            "by_day": detail(strict),
        },
        "read_depth": reads,
    }

    with (DATA / "footprint_dip_robustness.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    (DATA / "facts_footprint_robustness.json").write_text(
        json.dumps(facts, indent=2) + "\n", encoding="utf-8")

    print(f"{facts['n_variants_showing_a_dip']} of {facts['n_variants_tested']} processing "
          f"variants show a dip, fold range {facts['fold_range']['min']:.2f}x to "
          f"{facts['fold_range']['max']:.2f}x")
    for day, v in per_day.items():
        print(f"  {day:<12} median {v['median_fold']:.2f}x  "
              f"range {v['min_fold']:.2f}-{v['max_fold']:.2f}x  ({v['n_variants']} variants)")
    print("\ncounted calls, all reads, 0.7:")
    for r in named:
        print(f"  {r['day']:<12} {r['dip_fold']:.2f}x   footprint {r['footprint_median_gain_pp']:+.1f} pp"
              f"   neighbours {r['neighbour_median_gain_pp']:+.1f} pp")
    print("the statistic the stored arrays use (filtered + NoFullyUnmeth, 0.7, floor):")
    for r in stored:
        print(f"  {r['day']:<12} {r['dip_fold']:.2f}x   footprint {r['footprint_median_gain_pp']:+.1f} pp"
              f"   neighbours {r['neighbour_median_gain_pp']:+.1f} pp")


if __name__ == "__main__":
    main()
