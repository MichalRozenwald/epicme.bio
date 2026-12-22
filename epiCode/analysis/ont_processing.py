#!/usr/bin/env python3
"""Rebuild every nanopore processing choice from the reads, and price each one.

The project has two ways of turning a nanopore run into a methylation percentage,
and they disagree by up to twenty points on the same reads. This takes the question
back to the source: for each sample, every base modification call is extracted from
the aligned BAM with its probability, and then the pipeline is rebuilt step by step,
so each step's effect can be read off rather than argued about.

Three axes, rebuilt from one table of calls:

  read set     every read over the window
               reads passing the project's quality filters (overlap at least 0.9 of
                 the window, mismatch rate at most 0.7, mapping quality at least 60)
               those minus reads with no methylated call at all (NoFullyUnmeth)
  call rule    no threshold, 0.7, or 0.995 on the call probability
  summary      counted  = methylated / (methylated + canonical), over retained calls
               floor    = methylated / (reads x CpGs), uncalled slots counted as
                          unmethylated, which is what the stored arrays do

The combination (filtered reads, NoFullyUnmeth, 0.7, floor) is the stored arrays, so
the rebuild can be checked against them. Everything else is a step away from that.

Samples: Day 6, Day 28 and Day 35 T cells, CRISPRoff and control, plus the second
Day 35 CRISPRoff library.

Inputs
  /home/michalula/data/ont_roi_calls/<sample>.calls.tsv   modkit extract calls, ROI
  epiCausality/.../indels_mismatches_count.csv            the project's read QC
  epiCausality/.../CG_137_padded_reads_*.npy              the stored arrays
  epiCode/analysis/data/emseq_ont/emseq_conditions_cpg.csv

Outputs (epiCode/analysis/data/emseq_ont/)
  ont_processing_grid.csv        every sample x read set x threshold x summary
  ont_processing_per_cpg.csv     per-CpG values for the headline variants
  facts_ont_processing.json

Run:  ~/miniconda3/envs/cd55mo/bin/python epiCode/analysis/ont_processing.py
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
EPICAUS = Path("/home/michalula/code/epiCausality/epiCode/analyze_ont_data/T2T_v2.0_mapped/"
               "T_cells")

# Donor confirmed by Michal from the lab record on 2026-12-22, and independently
# visible in the genotypes: Day 6 is one donor, Day 28 and Day 35 are a second.
DONOR = {6: "donor 1", 28: "donor 2", 35: "donor 2"}

SAMPLES = {
    "d6_control": {"day": 6, "condition": "control",
                   "qc": "day_6/unedited/analyze_single_reads",
                   "array": ("day_6/unedited", "*mC0.7_*numFWD490*")},
    "d6_croff": {"day": 6, "condition": "CRISPRoff",
                 "qc": "day_6/croff/analyze_single_reads",
                 "array": ("day_6/croff", "*mC0.7_*modBaseQ10*numFWD802*")},
    "d28_control": {"day": 28, "condition": "control",
                    "qc": "day_28/unedited/analyze_single_reads",
                    "array": ("day_28/unedited", "*mC0.7_*numFWD6_numRVS18*")},
    "d28_croff": {"day": 28, "condition": "CRISPRoff",
                  "qc": "day_28/croff/analyze_single_reads",
                  "array": ("day_28/croff", "*mC0.7_*numFWD6_numRVS6*")},
    "d35_control": {"day": 35, "condition": "control",
                    "qc": "day_35/unedited/merged_2libraries",
                    "array": ("day_35/unedited/merged_2libraries", "*mC0.7_*numFWD87*")},
    "d35_croff_rep1": {"day": 35, "condition": "CRISPRoff",
                       "qc": "day_35/croff/replica_1/analyze_single_reads",
                       "array": ("day_35/croff/replica_1", "*mC0.7_*numFWD104*")},
    "d35_croff_rep2b": {"day": 35, "condition": "CRISPRoff (replicate 2B)",
                        "qc": "day_35/croff/replica_2b/analyze_single_reads",
                        "array": ("day_35/croff/replica_2b", "*mC0.7_*numFWD78*")},
}
QC = {"min_overlap": 0.9, "max_mismatch": 0.7, "min_mapq": 60, "min_mode_base_q": 10}
THRESHOLDS = {"none": 0.0, "0.7": 0.7, "0.995": 0.995}
READSETS = ["all reads", "quality filtered", "filtered, NoFullyUnmeth"]


def load_cpgs() -> tuple[list[int], list[int], np.ndarray, dict]:
    rows = list(csv.DictReader((OUT / "emseq_vs_ont_per_cpg.csv").open()))
    rows.sort(key=lambda r: int(r["amplicon_pos"]))
    t2t = [int(r["t2t_start"]) for r in rows]
    idx = [int(r["cpg_index"]) for r in rows]
    rel = np.array([int(r["rel_to_TSS"]) for r in rows])
    return t2t, idx, rel, {int(r["t2t_start"]): i for i, r in enumerate(rows)}


def read_qc(path: Path) -> tuple[dict, list[str]]:
    """Read name -> whether it passes the project's quality filters.

    The older tables (Day 6, Day 28) do not carry a mode base quality column, so that
    filter is applied only where the project itself recorded it. The filters actually
    used are returned alongside, and reported, rather than assumed.
    """
    rows = list(csv.DictReader(path.open()))
    has_mode_q = bool(rows) and "mode_base_qualities" in rows[0]
    used = ["overlap", "mismatch", "mapq"] + (["mode base quality"] if has_mode_q else [])
    out = {}
    for r in rows:
        ok = (float(r["fraction_overlap_aligned"]) >= QC["min_overlap"]
              and float(r["fraction_mismatches"]) <= QC["max_mismatch"]
              and float(r["mapping_qualities"]) >= QC["min_mapq"])
        if has_mode_q:
            ok = ok and float(r["mode_base_qualities"]) >= QC["min_mode_base_q"]
        out[r["read_name_str"]] = ok
    return out, used


def load_calls(sample: str, pos_index: dict) -> dict:
    """read id -> {cpg slot: (probability, is_methylated)} for calls inside the window."""
    path = CALLS / f"{sample}.calls.tsv"
    per_read = defaultdict(dict)
    with path.open() as fh:
        header = fh.readline().rstrip("\n").split("\t")
        c = {k: header.index(k) for k in
             ("read_id", "ref_position", "call_prob", "call_code", "ref_strand")}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            p = int(f[c["ref_position"]]) + 1          # extract is 0-based
            slot = pos_index.get(p)
            if slot is None:                            # minus-strand C of the same CpG
                slot = pos_index.get(p - 1)
            if slot is None:
                continue
            prob = float(f[c["call_prob"]])
            meth = f[c["call_code"]] == "m"
            prev = per_read[f[c["read_id"]]].get(slot)
            if prev is None or prob > prev[0]:
                per_read[f[c["read_id"]]][slot] = (prob, meth)
    return per_read


def summarise(per_read, keep_reads, thr, n_slots):
    """Return per-CpG counted percentages, floor percentages, and read statistics."""
    mod = np.zeros(n_slots)
    canon = np.zeros(n_slots)
    reads_used, floor_hits = 0, 0
    for rid, calls in per_read.items():
        if keep_reads is not None and rid not in keep_reads:
            continue
        kept = [(s, m) for s, (p, m) in calls.items() if p >= thr]
        reads_used += 1
        for s, m in kept:
            if m:
                mod[s] += 1
                floor_hits += 1
            else:
                canon[s] += 1
    valid = mod + canon
    counted = np.where(valid > 0, 100 * mod / np.maximum(valid, 1), np.nan)
    floor = np.where(valid > 0, 100 * mod / max(reads_used, 1), np.nan)
    return {"counted": counted, "floor_per_cpg": floor, "mod": mod, "valid": valid,
            "n_reads": reads_used,
            "floor_overall": 100 * floor_hits / max(reads_used * n_slots, 1),
            "counted_overall": 100 * mod.sum() / max(valid.sum(), 1)}


def main() -> None:
    t2t, idx, rel, pos_index = load_cpgs()
    n = len(t2t)
    cond_rows = list(csv.DictReader((OUT / "emseq_conditions_cpg.csv").open()))
    emseq = {c: np.array([float(r[f"{c}_pct"]) for r in cond_rows])
             for c in ("control", "CRISPRoff", "ZFPoff")}

    grid, per_cpg, facts = [], {}, {"cpgs": n, "qc_filters": QC, "samples": {}}
    for sample, meta in SAMPLES.items():
        if not (CALLS / f"{sample}.calls.tsv").exists():
            print(f"  {sample}: no calls table yet, skipped")
            continue
        qc, qc_used = read_qc(EPICAUS / meta["qc"] / "indels_mismatches_count.csv")
        per_read = load_calls(sample, pos_index)
        passing = {r for r, ok in qc.items() if ok}
        in_calls = set(per_read)
        facts["samples"][sample] = {
            "day": meta["day"], "condition": meta["condition"],
            "donor": DONOR[meta["day"]],
            "reads_with_calls_in_window": len(in_calls),
            "reads_in_project_qc_table": len(qc),
            "reads_passing_qc": len(passing & in_calls),
            "qc_filters_available": qc_used,
        }

        for thr_name, thr in THRESHOLDS.items():
            # which reads survive NoFullyUnmeth depends on the threshold
            nofully = {r for r in (passing & in_calls)
                       if any(m for s, (p, m) in per_read[r].items() if p >= thr)}
            for rs in READSETS:
                keep = (None if rs == "all reads" else
                        passing if rs == "quality filtered" else nofully)
                s = summarise(per_read, keep, thr, n)
                grid.append({"sample": sample, "day": meta["day"],
                             "condition": meta["condition"], "read_set": rs,
                             "threshold": thr_name, "n_reads": s["n_reads"],
                             "counted_pct": round(s["counted_overall"], 2),
                             "floor_pct": round(s["floor_overall"], 2),
                             "median_depth": int(np.median(s["valid"]))})
                per_cpg[(sample, rs, thr_name)] = s

        # the stored array, for comparison
        d, pat = meta["array"]
        hits = sorted((EPICAUS / d).rglob("CG_137_padded_reads_" + pat + ".npy"))
        if hits:
            a = np.load(hits[0])
            f = 100.0 * np.nansum(a == 1, axis=0) / a.shape[0]
            facts["samples"][sample]["stored_array"] = {
                "file": hits[0].name, "n_molecules": int(a.shape[0]),
                "floor_mean_pct_91": float(np.mean([f[i - 1] for i in idx]))}
            rebuilt = per_cpg.get((sample, "filtered, NoFullyUnmeth", "0.7"))
            if rebuilt is not None:
                facts["samples"][sample]["rebuild_check"] = {
                    "rebuilt_floor_pct": round(rebuilt["floor_overall"], 2),
                    "stored_floor_pct": round(facts["samples"][sample]["stored_array"]
                                              ["floor_mean_pct_91"], 2),
                    "rebuilt_reads": rebuilt["n_reads"],
                    "stored_molecules": int(a.shape[0])}

    with (OUT / "ont_processing_grid.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(grid[0]))
        w.writeheader()
        w.writerows(grid)

    # what each step costs, on the Day 35 CRISPRoff library
    def get(sample, rs, thr):
        s = per_cpg.get((sample, rs, thr))
        return None if s is None else s["counted_overall"]

    steps = {}
    for sample in ("d35_croff_rep1", "d35_control"):
        if (sample, "all reads", "0.7") not in per_cpg:
            continue
        base = per_cpg[(sample, "all reads", "0.7")]
        g = lambda rs, thr, kind="counted_overall": (
            per_cpg[(sample, rs, thr)][kind] if (sample, rs, thr) in per_cpg else None)
        steps[sample] = {
            "1 all reads, no threshold, counted": g("all reads", "none"),
            "2 all reads, 0.7, counted": g("all reads", "0.7"),
            "3 all reads, 0.995, counted": g("all reads", "0.995"),
            "4 quality filtered, 0.7, counted": g("quality filtered", "0.7"),
            "5 filtered + NoFullyUnmeth, 0.7, counted": g("filtered, NoFullyUnmeth", "0.7"),
            "6 filtered + NoFullyUnmeth, 0.7, floor": g("filtered, NoFullyUnmeth", "0.7", "floor_overall"),
            "7 filtered + NoFullyUnmeth, 0.995, floor": g("filtered, NoFullyUnmeth", "0.995", "floor_overall"),
            "reads kept": {rs: g(rs, "0.7", "n_reads") for rs in READSETS},
        }
    facts["steps_day35"] = steps

    # distance to EM-seq for each variant, Day 35
    facts["vs_emseq"] = {}
    for sample, cond in (("d35_control", "control"), ("d35_croff_rep1", "CRISPRoff"),
                         ("d35_croff_rep2b", "CRISPRoff")):
        rows = {}
        for (s, rs, thr), v in per_cpg.items():
            if s != sample:
                continue
            for kind in ("counted", "floor_per_cpg"):
                y = v[kind]
                ok = np.isfinite(y)
                d = y[ok] - emseq[cond][ok]
                rows[f"{rs} | {thr} | {'counted' if kind == 'counted' else 'floor'}"] = {
                    "bias_pp": float(d.mean()),
                    "median_abs_diff_pp": float(np.median(np.abs(d))),
                    "pearson_r": float(np.corrcoef(emseq[cond][ok], y[ok])[0, 1])}
        facts["vs_emseq"][sample] = rows

    # the days, on one consistent statistic
    facts["days_consistent"] = {}
    for day in (6, 28, 35):
        got = {}
        for sample, meta in SAMPLES.items():
            if meta["day"] != day or (sample, "all reads", "0.7") not in per_cpg:
                continue
            v = per_cpg[(sample, "all reads", "0.7")]
            got[meta["condition"]] = {"counted_pct": float(v["counted_overall"]),
                                      "n_reads": v["n_reads"],
                                      "median_depth": int(np.median(v["valid"]))}
        if "control" in got and "CRISPRoff" in got:
            got["gain_pp"] = got["CRISPRoff"]["counted_pct"] - got["control"]["counted_pct"]
        got["donor"] = DONOR[day]
        facts["days_consistent"][f"day{day}"] = got

    with (OUT / "ont_processing_per_cpg.csv").open("w", newline="") as fh:
        w = csv.writer(fh)
        variants = sorted({k for k in per_cpg})
        w.writerow(["cpg_index", "rel_to_TSS"] +
                   [f"{s}|{rs}|{t}|{kind}" for (s, rs, t) in variants
                    for kind in ("counted", "floor")])
        for i in range(n):
            row = [idx[i], rel[i]]
            for v in variants:
                row += [round(float(per_cpg[v]["counted"][i]), 2)
                        if np.isfinite(per_cpg[v]["counted"][i]) else "",
                        round(float(per_cpg[v]["floor_per_cpg"][i]), 2)
                        if np.isfinite(per_cpg[v]["floor_per_cpg"][i]) else ""]
            w.writerow(row)

    (OUT / "facts_ont_processing.json").write_text(json.dumps(facts, indent=1), encoding="utf-8")

    print("rebuild check: the stored arrays, against the same thing rebuilt from the reads")
    for s, v in facts["samples"].items():
        rc = v.get("rebuild_check")
        if rc:
            print(f"  {s:16s} stored {rc['stored_floor_pct']:5.1f}% on {rc['stored_molecules']:5d} "
                  f"molecules   rebuilt {rc['rebuilt_floor_pct']:5.1f}% on {rc['rebuilt_reads']:5d} reads")
    print("\nwhat each step does, Day 35, over the 91 CpGs")
    for s, v in facts["steps_day35"].items():
        print(f"  {s}")
        for k, val in v.items():
            if isinstance(val, dict):
                print(f"    reads kept: " + ", ".join(f"{a} {b}" for a, b in val.items()))
            elif val is not None:
                print(f"    {k:44s} {val:5.1f}%")
    print("\nthe days on one statistic (all reads, 0.7, counted)")
    for day, v in facts["days_consistent"].items():
        bits = [f"{c} {d['counted_pct']:.1f}% ({d['n_reads']} reads, depth {d['median_depth']})"
                for c, d in v.items() if isinstance(d, dict)]
        g = v.get("gain_pp")
        print(f"  {day}: " + ";  ".join(bits) + (f";  gain {g:+.1f} pp" if g else ""))
    print(f"\nwrote {OUT}/ont_processing_grid.csv, ont_processing_per_cpg.csv and the facts")


if __name__ == "__main__":
    main()
