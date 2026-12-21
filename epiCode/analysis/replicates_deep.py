#!/usr/bin/env python3
"""How much do Day 35 measurements of CD55 move, and what moves them.

Every claim in this project is a difference between two methylation numbers, so the
question behind all of them is which differences are real. This puts every available
pair of Day 35 measurements on one scale, percentage points per CpG over the 91 CpGs
both platforms share, and sorts them by what distinguishes the two members of the
pair:

  same library, two sequencing slices    nanopore, the control's 21 h and 37 h parts
  same tube, two EM-seq runs             the technical repeats, five pairs
  two cultures of one donor              EM-seq biological pairs, control and ZFPoff
  two CRISPRoff libraries                nanopore replicate 1 against replicate 2B
  same reads, two call thresholds        mC 0.7 against mC 0.995
  same reads, two statistics             filtered floor array against modkit pileup
  two chemistries                        nanopore against EM-seq

The ladder that comes out is the thing to quote when someone asks whether an eight
point difference means anything.

Beyond the per-CpG averages it also compares the molecules themselves: nanopore
gives one row per read, so the two CRISPRoff replicates can be compared as
distributions rather than as means.

Inputs
  epiCausality/.../T_cells/day_35/            the processed arrays, both replicates
  epiCode/analysis/data/emseq_ont/day35_*.bed  the pileups
  epiCode/analysis/data/emseq_ont/emseq_per_library_cpg.csv   the ten EM-seq libraries
  epiCode/analysis/data/emseq_ont/emseq_vs_ont_per_cpg.csv    the coordinate map

Outputs (epiCode/analysis/data/emseq_ont/)
  replicate_pairs.csv        one row per pair compared
  facts_replicates_deep.json
  figures/eo10_replicates.png

Run:  ~/miniconda3/envs/cd55mo/bin/python epiCode/analysis/replicates_deep.py
"""
from __future__ import annotations

import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
OUT = HERE / "data" / "emseq_ont"
FIGS = HERE / "figures"
EPICAUS = Path("/home/michalula/code/epiCausality/epiCode/analyze_ont_data/T2T_v2.0_mapped/"
               "T_cells/day_35")

ONT_ARRAYS = {
    ("control", "merged", 0.7): ("unedited/merged_2libraries/dimelo_v2_output", "*mC0.7_*numFWD87*"),
    ("control", "merged", 0.995): ("unedited/merged_2libraries/dimelo_v2_output", "*mC0.995_*numFWD87*"),
    ("control", "part_21h", 0.7): ("unedited/part1_21h_sequenced/dimelo_v2_output", "*mC0.7_*numFWD65*"),
    ("control", "part_37h", 0.7): ("unedited/part1_37h_sequenced/dimelo_v2_output", "*mC0.7_*numFWD86*"),
    ("CRISPRoff", "rep1", 0.7): ("croff/replica_1/analyze_single_reads/dimelo_v2_output", "*mC0.7_*numFWD104*"),
    ("CRISPRoff", "rep1", 0.995): ("croff/replica_1/analyze_single_reads/dimelo_v2_output", "*mC0.995_*numFWD104*"),
    ("CRISPRoff", "rep2b", 0.7): ("croff/replica_2b/analyze_single_reads/dimelo_v2_output", "*mC0.7_*numFWD78*"),
    ("CRISPRoff", "rep2b", 0.995): ("croff/replica_2b/analyze_single_reads/dimelo_v2_output", "*mC0.995_*numFWD78*"),
}
PILEUPS = {("control", "merged"): "day35_NT_thr0.7.bed",
           ("CRISPRoff", "rep1"): "day35_CRISPRoff_thr0.7.bed",
           ("CRISPRoff", "rep2b"): "day35_CRISPRoff_rep2_thr0.7.bed"}


def load_arrays() -> dict:
    out = {}
    for key, (d, pat) in ONT_ARRAYS.items():
        hits = sorted((EPICAUS / d).glob("CG_137_padded_reads_" + pat + ".npy"))
        if not hits:
            print(f"  missing array for {key}")
            continue
        a = np.load(hits[0])
        out[key] = a
    return out


def load_pileups(cmap) -> dict:
    out = {}
    for key, fname in PILEUPS.items():
        path = OUT / fname
        if not path.exists():
            continue
        d = {}
        for line in path.open():
            f = line.split("\t")
            if int(f[9]):
                d[int(f[1]) + 1] = 100 * int(f[11]) / int(f[9])
        out[key] = np.array([d.get(int(cmap[p]["t2t_start"]), np.nan) for p in sorted(cmap)])
    return out


def emseq_libraries(cmap) -> dict:
    """Per-library per-CpG percentages, over the 91 CpGs, in map order."""
    path = OUT / "emseq_per_library_cpg.csv"
    if not path.exists():
        return {}
    by = defaultdict(dict)
    meta = {}
    for r in csv.DictReader(path.open()):
        by[r["library"]][int(r["amplicon_pos"])] = float(r["pct_methylation"])
        meta[r["library"]] = (r["condition"], int(r["bio_rep"]), r["tube"], int(r["tech_rep"]))
    order = sorted(cmap)
    return {k: (np.array([v[p] for p in order]), meta[k]) for k, v in by.items()}


def compare(a: np.ndarray, b: np.ndarray) -> dict:
    ok = np.isfinite(a) & np.isfinite(b)
    a, b = a[ok], b[ok]
    d = b - a
    return {"n_cpgs": int(ok.sum()), "pearson_r": float(np.corrcoef(a, b)[0, 1]),
            "spearman_rho": float(stats.spearmanr(a, b).statistic),
            "median_abs_diff_pp": float(np.median(np.abs(d))),
            "mean_diff_pp": float(d.mean()),
            "p95_abs_diff_pp": float(np.percentile(np.abs(d), 95))}


def main() -> None:
    cmap = {int(r["amplicon_pos"]): r for r in
            csv.DictReader((OUT / "emseq_vs_ont_per_cpg.csv").open())}
    order = sorted(cmap)
    keep = [int(cmap[p]["cpg_index"]) - 1 for p in order]       # 0-based into the 137
    floor = lambda a: 100.0 * np.nansum(a == 1, axis=0) / a.shape[0]

    arrays = load_arrays()
    piles = load_pileups(cmap)
    ems = emseq_libraries(cmap)
    prof = {k: floor(v)[keep] for k, v in arrays.items()}

    pairs = []

    def add(kind, what, a, b, extra=""):
        pairs.append({"kind": kind, "comparison": what, "note": extra} | compare(a, b))

    # nanopore, same sample split by sequencing time
    if ("control", "part_21h", 0.7) in prof and ("control", "part_37h", 0.7) in prof:
        add("one library, two slices", "control 21 h vs 37 h of the same run",
            prof[("control", "part_21h", 0.7)], prof[("control", "part_37h", 0.7)],
            "nanopore arrays, mC 0.7")
    # nanopore, two CRISPRoff libraries
    if ("CRISPRoff", "rep1", 0.7) in prof and ("CRISPRoff", "rep2b", 0.7) in prof:
        add("two CRISPRoff libraries", "nanopore replicate 1 vs 2B, arrays",
            prof[("CRISPRoff", "rep1", 0.7)], prof[("CRISPRoff", "rep2b", 0.7)], "mC 0.7")
    if ("CRISPRoff", "rep1") in piles and ("CRISPRoff", "rep2b") in piles:
        add("two CRISPRoff libraries", "nanopore replicate 1 vs 2B, pileups",
            piles[("CRISPRoff", "rep1")], piles[("CRISPRoff", "rep2b")], "threshold 0.7")
    # nanopore, the two methodological axes
    for cond, run in (("control", "merged"), ("CRISPRoff", "rep1"), ("CRISPRoff", "rep2b")):
        if (cond, run, 0.7) in prof and (cond, run, 0.995) in prof:
            add("same reads, two thresholds", f"{cond} {run}, mC 0.7 vs mC 0.995",
                prof[(cond, run, 0.7)], prof[(cond, run, 0.995)], "arrays")
        if (cond, run, 0.7) in prof and (cond, run) in piles:
            add("same reads, two statistics", f"{cond} {run}, filtered array vs pileup",
                prof[(cond, run, 0.7)], piles[(cond, run)], "both at 0.7")

    # EM-seq, technical and biological
    for name, (p, (cond, bio, tube, tech)) in ems.items():
        for name2, (p2, (cond2, bio2, tube2, tech2)) in ems.items():
            if name >= name2 or cond != cond2:
                continue
            if bio == bio2 and tube == tube2:
                add("one tube, two EM-seq runs", f"{name.split('_barcode')[0]} vs "
                    f"{name2.split('_barcode')[0]}", p, p2, cond)
            elif bio != bio2:
                add("two cultures, one donor", f"{name.split('_barcode')[0]} vs "
                    f"{name2.split('_barcode')[0]}", p, p2, cond)

    # the two chemistries, pooled EM-seq against each nanopore library
    cond_rows = list(csv.DictReader((OUT / "emseq_conditions_cpg.csv").open()))
    em_pool = {c: np.array([float(r[f"{c}_pct"]) for r in cond_rows])
               for c in ("control", "CRISPRoff", "ZFPoff")}
    for (cond, run), pile in piles.items():
        add("two chemistries", f"EM-seq vs nanopore {run}, {cond}", em_pool[cond], pile,
            "pileup at 0.7")

    with (OUT / "replicate_pairs.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(pairs[0]))
        w.writeheader()
        w.writerows(pairs)

    # molecules, not averages: the two CRISPRoff libraries and the control
    mol = {}
    for key in (("control", "merged", 0.7), ("CRISPRoff", "rep1", 0.7), ("CRISPRoff", "rep2b", 0.7)):
        if key not in arrays:
            continue
        a = arrays[key][:, keep]
        frac = 100.0 * np.nansum(a == 1, axis=1) / a.shape[1]
        mol[key[1] if key[0] == "CRISPRoff" else "control"] = frac
    molecules = {}
    for k, v in mol.items():
        molecules[k] = {"n_molecules": int(v.size), "mean_pct": float(v.mean()),
                        "median_pct": float(np.median(v)),
                        "pct_molecules_over_50": float(100 * (v > 50).mean()),
                        "pct_molecules_under_10": float(100 * (v < 10).mean())}
    if "rep1" in mol and "rep2b" in mol:
        ks = stats.ks_2samp(mol["rep1"], mol["rep2b"])
        mw = stats.mannwhitneyu(mol["rep1"], mol["rep2b"])
        molecules["rep1_vs_rep2b"] = {"ks_statistic": float(ks.statistic), "ks_p": float(ks.pvalue),
                                      "mannwhitney_p": float(mw.pvalue)}

    # cross-check against the replicate DMR run already in the project
    dmr = (EPICAUS.parent / "day_35/modkit_dmr/replicas_compare/repl_modkit_dmr/mc_07/notFiltered/"
           "rel12_croff_dmr_output/"
           "20251110_single_base_noFilter_mC07_noFilter_repl1_vs_repl2_CRoff_day35.bed")
    cross = None
    if dmr.exists():
        theirs = {}
        for line in dmr.open():
            f = line.rstrip("\n").split("\t")
            theirs[(int(f[1]), f[5])] = (100 * float(f[12]), 100 * float(f[13]),
                                         int(f[7]), int(f[9]))

        def bystrand(name):
            d = {}
            path = OUT / name
            if not path.exists():
                return d
            for line in path.open():
                f = line.split("\t")
                if int(f[9]):
                    d[(int(f[1]), f[5])] = (100 * int(f[11]) / int(f[9]), int(f[9]))
            return d

        m1, m2 = bystrand("day35_CRISPRoff_thr0.7_bystrand.bed"), bystrand("day35_CRISPRoff_rep2_thr0.7_bystrand.bed")
        shared = [k for k in theirs if k in m1 and k in m2]
        if shared:
            ta = np.array([theirs[k][0] for k in shared]); tb = np.array([theirs[k][1] for k in shared])
            ma = np.array([m1[k][0] for k in shared]);     mb = np.array([m2[k][0] for k in shared])
            cross = {
                "their_file": dmr.name, "n_sites_theirs": len(theirs), "n_sites_shared": len(shared),
                "rep1": {"their_mean_pct": float(ta.mean()), "my_mean_pct": float(ma.mean()),
                         "pearson_r": float(np.corrcoef(ta, ma)[0, 1]),
                         "median_abs_diff_pp": float(np.median(np.abs(ma - ta))),
                         "their_mean_depth": float(np.mean([theirs[k][2] for k in shared])),
                         "my_mean_depth": float(np.mean([m1[k][1] for k in shared]))},
                "rep2": {"their_mean_pct": float(tb.mean()), "my_mean_pct": float(mb.mean()),
                         "pearson_r": float(np.corrcoef(tb, mb)[0, 1]),
                         "median_abs_diff_pp": float(np.median(np.abs(mb - tb))),
                         "their_mean_depth": float(np.mean([theirs[k][3] for k in shared])),
                         "my_mean_depth": float(np.mean([m2[k][1] for k in shared]))},
                "replicate_difference_pp": {"theirs": float(np.mean(tb - ta)),
                                            "mine": float(np.mean(mb - ma))},
            }

    by_kind = defaultdict(list)
    for p in pairs:
        by_kind[p["kind"]].append(p["median_abs_diff_pp"])
    facts = {
        "scale": "percentage points per CpG, over the 91 CpGs both platforms measure",
        "ladder": {k: {"n_pairs": len(v), "median_pp": float(np.median(v)),
                       "range_pp": [float(min(v)), float(max(v))]}
                   for k, v in sorted(by_kind.items(), key=lambda kv: np.median(kv[1]))},
        "pairs": pairs,
        "molecules": molecules,
        "cross_check_modkit_dmr": cross,
        "note_no_second_control": ("the Day 35 control is one biological sample sequenced in parts, "
                                   "so nanopore has no second control library; EM-seq has no second "
                                   "CRISPRoff culture either, which leaves each platform blind to "
                                   "one arm of the design"),
    }
    (OUT / "facts_replicates_deep.json").write_text(json.dumps(facts, indent=1), encoding="utf-8")

    print("what moves a per-CpG methylation number, median over pairs")
    for k, v in facts["ladder"].items():
        print(f"  {k:28s} {v['median_pp']:5.1f} pp   ({v['n_pairs']} pair"
              f"{'s' if v['n_pairs'] > 1 else ''}, range {v['range_pp'][0]:.1f} to {v['range_pp'][1]:.1f})")
    if facts.get("cross_check_modkit_dmr"):
        c = facts["cross_check_modkit_dmr"]
        print(f"\ncross-check against the project's own replicate DMR run, "
              f"{c['n_sites_shared']} shared sites")
        for k in ("rep1", "rep2"):
            v = c[k]
            print(f"  {k}: {v['their_mean_pct']:.1f}% theirs vs {v['my_mean_pct']:.1f}% mine, "
                  f"r={v['pearson_r']:.4f}, median difference {v['median_abs_diff_pp']:.2f} pp, "
                  f"depth {v['their_mean_depth']:.0f} vs {v['my_mean_depth']:.0f}")
        print(f"  replicate difference: {c['replicate_difference_pp']['theirs']:+.2f} pp theirs, "
              f"{c['replicate_difference_pp']['mine']:+.2f} pp mine")
    print("\nmolecules, CRISPRoff replicates and the control")
    for k in ("control", "rep1", "rep2b"):
        if k in molecules:
            m = molecules[k]
            print(f"  {k:8s} {m['n_molecules']:4d} molecules, mean {m['mean_pct']:5.1f}%, "
                  f"{m['pct_molecules_over_50']:5.1f}% of molecules above 50%, "
                  f"{m['pct_molecules_under_10']:5.1f}% below 10%")
    if "rep1_vs_rep2b" in molecules:
        v = molecules["rep1_vs_rep2b"]
        print(f"  replicate 1 vs 2B as distributions: KS = {v['ks_statistic']:.3f}, "
              f"p = {v['ks_p']:.3f}")
    draw(facts, mol, prof, piles, em_pool, order, cmap)
    print(f"\nwrote {OUT}/replicate_pairs.csv and facts_replicates_deep.json")


def draw(facts, mol, prof, piles, em_pool, order, cmap):
    import sys as _sys
    _sys.path.insert(0, str(HERE))
    from manuscript_figures import BLUE, ORANGE, INK, MUT, style, save
    plt = style()
    SHORT = {"one library, two slices": "sequencing\nslices",
             "one tube, two EM-seq runs": "EM-seq\ntechnical",
             "two CRISPRoff libraries": "nanopore\nreplicates",
             "two cultures, one donor": "EM-seq\nbiological",
             "two chemistries": "the two\nchemistries",
             "same reads, two statistics": "choice of\nstatistic",
             "same reads, two thresholds": "choice of\nthreshold"}
    fig, axes = plt.subplots(1, 3, figsize=(8.4, 3.1),
                             gridspec_kw={"width_ratios": [1.7, 1, 1.1]})

    ax = axes[0]
    kinds = list(facts["ladder"])
    for i, k in enumerate(kinds):
        vals = [p["median_abs_diff_pp"] for p in facts["pairs"] if p["kind"] == k]
        xs = np.linspace(-0.12, 0.12, len(vals)) if len(vals) > 1 else [0]
        ax.plot([i + x for x in xs], vals, "o", ms=4.2,
                color=ORANGE if "chemistr" in k else BLUE, alpha=0.9)
        ax.hlines(np.median(vals), i - 0.26, i + 0.26, color=INK, lw=1.4)
    ax.set_xticks(range(len(kinds)))
    ax.set_xticklabels([SHORT.get(k, k) for k in kinds], fontsize=6.8)
    ax.set_xlim(-0.6, len(kinds) - 0.4)
    ax.set_ylabel("median difference per CpG, pp")
    ax.set_title("A   What moves a methylation number", fontsize=8.8)

    ax = axes[1]
    for k, col, ls in (("control", BLUE, "-"), ("rep1", ORANGE, "-"), ("rep2b", ORANGE, "--")):
        if k in mol:
            v = np.sort(mol[k])
            ax.plot(v, np.linspace(0, 100, v.size), ls, lw=1.3, color=col,
                    label=f"{k} (n={v.size})")
    ax.set_xlabel("methylation of one molecule, %")
    ax.set_ylabel("molecules at or below, %")
    ax.set_title("B   The molecules, not the mean", fontsize=8.8)
    ax.legend(fontsize=7.0, loc="lower right")

    ax = axes[2]
    rel = np.array([int(cmap[p]["rel_to_TSS"]) for p in order])
    if ("CRISPRoff", "rep1") in piles:
        ax.plot(rel, piles[("CRISPRoff", "rep1")], "-", lw=1.1, color=ORANGE, label="nanopore rep 1")
    if ("CRISPRoff", "rep2b") in piles:
        ax.plot(rel, piles[("CRISPRoff", "rep2b")], "--", lw=1.1, color=INK, label="nanopore rep 2B")
    ax.plot(rel, em_pool["CRISPRoff"], ":", lw=1.2, color=BLUE, label="EM-seq, pooled")
    ax.axvspan(35, 57, color=INK, alpha=0.10, lw=0)
    ax.set_xlabel("position relative to the TSS (bp)")
    ax.set_ylabel("% CpG methylation")
    ax.set_ylim(-4, 104)
    ax.set_title("C   CRISPRoff, three measurements", fontsize=8.8)
    ax.legend(fontsize=6.8, loc="lower center")
    fig.tight_layout()
    save(fig, "eo10_replicates")


if __name__ == "__main__":
    main()
