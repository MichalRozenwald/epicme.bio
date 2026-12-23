#!/usr/bin/env python3
"""Figures for the read-filter comparison.

    of1_cascade.png     the six filters applied one at a time, Day 35
    of2_cost.png        how many reads each filter removes, per sample
    of3_spread.png      how far the two summary conventions move across all variants
    of4_vs_emseq.png    every Day 35 variant against the EM-seq value
    of5_days.png        the editing gain at Days 6, 28 and 35 under four processing choices

Run:  ~/miniconda3/envs/cd55mo/bin/python epiCode/analysis/ont_filters_figures.py
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "data" / "emseq_ont"
sys.path.insert(0, str(HERE))
from manuscript_figures import BLUE, ORANGE, INK, MUT, style, save  # noqa: E402

F = json.loads((DATA / "facts_ont_filters.json").read_text())
LADDER = list(csv.DictReader((DATA / "ont_filter_ladder.csv").open()))
plt = style()

SHORT = {
    "all reads": "all\nreads",
    "+ mapping quality at least 60": "+ mapQ\n60",
    "+ mode base quality at least 10": "+ base Q\n10",
    "+ at least 0.9 of the window aligned": "+ aligned\n0.9",
    "+ at most 0.7 of the read mismatching": "+ mismatch\n0.7",
    "+ read spans the window end to end": "+ full\nspan",
    "+ read has at least one methylated call": "+ has\nmC",
}
NICE = {"d6_control": "Day 6 control", "d6_croff": "Day 6 CRISPRoff",
        "d28_control": "Day 28 control", "d28_croff": "Day 28 CRISPRoff",
        "d35_control": "Day 35 control", "d35_croff_rep1": "Day 35 CRISPRoff",
        "d35_croff_rep2b": "Day 35 CRISPRoff rep 2B"}
FILTER_SHORT = {"mapq": "mapQ $\\geq$ 60", "modeq": "mode base Q $\\geq$ 10",
                "overlap": "window $\\geq$ 0.9 aligned", "mismatch": "mismatch $\\leq$ 0.7",
                "span": "spans the window", "nofullyunmeth": "has a methyl. call"}


def rows(**kw):
    out = LADDER
    for k, v in kw.items():
        out = [r for r in out if r[k] == v]
    return out


# ------------------------------------------------------------------ 1
def fig_cascade():
    """Reads kept, and the two statistics, at each step of the cascade."""
    samples = ["d35_control", "d35_croff_rep1"]
    fig, axes = plt.subplots(2, 2, figsize=(8.6, 5.6),
                             gridspec_kw={"height_ratios": [1.0, 1.25]})
    for col, s in enumerate(samples):
        r = sorted(rows(sample=s, threshold="0.7", mode="cumulative"),
                   key=lambda d: int(d["step"]))
        x = np.arange(len(r))
        labels = [SHORT[d["stage"]] for d in r]
        reads = [int(d["n_reads"]) for d in r]
        counted = [float(d["counted_91"]) for d in r]
        floor = [float(d["floor_91"]) for d in r]
        col_main = BLUE if "control" in s else ORANGE

        ax = axes[0][col]
        b = ax.bar(x, reads, 0.66, color=col_main, edgecolor=INK, linewidth=0.5)
        for bb, v in zip(b, reads):
            ax.text(bb.get_x() + bb.get_width() / 2, v + max(reads) * 0.03, f"{v}",
                    ha="center", fontsize=7.0, color=INK)
        ax.set_title(f"{NICE[s]} — reads kept")
        ax.set_ylim(0, max(reads) * 1.22)
        ax.set_xticks(x)
        ax.set_xticklabels([])
        if col == 0:
            ax.set_ylabel("reads")

        ax = axes[1][col]
        ax.plot(x, counted, "-o", color=INK, markersize=4.2, linewidth=1.5,
                label="counted (pileup convention)")
        ax.plot(x, floor, "--s", color=col_main, markersize=4.2, linewidth=1.5,
                label="floor (array convention)")
        for xi, v in zip(x, counted):
            ax.annotate(f"{v:.1f}", (xi, v), textcoords="offset points", xytext=(0, 6),
                        ha="center", fontsize=6.8, color=INK)
        for xi, v in zip(x, floor):
            ax.annotate(f"{v:.1f}", (xi, v), textcoords="offset points", xytext=(0, -11),
                        ha="center", fontsize=6.8, color=col_main)
        lo = min(min(counted), min(floor))
        hi = max(max(counted), max(floor))
        pad = max(1.6, (hi - lo) * 0.42)
        ax.set_ylim(lo - pad, hi + pad)
        ax.set_xticks(x)
        ax.set_xticklabels(labels, fontsize=6.9)
        ax.set_title("methylation over the 91 EM-seq CpGs, %")
        if col == 0:
            ax.set_ylabel("methylation, %")
        if col == 1:
            ax.legend(loc="center right", fontsize=7.4)
    fig.suptitle("Each filter in turn, at a call threshold of 0.7",
                 x=0.005, ha="left", fontsize=10.4, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.965))
    save(fig, "of1_cascade")


# ------------------------------------------------------------------ 2
def fig_cost():
    """Reads removed by each filter, and what is left, per sample."""
    samples = list(F["leave_one_out"])
    # the two filters that never remove a read anywhere are left out of the stack
    order = [f for f in F["order"]
             if any(F["leave_one_out"][s]["per_filter"][f]["removed"] for s in samples)]
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 4.3),
                             gridspec_kw={"width_ratios": [1.35, 1.0]})

    ax = axes[0]
    y = np.arange(len(samples))
    left = np.zeros(len(samples))
    shades = {"mapq": "#0072B2", "modeq": "#E69F00", "overlap": "#56B4E9",
              "span": "#7A8B83", "mismatch": "#D55E00", "nofullyunmeth": "#C9D2CC"}
    for f in order:
        vals = np.array([100 * F["leave_one_out"][s]["per_filter"][f]["removed"]
                         / F["leave_one_out"][s]["reads_with_calls"] for s in samples])
        ax.barh(y, vals, 0.66, left=left, color=shades[f], edgecolor="white",
                linewidth=0.6, label=FILTER_SHORT[f])
        left += vals
    ax.barh(y, 100 - left, 0.66, left=left, color="white", edgecolor=MUT,
            linewidth=0.7, label="kept")
    for yi, s in enumerate(samples):
        k = F["leave_one_out"][s]["per_filter"]["nofullyunmeth"]["left"]
        n = F["leave_one_out"][s]["reads_with_calls"]
        ax.text(101, yi, f"{k} of {n}", va="center", fontsize=7.2, color=INK)
    ax.set_yticks(y)
    ax.set_yticklabels([NICE[s] for s in samples], fontsize=7.6)
    ax.invert_yaxis()
    ax.set_xlim(0, 118)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xlabel("per cent of reads over the window")
    ax.set_title("Which filter removes the reads")
    handles, labels = ax.get_legend_handles_labels()

    ax = axes[1]
    base = rows(sample="d35_croff_rep1", threshold="0.7", mode="cumulative")[-1]
    loo = rows(sample="d35_croff_rep1", threshold="0.7", mode="leave-one-out")
    names = [r["stage"].split(": ", 1)[1] for r in loo]
    extra = [int(r["n_reads"]) - int(base["n_reads"]) for r in loo]
    yy = np.arange(len(names))
    ax.barh(yy, extra, 0.6, color=ORANGE, edgecolor=INK, linewidth=0.5)
    for yi, v in zip(yy, extra):
        ax.text(v + 1.4, yi, f"+{v}" if v else "0", va="center", fontsize=7.4, color=INK)
    ax.set_yticks(yy)
    ax.set_yticklabels([n.replace(" at least", " $\\geq$").replace(" at most", " $\\leq$")
                        for n in names], fontsize=7.2)
    ax.invert_yaxis()
    ax.set_xlim(0, max(extra) * 1.5 + 2)
    ax.set_xlabel("extra reads if this one filter is dropped")
    ax.set_title("Day 35 CRISPRoff: what each filter\nadds that the others do not")
    fig.tight_layout(rect=(0, 0.09, 1, 1))
    fig.legend(handles, labels, loc="lower left", bbox_to_anchor=(0.06, 0.0),
               ncol=5, fontsize=7.2)
    save(fig, "of2_cost")


# ------------------------------------------------------------------ 3
def fig_spread():
    """How much the whole filter cascade moves each summary convention."""
    samples = ["d6_control", "d6_croff", "d28_control", "d28_croff",
               "d35_control", "d35_croff_rep1", "d35_croff_rep2b"]
    fig, ax = plt.subplots(figsize=(8.4, 3.8))
    x = np.arange(len(samples))
    w = 0.36
    for off, key, colr, lab in ((-w / 2, "counted_91", INK, "counted (pileup convention)"),
                                (+w / 2, "floor_91", ORANGE, "floor (array convention)")):
        lo, hi, first, last = [], [], [], []
        for s in samples:
            r = sorted(rows(sample=s, threshold="0.7", mode="cumulative"),
                       key=lambda d: int(d["step"]))
            v = [float(d[key]) for d in r]
            lo.append(min(v)); hi.append(max(v)); first.append(v[0]); last.append(v[-1])
        lo, hi = np.array(lo), np.array(hi)
        ax.bar(x + off, hi - lo, w, bottom=lo, color=colr, alpha=0.30,
               edgecolor=colr, linewidth=0.8, label=lab)
        ax.plot(x + off, first, "o", color=colr, markersize=4.6, label=None)
        ax.plot(x + off, last, "_", color=colr, markersize=11, markeredgewidth=2.0,
                label=None)
        for xi, a, b in zip(x + off, first, last):
            ax.annotate(f"{b - a:+.1f}", (xi, max(a, b)), textcoords="offset points",
                        xytext=(0, 5), ha="center", fontsize=6.8, color=colr)
    ax.set_xticks(x)
    ax.set_xticklabels([NICE[s].replace("Day ", "D") for s in samples], fontsize=7.4)
    ax.set_ylabel("methylation over the 91 CpGs, %")
    ax.set_title("What filtering costs each convention  "
                 "(dot: all reads   dash: full cascade   number: the move)")
    ax.legend(loc="lower left", bbox_to_anchor=(0.01, 0.10), fontsize=7.6)
    fig.tight_layout()
    save(fig, "of3_spread")


# ------------------------------------------------------------------ 4
def fig_vs_emseq():
    """Every Day 35 variant, as its distance from the EM-seq value."""
    fig, axes = plt.subplots(1, 2, figsize=(9.0, 4.2), sharex=True)
    for ax, s, cond in zip(axes, ("d35_control", "d35_croff_rep1"),
                           ("control", "CRISPRoff")):
        keys = [k for k in F["variants"] if k.startswith(s + "|")]
        keys.sort(key=lambda k: F["variants"][k]["bias_pp"])
        vals = [F["variants"][k]["bias_pp"] for k in keys]
        labs = [" · ".join(k.split("|")[1:]) for k in keys]
        colrs = [ORANGE if k.split("|")[3] == "floor" else INK for k in keys]
        y = np.arange(len(keys))
        ax.barh(y, vals, 0.62, color=colrs, edgecolor=INK, linewidth=0.4)
        for yi, v, k in zip(y, vals, keys):
            ax.text(v + (0.7 if v >= 0 else -0.7), yi,
                    f"{F['variants'][k]['mean_pct']:.1f}%", va="center",
                    ha="left" if v >= 0 else "right", fontsize=6.9, color=INK)
        ax.axvline(0, color=MUT, linewidth=1.0)
        ax.set_yticks(y)
        ax.set_yticklabels(labs, fontsize=7.0)
        ax.invert_yaxis()
        em = F["emseq_mean_91"][cond]
        ax.set_title(f"Day 35 {cond} — EM-seq says {em:.1f}%")
        ax.set_xlabel("nanopore minus EM-seq, percentage points")
        pad = max(abs(min(vals)), abs(max(vals))) * 0.42
        ax.set_xlim(min(vals) - pad, max(vals) + pad)
    fig.suptitle("Dark bars: counted.  Orange bars: floor.",
                 x=0.005, ha="left", fontsize=8.6)
    fig.tight_layout(rect=(0, 0, 1, 0.955))
    save(fig, "of4_vs_emseq")


# ------------------------------------------------------------------ 5
def fig_days():
    """The editing gain at each day, under four processing choices."""
    choices = [("all reads", "0.7", "counted"), ("full cascade", "0.7", "counted"),
               ("all reads", "0.7", "floor"), ("full cascade", "0.7", "floor")]
    labels = ["all reads\ncounted", "full cascade\ncounted",
              "all reads\nfloor", "full cascade\nfloor"]
    days = [6, 28, 35]
    fig, ax = plt.subplots(figsize=(8.0, 3.8))
    x = np.arange(len(choices))
    w = 0.26
    hatches = ["", "//", ".."]
    for i, d in enumerate(days):
        vals = [F["ladder"][f"day{d}|{c[0]}|{c[1]}|{c[2]}"]["gain_pp"] for c in choices]
        b = ax.bar(x + (i - 1) * w, vals, w, color=ORANGE if i == 2 else BLUE,
                   alpha=1.0 if i == 2 else 0.55 + 0.2 * i, edgecolor=INK,
                   linewidth=0.5, hatch=hatches[i], label=f"Day {d}")
        for bb, v in zip(b, vals):
            ax.text(bb.get_x() + bb.get_width() / 2, v + 0.9, f"{v:.0f}", ha="center",
                    fontsize=6.9, color=INK)
    em = F["emseq_mean_91"]["CRISPRoff"] - F["emseq_mean_91"]["control"]
    ax.axhline(em, color=MUT, linestyle=":", linewidth=1.4)
    ax.text(len(choices) - 0.45, em + 1.4, f"EM-seq, Day 35: {em:.0f}", fontsize=7.2,
            color=MUT, ha="right")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.6)
    ax.set_ylabel("CRISPRoff minus control, percentage points")
    ax.set_title("The measured effect of editing, under four ways of processing the same reads")
    ax.set_ylim(0, 88)
    ax.legend(loc="upper left", ncol=3, fontsize=7.6)
    fig.tight_layout()
    save(fig, "of5_days")


def main():
    fig_cascade()
    fig_cost()
    fig_spread()
    fig_vs_emseq()
    fig_days()


if __name__ == "__main__":
    main()
