#!/usr/bin/env python3
"""Figures for the nanopore processing audit.

    op1_steps.png      what each processing step does to the number
    op2_vs_emseq.png   how far each variant sits from EM-seq
    op3_days.png       Day 6, Day 28 and Day 35 on one consistent statistic
    op4_rebuild.png    the stored arrays against the same thing rebuilt from reads

Run:  ~/miniconda3/envs/cd55mo/bin/python epiCode/analysis/ont_processing_figures.py
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "data" / "emseq_ont"
import sys
sys.path.insert(0, str(HERE))
from manuscript_figures import BLUE, ORANGE, INK, MUT, style, save  # noqa: E402

F = json.loads((DATA / "facts_ont_processing.json").read_text())
plt = style()

STEP_LABELS = {
    "1 all reads, no threshold, counted": "all reads\nno thr.",
    "2 all reads, 0.7, counted": "all reads\n0.7",
    "3 all reads, 0.995, counted": "all reads\n0.995",
    "4 quality filtered, 0.7, counted": "QC reads\n0.7",
    "5 filtered + NoFullyUnmeth, 0.7, counted": "+ drop\nunmeth.",
    "6 filtered + NoFullyUnmeth, 0.7, floor": "+ floor\n0.7",
    "7 filtered + NoFullyUnmeth, 0.995, floor": "+ floor\n0.995",
}


def emseq_means():
    rows = list(csv.DictReader((DATA / "emseq_conditions_cpg.csv").open()))
    return {c: float(np.mean([float(r[f"{c}_pct"]) for r in rows]))
            for c in ("control", "CRISPRoff", "ZFPoff")}


def fig_steps():
    em = emseq_means()
    samples = [s for s in ("d35_control", "d35_croff_rep1") if s in F["steps_day35"]]
    fig, axes = plt.subplots(1, len(samples), figsize=(8.0, 3.4), sharey=True)
    axes = np.atleast_1d(axes)
    for ax, sample in zip(axes, samples):
        steps = {k: v for k, v in F["steps_day35"][sample].items()
                 if k in STEP_LABELS and v is not None}
        x = np.arange(len(steps))
        cond = "control" if "control" in sample else "CRISPRoff"
        col = BLUE if cond == "control" else ORANGE
        vals = list(steps.values())
        bars = ax.bar(x, vals, 0.68, color=col, edgecolor=INK, linewidth=0.5)
        for b, v in zip(bars, vals):
            ax.text(b.get_x() + b.get_width() / 2, v + 1.2, f"{v:.1f}", ha="center",
                    fontsize=7.0, color=INK)
        ax.axhline(em[cond], color=INK, lw=1.1, ls=":")
        ax.text(len(steps) - 0.4, em[cond] + 1.5, "EM-seq", fontsize=7.0, color=INK, ha="right")
        ax.set_xticks(x)
        ax.set_xticklabels([STEP_LABELS[k] for k in steps], fontsize=6.8)
        ax.set_xlabel("counted statistic on the left, floor convention on the right",
                      fontsize=6.8)
        ax.set_title(f"{'A' if cond == 'control' else 'B'}   {cond}, Day 35", fontsize=8.8)
        ax.set_ylim(0, 100)
    axes[0].set_ylabel("% CpG methylation over the 91 CpGs")
    fig.tight_layout()
    save(fig, "op1_steps")


def fig_vs_emseq():
    rows = []
    for sample, variants in F["vs_emseq"].items():
        for name, v in variants.items():
            rs, thr, kind = [p.strip() for p in name.split("|")]
            rows.append({"sample": sample, "read_set": rs, "threshold": thr, "kind": kind,
                         "bias": v["bias_pp"], "r": v["pearson_r"]})
    keep = [r for r in rows if r["read_set"] in ("all reads", "filtered, NoFullyUnmeth")
            and r["threshold"] in ("0.7", "0.995")]
    fig, ax = plt.subplots(figsize=(7.6, 3.4))
    labels, biases, cols, hatches = [], [], [], []
    for sample, col in (("d35_control", BLUE), ("d35_croff_rep1", ORANGE),
                        ("d35_croff_rep2b", ORANGE)):
        for r in keep:
            if r["sample"] != sample:
                continue
            short = ("every read" if r["read_set"] == "all reads" else "pipeline reads")
            labels.append(f"{sample.replace('d35_', '')}\n{short}, {r['threshold']}, {r['kind']}")
            biases.append(r["bias"])
            cols.append(col)
            hatches.append("///" if sample.endswith("rep2b") else "")
    y = np.arange(len(labels))
    for i, (b, c, h) in enumerate(zip(biases, cols, hatches)):
        ax.barh(i, b, 0.7, color="white" if h else c, edgecolor=c if h else INK,
                linewidth=0.9 if h else 0.5, hatch=h)
    ax.axvline(0, color=INK, lw=1.0)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=5.6)
    ax.invert_yaxis()
    ax.set_xlabel("nanopore minus EM-seq, percentage points")
    ax.set_title("Distance from EM-seq, by processing choice", fontsize=8.8)
    fig.tight_layout()
    save(fig, "op2_vs_emseq")


def fig_days():
    d = F["days_consistent"]
    days = [k for k in ("day6", "day28", "day35") if d.get(k)]
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(7.6, 3.1),
                                  gridspec_kw={"width_ratios": [1.3, 1]})
    x = np.arange(len(days))
    w = 0.38
    ctrl = [d[k].get("control", {}).get("counted_pct", np.nan) for k in days]
    cro = [d[k].get("CRISPRoff", {}).get("counted_pct", np.nan) for k in days]
    ax.bar(x - w / 2, ctrl, w, color=BLUE, edgecolor=INK, linewidth=0.5, label="control")
    ax.bar(x + w / 2, cro, w, color=ORANGE, edgecolor=INK, linewidth=0.5, label="CRISPRoff")
    for xi, v in zip(x - w / 2, ctrl):
        if np.isfinite(v):
            ax.text(xi, v + 1.5, f"{v:.0f}", ha="center", fontsize=7.0, color=INK)
    for xi, v in zip(x + w / 2, cro):
        if np.isfinite(v):
            ax.text(xi, v + 1.5, f"{v:.0f}", ha="center", fontsize=7.0, color=INK)
    ax.set_xticks(x)
    ax.set_xticklabels([k.replace("day", "Day ") for k in days])
    ax.set_ylim(0, 100)
    ax.set_ylabel("% CpG methylation, every read at 0.7")
    ax.set_title("A   One statistic, three timepoints", fontsize=8.8)
    ax.legend(fontsize=7.4, loc="upper left")

    reads = [[d[k].get(c, {}).get("n_reads", 0) for k in days] for c in ("control", "CRISPRoff")]
    ax2.bar(x - w / 2, reads[0], w, color=BLUE, edgecolor=INK, linewidth=0.5)
    ax2.bar(x + w / 2, reads[1], w, color=ORANGE, edgecolor=INK, linewidth=0.5)
    for xi, v in zip(list(x - w / 2) + list(x + w / 2), reads[0] + reads[1]):
        ax2.text(xi, v * 1.15 + 1, f"{v}", ha="center", fontsize=6.6, color=INK)
    ax2.set_yscale("log")
    ax2.set_xticks(x)
    ax2.set_xticklabels([k.replace("day", "Day ") for k in days])
    ax2.set_ylabel("reads over the window")
    ax2.set_title("B   How much data each day has", fontsize=8.8)
    fig.tight_layout()
    save(fig, "op3_days")


def fig_rebuild():
    pairs = [(s, v["rebuild_check"]) for s, v in F["samples"].items() if "rebuild_check" in v]
    if not pairs:
        return
    fig, ax = plt.subplots(figsize=(4.4, 3.4))
    for i, (s, rc) in enumerate(pairs):
        ax.plot([i - 0.18], [rc["stored_floor_pct"]], "o", ms=6, color=ORANGE,
                label="stored array" if i == 0 else None)
        ax.plot([i + 0.18], [rc["rebuilt_floor_pct"]], "^", ms=6, color=INK, mfc="white",
                label="rebuilt from reads" if i == 0 else None)
        ax.plot([i - 0.18, i + 0.18], [rc["stored_floor_pct"], rc["rebuilt_floor_pct"]],
                "-", lw=0.8, color=MUT)
    ax.set_xticks(range(len(pairs)))
    ax.set_xticklabels([s.replace("d35_", "").replace("d6_", "D6 ").replace("d28_", "D28 ")
                        for s, _ in pairs], fontsize=6.6, rotation=20)
    ax.set_ylabel("floor estimate, % over the 91 CpGs")
    ax.set_title("The stored arrays, reproduced", fontsize=8.8)
    ax.legend(fontsize=7.0, loc="best")
    fig.tight_layout()
    save(fig, "op4_rebuild")


if __name__ == "__main__":
    fig_steps()
    fig_vs_emseq()
    fig_days()
    fig_rebuild()
    print("four figures written")
