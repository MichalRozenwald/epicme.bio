#!/usr/bin/env python3
"""Figure 4G-I: the editor against the two copies of CD55.

Drawn from facts_alleles_single_molecule.json only, in the manuscript's own
style, so nothing here is typed twice.

Run:  ~/miniconda3/envs/cd55mo/bin/python epiCode/analysis/allele_manuscript_figure.py
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "figures"
FONTS = Path.home() / "code/epicme.bio/manuscript/fonts"
FACTS = HERE / "data" / "emseq_ont" / "facts_alleles_single_molecule.json"
BLUE, ORANGE = "#0072B2", "#E69F00"
PINK, GREYD = "#CC79A7", "#55615B"
INK, MUT, GRID = "#14211C", "#55615B", "#C9D2CC"
ORDER = ["d6_control", "d6_croff", "d28_control", "d35_control",
         "d35_croff_rep1", "d35_croff_rep2b"]
SHORT = {"d6_control": "Day 6\nunedited", "d6_croff": "Day 6\nCRISPRoff",
         "d28_control": "Day 28\nunedited", "d35_control": "Day 35\nunedited",
         "d35_croff_rep1": "Day 35\nCRISPRoff 1", "d35_croff_rep2b": "Day 35\nCRISPRoff 2B"}


def style():
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import font_manager as fm
    import matplotlib.pyplot as plt
    for t in FONTS.glob("*.ttf"):
        fm.fontManager.addfont(str(t))
    plt.rcParams.update({
        "font.family": "Red Hat Text", "font.size": 8.6,
        "axes.edgecolor": MUT, "axes.labelcolor": INK, "text.color": INK,
        "xtick.color": MUT, "ytick.color": MUT, "axes.titlesize": 9.4,
        "axes.titleweight": "bold", "axes.titlelocation": "left",
        "figure.facecolor": "white", "axes.facecolor": "white",
        "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.5, "grid.alpha": 0.7,
        "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
        "savefig.facecolor": "white",
    })
    return plt


def main() -> None:
    plt = style()
    A = json.loads(FACTS.read_text(encoding="utf-8"))
    L = A["libraries"]
    keys = [k for k in ORDER if k in L]

    fig, axes = plt.subplots(1, 3, figsize=(11.2, 3.6),
                             gridspec_kw={"wspace": 0.42, "width_ratios": [1.25, 1.0, 0.85]})

    # ---- G: allelic difference at the peak ----
    ax = axes[0]
    ys = np.arange(len(keys))[::-1]
    for y, k in zip(ys, keys):
        e = L[k]["peak"]
        col = ORANGE if L[k]["condition"] == "CRISPRoff" else BLUE
        mk = "s" if L[k]["condition"] == "CRISPRoff" else "o"
        ax.plot(e["ci_pp"], [y, y], color=col, lw=2.0, solid_capstyle="round", zorder=3)
        ax.plot(e["diff_pp"], y, mk, color=col, ms=6, zorder=4)
    ax.axvline(0, color=INK, lw=0.9, zorder=2)
    ax.set_yticks(ys)
    ax.set_yticklabels([SHORT[k].replace("\n", " ") + f"  (d{L[k]['donor']})" for k in keys], fontsize=8)
    ax.set_xlabel("haplotype 1 − haplotype 2 (percentage points)")
    ax.set_title("G   No allelic preference at the target")
    ax.grid(axis="y", visible=False)
    ax.set_xlim(-8.5, 7.5)

    # ---- H: the mosaic ceiling ----
    ax = axes[1]
    xs = np.arange(len(keys))
    for x, k in zip(xs, keys):
        m = L[k]["edited_molecules"]
        col = ORANGE if L[k]["condition"] == "CRISPRoff" else BLUE
        f, lo, hi = m["all"]["pct"], m["all"]["ci_pct"][0], m["all"]["ci_pct"][1]
        ax.bar(x, f, color=col, width=0.62, zorder=3)
        ax.errorbar(x, f, yerr=[[f - lo], [hi - f]], color=INK, capsize=2.5, lw=0.9, zorder=4)
        ax.text(x, f + 3.0, f"{f:.0f}", ha="center", fontsize=8, fontweight="bold", zorder=5)
    ax.axhline(50, color="#C2462F", ls="--", lw=1.4, zorder=5)
    ax.text(len(keys) - 0.45, 54, "ceiling if one allele\nper cell were edited",
            ha="right", fontsize=7.6, color="#C2462F", zorder=6,
            bbox=dict(fc="white", ec="none", alpha=0.9, pad=1.2))
    ax.set_xticks(xs)
    TINY = {"d6_control": "D6\nNT", "d6_croff": "D6\nCR", "d28_control": "D28\nNT",
            "d35_control": "D35\nNT", "d35_croff_rep1": "D35\nCR1", "d35_croff_rep2b": "D35\nCR2B"}
    ax.set_xticklabels([TINY[k] for k in keys], fontsize=7.8)
    ax.set_xlabel("NT unedited · CR CRISPRoff", fontsize=7.4, color=MUT)
    ax.set_ylim(0, 112)
    ax.set_ylabel("molecules carrying the mark (%)")
    ax.set_title("H   Editing is biallelic")
    ax.grid(axis="x", visible=False)

    # ---- I: repeat length against apparent allelic methylation, unedited only ----
    ax = axes[2]
    uned = [k for k in keys if L[k]["condition"] == "control"]
    for k in uned:
        rd, asm = L[k]["repeat"]["diff_bp"], abs(L[k]["amplicon"]["diff_pp"])
        d = L[k]["donor"]
        ax.plot(rd, asm, "o" if d == 1 else "^", color=(PINK if d == 1 else GREYD),
                ms=9, mec="white", mew=1.0, zorder=4)
        ax.annotate(SHORT[k].split("\n")[0], (rd, asm), xytext=(0, -13),
                    textcoords="offset points", ha="center", fontsize=7.4, color=MUT)
    ax.set_xlim(0, 13.5); ax.set_ylim(-0.6, 3.6)
    ax.set_xlabel("(GC)n repeat: haplotype\nlength difference (bp)")
    ax.set_ylabel("allelic methylation\ndifference (pp)")
    ax.set_title("I   It tracks the repeat")
    ax.annotate("donor 1", (L["d6_control"]["repeat"]["diff_bp"],
                            abs(L["d6_control"]["amplicon"]["diff_pp"])),
                xytext=(-6, 9), textcoords="offset points", ha="right",
                fontsize=8, color=PINK, fontweight="bold")
    ax.annotate("donor 2", (L["d35_control"]["repeat"]["diff_bp"],
                            abs(L["d35_control"]["amplicon"]["diff_pp"])),
                xytext=(8, 10), textcoords="offset points", fontsize=8,
                color=GREYD, fontweight="bold")

    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"fig4g_alleles.{ext}", dpi=200, bbox_inches="tight")
    print(f"  wrote fig4g_alleles.png  ({len(keys)} libraries)")


if __name__ == "__main__":
    main()
