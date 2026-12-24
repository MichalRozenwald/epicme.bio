#!/usr/bin/env python3
"""Figures for the per-molecule recomputation.

Two things to show, and they are different claims.

Left: what the answer is. The page scores one averaged molecule; scoring every
molecule and averaging afterwards gives a different number, and the difference
splits into two parts — scoring molecules at all, and the correlation between
CpGs along a molecule.

Right: what the average hides. The spread of predicted binding across molecules,
against a null where each CpG keeps its own rate but molecules are shuffled apart.

Colour means direction, as everywhere else on this page: orange for a factor the
methylation recruits, blue for one it displaces.
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

BLUE, ORANGE, GREY, INK = "#0072B2", "#E69F00", "#8C8C8C", "#1A1A1A"
plt.rcParams.update({
    "font.size": 8.5, "axes.labelsize": 9, "axes.titlesize": 9.5,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#4D4D4D", "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": "#4D4D4D", "ytick.color": "#4D4D4D",
    "figure.dpi": 200, "savefig.dpi": 200, "savefig.bbox": "tight",
})


def fig_decomposition(df, out, n=12):
    """Three estimates of the same quantity, per factor, in one row each."""
    d = df.reindex(df.log2fc_mixture.abs().sort_values(ascending=False).index).head(n)
    d = d.sort_values("log2fc_mixture")
    fig, ax = plt.subplots(figsize=(6.6, 0.33 * len(d) + 1.5))
    y = np.arange(len(d))
    for yi, r in zip(y, d.itertuples()):
        col = ORANGE if r.log2fc_mixture > 0 else BLUE
        ax.plot([r.log2fc_population_average, r.log2fc_mixture], [yi, yi],
                color=col, lw=1.2, alpha=0.5, zorder=1)
        ax.plot(r.log2fc_population_average, yi, marker="|", ms=11, mew=2,
                color=GREY, zorder=3)
        ax.plot(r.log2fc_null_mixture, yi, marker="o", ms=4.2, mfc="white",
                mec=col, mew=1.3, zorder=3)
        ax.plot(r.log2fc_mixture, yi, marker="o", ms=6, color=col, zorder=4)
    ax.axvline(0, color="#4D4D4D", lw=0.9)
    ax.set_yticks(y)
    ax.set_yticklabels(d.tf, fontsize=8)
    ax.set_ylim(-0.8, len(d) - 0.2)
    ax.set_xlabel("log$_2$ change in predicted occupancy, CD55-LOW to CD55-HIGH")
    from matplotlib.lines import Line2D
    ax.legend(handles=[
        Line2D([], [], ls="", marker="|", ms=11, mew=2, color=GREY,
               label="one averaged molecule (what the page shows)"),
        Line2D([], [], ls="", marker="o", ms=4.2, mfc="white", mec=GREY, mew=1.3,
               label="molecules scored one by one, correlations broken"),
        Line2D([], [], ls="", marker="o", ms=6, color=GREY,
               label="the real molecules")],
        loc="lower center", bbox_to_anchor=(0.5, 1.0), frameon=False, ncol=1,
        handletextpad=0.4)
    fig.savefig(out)
    plt.close(fig)


def fig_distributions(df, npz, out, n=6):
    """What the average hides: the spread across molecules, against the null."""
    d = df.reindex(df.log2fc_mixture.abs().sort_values(ascending=False).index).head(n)
    z = np.load(npz)
    fig, axes = plt.subplots(len(d), 1, figsize=(6.0, 0.95 * len(d) + 0.9), sharex=False)
    if len(d) == 1:
        axes = [axes]
    for ax, r in zip(axes, d.itertuples()):
        lo, hi = z[f"{r.tf}__LOW"], z[f"{r.tf}__HIGH"]
        col = ORANGE if r.log2fc_mixture > 0 else BLUE
        lim = (min(lo.min(), hi.min()), max(lo.max(), hi.max()))
        bins = np.linspace(lim[0], lim[1], 70)
        ax.hist(lo, bins=bins, color=GREY, alpha=0.55, density=True, label="CD55-LOW")
        ax.hist(hi, bins=bins, color=col, alpha=0.55, density=True, label="CD55-HIGH")
        # the same distribution again as an outline at full strength: it is the
        # shape cue that tells the two apart without colour, and it puts the hue
        # itself on the page, which a translucent fill never does
        ax.hist(hi, bins=bins, histtype="step", color=col, lw=0.9, density=True)
        ax.axvline(r.log2fc_population_average + np.log2(1), color=GREY, lw=0, alpha=0)
        ax.set_yticks([])
        ax.set_ylabel(r.tf, rotation=0, ha="right", va="center", fontsize=8.5,
                      fontweight="bold")
        ax.text(0.995, 0.86, f"molecules spread {r.spread_ratio_HIGH:.1f}x wider "
                             f"than chance", transform=ax.transAxes, ha="right",
                va="top", fontsize=7.0, color="#595959")
        for s in ("left",):
            ax.spines[s].set_visible(False)
    axes[0].legend(loc="upper left", frameon=False, fontsize=7.6)
    axes[-1].set_xlabel("log$_2$ predicted occupancy of one molecule, "
                        "against a fully unmethylated window")
    fig.subplots_adjust(hspace=0.55)
    fig.savefig(out)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", required=True)
    ap.add_argument("--npz", required=True)
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    df = pd.read_csv(a.table, sep="\t")
    fig_decomposition(df, f"{a.out_dir}/fig5_per_molecule_decomposition.png")
    fig_distributions(df, a.npz, f"{a.out_dir}/fig6_per_molecule_spread.png")
    top = df.reindex(df.log2fc_mixture.abs().sort_values(ascending=False).index).head(1).iloc[0]
    print(f"wrote 2 figures to {a.out_dir}")
    print(f"  largest mover {top.tf}: page {top.log2fc_population_average:+.2f}, "
          f"per molecule {top.log2fc_mixture:+.2f} "
          f"(+{top.molecule_resolution_gain:.2f} from scoring molecules, "
          f"+{top.comethylation_gain:.2f} from co-methylation), "
          f"spread {top.spread_ratio_HIGH:.1f}x the null")


if __name__ == "__main__":
    main()
