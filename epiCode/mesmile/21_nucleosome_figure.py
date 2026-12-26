#!/usr/bin/env python3
"""Figure: the +114..+208 gap against nucleosomes, accessibility and H3K4me3.

Left, the promoter in profile: where the nucleosomes are, where T cells are
open, where H3K4me3 sits, and what CRISPRoff managed to write. The three traces
disagree about the gap, and that disagreement is the finding - no nucleosome
over it, yet no access to it either. Right, the same thing as a test rather than
a picture: across the island's CpGs, how much methylation the editor added
against how accessible that base is.

Colour: blue is accessibility, orange is the histone mark, black is the
nucleosome signal, grey is our own methylation. Each also has its own marker and
line style, so the figure survives greyscale and colour-vision deficiency; 08
checks that.
"""
import argparse, json, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
BLUE, ORANGE, GREY, INK = "#0072B2", "#E69F00", "#8C8C8C", "#1A1A1A"
TSS = 207321678
GAP = (TSS + 114, TSS + 208)
PROTO = (207321713, 207321732)

plt.rcParams.update({
    "font.size": 8.5, "axes.labelsize": 9, "axes.titlesize": 9.5,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#4D4D4D", "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": "#4D4D4D", "ytick.color": "#4D4D4D",
    "figure.dpi": 200, "savefig.dpi": 200, "savefig.bbox": "tight",
})


def smooth(v, w=25):
    k = np.ones(w) / w
    return np.convolve(np.nan_to_num(v, nan=0.0), k, mode="same")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default=os.path.join(HERE, "results"))
    ap.add_argument("--out-dir", dest="out", default=os.path.join(HERE, "report", "figures"))
    a = ap.parse_args()
    z = np.load(f"{a.results}/nucleosome_profiles.npz")
    tr = pd.read_csv(f"{a.results}/nucleosome_tracks.tsv", sep="\t")
    dips = pd.read_csv(f"{a.results}/tcell_dips.tsv", sep="\t")
    pos = z["pos"]
    lo, hi = TSS - 600, TSS + 650
    m = (pos >= lo) & (pos < hi)
    x = pos[m] - TSS

    def mean_of(assay):
        f = tr[tr.assay == assay].file
        if len(f) == 0:
            return None
        return np.nanmean(np.vstack([smooth(z[k])[m] for k in f]), axis=0)

    acc = mean_of("ATAC-seq")
    k4 = mean_of("H3K4me3")
    nsome = mean_of("MNase-seq")
    n_acc = int((tr.assay == "ATAC-seq").sum())
    n_k4 = int((tr.assay == "H3K4me3").sum())
    n_ns = int((tr.assay == "MNase-seq").sum())

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.8, 3.5),
                                 gridspec_kw=dict(width_ratios=[1.5, 1.0]))
    ax.axvspan(GAP[0] - TSS, GAP[1] - TSS, color="#DCE9F2", lw=0, zorder=0)
    ax.axvspan(PROTO[0] - TSS, PROTO[1] - TSS, facecolor="none", edgecolor="#9A6B20",
               lw=0.8, hatch="////", zorder=1)
    ax.text(np.mean(GAP) - TSS, 0.965, "the gap", transform=ax.get_xaxis_transform(),
            ha="center", va="top", fontsize=7, color="#2B6A99")

    ax.plot(x, acc / np.nanmax(acc), color=BLUE, lw=1.5, marker="", zorder=3,
            label=f"open chromatin, T cells (ATAC, n = {n_acc})")
    ax.plot(x[::40], (acc / np.nanmax(acc))[::40], "o", ms=3, color=BLUE, zorder=4)
    ax.plot(x, k4 / np.nanmax(k4), color=ORANGE, lw=1.5, ls=(0, (5, 2)), zorder=3,
            label=f"H3K4me3, T cells (n = {n_k4})")
    ax.plot(x[::40], (k4 / np.nanmax(k4))[::40], "^", ms=3.4, color=ORANGE, zorder=4)
    if nsome is not None:
        ax.plot(x, nsome / np.nanmax(nsome), color=INK, lw=1.3, ls=(0, (1, 1.6)), zorder=3,
                label=f"nucleosomes (MNase, K562 + GM12878, n = {n_ns})")
        ax.plot(x[20::40], (nsome / np.nanmax(nsome))[20::40], "s", ms=2.8, color=INK, zorder=4)
        aud = json.load(open(f"{a.results}/nucleosome_facts.json"))["mnase_audit"]["tracks"]
        z0 = min(t["zero_run_at_gap"]["from"] for t in aud.values())
        z1 = max(t["zero_run_at_gap"]["to"] for t in aud.values())
        ax.plot([z0, z1], [-0.035, -0.035], color=INK, lw=3.0, solid_capstyle="butt",
                clip_on=False, zorder=5)
        ax.text((z0 + z1) / 2, -0.175, f"no nucleosome signal, {z0:+d} to {z1:+d}",
                transform=ax.get_xaxis_transform(), ha="center", va="top",
                fontsize=6.8, color=INK)

    d = dips[(dips.pos_hg38 >= lo) & (dips.pos_hg38 < hi)]
    ax.bar(d.dist_to_tss, d.gain_D6, width=6, color=GREY, alpha=0.65, zorder=2,
           label="methylation CRISPRoff added (day 6)")
    ax.set_xlabel("distance from the CD55 TSS (bp)", labelpad=22)
    ax.set_ylabel("signal, scaled to its own maximum")
    ax.set_ylim(0, 1.05)
    ax.spines["bottom"].set_position(("data", 0))
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, 1.42), frameon=False, fontsize=7.0)

    # the test
    isl = dips[dips.pos_hg38.between(207321199, 207322019)]
    idx = isl.pos_hg38.to_numpy() - pos[0]
    accv = np.nanmean(np.vstack([z[k][idx] for k in tr[tr.assay == "ATAC-seq"].file]), axis=0)
    ingap = isl.pos_hg38.between(*GAP).to_numpy()
    bx.plot(accv[~ingap], isl.gain_D6.to_numpy()[~ingap], "o", ms=3.4, color=GREY,
            alpha=0.8, label="other island CpGs")
    bx.plot(accv[ingap], isl.gain_D6.to_numpy()[ingap], "^", ms=5, color=BLUE,
            mec=INK, mew=0.3, label="CpGs in the gap")
    rho = tr[tr.assay == "ATAC-seq"].rho_partial_D6.median()
    bx.set_xlabel("open chromatin at that base (mean ATAC)")
    bx.set_ylabel("methylation CRISPRoff added (day 6)")
    bx.set_title(f"rho = {rho:+.2f} with distance from the target held out",
                 loc="left", fontsize=8.2)
    bx.legend(frameon=False, loc="upper left", fontsize=7.2)
    fig.tight_layout()
    fig.savefig(f"{a.out}/fig15_nucleosome.png")
    plt.close(fig)
    print("wrote fig15_nucleosome ->", a.out)


if __name__ == "__main__":
    main()
