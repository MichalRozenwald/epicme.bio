#!/usr/bin/env python3
"""Figures: T-cell methylation hills, single-molecule footprints, TF locations.

The question these answer is where the methylation sits relative to where the
proteins sit, at two scales.

At the scale of the locus (fig 7) the answer is a shape: two hills of methylation
with a deep valley between them, and every mapped factor inside the valley.

At the scale of a protein (figs 8, 9, 10) the answer needs methylation to be
there in the first place. In unedited T cells the valley is 3 % methylated, so
there is nothing for a bound factor to keep off and no footprint can be measured.
CRISPRoff writes methylation into the valley, and only then does the question have
an answer to give.

Colour: blue = unedited, orange = CRISPRoff, and each also has its own marker, so
the figures survive greyscale and colour-vision deficiency. 08 checks that.
"""
import argparse
import importlib.util
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
BLUE, ORANGE, GREY, INK = "#0072B2", "#E69F00", "#8C8C8C", "#1A1A1A"
PALE = "#D9D9D9"
TSS = 207321678
ISLAND = (207321199, 207322019)

plt.rcParams.update({
    "font.size": 8.5, "axes.labelsize": 9, "axes.titlesize": 9.5,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#4D4D4D", "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": "#4D4D4D", "ytick.color": "#4D4D4D",
    "figure.dpi": 200, "savefig.dpi": 200, "savefig.bbox": "tight",
})

_spec = importlib.util.spec_from_file_location(
    "rf", os.path.join(HERE, "07_report_figures.py"))
_rf = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_rf)
place_labels = _rf.place_labels


TRACKS = [
    ("meSMiLE best site",       GREY,   "s", "meSMiLE panel, best site"),
    ("UniBind T-cell",          BLUE,   "|", "UniBind, T-cell ChIP + motif"),
    ("ChIP-Atlas T-cell centre", ORANGE, "o", "ChIP-Atlas T-cell, peak centre"),
    ("DNase footprint K562",    "#56B4E9", "x", "DNase footprint (K562)"),
]


def kb(ax):
    ax.set_xlabel("distance from the CD55 TSS (kb)")
    ax.xaxis.set_major_formatter(lambda v, _: f"{v/1000:+.0f}")


def mark_island(ax, label=True):
    ax.axvspan(ISLAND[0] - TSS, ISLAND[1] - TSS, color="#F2F2F2", zorder=0, lw=0)
    ax.axvline(0, color=INK, lw=0.7, ls=(0, (4, 3)), zorder=1)
    if label:
        ax.text(np.mean(ISLAND) - TSS, 1.0, "CpG island", ha="center", va="bottom",
                fontsize=7, color="#595959", transform=ax.get_xaxis_transform())


# --------------------------------------------------------------- figure 7

def fig_window(per, sites, facts, out):
    fig, (ax, bx) = plt.subplots(2, 1, figsize=(7.4, 4.6), sharex=True,
                                 gridspec_kw=dict(height_ratios=[2.6, 1.0], hspace=0.12))
    x = per.dist_to_tss.to_numpy()

    for h in facts["hills"]["D6_unedited"]["hills"]:
        ax.axvspan(h["start"] - TSS, h["end"] - TSS, color="#FBEFD9", lw=0, zorder=0)
    mark_island(ax)

    ax.plot(x, per.smoothed_D6_unedited, color=BLUE, lw=1.4, zorder=3)
    ax.plot(x, per.smoothed_D6_CRISPRoff, color=ORANGE, lw=1.4, ls=(0, (5, 2)), zorder=3)
    ax.plot(x, per.frac_D6_unedited, "o", ms=2.6, color=BLUE, alpha=0.75, zorder=4)
    ax.plot(x, per.frac_D6_CRISPRoff, "^", ms=2.8, color=ORANGE, alpha=0.75, zorder=4)
    ax.set_ylabel("CpG methylated\n(fraction of reads)")
    ax.set_ylim(-0.03, 1.03)

    for h in facts["hills"]["D6_unedited"]["hills"]:
        if h["n_cpg"] < 3:
            continue
        ax.annotate(f"hill, crest {h['crest_frac']:.0%}",
                    (h["crest_pos"] - TSS, h["crest_frac"]), textcoords="offset points",
                    xytext=(0, 9), ha="center", fontsize=6.8, color="#8A6D1F")

    ax.legend(handles=[
        Line2D([], [], color=BLUE, marker="o", ms=3.4, lw=1.4, label="unedited T cells, day 6"),
        Line2D([], [], color=ORANGE, marker="^", ms=3.6, lw=1.4, ls=(0, (5, 2)),
               label="CRISPRoff T cells, day 6"),
        Rectangle((0, 0), 1, 1, facecolor="#FBEFD9", label="hill (smoothed profile above its median)"),
    ], loc="upper center", ncol=2, frameon=False, bbox_to_anchor=(0.5, 1.30))

    # TF tracks
    rows = [t for t in TRACKS if (sites.track == t[0]).any()]
    for i, (track, col, mk, lab) in enumerate(rows):
        g = sites[sites.track == track]
        y = len(rows) - 1 - i
        ctr = ((g.start0 + g.end) / 2 - TSS).to_numpy()
        if mk == "|":
            bx.vlines(ctr, y - 0.30, y + 0.30, color=col, lw=0.9)
        elif mk == "s":
            bx.plot(ctr, np.full(ctr.size, y), "s", ms=3.0, color=col, mec=INK, mew=0.3)
        elif mk == "x":
            bx.plot(ctr, np.full(ctr.size, y), "x", ms=3.0, color=col, mew=0.8)
        else:
            bx.plot(ctr, np.full(ctr.size, y), "o", ms=3.0, color=col, mec="none", alpha=0.8)
        bx.text(0.004, (y + 0.45) / (len(rows) + 0.6), f"{lab}  ({len(g)})",
                transform=bx.transAxes, fontsize=6.6, color="#404040",
                ha="left", va="bottom",
                bbox=dict(boxstyle="square,pad=0.12", fc="white", ec="none", alpha=0.85))
    bx.set_ylim(-0.6, len(rows) + 0.0)
    bx.set_yticks([])
    bx.axvspan(ISLAND[0] - TSS, ISLAND[1] - TSS, color="#F2F2F2", zorder=0, lw=0)
    bx.axvline(0, color=INK, lw=0.7, ls=(0, (4, 3)), zorder=1)
    bx.set_ylabel("where the\nfactors sit")
    kb(bx)
    fig.savefig(out)
    plt.close(fig)


# --------------------------------------------------------------- figure 8

def _prof(ax, rows, colour, marker, label, ls="-"):
    r = [q for q in rows if q["mean"] is not None]
    if not r:
        return
    m = np.array([q["mid"] for q in r])
    v = np.array([q["mean"] for q in r])
    e = np.array([q["sem"] if q["sem"] is not None else 0.0 for q in r])
    ax.errorbar(m, v, yerr=e, color=colour, marker=marker, ms=3.4, lw=1.3, ls=ls,
                capsize=1.8, elinewidth=0.7, label=label)


def _strip(ax, groups, rng, title, ylab):
    """One column per group: every CpG as a dot, the mean as a wide bar."""
    for i, (lab, vals, col, mk) in enumerate(groups):
        v = np.asarray([x for x in vals if np.isfinite(x)])
        if v.size == 0:
            continue
        jit = rng.uniform(-0.13, 0.13, v.size)
        ax.plot(np.full(v.size, i) + jit, v, mk, ms=3.2, color=col, alpha=0.75,
                mec="none" if mk == "o" else col)
        ax.hlines(v.mean(), i - 0.30, i + 0.30, color=INK, lw=1.6, zorder=5)
        ax.text(i, ax.get_ylim()[0], f"n={v.size}", ha="center", va="bottom",
                fontsize=6.4, color="#595959")
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels([g[0] for g in groups], fontsize=7)
    ax.axhline(0, color=INK, lw=0.7, ls=(0, (4, 3)))
    ax.set_title(title, loc="left", fontsize=8.6)
    ax.set_ylabel(ylab)


def fig_test_cpgs(fp, per, sites, out):
    rng = np.random.default_rng(7)
    isl = per.in_island.to_numpy()
    pos = per.pos_hg38.to_numpy().astype(float)

    def under(track):
        g = sites[sites.track == track]
        h = np.zeros(pos.size, bool)
        for a_, b_ in zip(g.start0, g.end):
            h |= (pos >= a_) & (pos < b_)
        return h

    dn, ub = under("DNase footprint K562"), under("UniBind T-cell")
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.6, 3.2))

    v = fp["fp_D6_unedited"].to_numpy(); w = fp["fp_D6_CRISPRoff"].to_numpy()
    m = ~isl
    ax.set_ylim(min(np.nanmin(v[m]), np.nanmin(w[m])) - 0.06,
                max(np.nanmax(v[m]), np.nanmax(w[m])) + 0.06)
    _strip(ax, [("under a\nfootprint\nunedited", v[m & dn], ORANGE, "^"),
                ("elsewhere\nunedited", v[m & ~dn], GREY, "o"),
                ("under a\nfootprint\nCRISPRoff", w[m & dn], ORANGE, "^"),
                ("elsewhere\nCRISPRoff", w[m & ~dn], GREY, "o")], rng,
           "outside the island: methylation is natural",
           "footprint depth\n(flanks minus this CpG, same molecule)")

    u = fp["fp_D6_CRISPRoff"].to_numpy(); t = fp["fp_D35_CRISPRoff"].to_numpy()
    m = isl
    bx.set_ylim(min(np.nanmin(u[m]), np.nanmin(t[m])) - 0.10,
                max(np.nanmax(u[m]), np.nanmax(t[m])) + 0.10)
    _strip(bx, [("under a\nT-cell site\nday 6", u[m & ub], BLUE, "o"),
                ("elsewhere\nday 6", u[m & ~ub], GREY, "o"),
                ("under a\nT-cell site\nday 35", t[m & ub], BLUE, "o"),
                ("elsewhere\nday 35", t[m & ~ub], GREY, "o")], rng,
           "inside the island: only after CRISPRoff", "")
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)


# --------------------------------------------------------------- figure 9

def fig_footprint_track(fp, sites, out, sample="D6_CRISPRoff"):
    fig, (ax, bx) = plt.subplots(2, 1, figsize=(7.4, 3.8), sharex=True,
                                 gridspec_kw=dict(height_ratios=[2.5, 0.8], hspace=0.12))
    x = fp.dist_to_tss.to_numpy()
    v = fp[f"fp_{sample}"].to_numpy()
    lo = fp[f"fp_lo_{sample}"].to_numpy()
    hi = fp[f"fp_hi_{sample}"].to_numpy()
    sig = (lo > 0) & np.isfinite(v)

    mark_island(ax)
    ax.axhline(0, color=INK, lw=0.7, ls=(0, (4, 3)), zorder=1)
    ax.vlines(x, lo, hi, color=PALE, lw=1.0, zorder=2)
    ax.plot(x[~sig], v[~sig], "o", ms=2.8, color=GREY, zorder=3)
    ax.plot(x[sig], v[sig], "^", ms=3.6, color=ORANGE, mec=INK, mew=0.3, zorder=4)
    ax.set_ylabel("footprint depth\n(flanks minus this CpG)")
    ax.legend(handles=[
        Line2D([], [], color=ORANGE, marker="^", ms=4, ls="none", mec=INK, mew=0.3,
               label="dip holds in 95 % of bootstraps"),
        Line2D([], [], color=GREY, marker="o", ms=3.4, ls="none", label="no dip"),
        Line2D([], [], color=PALE, lw=1.6, label="95 % bootstrap interval"),
    ], loc="upper center", ncol=3, frameon=False, bbox_to_anchor=(0.5, 1.22))

    rows = [t for t in TRACKS[:3] if (sites.track == t[0]).any()]
    for i, (track, col, mk, lab) in enumerate(rows):
        g = sites[sites.track == track]
        y = len(rows) - 1 - i
        ctr = ((g.start0 + g.end) / 2 - TSS).to_numpy()
        bx.plot(ctr, np.full(ctr.size, y), "|" if mk == "|" else mk, ms=3.2,
                color=col, mew=0.9, alpha=0.85)
        bx.text(0.004, (y + 0.42) / len(rows), lab, transform=bx.transAxes,
                fontsize=6.6, color="#404040", ha="left", va="bottom")
    bx.set_ylim(-0.7, len(rows) - 0.1)
    bx.set_yticks([])
    bx.axvspan(ISLAND[0] - TSS, ISLAND[1] - TSS, color="#F2F2F2", zorder=0, lw=0)
    bx.axvline(0, color=INK, lw=0.7, ls=(0, (4, 3)), zorder=1)
    bx.set_ylabel("factors")
    kb(bx)
    fig.savefig(out)
    plt.close(fig)


# -------------------------------------------------------------- figure 10

def fig_tests(en, facts, pt, out, top=12):
    """Left: does protection grow with the amount of methylation there is to
    exclude — the signature a real footprint has to show. Right: factor by factor."""
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(7.6, 3.4),
                                 gridspec_kw=dict(width_ratios=[1.0, 1.25]))
    items_left, ticks = [], {}
    o = en[en.scope == "outside the island (natural methylation)"]
    order = ["D6_unedited", "D35_unedited", "D6_CRISPRoff", "D35_CRISPRoff"]
    for track, col, mk, lab in (("DNase footprint K562", ORANGE, "^", "DNase footprint (K562)"),
                                ("UniBind K562", BLUE, "o", "UniBind motif site (K562)")):
        g = o[o.track == track].set_index("sample").reindex(order).dropna(subset=["diff"])
        if g.empty:
            continue
        xv = [facts["samples"][s_]["outside_methylation"] for s_ in g.index]
        ax.plot(xv, g["diff"], marker=mk, ms=5, lw=1.3, color=col,
                ls="-" if mk == "^" else (0, (5, 2)), label=lab)
        ticks.update({float(x_): s_.replace("_", " ") for x_, s_ in zip(xv, g.index)})
    ax.axhline(0, color=INK, lw=0.7, ls=(0, (4, 3)))
    if ticks:
        ax.set_xticks(sorted(ticks))
        ax.set_xticklabels([f"{ticks[t]}\n{t:.2f}" for t in sorted(ticks)], fontsize=6.6)
    ax.set_xlabel("sample, and how much of it outside the island is methylated")
    ax.set_ylabel("protection\n(under the site minus elsewhere)")
    ax.set_title("the 7 CpGs under a DNase footprint", loc="left", fontsize=8.6)
    ax.legend(frameon=False, fontsize=7, loc="upper left")

    pick = pd.concat([pt.nlargest(top // 2, "fp_D6_CRISPRoff"),
                      pt.nsmallest(top // 2, "fp_D6_CRISPRoff")]
                     ).drop_duplicates(["track", "tf"]).sort_values("fp_D6_CRISPRoff")
    y = np.arange(len(pick))
    cols = [BLUE if r == "UniBind T-cell" else ORANGE for r in pick.track]
    bx.hlines(y, 0, pick.fp_D6_CRISPRoff, color=cols, lw=1.4)
    for i, (yy, r) in enumerate(zip(y, pick.to_dict("records"))):
        mk = "o" if r["track"] == "UniBind T-cell" else "^"
        bx.plot([r["fp_D6_CRISPRoff"]], [yy], mk, ms=4.6, color=cols[i],
                mec=INK, mew=0.3)
    bx.axvline(0, color=INK, lw=0.7, ls=(0, (4, 3)))
    bx.set_yticks(y)
    bx.set_yticklabels([f"{r['tf']}  ({r['n_cpg']})" for r in pick.to_dict("records")],
                       fontsize=7)
    bx.set_xlabel("footprint depth after CRISPRoff\n(flanks minus this CpG)")
    bx.set_title("factor by factor, inside the island", loc="left", fontsize=8.6)
    bx.legend(handles=[
        Line2D([], [], color=BLUE, marker="o", ms=4.4, lw=1.4, label="UniBind T-cell"),
        Line2D([], [], color=ORANGE, marker="^", ms=4.4, lw=1.4, label="ChIP-Atlas T-cell"),
    ], frameon=False, loc="upper left", fontsize=7)
    fig.tight_layout()
    place_labels(fig, ax, items_left)
    fig.savefig(out)
    plt.close(fig)


def _unused_fig_factors(pt, out, top=14):
    fig, ax = plt.subplots(figsize=(7.4, 3.6))
    ax.axhline(0, color=INK, lw=0.7, ls=(0, (4, 3)))
    items = []
    for track, col, mk in (("UniBind T-cell", BLUE, "o"),
                           ("ChIP-Atlas T-cell centre", ORANGE, "^")):
        g = pt[pt.track == track]
        if g.empty:
            continue
        ax.scatter(g.meth_gain_D6, g.fp_D6_CRISPRoff, s=8 + 1.6 * g.n_cpg, marker=mk,
                   facecolor=col, edgecolor=INK, linewidth=0.3, alpha=0.8,
                   label=f"{track} ({len(g)} factors)")
    pick = pd.concat([pt.nlargest(top // 2, "fp_D6_CRISPRoff"),
                      pt.nsmallest(top // 2, "fp_D6_CRISPRoff")]).drop_duplicates(["track", "tf"])
    for r in pick.to_dict("records"):
        col = BLUE if r["track"] == "UniBind T-cell" else ORANGE
        items.append((r["meth_gain_D6"], r["fp_D6_CRISPRoff"], r["tf"], col))
    ax.set_xlabel("methylation CRISPRoff added at this factor's CpGs (day 6)")
    ax.set_ylabel("footprint depth after CRISPRoff\n(flanks minus this CpG)")
    ax.legend(frameon=False, loc="upper left", fontsize=7.4)
    lo, hi = pt.fp_D6_CRISPRoff.min(), pt.fp_D6_CRISPRoff.max()
    pad = 0.28 * (hi - lo + 1e-9)
    ax.set_ylim(lo - pad, hi + pad)
    xlo, xhi = pt.meth_gain_D6.min(), pt.meth_gain_D6.max()
    xpad = 0.12 * (xhi - xlo + 1e-9)
    ax.set_xlim(xlo - xpad, xhi + xpad)
    place_labels(fig, ax, items)
    fig.savefig(out)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default=os.path.join(HERE, "results"))
    ap.add_argument("--out-dir", dest="out", default=os.path.join(HERE, "report", "figures"))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    per = pd.read_csv(f"{a.results}/tcell_per_cpg.tsv", sep="\t")
    fp = pd.read_csv(f"{a.results}/tcell_footprints.tsv", sep="\t")
    sites = pd.read_csv(f"{a.results}/tcell_tf_sites.tsv", sep="\t")
    pt = pd.read_csv(f"{a.results}/tcell_per_tf.tsv", sep="\t")
    facts = json.load(open(f"{a.results}/tcell_facts.json"))

    fig_window(per, sites, facts, f"{a.out}/fig7_tcell_window.png")
    fig_test_cpgs(fp, per, sites, f"{a.out}/fig8_tcell_aggregate.png")
    fig_footprint_track(fp, sites, f"{a.out}/fig9_tcell_footprints.png")
    en = pd.read_csv(f"{a.results}/tcell_enrichment.tsv", sep="\t")
    fig_tests(en, facts, pt, f"{a.out}/fig10_tcell_factors.png")
    print("wrote fig7_tcell_window, fig8_tcell_aggregate, fig9_tcell_footprints, "
          "fig10_tcell_factors ->", a.out)


if __name__ == "__main__":
    main()
