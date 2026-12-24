#!/usr/bin/env python3
"""Zoomed views: where CRISPRoff failed to methylate, and which factors sit there.

Figure 11 is the whole CpG island at once, day 6 above day 35, with every CpG
drawn as a lollipop from its unedited level to its edited one, so the stem is the
methylation CRISPRoff added. The dips are shaded and the factor sites run
underneath at the same scale.

Figure 12 zooms to base resolution on the two dips that matter: the one on the
protospacer, which is dCas9 itself, and the one 60 to 155 bp downstream of it,
which is not. Every binding site in those windows is drawn and named.

Colour: blue is before editing, orange after, as everywhere else on this page;
each also carries its own marker. Grey is for things that are neither.
"""
import argparse, json, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
BLUE, ORANGE, GREY, INK = "#0072B2", "#E69F00", "#8C8C8C", "#1A1A1A"
DIPWASH, TARGETWASH = "#EAF2F8", "#FBE3C8"
TSS = 207321678
PROTO = (207321713, 207321732)

plt.rcParams.update({
    "font.size": 8.5, "axes.labelsize": 9, "axes.titlesize": 9.5,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#4D4D4D", "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": "#4D4D4D", "ytick.color": "#4D4D4D",
    "figure.dpi": 200, "savefig.dpi": 200, "savefig.bbox": "tight",
})

SRC_STYLE = {
    "UniBind T-cell": (BLUE, 0),
    "UniBind K562": ("#56B4E9", 1),
    "meSMiLE panel best site": (GREY, 2),
    "JASPAR motif in a DNase footprint": ("#BFBFBF", 3),
}


def shade(ax, clusters, label=False):
    for r in clusters.to_dict("records"):
        a, b = r["start"] - TSS - 12, r["end"] - TSS + 12
        ax.axvspan(a, b, color=TARGETWASH if r["on_target"] else DIPWASH, lw=0, zorder=0)
        if label:
            ax.text((a + b) / 2, 1.005, f"{r['cluster']}", transform=ax.get_xaxis_transform(),
                    ha="center", va="bottom", fontsize=6.6,
                    color="#9A6B20" if r["on_target"] else "#2B6A99")
    ax.axvspan(PROTO[0] - TSS, PROTO[1] - TSS, facecolor="none", edgecolor="#9A6B20",
               lw=0.8, hatch="////", zorder=1, alpha=0.75)


def lolli(ax, d, day):
    x = d.dist_to_tss.to_numpy()
    lo = d[f"frac_{day}_unedited"].to_numpy()
    hi = d[f"frac_{day}_CRISPRoff"].to_numpy()
    ax.vlines(x, lo, hi, color="#C9C9C9", lw=1.0, zorder=2)
    ax.plot(x, lo, "o", ms=2.6, color=BLUE, zorder=3)
    ax.plot(x, hi, "^", ms=3.2, color=ORANGE, zorder=4)
    ax.set_ylim(-0.03, 1.03)
    ax.set_ylabel(f"{day.replace('D', 'day ')}\nmethylated fraction")


def fig_island(d, clusters, sites, out, lo=-520, hi=420):
    m = (d.dist_to_tss >= lo) & (d.dist_to_tss <= hi)
    dd = d[m]
    fig, (a1, a2, a3) = plt.subplots(
        3, 1, figsize=(9.0, 7.4), sharex=True,
        gridspec_kw=dict(height_ratios=[1.9, 1.9, 3.3], hspace=0.14))
    for ax, day in ((a1, "D6"), (a2, "D35")):
        shade(ax, clusters, label=(ax is a1))
        lolli(ax, dd, day)
        ax.axvline(0, color=INK, lw=0.7, ls=(0, (4, 3)), zorder=1)
    a1.legend(handles=[
        Line2D([], [], color=BLUE, marker="o", ms=3.6, ls="none", label="before editing"),
        Line2D([], [], color=ORANGE, marker="^", ms=3.8, ls="none", label="after CRISPRoff"),
        Rectangle((0, 0), 1, 1, facecolor=TARGETWASH, label="dip on the protospacer"),
        Rectangle((0, 0), 1, 1, facecolor=DIPWASH, label="dip elsewhere"),
    ], loc="upper center", ncol=4, frameon=False, bbox_to_anchor=(0.5, 1.30))

    # the factor sites, and the names of those that fall in a dip
    shade(a3, clusters)
    a3.axvline(0, color=INK, lw=0.7, ls=(0, (4, 3)), zorder=1)
    spans = [(r["start"] - TSS - 12, r["end"] - TSS + 12) for r in clusters.to_dict("records")]
    for src, (col, row) in SRC_STYLE.items():
        g = sites[sites.source == src]
        y = (3 - row) * 1.35
        for r in g.to_dict("records"):
            s0, s1 = r["start0"] - TSS, r["end"] - TSS
            if s1 < lo or s0 > hi:
                continue
            inside = any(s1 > a and s0 < b for a, b in spans)
            a3.add_patch(Rectangle((s0, y - 0.16), max(s1 - s0, 3), 0.32, lw=0,
                                   color=col, alpha=1.0 if inside else 0.35, zorder=3))
        a3.text(lo + 6, y + 0.22, f"{src}  ({len(g)})", fontsize=6.6, color="#404040",
                va="bottom", ha="left",
                bbox=dict(boxstyle="square,pad=0.1", fc="white", ec="none", alpha=0.85))
    # name every UniBind and meSMiLE site that lands in a dip, once per factor per
    # row, and skip a name that would land on one already written
    placed = {}
    for src in ("UniBind T-cell", "UniBind K562", "meSMiLE panel best site"):
        row = SRC_STYLE[src][1]
        y = (3 - row) * 1.35
        g = sites[sites.source == src].copy()
        g["mid"] = (g.start0 + g.end) / 2 - TSS
        g = g.sort_values("mid")
        done, xs = set(), []
        for r in g.to_dict("records"):
            s0, s1 = r["start0"] - TSS, r["end"] - TSS
            if s1 < lo or s0 > hi or not any(s1 > a and s0 < b for a, b in spans):
                continue
            tf = r["tf"].replace("_DBD", "").replace("_FL", "")
            if tf in done or any(abs(r["mid"] - q) < 9 for q in xs):
                continue
            done.add(tf); xs.append(r["mid"])
            a3.annotate(tf, (r["mid"], y - 0.22), fontsize=5.6, rotation=90,
                        ha="center", va="top", color=SRC_STYLE[src][0])
        placed[src] = len(done)

    a3.set_ylim(-0.95, 4.55)
    a3.set_yticks([])
    a3.set_ylabel("binding sites")
    a3.set_xlabel("distance from the CD55 TSS (bp)")
    a3.set_xlim(lo, hi)
    fig.savefig(out)
    plt.close(fig)


def merge_by_tf(g, gap=4):
    """One bar per factor per place. UniBind lists a site once per ChIP dataset,
    so CTCF can appear eight times at the same base and swamp the panel."""
    out = []
    for (tf, src), h in g.groupby(["tf", "source"]):
        h = h.sort_values("start0")
        cur = None
        for r in h.to_dict("records"):
            if cur and r["start0"] <= cur["end"] + gap:
                cur["end"] = max(cur["end"], r["end"])
                cur["n"] += 1
            else:
                if cur:
                    out.append(cur)
                cur = dict(tf=tf, source=src, start0=r["start0"], end=r["end"], n=1)
        if cur:
            out.append(cur)
    return pd.DataFrame(out)


def fig_zoom(d, clusters, sites, out):
    """Base resolution on the protospacer dip and the one downstream of it."""
    panels = [("On the protospacer: dCas9 itself", -10, 95),
              ("Downstream of it, +114 to +208: not the target", 95, 250)]
    fig, axes = plt.subplots(2, 2, figsize=(8.4, 5.6),
                             gridspec_kw=dict(height_ratios=[1.5, 2.3], hspace=0.10,
                                              wspace=0.14))
    for col, (title, lo, hi) in enumerate(panels):
        ax, bx = axes[0][col], axes[1][col]
        dd = d[(d.dist_to_tss >= lo) & (d.dist_to_tss <= hi)]
        shade(ax, clusters)
        x = dd.dist_to_tss.to_numpy()
        w = (hi - lo) / 55
        ax.bar(x - w / 2, dd.gain_D6, width=w, color=ORANGE, label="day 6")
        ax.bar(x + w / 2, dd.gain_D35, width=w, color="#8C5A00", label="day 35")
        mir = np.nanmean(dd.mirror_gain_D6)
        if np.isfinite(mir):
            ax.axhline(mir, color=BLUE, lw=1.1, ls=(0, (5, 2)))
            ax.text(0.985, mir, "same distance, other side of the target",
                    transform=ax.get_yaxis_transform(), color=BLUE, fontsize=6.3,
                    va="center", ha="right",
                    bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none", alpha=0.9))
        ax.set_ylim(0, 1.0)
        ax.set_title(title, loc="left", fontsize=8.6)
        if col == 0:
            ax.set_ylabel("methylation CRISPRoff\nadded (fraction)")
            ax.legend(frameon=False, fontsize=7, loc="upper right", ncol=2)

        shade(bx, clusters)
        g = sites[(sites.end - TSS > lo) & (sites.start0 - TSS < hi)]
        jas = g[g.source == "JASPAR motif in a DNase footprint"]
        g = merge_by_tf(g[g.source != "JASPAR motif in a DNase footprint"])
        g["s0"] = (g.start0 - TSS).clip(lower=lo)
        g["s1"] = (g.end - TSS).clip(upper=hi)
        g = g.sort_values("s0")
        span = hi - lo
        lanes = []                       # right edge, in data units, per lane
        for r in g.to_dict("records"):
            # a bar plus its name to the left of it needs this much room
            need = max(r["s1"] - r["s0"], span * 0.012) + span * 0.115 * len(r["tf"]) / 6
            k = 0
            while k < len(lanes) and lanes[k] > r["s0"] - span * 0.02:
                k += 1
            if k == len(lanes):
                lanes.append(-1e9)
            lanes[k] = r["s0"] + need
            colr = SRC_STYLE[r["source"]][0]
            bx.add_patch(Rectangle((r["s0"], -k - 0.32), max(r["s1"] - r["s0"], span * 0.006),
                                   0.3, lw=0, color=colr, zorder=3))
            bx.text(r["s1"] + span * 0.012, -k - 0.17,
                    r["tf"].replace("_DBD", "").replace("_FL", ""),
                    fontsize=6.3, ha="left", va="center", color=colr, zorder=4)
        bx.set_ylim(-len(lanes) - 0.55, 0.55)
        bx.set_yticks([])
        bx.set_xlabel("distance from the CD55 TSS (bp)")
        if col == 0:
            bx.set_ylabel("binding sites")
        bx.text(0.985, 0.025,
                f"+{jas.tf.nunique()} more factors as a JASPAR motif inside a DNase footprint",
                transform=bx.transAxes, ha="right", va="bottom", fontsize=6.3, color="#707070")
        for q in (ax, bx):
            q.set_xlim(lo, hi)
    fig.legend(handles=[Line2D([], [], color=c, lw=4, label=s)
                        for s, (c, _) in SRC_STYLE.items()
                        if s != "JASPAR motif in a DNase footprint"],
               loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.03),
               fontsize=7.2)
    fig.savefig(out)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default=os.path.join(HERE, "results"))
    ap.add_argument("--out-dir", dest="out", default=os.path.join(HERE, "report", "figures"))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    d = pd.read_csv(f"{a.results}/tcell_dips.tsv", sep="\t")
    clusters = pd.read_csv(f"{a.results}/tcell_dip_clusters.tsv", sep="\t")
    sites = pd.read_csv(f"{a.results}/tcell_dip_annotation.tsv", sep="\t")
    allsites = pd.read_csv(f"{a.results}/tcell_tf_sites.tsv", sep="\t")
    # the annotation table only holds sites inside a dip; for the island figure the
    # rest must be drawn too, pale, or the dips would look special by omission
    full = []
    import importlib.util as il
    sp = il.spec_from_file_location("dips", os.path.join(HERE, "17_tcell_dips.py"))
    mod = il.module_from_spec(sp); sp.loader.exec_module(mod)
    full = mod.site_catalogue()
    fig_island(d, clusters, full, f"{a.out}/fig11_tcell_island_zoom.png")
    fig_zoom(d, clusters, full, f"{a.out}/fig12_tcell_dip_zoom.png")
    print("wrote fig11_tcell_island_zoom, fig12_tcell_dip_zoom ->", a.out)


if __name__ == "__main__":
    main()
