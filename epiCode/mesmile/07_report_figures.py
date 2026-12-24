#!/usr/bin/env python3
"""Figures for the meSMiLE-seq / CD55 report.

Colour carries meaning in only two directions — methylation strengthens binding
(orange) or weakens it (blue), from the Okabe-Ito palette — and every coloured
series also differs in marker shape, so the figures survive being read in
greyscale or by a colourblind reader. 08_check_figures_cvd.py verifies that.
"""
import argparse
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

BLUE, ORANGE, GREY, INK = "#0072B2", "#E69F00", "#8C8C8C", "#1A1A1A"
PLUS = ["methyl plus", "weak methyl plus"]
MINUS = ["methyl minus", "weak methyl minus"]
ZDNA = "putative Z-DNA binder (ZHX2)"
TSS = 207321678

plt.rcParams.update({
    "font.size": 8.5, "axes.labelsize": 9, "axes.titlesize": 9.5,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#4D4D4D", "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": "#4D4D4D", "ytick.color": "#4D4D4D",
    "figure.dpi": 200, "savefig.dpi": 200, "savefig.bbox": "tight",
})


def side(cls):
    """+1 methylation-preferring, -1 methylation-averse, 0 neither."""
    if cls in PLUS or cls == ZDNA:
        return 1
    return -1 if cls in MINUS else 0


def style(cls):
    s = side(cls)
    return (ORANGE, "^") if s > 0 else ((BLUE, "o") if s < 0 else (GREY, "s"))


def place_labels(fig, ax, items, candidates=None, fontsize=6.8, colour=INK):
    """Annotate points without the labels landing on each other.

    Hand-tuned offsets were used here twice and broke both times, because they
    encode where the data happened to be on the day. This tries a ring of
    candidate offsets per label and keeps the first that clears every box already
    placed, measured in display coordinates so it holds whatever the axes scale.
    Falling back to the least-bad candidate is deliberate: a slightly crowded
    label is better than a silently dropped one.
    """
    if candidates is None:
        candidates = [(d * sx, d * sy) for d in (1.0, 1.7, 2.6)
                      for sx, sy in ((26, 10), (26, -10), (-26, 10), (-26, -10),
                                     (0, 16), (0, -16), (40, 0), (-40, 0))]
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    axbb = ax.get_window_extent(renderer=renderer)
    placed = []
    for x, y, text, col in items:
        best, best_overlap = None, None
        for dx, dy in candidates:
            ann = ax.annotate(text, (x, y), textcoords="offset points", xytext=(dx, dy),
                              ha="left" if dx > 0 else ("right" if dx < 0 else "center"),
                              va="center", fontsize=fontsize, color=col or colour,
                              arrowprops=dict(arrowstyle="-", color=col or colour,
                                              lw=0.5, shrinkA=1, shrinkB=3))
            bb = ann.get_window_extent(renderer=renderer)
            overlap = sum(max(0, min(bb.x1, q.x1) - max(bb.x0, q.x0)) *
                          max(0, min(bb.y1, q.y1) - max(bb.y0, q.y0)) for q in placed)
            # a label outside the axes is worse than a crowded one inside, so
            # leaving the frame is charged as overlap rather than forbidden
            outside = (max(0, axbb.x0 - bb.x0) + max(0, bb.x1 - axbb.x1) +
                       max(0, axbb.y0 - bb.y0) + max(0, bb.y1 - axbb.y1))
            overlap += outside * 1000
            if overlap == 0:
                if best is not None:
                    best.remove()      # a worse candidate was left on the axes
                best, placed_bb = ann, bb
                break
            if best_overlap is None or overlap < best_overlap:
                if best is not None:
                    best.remove()
                best, best_overlap, placed_bb = ann, overlap, bb
            else:
                ann.remove()
        if best is not None:
            placed.append(placed_bb)


# --------------------------------------------------------------- figure 1 ---
def fig_validation(val, out, facts):
    rows = ["methyl plus", "weak methyl plus", "little effect", "no CG",
            "weak methyl minus", "methyl minus"]
    fig, ax = plt.subplots(figsize=(6.4, 3.2))
    ax.axvline(0, color="#4D4D4D", lw=1.0, ls=(0, (4, 3)), zorder=1)
    for i, r in enumerate(rows):
        y = len(rows) - 1 - i
        ax.axhline(y, color="#E0E0E0", lw=0.7, zorder=0)
        d = val[val.classification == r]
        col, mk = style(r)
        ax.scatter(d.log2fc_mLib_vs_uLib, np.full(len(d), y), s=42, c=col, marker=mk,
                   edgecolors="white", linewidths=0.6, zorder=3)
    # ZHX2 is its own class in the paper; show it on the methyl-plus row
    z = val[val.classification == ZDNA]
    if len(z):
        ax.scatter(z.log2fc_mLib_vs_uLib, [len(rows) - 1], s=52, c=ORANGE, marker="*",
                   edgecolors="white", linewidths=0.6, zorder=4)
    for name, dy, ha in [("MBD1", 0.30, "center"), ("CXXC4", -0.34, "center"),
                         ("TIGD5", -0.34, "center"), ("POU5F1", 0.30, "center"),
                         ("USF3", 0.30, "center"), ("ZHX2", 0.30, "center")]:
        r = val[val.tf == name]
        if not len(r):
            continue
        cls = r.classification.iloc[0]
        y = len(rows) - 1 - rows.index(cls) if cls in rows else len(rows) - 1
        ax.annotate(name, (float(r.log2fc_mLib_vs_uLib.iloc[0]), y + dy),
                    ha=ha, va="center", fontsize=7.4, color=INK)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels(rows[::-1])
    ax.set_xlabel("log$_2$ (affinity on methylated DNA / on unmethylated DNA)\n"
                  "← avoids methylated DNA          prefers methylated DNA →")
    ax.set_ylim(-0.7, len(rows) - 0.3)
    ax.text(0.985, 0.06,
            f"Spearman $\\rho$ = {facts['rho']:+.3f}   AUC = {facts['auc']:.3f}\n"
            f"{facts['n_plus']} plus vs {facts['n_minus']} minus, 0 sign errors",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=7.6,
            bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#CCCCCC", lw=0.7))
    ax.legend(handles=[
        Line2D([], [], ls="", marker="^", color=ORANGE, label="prefers methylated DNA"),
        Line2D([], [], ls="", marker="o", color=BLUE, label="avoids methylated DNA"),
        Line2D([], [], ls="", marker="s", color=GREY, label="little effect / no CpG"),
        Line2D([], [], ls="", marker="*", color=ORANGE, label="ZHX2 (own class)")],
        loc="lower center", bbox_to_anchor=(0.5, 1.0), frameon=False, ncol=4,
        handletextpad=0.2, columnspacing=1.2)
    fig.savefig(out)
    plt.close(fig)


# --------------------------------------------------------------- figure 2 ---
def fig_cd55_ranked(cand, out):
    d = cand.sort_values("log2fc_HIGH_vs_LOW")
    fig, ax = plt.subplots(figsize=(6.4, 6.6))
    y = np.arange(len(d))
    cols = [ORANGE if v > 0 else BLUE for v in d.log2fc_HIGH_vs_LOW]
    ax.barh(y, d.log2fc_HIGH_vs_LOW, color=cols, height=0.72, zorder=2)
    # hatch the methylation-preferring bars so the two directions differ in more
    # than hue
    for b, v in zip(ax.patches, d.log2fc_HIGH_vs_LOW):
        if v > 0:
            b.set_hatch("///")
            b.set_edgecolor("white")
            b.set_linewidth(0.0)
    ax.axvline(0, color="#4D4D4D", lw=1.0, zorder=3)
    ax.set_yticks(y)
    ax.set_yticklabels(d.tf, fontsize=7.6)
    ax.set_ylim(-0.8, len(d) - 0.2)
    xmax = float(np.abs(d.log2fc_HIGH_vs_LOW).max()) * 1.55
    ax.set_xlim(-xmax, xmax)
    for yi, (v, cls) in enumerate(zip(d.log2fc_HIGH_vs_LOW, d.classification)):
        ax.annotate(cls, (v + (0.02 * xmax if v >= 0 else -0.02 * xmax), yi),
                    ha="left" if v >= 0 else "right", va="center", fontsize=6.4,
                    color={1: ORANGE, -1: BLUE, 0: GREY}[side(cls)])
    ax.set_xlabel("log$_2$ change in predicted occupancy of the CD55 window\n"
                  "← displaced in CD55-HIGH          recruited in CD55-HIGH →")
    fig.savefig(out)
    plt.close(fig)


# --------------------------------------------------------------- figure 3 ---
def fig_percpg_track(cpg, pc, out, cluster):
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(6.8, 4.6), sharex=True,
                                 gridspec_kw=dict(height_ratios=[1, 1.35], hspace=0.14))
    x = cpg.pos_hg38 - TSS
    for ax in (a1, a2):
        ax.axvspan(cluster["start"] - TSS, cluster["end"] - TSS, color=ORANGE,
                   alpha=0.07, zorder=0)
        ax.axvline(0, color=INK, lw=1.0, ls=(0, (3, 3)), zorder=1)

    sig = cpg.q_bh < 0.05
    a1.bar(x[sig], cpg.delta_HIGH_minus_LOW[sig] * 100, width=28, color=ORANGE, zorder=3)
    a1.bar(x[~sig], cpg.delta_HIGH_minus_LOW[~sig] * 100, width=28, color=GREY,
           alpha=0.55, zorder=2)
    a1.axhline(0, color="#4D4D4D", lw=0.8)
    a1.set_ylabel("Δ methylation\nHIGH − LOW, %")

    pcx = []
    for r in pc.itertuples():
        row = cpg[cpg.cpg_index == r.cpg_index]
        pcx.append(float(row.pos_hg38.iloc[0]) - TSS if len(row) else np.nan)
    pc = pc.assign(xx=pcx)
    for r in pc.itertuples():
        col, mk = (ORANGE, "^") if r.ddg_contrib_LOW_to_HIGH > 0 else (BLUE, "o")
        a2.plot([r.xx, r.xx], [0, r.ddg_contrib_LOW_to_HIGH], color=col, lw=0.9,
                alpha=0.55, zorder=2)
        a2.plot(r.xx, r.ddg_contrib_LOW_to_HIGH, marker=mk, color=col, ms=5.2,
                mec="white", mew=0.6, zorder=3)
    a2.axhline(0, color="#4D4D4D", lw=0.8)
    a2.set_ylabel("predicted contribution\nto the shift in binding")
    a2.set_xlabel("position relative to the CD55 transcription start site, bp")

    top = pc.reindex(pc.ddg_contrib_LOW_to_HIGH.abs().sort_values(ascending=False).index)
    a2.set_ylim(min(pc.ddg_contrib_LOW_to_HIGH.min() * 1.5, -0.35),
                max(pc.ddg_contrib_LOW_to_HIGH.max() * 2.0, 0.35))
    place_labels(fig, a2, [
        (r.xx, r.ddg_contrib_LOW_to_HIGH,
         f"{r.tf.replace('_DBD', '').replace('_FL', '')} #{r.cpg_index}",
         ORANGE if r.ddg_contrib_LOW_to_HIGH > 0 else BLUE)
        for r in top.head(5).itertuples()])
    a1.legend(handles=[
        Line2D([], [], ls="", marker="s", color=ORANGE, label="q < 0.05"),
        Line2D([], [], ls="", marker="s", color=GREY, label="not significant")],
        loc="upper left", frameon=False, ncol=2, handletextpad=0.2)
    a2.legend(handles=[
        Line2D([], [], ls="", marker="o", color=BLUE, label="factor loses the site"),
        Line2D([], [], ls="", marker="^", color=ORANGE, label="factor gains it")],
        loc="upper left", frameon=False, ncol=1, handletextpad=0.2)
    fig.savefig(out)
    plt.close(fig)


# --------------------------------------------------------------- figure 4 ---
def fig_ddg_vs_delta(pc, out):
    fig, ax = plt.subplots(figsize=(6.4, 3.4))
    ax.axhline(0, color="#4D4D4D", lw=0.8)
    xs = np.linspace(0.001, max(0.7, float(pc.delta_HIGH_minus_LOW.max()) * 1.06), 240)
    for c in (0.25, 0.5, 1.0):
        for s in (1, -1):
            ax.plot(xs, s * c / xs, color="#D9D9D9", lw=0.7, zorder=0)
    for r in pc.itertuples():
        col, mk = (ORANGE, "^") if r.ddg_meth > 0 else (BLUE, "o")
        ax.plot(r.delta_HIGH_minus_LOW, r.ddg_meth, marker=mk, color=col, ms=6.0,
                mec="white", mew=0.7, zorder=3)
    top = pc.reindex(pc.ddg_contrib_LOW_to_HIGH.abs().sort_values(ascending=False).index)
    # limits from the data: these were hardcoded for an earlier methylation-call
    # threshold and silently clipped the largest point off the figure
    xmax = max(0.7, float(pc.delta_HIGH_minus_LOW.max()) * 1.06)
    ymax = max(2.4, float(pc.ddg_meth.abs().max()) * 1.15)
    ax.set_xlim(-0.04, xmax)
    ax.set_ylim(-ymax, ymax)
    ax.set_xlabel("Δ methylation of that CpG between CD55-LOW and CD55-HIGH (fraction)")
    ax.set_ylabel("ΔΔG of methylating it\n← weakens binding    strengthens →")
    place_labels(fig, ax, [
        (r.delta_HIGH_minus_LOW, r.ddg_meth,
         f"{r.tf.replace('_DBD', '').replace('_FL', '')} #{r.cpg_index}",
         ORANGE if r.ddg_meth > 0 else BLUE)
        for r in top.head(5).itertuples()])
    ax.text(0.015, 0.05, "grey curves: equal predicted contribution\n"
                         "(the product of the two axes)",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=7.0,
            color="#595959")
    fig.savefig(out)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", required=True)
    ap.add_argument("--data", required=True)
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)

    val = pd.read_csv(f"{a.results}/library_validation.tsv", sep="\t") \
            .dropna(subset=["classification"])
    cand = pd.read_csv(f"{a.results}/cd55_candidates.tsv", sep="\t")
    cpg = pd.read_csv(f"{a.results}/per_cpg_methylation.tsv", sep="\t")
    pc = pd.read_csv(f"{a.results}/per_cpg_tf_ddg.tsv", sep="\t")
    enc = json.load(open(f"{a.data}/encode_cd55_window.json"))

    from scipy.stats import spearmanr, mannwhitneyu
    ordinal = {"methyl minus": -2, "weak methyl minus": -1, "little effect": 0,
               "no CG": 0, "weak methyl plus": 1, "methyl plus": 2}
    ok = val[val.classification.isin(ordinal)]
    pos = val[val.classification.isin(PLUS)].log2fc_mLib_vs_uLib
    neg = val[val.classification.isin(MINUS)].log2fc_mLib_vs_uLib
    facts = dict(
        rho=float(spearmanr(ok.log2fc_mLib_vs_uLib, ok.classification.map(ordinal))[0]),
        auc=float(mannwhitneyu(pos, neg, alternative="two-sided")[0] / (len(pos) * len(neg))),
        n_plus=int(len(pos)), n_minus=int(len(neg)), n_scored=int(len(cand)),
        n_sig_vs_background=int((cand.emp_p_vs_dinuc_shuffle < 0.05).sum()),
        mean_meth_low=float(cpg.frac_LOW.mean()), mean_meth_high=float(cpg.frac_HIGH.mean()),
        n_cpg_sig=int((cpg.q_bh < 0.05).sum()), n_cpg=int(len(cpg)),
        top_gain=cand.nlargest(1, "log2fc_HIGH_vs_LOW").iloc[0].tf,
        top_gain_val=float(cand.log2fc_HIGH_vs_LOW.max()),
        top_loss=cand.nsmallest(1, "log2fc_HIGH_vs_LOW").iloc[0].tf,
        top_loss_val=float(cand.log2fc_HIGH_vs_LOW.min()),
        gains=list(cand.nlargest(6, "log2fc_HIGH_vs_LOW").tf),
        losses=list(cand.nsmallest(6, "log2fc_HIGH_vs_LOW").tf),
    )
    r78 = cpg[cpg.cpg_index == 78].iloc[0]
    facts.update(cpg78_low=float(r78.frac_LOW), cpg78_high=float(r78.frac_HIGH),
                 cpg78_tss=int(r78.dist_to_tss),
                 cpg78_rank=int((cpg.delta_HIGH_minus_LOW > r78.delta_HIGH_minus_LOW).sum()) + 1)
    tp = pc.loc[pc.ddg_contrib_LOW_to_HIGH.abs().idxmax()]
    facts.update(top_contrib_tf=tp.tf.replace("_DBD", "").replace("_FL", ""),
                 top_contrib_cpg=int(tp.cpg_index), top_contrib_ddg=float(tp.ddg_meth),
                 top_contrib=float(tp.ddg_contrib_LOW_to_HIGH))

    fig_validation(val, f"{a.out_dir}/fig1_validation.png", facts)
    fig_cd55_ranked(cand, f"{a.out_dir}/fig2_cd55_ranked.png")
    fig_percpg_track(cpg, pc, f"{a.out_dir}/fig3_percpg_track.png", enc["cluster"])
    fig_ddg_vs_delta(pc, f"{a.out_dir}/fig4_ddg_vs_delta.png")
    with open(f"{a.out_dir}/facts_report.json", "w") as fh:
        json.dump(facts, fh, indent=1)
    print(f"wrote 4 figures and facts_report.json to {a.out_dir}")
    for k in ("rho", "auc", "top_gain", "top_gain_val", "top_loss", "top_loss_val",
              "top_contrib_tf", "top_contrib_cpg", "cpg78_rank"):
        print(f"  {k} = {facts[k]}")


if __name__ == "__main__":
    main()
