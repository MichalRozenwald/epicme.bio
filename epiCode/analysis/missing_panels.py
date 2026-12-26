#!/usr/bin/env python3
"""The panels the figure plan had left as blue placeholder boxes.

Four slots in Michal's seven-figure plan carried a blue box and no artwork. This
module draws all four, and draws each one from data already in the project rather
than from a drawing of the design:

    fig4a_design.png          Fig 4A    what was measured when, on how many
                                        molecules, and in which donor
    fig4f_replicates.png      Fig 4F    Day 35 CRISPRoff replicate 1 against
                                        replicate 2B, four ways
    fig5n_editors.png         Fig 5N    CRISPRoff and ZFPoff to scale on the
                                        promoter, and each sparing its own site
    fig11n_motif_vs_chip.png  Fig 11N-P the negative example her draft asked for:
                                        a motif match is not occupancy

Two of the four were called undrawable in the draft and are not:

  * Fig 4F was marked "no artwork, no analysis on disk: only replica_1 was
    sequenced". Both Day 35 CRISPRoff libraries have been processed since
    (epiCausality .../day_35/croff/replica_1 and replica_2b) and rep1_vs_rep2.py
    has compared them at four levels. That comparison is what this panel draws.
  * The Fig 5 editor outline was marked as needing "the two constructs' actual
    domain composition and lengths, which are not in this repository". The domain
    ORDER is in the repository - it is printed on Michal's own panels and recorded
    in manuscript/figures_experimental/PROVENANCE.md - and the part that decides
    the biology, the geometry on the DNA, is measured here. So the panel draws the
    DNA side to scale and the protein side as ordered domains only, saying which
    is which. No box width on the cassette row is a claim about a length.

Conventions are manuscript_figures.py's, imported from it: Red Hat Text, blue for
low methylation or unedited, orange for high or edited, nothing carried by a third
hue. Red Hat Text has no glyph for Delta, >=, -> or rho, so those are words.

Run:  ~/miniconda3/envs/cd55mo/bin/python missing_panels.py
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from manuscript_figures import (BLUE, ORANGE, INK, MUT, GRID, TSS, PROTO, PAM, ZFP,
                               OUT, style, save, reference, load, bh)

HERE = Path(__file__).resolve().parent
EO = HERE / "data" / "emseq_ont"
TFK562 = Path.home() / "code/cd55-multiomics/data/tfk562"

FACTS: dict = {}


def facts(name: str) -> dict:
    return json.loads((EO / name).read_text(encoding="utf-8"))


# --------------------------------------------------------------- Figure 4A
def fig4a_design(plt):
    """Fig 4A: the design, carrying its own depth and its own confound.

    The source draft's panel was a blue box reading 'Schematic of experiment'.
    A schematic that only repeats the Methods is decoration, so this one is
    drawn on a real day axis and carries the three things a reader of Fig 4
    needs and cannot get from the other panels: which assay ran on which day,
    how many molecules stand behind each nanopore point, and the fact that the
    Day 6 timepoint is a different donor from Days 28 and 35.

    Nanopore is drawn at Days 6, 28 and 35 only. The Results text said "Days 0,
    6, 28 and 35"; there is no Day 0 nanopore dataset in epiEditData, so the
    text is wrong and the figure is not drawn to match it.
    """
    D = facts("facts_days_thresholds.json")["days"]
    ont = {6: (D["day6"]["control 0.7"]["n_molecules"], D["day6"]["CRISPRoff 0.7"]["n_molecules"]),
           28: (D["day28"]["control 0.7"]["n_molecules"], D["day28"]["CRISPRoff 0.7"]["n_molecules"]),
           35: (D["day35"]["control 0.7"]["n_molecules"], D["day35"]["CRISPRoff 0.7"]["n_molecules"])}
    rep2 = D["day35"]["CRISPRoff_rep2b 0.7"]["n_molecules"]
    flow = [6, 11, 14, 19, 19, 35]
    flow_lab = ["6", "11", "14", "19\nbefore", "19\nafter", "35"]

    fig = plt.figure(figsize=(11.6, 5.4))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.15, 1.0], hspace=0.30)
    axd = fig.add_subplot(gs[0])      # the design rows
    axn = fig.add_subplot(gs[1], sharex=axd)   # depth behind the nanopore points

    # --- donor spans first, so everything else sits on top of them
    for x0, x1, col in ((3.6, 8.6, BLUE), (25.4, 38.6, ORANGE)):
        axd.axvspan(x0, x1, color=col, alpha=0.09, lw=0)
        axn.axvspan(x0, x1, color=col, alpha=0.09, lw=0)
    axd.text(6.1, 5.72, "donor 1", ha="center", fontsize=7.8, color=BLUE, fontweight="bold")
    axd.text(32.0, 5.72, "donor 2", ha="center", fontsize=7.8, color=ORANGE, fontweight="bold")
    axd.text(17.0, 5.72, "two genomes, not one time course", ha="center", fontsize=7.4,
             color=MUT, style="italic")

    rows = {"electroporation": 4.6, "restimulation": 3.4, "flow cytometry": 2.2,
            "nanopore (nCATS)": 1.0, "EM-seq amplicon": -0.2}
    for lab, y in rows.items():
        axd.axhline(y, color=GRID, lw=0.8, zorder=0)
        axd.text(-5.0, y, lab, ha="right", va="center", fontsize=8.0, color=INK)

    axd.plot([0], [rows["electroporation"]], marker="v", ms=9, color=INK, zorder=5)
    axd.text(1.4, rows["electroporation"] + 0.30, "one delivery, Day 0", fontsize=7.4, color=INK)

    axd.plot([19], [rows["restimulation"]], marker="o", ms=7, mfc="white", mec=INK, mew=1.2,
             zorder=5)
    axd.text(19, rows["restimulation"] + 0.30, "two rounds; the flow panel brackets one of them "
             "at Day 19  [confirm the second date]", fontsize=7.0, color=MUT, ha="center")

    for d, lab in zip(flow, flow_lab):
        off = -1.1 if lab.endswith("before") else (1.1 if lab.endswith("after") else 0.0)
        axd.plot([d + off], [rows["flow cytometry"]], marker="s", ms=6, color=MUT, zorder=5)
        axd.text(d + off, rows["flow cytometry"] + 0.26, lab.replace("\n", " "), ha="center",
                 va="bottom", fontsize=6.9, color=MUT)

    for d in ont:
        axd.plot([d], [rows["nanopore (nCATS)"]], marker="D", ms=7, color=INK, zorder=5)
    axd.plot([35], [rows["EM-seq amplicon"]], marker="D", ms=7, color=INK, zorder=5)
    axd.text(35, rows["EM-seq amplicon"] + 0.26, "Day 35 only", fontsize=7.0, color=MUT,
             va="bottom", ha="center")

    axd.set_ylim(-0.95, 6.15)
    axd.set_yticks([])
    axd.set_title("A   What was measured, when, and in whom")
    axd.grid(False)
    for sp in ("left", "bottom"):
        axd.spines[sp].set_visible(False)
    axd.tick_params(axis="x", length=0, labelbottom=False)

    # --- depth behind each nanopore timepoint
    w = 1.5
    for i, (d, (un, cr)) in enumerate(sorted(ont.items())):
        axn.bar(d - w / 2, un, width=w, color=BLUE, label="unedited" if i == 0 else None)
        axn.bar(d + w / 2, cr, width=w, color=ORANGE, label="CRISPRoff" if i == 0 else None)
        axn.text(d - w / 2, un, f"{un:,}", ha="center", va="bottom", fontsize=6.9, color=INK)
        axn.text(d + w / 2, cr, f"{cr:,}", ha="center", va="bottom", fontsize=6.9, color=INK)
    axn.bar(35 + 1.7 * w, rep2, width=w, color=ORANGE, alpha=0.45, hatch="///", edgecolor="white")
    axn.text(35 + 1.7 * w, rep2, f"{rep2:,}", ha="center", va="bottom", fontsize=6.9, color=INK)
    axn.annotate("second Day 35\nlibrary (Fig 4F)", xy=(35 + 1.7 * w, rep2 * 0.8),
                 xytext=(31.0, 2600), fontsize=6.8, color=MUT, ha="center",
                 arrowprops=dict(arrowstyle="-", color=MUT, lw=0.8))
    axn.annotate("12 edited molecules:\nlevels only, no effect size",
                 xy=(28 + w / 2, ont[28][1]), xytext=(18.5, 150), fontsize=7.0, color=MUT,
                 arrowprops=dict(arrowstyle="-", color=MUT, lw=0.8))
    axn.set_yscale("log")
    axn.set_ylim(6, 20000)
    axn.set_ylabel("molecules sequenced\n(log scale)")
    axn.set_xlabel("days after electroporation")
    axn.set_xlim(-6.5, 41)
    axn.set_xticks([0, 6, 11, 14, 19, 28, 35])
    axn.set_title("     The depth behind each nanopore point")
    axn.legend(fontsize=7.2, loc="upper left", ncol=2)

    FACTS["fig4a_design"] = {
        "flow_days": [6, 11, 14, "19 before restimulation", "19 after restimulation", 35],
        "nanopore_days": [6, 28, 35], "emseq_days": [35],
        "molecules": {str(d): {"unedited": u, "CRISPRoff": c} for d, (u, c) in ont.items()},
        "day35_CRISPRoff_replicate_2b_molecules": rep2,
        "donors": {"day6": "donor 1", "day28": "donor 2", "day35": "donor 2"},
        "note": ("no Day 0 nanopore dataset exists in epiEditData; the Results text that named "
                 "Days 0, 6, 28 and 35 was wrong")}
    save(fig, "fig4a_design")


# --------------------------------------------------------------- Figure 4F
def fig4f_replicates(plt):
    """Fig 4F: the replicate comparison the plan asked for and the draft called impossible.

    Four levels, left to right: the two profiles over the window, the same data
    as a scatter, the agreement as a Bland-Altman plot, and where this pair sits
    on the project's own ladder of variation. The last panel is what makes the
    first three interpretable: a 2 pp median gap between two libraries is only
    meaningful against the 14 pp that two statistics on the same reads produce.
    """
    R = facts("facts_rep1_vs_rep2.json")
    L = facts("facts_replicates_deep.json")["ladder"]
    per = pd.read_csv(EO / "rep1_vs_rep2_per_cpg.csv")
    p07 = R["per_cpg"]["0.7"]
    x, y = per["rep1_0.7"].to_numpy(), per["rep2_0.7"].to_numpy()
    rel = per["rel_to_TSS"].to_numpy()

    fig = plt.figure(figsize=(12.4, 3.7))
    gs = fig.add_gridspec(1, 4, width_ratios=[2.5, 1.5, 1.5, 1.9], wspace=0.46)
    axp, axs, axb, axl = (fig.add_subplot(gs[0, i]) for i in range(4))

    # profiles
    axp.axvspan(PROTO[0] - TSS, PAM[1] - TSS, color=MUT, alpha=0.18, lw=0)
    axp.plot(rel, x, "-", lw=1.3, color=ORANGE,
             label=f"replicate 1  ({R['reads']['rep1']['n_reads']} reads)")
    axp.plot(rel, y, lw=1.3, color=INK, ls=(0, (4, 2)),
             label=f"replicate 2B  ({R['reads']['rep2']['n_reads']} reads)")
    axp.set_xlabel("bp relative to the TSS")
    axp.set_ylabel("methylation (%)\ncounted calls, threshold 0.7")
    axp.set_ylim(0, 102)
    axp.set_title("F   One donor, one day, two libraries")
    axp.legend(fontsize=7.0, loc="lower left", ncol=2,
               bbox_to_anchor=(0.0, -0.02))
    axp.text(0.985, 0.965, "grey band: protospacer and PAM", transform=axp.transAxes,
             ha="right", va="top", fontsize=6.8, color=MUT)

    # scatter
    axs.plot([0, 100], [0, 100], color=MUT, lw=0.9, ls=(0, (4, 3)), zorder=1)
    axs.scatter(x, y, s=16, color=ORANGE, edgecolor="white", linewidth=0.4, zorder=3)
    axs.set_xlim(0, 102)
    axs.set_ylim(0, 102)
    axs.set_box_aspect(1)
    axs.set_xlabel("replicate 1 (%)")
    axs.set_ylabel("replicate 2B (%)")
    axs.set_title("Per CpG")
    axs.text(0.05, 0.97, f"r = {p07['pearson_r']:.3f}\n{p07['n']} CpGs\n"
                         f"{p07['n_cpgs_over_10pp']} differ by\nover 10 points",
             transform=axs.transAxes, va="top", fontsize=7.2, color=INK)

    # Bland-Altman
    mean, diff = (x + y) / 2, y - x
    lo, hi = p07["loa_pp"]
    axb.axhline(0, color=MUT, lw=0.9)
    axb.axhline(p07["mean_diff_pp"], color=ORANGE, lw=1.2)
    for b in (lo, hi):
        axb.axhline(b, color=INK, lw=0.9, ls=(0, (4, 3)))
    axb.scatter(mean, diff, s=16, color=ORANGE, edgecolor="white", linewidth=0.4, zorder=3)
    axb.set_xlabel("mean of the two (%)")
    axb.set_ylabel("replicate 2B minus replicate 1\n(percentage points)")
    axb.set_title("Agreement")
    axb.set_box_aspect(1)
    axb.set_ylim(min(diff.min(), lo) - 3.0, max(diff.max(), hi) + 16.0)
    axb.text(0.04, 0.97, f"bias {p07['mean_diff_pp']:+.1f} pp\n"
                         f"limits {lo:.0f} to {hi:+.0f} pp\nFisher with BH: "
                         f"{R['fisher_rep1_vs_rep2'].get('n_significant_q05', 0)} of {p07['n']}\n"
                         f"CpGs differ",
             transform=axb.transAxes, va="top", fontsize=7.2, color=INK)

    # the ladder
    order = ["one library, two slices", "one tube, two EM-seq runs", "two CRISPRoff libraries",
             "two cultures, one donor", "two chemistries", "same reads, two statistics",
             "same reads, two thresholds"]
    short = ["one library,\ntwo slices", "one tube,\ntwo EM-seq runs", "two CRISPRoff\nlibraries",
             "two cultures,\none donor", "two\nchemistries", "same reads,\ntwo statistics",
             "same reads,\ntwo thresholds"]
    vals = [L[k]["median_pp"] for k in order]
    cols = [ORANGE if k == "two CRISPRoff libraries" else MUT for k in order]
    axl.barh(range(len(vals)), vals, color=cols, height=0.68)
    axl.set_yticks(range(len(vals)))
    axl.set_yticklabels(short, fontsize=6.8)
    axl.invert_yaxis()
    axl.set_xlabel("median difference per CpG\n(percentage points)")
    axl.set_title("This pair, against everything else")
    for i, v in enumerate(vals):
        axl.text(v + 0.35, i, f"{v:.1f}", va="center", fontsize=6.9, color=INK)
    axl.set_xlim(0, max(vals) * 1.22)

    FACTS["fig4f_replicates"] = {
        "design": R["design"], "per_cpg_0.7": p07,
        "reads": {k: {"n_reads": v["n_reads"],
                      "pct_covering_over_90pct_of_roi": v["pct_reads_covering_over_90pct_of_roi"]}
                  for k, v in R["reads"].items()},
        "molecules": R["molecules"], "ladder_median_pp": dict(zip(order, vals))}
    save(fig, "fig4f_replicates")


# --------------------------------------------------------------- Figure 5N
def fig5n_editors(plt, ref):
    """Fig 5N: the two editors to scale, and the control that the draft never showed.

    The plan's placeholder read 'Experiment outline'. The informative version of
    that outline is the geometry, because the geometry is what the data turned
    out to test: CRISPRoff and ZFPoff carry the same effectors to overlapping
    sites, and each one leaves its OWN site unmethylated while methylating the
    other's. That is the control which rules out sequence and basecalling as the
    cause of the footprint dip, and it is not in the draft at all.

    Scale. The DNA row is to scale in base pairs. The two protein blobs are drawn
    to scale against the DNA, converting the dimensions the Results already quote
    - about 10 nm for a dCas9 ribonucleoprotein, about 3.8 nm for a zinc-finger
    protein - at 0.34 nm per base pair of B-form DNA. The cassette row below is
    domain ORDER only, as printed on Michal's own panels; its box widths are not
    lengths and are drawn equal, except the DNA-binding module, which keeps the
    same scale as the blob above it.
    """
    Z = facts("facts_emseq_ont.json")["zfpoff"]
    per = pd.DataFrame(Z["per_cpg_gain_71_80"])
    NM_PER_BP = 0.34
    DCAS9_NM, ZFP_NM = 10.0, 3.8

    fig = plt.figure(figsize=(11.6, 6.2))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1.0], width_ratios=[1.6, 1.0],
                          hspace=0.42, wspace=0.28)
    axg = fig.add_subplot(gs[0, :])       # geometry on the DNA
    axc = fig.add_subplot(gs[1, 0])       # the measured mutual sparing
    axd = fig.add_subplot(gs[1, 1])       # the domain cassettes

    # ---- geometry
    lo, hi = 10, 70
    cp = per[(per.rel_to_TSS >= lo - 12) & (per.rel_to_TSS <= hi + 6)]
    axg.axhline(0, color=INK, lw=2.2, solid_capstyle="butt")
    axg.text(lo - 11.0, 0.14, "CD55 promoter, plus strand", fontsize=7.2, color=MUT)

    for x0, x1, lab, y, col in (
            (ZFP[0] - TSS, ZFP[1] - TSS, "ZFPoff target, +29 to +48 (20 bp)", -0.45, INK),
            (PROTO[0] - TSS, PROTO[1] - TSS, "CRISPRoff protospacer, +35 to +54 (20 bp)",
             -0.95, ORANGE)):
        axg.plot([x0, x1], [y, y], lw=6.0, color=col, solid_capstyle="butt", alpha=0.85)
        lx = (PAM[1] - TSS + 4.0) if col is ORANGE else (x1 + 2.0)
        axg.text(lx, y, lab, ha="left", va="center", fontsize=7.2, color=col)
    axg.plot([PAM[0] - TSS, PAM[1] - TSS], [-0.95, -0.95], lw=6.0, color=BLUE,
             solid_capstyle="butt")
    axg.text((PAM[0] + PAM[1]) / 2 - TSS, -1.14, "PAM", ha="center", va="top", fontsize=7.0,
             color=BLUE)
    overlap = min(ZFP[1], PROTO[1]) - max(ZFP[0], PROTO[0]) + 1
    axg.annotate(f"{overlap} of 20 bp shared",
                 xy=((max(ZFP[0], PROTO[0]) + min(ZFP[1], PROTO[1])) / 2 - TSS, -0.70),
                 ha="center", va="center", fontsize=7.0, color=MUT)

    for _, r in cp.iterrows():
        axg.plot([r.rel_to_TSS, r.rel_to_TSS], [0, 0.30], lw=1.1, color=MUT)
        axg.plot([r.rel_to_TSS], [0.30], marker="o", ms=4.6, color=MUT, mec="white", mew=0.5)
        axg.text(r.rel_to_TSS, 0.38, f"{int(r.cpg_index)}", ha="center", fontsize=6.4, color=MUT)
    axg.text(lo - 11.0, 0.40, "CpG", fontsize=7.0, color=MUT)

    for nm, centre, col, name in ((DCAS9_NM, (PROTO[0] + PROTO[1]) / 2 - TSS, ORANGE,
                                  "dCas9 RNP\nabout 10 nm"),
                                 (ZFP_NM, (ZFP[0] + ZFP[1]) / 2 - TSS, INK,
                                  "zinc finger\nabout 3.8 nm")):
        half = nm / NM_PER_BP / 2
        yc = 1.35 if col == ORANGE else 0.80
        from matplotlib.patches import Ellipse
        axg.add_patch(Ellipse((centre, yc), width=2 * half, height=0.52, facecolor=col,
                              alpha=0.30, edgecolor=col, lw=1.0))
        axg.text(centre, yc, name, ha="center", va="center", fontsize=7.0, color=INK)
    axg.set_xlim(lo - 12, hi + 34)
    axg.set_ylim(-1.55, 1.80)
    axg.set_yticks([])
    axg.set_xlabel("bp relative to the TSS")
    axg.set_title("N   The two editors on the same promoter, drawn to scale")
    axg.grid(False)
    for s in ("left",):
        axg.spines[s].set_visible(False)

    # ---- the measured consequence
    idx = np.arange(len(per))
    w = 0.38
    axc.bar(idx - w / 2, per.crisproff_gain_pp, width=w, color=ORANGE, label="CRISPRoff")
    axc.bar(idx + w / 2, per.zfpoff_gain_pp, width=w, color=INK, alpha=0.75, label="ZFPoff")
    for i, r in per.reset_index().iterrows():
        if r.in_crisproff_footprint:
            axc.text(i - w / 2, r.crisproff_gain_pp + 2.5, "C", ha="center", fontsize=6.6,
                     color=ORANGE, fontweight="bold")
        if r.in_zfp_target:
            axc.text(i + w / 2, r.zfpoff_gain_pp + 2.5, "Z", ha="center", fontsize=6.6,
                     color=INK, fontweight="bold")
    axc.set_xticks(idx)
    axc.set_xticklabels([f"{int(r.cpg_index)}\n{int(r.rel_to_TSS):+d}"
                         for _, r in per.iterrows()], fontsize=6.6)
    axc.set_xlabel("CpG index, and bp from the TSS")
    axc.set_ylabel("methylation gained over control\n(percentage points, EM-seq)")
    axc.set_ylim(0, 178)
    axc.set_title("Each editor writes least inside its own target")
    axc.legend(fontsize=7.2, loc="upper left", ncol=2)
    axc.text(0.99, 0.985, "C: under the dCas9 footprint     Z: in the ZFP target",
             transform=axc.transAxes, ha="right", va="top", fontsize=6.8, color=MUT)
    for cpg, note in ((73, "ZFP site only"), (77, "dCas9 site only")):
        i = int(per.index[per.cpg_index == cpg][0])
        hi_bar = max(per.loc[i, "crisproff_gain_pp"], per.loc[i, "zfpoff_gain_pp"])
        axc.annotate(note, xy=(i, hi_bar + 4), xytext=(i, 124), ha="center", fontsize=6.9,
                     color=INK, arrowprops=dict(arrowstyle="-", color=MUT, lw=0.8))

    # ---- domain order
    axd.set_xlim(0, 10)
    axd.set_ylim(0, 3)
    axd.axis("off")
    axd.set_title("Domain order, as printed on the source panels")
    EQ = 1.55
    for row, (label, dbd, dbd_nm, col) in enumerate((
            ("CRISPRoff", "dCas9", DCAS9_NM, ORANGE), ("ZFPoff", "ZFP", ZFP_NM, INK))):
        y = 2.0 - row * 1.0
        axd.text(0.0, y + 0.40, label, fontsize=8.0, fontweight="bold", color=col)
        xx = 0.0
        for name in ("Dnmt3A/L", dbd, "BFP", "KRAB"):
            is_dbd = name == dbd
            wdt = EQ * (dbd_nm / DCAS9_NM) if is_dbd else EQ
            axd.add_patch(plt.Rectangle((xx, y - 0.18), wdt, 0.36,
                                        facecolor=col if is_dbd else "white",
                                        alpha=0.30 if is_dbd else 1.0,
                                        edgecolor=col if is_dbd else MUT, lw=1.0))
            axd.text(xx + wdt / 2, y, name, ha="center", va="center", fontsize=6.9, color=INK)
            xx += wdt + 0.10
    axd.text(0.0, 0.42, "Box widths are not lengths. The DNA-binding\nmodule keeps the scale of "
                        "the panel above;\nthe shared effector boxes are drawn equal.",
             fontsize=6.8, color=MUT, va="top")

    sparing = {int(r.cpg_index): {"rel_to_TSS": int(r.rel_to_TSS),
                                 "crisproff_gain_pp": float(r.crisproff_gain_pp),
                                 "zfpoff_gain_pp": float(r.zfpoff_gain_pp)}
               for _, r in per.iterrows()}
    FACTS["fig5n_editors"] = {
        "crisproff_protospacer_rel": [PROTO[0] - TSS, PROTO[1] - TSS],
        "pam_rel": [PAM[0] - TSS, PAM[1] - TSS],
        "zfpoff_target_rel": Z["target_rel_to_TSS"], "shared_bp": int(overlap),
        "dcas9_nm": DCAS9_NM, "zfp_nm": ZFP_NM, "nm_per_bp": NM_PER_BP,
        "per_cpg_gain": sparing,
        "editor_vs_editor_pearson_r": Z["editor_vs_editor_pearson_r"],
        "cassette_order": ["Dnmt3A/L", "DNA-binding module", "BFP", "KRAB"],
        "cassette_source": "printed on the source panels; see figures_experimental/PROVENANCE.md"}
    save(fig, "fig5n_editors")


# ------------------------------------------------------------ Figure 11N-P
def fig11n_motif_vs_chip(plt):
    """Fig 11N-P: the negative example the source draft asked for by name.

    Michal's draft put a blue box labelled 'Negative example' after two notes:
    'Mapping to specific candidates for regulations' and 'Buuut the ChIP-seq
    resolution is much broader'. Both are answered here from the K562 catalogues.

    N  the funnel: of the factors with a motif match in this region, how many
       were ever assayed here, how many are actually bound, how many have a site
       that is both a motif and a footprint
    O  one positive and one negative example at the locus, drawn the same way
    P  her own objection, measured: a ChIP-seq peak here is about forty times
       wider than a motif, and motif score does not separate bound from unbound
    """
    cat = pd.read_csv(TFK562 / "tf_catalogue.csv")
    jas = pd.read_csv(TFK562 / "jaspar_hits_roi.csv")
    enc = pd.read_csv(TFK562 / "encode_peaks_roi.csv")
    uni = pd.read_csv(TFK562 / "unibind_sites_roi.csv")
    for c in ("jaspar_hits", "encode_assayed", "encode_roi_peaks", "unibind_sites",
              "footprinted_unibind_sites"):
        cat[c] = cat[c].fillna(0)
    cat["bound"] = cat["bound"].astype(bool)

    motif_tfs = set(jas.tf)
    sub = cat[cat.tf.isin(motif_tfs)]
    steps = [("a motif match here", len(motif_tfs)),
             ("ever assayed in K562", int((sub.encode_assayed > 0).sum())),
             ("a ChIP-seq peak here", int((sub.encode_roi_peaks > 0).sum())),
             ("a motif under a peak\n(UniBind)", int((sub.unibind_sites > 0).sum())),
             ("that site in a footprint", int((sub.footprinted_unibind_sites > 0).sum()))]

    fig = plt.figure(figsize=(12.4, 4.0))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.25, 2.1, 1.5], wspace=0.42)
    axf, axe, axw = (fig.add_subplot(gs[0, i]) for i in range(3))

    # ---- N, the funnel
    ys = np.arange(len(steps))
    vals = [v for _, v in steps]
    axf.barh(ys, vals, color=[BLUE] + [MUT] * 2 + [ORANGE] * 2, height=0.66)
    axf.set_yticks(ys)
    axf.set_yticklabels([s for s, _ in steps], fontsize=6.9)
    axf.invert_yaxis()
    axf.set_xscale("log")
    axf.set_xlim(8, 1400)
    axf.set_xlabel("transcription factors (log scale)")
    axf.set_title("N   A motif match is mostly untestable")
    for yv, v in zip(ys, vals):
        axf.text(v * 1.12, yv, f"{v}", va="center", fontsize=7.2, color=INK)
    axf.text(0.98, 0.06, f"{vals[0] - vals[1]} of the {vals[0]} were\nnever assayed here at all",
             transform=axf.transAxes, fontsize=6.9, color=MUT, va="bottom", ha="right")

    # ---- O, one positive and one negative, drawn alike
    pos_tf, neg_tf = "SP1", "TCFL5"
    rows = ((pos_tf, 1.45, "positive example"), (neg_tf, 0.0, "negative example"))
    roi0, roi1 = 207_318_092, 207_324_452
    for tf, y, tag in rows:
        r = cat[cat.tf == tf].iloc[0]
        axe.axhline(y, color=GRID, lw=0.8, zorder=0)
        hits = jas[jas.tf == tf]
        axe.plot((hits.start0 + hits.end) / 2 - TSS, [y + 0.20] * len(hits), marker="v", ms=6,
                 ls="none", color=INK, zorder=4)
        pk = enc[enc.symbol == tf]
        for _, pr in pk.iterrows():
            axe.plot([pr.start0 - TSS, pr.end - TSS], [y, y], lw=7.0, color=ORANGE, alpha=0.5,
                     solid_capstyle="butt", zorder=2)
        us = uni[uni.tf == tf]
        if len(us):
            axe.plot((us.start0 + us.end) / 2 - TSS, [y - 0.19] * len(us), marker="^", ms=6,
                     ls="none", color=BLUE, zorder=4)
        x0 = roi0 - TSS - 60
        axe.text(x0, y + 0.40, f"{tf}", fontsize=8.6, fontweight="bold", color=INK, ha="left")
        axe.text(x0 + 980, y + 0.40, tag, fontsize=7.2, color=MUT, ha="left", va="baseline")
        axe.text(x0, y - 0.32, f"{int(r.jaspar_hits)} motif matches   |   "
                               f"{int(r.encode_assayed)} ChIP-seq experiment"
                               f"{'' if int(r.encode_assayed) == 1 else 's'} in K562   |   "
                               f"{int(r.encode_roi_peaks)} peaks here",
                 fontsize=6.9, color=MUT, ha="left", va="top")
        axe.text(x0, y - 0.50, f"{int(r.unibind_sites)} motif-under-peak sites   |   "
                               f"{r.k562_tpm:.0f} TPM in K562",
                 fontsize=6.9, color=MUT, ha="left", va="top")
    axe.axvspan(207_321_199 - TSS, 207_322_019 - TSS, color=BLUE, alpha=0.10, lw=0, zorder=0)
    axe.text(207_321_609 - TSS, 2.18, "CpG island", ha="center", fontsize=7.0, color=BLUE)
    axe.set_xlim(roi0 - TSS - 100, roi1 - TSS + 100)
    axe.set_ylim(-0.80, 2.35)
    axe.set_yticks([])
    axe.set_xlabel("bp relative to the TSS")
    axe.set_title("O   Same region, same evidence, opposite answer")
    axe.grid(False)
    axe.spines["left"].set_visible(False)
    axe.text(0.5, -0.185, "down triangle: JASPAR match      bar: ENCODE peak      "
                          "up triangle: motif under a peak",
             transform=axe.transAxes, ha="center", fontsize=6.8, color=MUT)

    # ---- P, her own objection, measured
    enc = enc.assign(w=enc.end - enc.start0)
    jas = jas.assign(w=jas.end - jas.start0)
    axw.boxplot([jas.w, enc.w], vert=True, widths=0.5, showfliers=False,
                medianprops=dict(color=ORANGE, lw=1.6),
                boxprops=dict(color=MUT), whiskerprops=dict(color=MUT),
                capprops=dict(color=MUT))
    axw.set_yscale("log")
    axw.set_xticks([1, 2])
    axw.set_xticklabels([f"JASPAR match\n(n = {len(jas):,})", f"ENCODE peak\n(n = {len(enc):,})"],
                        fontsize=7.0)
    axw.set_ylabel("width in this region (bp, log scale)")
    axw.set_title("P   Why a peak cannot place a motif")
    ratio = enc.w.median() / jas.w.median()
    axw.set_ylim(4, 90000)
    axw.set_yticks([10, 100, 1000])
    axw.text(0.5, 0.985, f"median {jas.w.median():.0f} bp against {enc.w.median():.0f} bp: "
                         f"one peak\nspans about {ratio:.0f} motif widths",
             transform=axw.transAxes, va="top", ha="center", fontsize=7.0, color=INK)

    merged = jas.merge(cat[["tf", "encode_roi_peaks", "encode_assayed"]], on="tf", how="left")
    merged["grp"] = np.where(merged.encode_roi_peaks.fillna(0) > 0, "peak",
                             np.where(merged.encode_assayed.fillna(0) > 0, "no peak", "untested"))
    sc = {g: merged.score[merged.grp == g] for g in ("peak", "no peak")}
    u = stats.mannwhitneyu(sc["peak"], sc["no peak"], alternative="two-sided")
    axw.text(0.5, 0.875, f"and motif score does not separate them: median\n"
                          f"{sc['peak'].median():.0f} with a peak, {sc['no peak'].median():.0f} "
                          f"without, Mann-Whitney p = {u.pvalue:.2f}",
             transform=axw.transAxes, va="top", ha="center", fontsize=7.0, color=MUT)

    FACTS["fig11n_motif_vs_chip"] = {
        "funnel": {k.replace("\n", " "): v for k, v in steps},
        "positive_example": pos_tf, "negative_example": neg_tf,
        "negative_example_detail": {
            "jaspar_hits": int(cat.loc[cat.tf == neg_tf, "jaspar_hits"].iloc[0]),
            "encode_experiments_k562": int(cat.loc[cat.tf == neg_tf, "encode_assayed"].iloc[0]),
            "peaks_in_roi": int(cat.loc[cat.tf == neg_tf, "encode_roi_peaks"].iloc[0]),
            "bound_by_any_catalogue": bool(cat.loc[cat.tf == neg_tf, "bound"].iloc[0])},
        "n_motif_tfs_assayed_and_unbound": int(
            ((sub.encode_assayed > 0) & (~sub.bound)).sum()),
        "median_width_bp": {"jaspar": float(jas.w.median()), "encode_peak": float(enc.w.median()),
                            "ratio": float(ratio)},
        "motif_score_by_occupancy": {"median_with_peak": float(sc["peak"].median()),
                                     "median_without_peak": float(sc["no peak"].median()),
                                     "mannwhitney_p": float(u.pvalue)}}
    save(fig, "fig11n_motif_vs_chip")


def main():
    OUT.mkdir(exist_ok=True)
    plt = style()
    ref = reference()
    print("building the four placeholder panels")
    fig4a_design(plt)
    fig4f_replicates(plt)
    fig5n_editors(plt, ref)
    fig11n_motif_vs_chip(plt)
    (OUT / "facts_missing_panels.json").write_text(json.dumps(FACTS, indent=2), encoding="utf-8")
    print("  wrote facts_missing_panels.json")


if __name__ == "__main__":
    main()
