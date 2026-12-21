#!/usr/bin/env python3
"""Figures for the coordinate-matched EM-seq / nanopore comparison.

Every panel is drawn from emseq_ont_coordinates.py's outputs, in the same style
as the manuscript panels: two hues only, blue for the unedited control and orange
for CRISPRoff, everything else separated by marker, line style or position.

    eo1_map.png         where the EM-seq amplicon sits, and how it was located
    eo2_profiles.png    both chemistries along the locus, NT and CRISPRoff
    eo3_scatter.png     per-CpG agreement, and the gain-versus-gain test
    eo4_agreement.png   Bland-Altman, pileup versus the filtered floor arrays
    eo5_footprint.png   the editor footprint, measured twice
    eo6_what_changed.png  why the old global comparison looked like a disagreement

Run:  ~/miniconda3/envs/cd55mo/bin/python epiCode/analysis/emseq_ont_figures.py
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np

import emseq_ont_coordinates as eoc
from manuscript_figures import BLUE, ORANGE, INK, MUT, GRID, style, save

HERE = Path(__file__).resolve().parent
DATA = HERE / "data" / "emseq_ont"
OUT = HERE / "figures"
TSS = 207_321_678
ISLAND = (207_321_199, 207_322_019)      # UCSC CpG island
PROTO = (207_321_713, 207_321_732)       # CRISPRoff protospacer, +35..+54
PAM = (207_321_733, 207_321_735)         # CGG, +55..+57

plt = style()
F = json.loads((DATA / "facts_emseq_ont.json").read_text())
T = list(csv.DictReader((DATA / "emseq_vs_ont_per_cpg.csv").open()))
ALL = list(csv.DictReader((DATA / "ont_all_137_cpgs.csv").open()))


def c(rows, key, kind=float):
    return np.array([kind(r[key]) for r in rows])


REL = c(T, "rel_to_TSS")
EM_NT, EM_CO = c(T, "emseq_nt_pct"), c(T, "emseq_crisproff_pct")
EM_ZFP = c(T, "emseq_zfpoff_pct")
ON_NT, ON_CO = c(T, "ont_nt_pileup_pct"), c(T, "ont_crisproff_pileup_pct")
FL_NT, FL_CO = c(T, "ont_nt_floor_pct"), c(T, "ont_crisproff_floor_pct")
IDX = c(T, "cpg_index", int)


def fig_map():
    """Panel A: the amplicon on the locus. Panel B: how uniquely it was located."""
    fig, (ax, ax2) = plt.subplots(2, 1, figsize=(7.4, 4.0),
                                  gridspec_kw={"height_ratios": [1.35, 1]})

    rel_all = c(ALL, "rel_to_TSS")
    inside = c(ALL, "in_emseq_amplicon", int).astype(bool)
    ax.vlines(rel_all[~inside], 0.52, 0.78, color=MUT, lw=1.0)
    ax.vlines(rel_all[inside], 0.52, 0.78, color=ORANGE, lw=1.1)
    ax.axvline(0, color=INK, lw=0.9, ls=":")
    ax.text(40, 1.06, "TSS", ha="left", fontsize=7.6, color=INK)
    m = F["mapping"]
    ax.add_patch(plt.Rectangle((m["rel_to_TSS_first"], 0.30), m["span_bp"], 0.13,
                               color=ORANGE, alpha=0.30))
    ax.text((m["rel_to_TSS_first"] + m["rel_to_TSS_last"]) / 2, 0.14,
            f"EM-seq amplicon, {m['n_positions']} CpGs = CpG_{m['cpg_index_first']} to "
            f"CpG_{m['cpg_index_last']}  ({m['span_bp']:,} bp)",
            ha="center", fontsize=7.6, color=ORANGE)
    ax.add_patch(plt.Rectangle((ISLAND[0] - TSS, 0.84), ISLAND[1] - ISLAND[0], 0.08,
                               color=BLUE, alpha=0.35))
    ax.text(ISLAND[0] - TSS - 90, 0.945, "CpG island", fontsize=7.2, color=BLUE, ha="right")
    for lo, hi, lab in ((PROTO[0] - TSS, PROTO[1] - TSS, "protospacer"),
                        (PAM[0] - TSS, PAM[1] - TSS, "PAM")):
        ax.add_patch(plt.Rectangle((lo, 0.46), max(hi - lo, 12), 0.38,
                                   facecolor="none", edgecolor=INK, lw=0.9))
    ax.annotate("CRISPRoff protospacer + PAM\n(CpG_74 to CpG_77)", xy=(PROTO[0] - TSS, 0.46),
                xytext=(900, 0.14), fontsize=7.2, color=INK,
                arrowprops=dict(arrowstyle="-", color=INK, lw=0.7))
    ax.set_xlim(rel_all.min() - 150, rel_all.max() + 150)
    ax.set_ylim(0.02, 1.16)
    ax.set_yticks([])
    ax.set_xlabel("position relative to the CD55 TSS (bp, hg38)")
    ax.set_title("A   The 91 EM-seq positions are CpG_20 to CpG_110 of the 137-CpG nanopore window",
                 fontsize=8.8)
    ax.grid(False)

    # B: the fingerprint search landscape
    em = eoc.read_emseq()
    pos = em["pos"]
    chrom, lo, hi = eoc.SEARCH
    cpg, _ = eoc.cpg_positions(chrom, lo, hi)
    cpgset = set(cpg)
    xs, ys = [], []
    for anchor in cpg:
        off = anchor - pos[0]
        xs.append(anchor + eoc.T2T_TO_HG38 - TSS)
        ys.append(sum((off + p) in cpgset for p in pos))
    ys = np.array(ys)
    ax2.vlines(xs, 0, ys, color=MUT, lw=0.9)
    best = int(np.argmax(ys))
    ax2.plot(xs[best], ys[best], "o", ms=5.5, color=ORANGE)
    ax2.annotate(f"{ys[best]} of {len(pos)} at one offset\n(next best: {sorted(ys)[-2]})",
                 xy=(xs[best], ys[best]), xytext=(xs[best] + 500, ys[best] * 0.72),
                 fontsize=7.6, color=ORANGE,
                 arrowprops=dict(arrowstyle="-", color=ORANGE, lw=0.8))
    ax2.set_xlabel("candidate start of the amplicon, relative to the TSS (bp)")
    ax2.set_ylabel("EM-seq positions\nlanding on a CpG")
    ax2.set_title("B   The CpG spacing fingerprint fits in exactly one place, so the map is not a guess",
                  fontsize=8.8)
    fig.tight_layout()
    save(fig, "eo1_map")


def fig_profiles():
    """Both chemistries, per CpG, along the locus."""
    fig, axes = plt.subplots(2, 1, figsize=(7.4, 4.6), sharex=True)
    rel_all = c(ALL, "rel_to_TSS")
    inside = c(ALL, "in_emseq_amplicon", int).astype(bool)

    for ax, (em, on, allkey, lab, col) in zip(axes, [
            (EM_NT, ON_NT, "ont_nt_pileup_pct", "non-targeting control", BLUE),
            (EM_CO, ON_CO, "ont_crisproff_pileup_pct", "CRISPRoff", ORANGE)]):
        out = np.array([float(r[allkey]) if r[allkey] else np.nan for r in ALL])
        ax.plot(rel_all[~inside], out[~inside], "o", ms=2.6, color=MUT, alpha=0.75,
                label="nanopore, CpGs the amplicon cannot see")
        ax.plot(REL, on, "-o", ms=2.8, lw=1.0, color=col, label="nanopore pileup")
        ax.plot(REL, em, "--s", ms=2.6, lw=1.0, color=col, mfc="white",
                label="EM-seq")
        ax.axvspan(PROTO[0] - TSS, PAM[1] - TSS, color=INK, alpha=0.08, lw=0)
        ax.axvline(0, color=INK, lw=0.8, ls=":")
        ax.annotate("editor site", xy=((PROTO[0] + PAM[1]) / 2 - TSS, 100),
                    xytext=(700, 72), fontsize=7.2, color=INK, ha="left",
                    arrowprops=dict(arrowstyle="->", color=INK, lw=0.7))
        ax.set_ylim(-4, 106)
        ax.set_ylabel("% CpG methylation")
        ax.set_title(f"{'A' if col == BLUE else 'B'}   {lab}, Day 35, one donor", fontsize=8.8)
    axes[1].set_xlabel("position relative to the CD55 TSS (bp, hg38)")
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, ["nanopore, CpGs the amplicon cannot see", "nanopore pileup, matched CpGs",
                   "EM-seq, matched CpGs"], loc="lower center", ncol=3, fontsize=7.4,
               bbox_to_anchor=(0.5, -0.035))
    fig.tight_layout()
    save(fig, "eo2_profiles")


def fig_scatter():
    """Per-CpG agreement, and the gain-versus-gain test that used to come out null."""
    fig, axes = plt.subplots(1, 3, figsize=(7.6, 2.9))
    a = F["agreement"]
    for ax, (x, y, s, lab, col) in zip(axes[:2], [
            (EM_NT, ON_NT, a["NT"]["pileup_thr0.7"], "non-targeting control", BLUE),
            (EM_CO, ON_CO, a["CRISPRoff"]["pileup_thr0.7"], "CRISPRoff", ORANGE)]):
        ax.plot([0, 100], [0, 100], color=MUT, lw=0.8, ls=":")
        ax.plot(x, y, "o", ms=3.4, color=col, alpha=0.85)
        xx = np.linspace(min(x), max(x), 50)
        ax.plot(xx, s["ols_slope"] * xx + s["ols_intercept"], "-", lw=1.0, color=INK)
        ax.set_title(f"{'A' if col == BLUE else 'B'}   {lab}", fontsize=8.8)
        ax.set_xlabel("EM-seq, % methylation")
        ax.text(0.04, 0.95, f"r = {s['pearson_r']:+.3f}\nbias = {s['mean_bias_pp']:+.1f} pp\n"
                            f"median diff = {s['median_abs_diff_pp']:.1f} pp",
                transform=ax.transAxes, va="top", fontsize=7.4, color=INK)
    axes[0].set_ylabel("nanopore pileup, % methylation")

    ax = axes[2]
    d = F["delta"]["pileup_thr0.7"]
    ax.axhline(0, color=MUT, lw=0.8)
    ax.axvline(0, color=MUT, lw=0.8)
    ax.plot([-10, 100], [-10, 100], color=MUT, lw=0.8, ls=":")
    ax.plot(EM_CO - EM_NT, ON_CO - ON_NT, "o", ms=3.4, color=ORANGE, alpha=0.85)
    ax.set_title("C   Gain at each CpG, both chemistries", fontsize=8.8)
    ax.set_xlabel("EM-seq gain, pp")
    ax.set_ylabel("nanopore gain, pp")
    ax.text(0.04, 0.95, f"r = {d['pearson_r']:+.3f}\np = {d['pearson_p']:.0e}\n"
                        f"n = {d['n']} CpGs", transform=ax.transAxes, va="top",
            fontsize=7.4, color=INK)
    fig.tight_layout()
    save(fig, "eo3_scatter")


def fig_agreement():
    """Bland-Altman, and what the choice of nanopore statistic does to the bias."""
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.0))
    a = F["agreement"]
    for ax, (em, on, fl, s_on, s_fl, lab, col) in zip(axes, [
            (EM_NT, ON_NT, FL_NT, a["NT"]["pileup_thr0.7"], a["NT"]["filtered_floor_arrays"],
             "non-targeting control", BLUE),
            (EM_CO, ON_CO, FL_CO, a["CRISPRoff"]["pileup_thr0.7"],
             a["CRISPRoff"]["filtered_floor_arrays"], "CRISPRoff", ORANGE)]):
        ax.plot((em + on) / 2, on - em, "o", ms=3.2, color=col, alpha=0.85,
                label="pileup of every read")
        ax.plot((em + fl) / 2, fl - em, "^", ms=3.2, mfc="white", color=col,
                label="filtered floor arrays")
        ax.axhline(s_on["mean_bias_pp"], color=INK, lw=1.0)
        ax.axhline(s_fl["mean_bias_pp"], color=INK, lw=1.0, ls="--")
        for v in (s_on["loa_lower_pp"], s_on["loa_upper_pp"]):
            ax.axhline(v, color=MUT, lw=0.7)
        ax.text(0.015, 0.03, f"bias {s_on['mean_bias_pp']:+.1f} pp (pileup, solid)\n"
                             f"bias {s_fl['mean_bias_pp']:+.1f} pp (floor arrays, dashed)\n"
                             f"thin lines: limits of agreement, pileup",
                transform=ax.transAxes, fontsize=6.9, color=MUT)
        ax.axhline(0, color=MUT, lw=0.8, ls=":")
        ax.set_title(f"{'A' if col == BLUE else 'B'}   {lab}", fontsize=8.8)
        ax.set_xlabel("mean of the two methods, %")
        ax.set_ylabel("nanopore minus EM-seq, pp")
        ax.legend(fontsize=7.0, loc="upper left", ncol=2)
    fig.tight_layout()
    save(fig, "eo4_agreement")


def fig_footprint():
    """The editor footprint, measured by two chemistries, then by two editors."""
    fp = F["footprint"]
    z = F["zfpoff"]
    fig, (ax, ax2) = plt.subplots(2, 1, figsize=(7.4, 5.0))
    keep = (IDX >= 66) & (IDX <= 86)
    x = np.arange(keep.sum())
    w = 0.38
    inside = np.isin(IDX[keep], fp["cpg_indices"])
    ax.bar(x - w / 2, (EM_CO - EM_NT)[keep], w, color=ORANGE, edgecolor=INK,
           linewidth=0.5, label="EM-seq")
    ax.bar(x + w / 2, (ON_CO - ON_NT)[keep], w, color="white", edgecolor=ORANGE,
           linewidth=0.9, hatch="///", label="nanopore pileup")
    for i in np.where(inside)[0]:
        ax.axvspan(i - 0.5, i + 0.5, color=INK, alpha=0.08, lw=0)
    ax.set_xticks(x)
    ax.set_xticklabels([f"{i}" for i in IDX[keep]], fontsize=6.8)
    ax.set_xlim(-0.8, len(x) - 0.2)
    ax.set_ylabel("methylation gained, pp\n(CRISPRoff minus control)")
    ax.set_xlabel("CpG index (shaded: under the CRISPRoff protospacer and PAM)")
    ax.set_title(f"A   Both chemistries see the dip: {fp['emseq_median_gain_pp']:.0f} pp by EM-seq and "
                 f"{fp['ont_median_gain_pp']:.0f} pp by nanopore under the editor, against "
                 f"{fp['emseq_neighbour_median_gain_pp']:.0f} and "
                 f"{fp['ont_neighbour_median_gain_pp']:.0f} pp either side", fontsize=8.6)
    ax.legend(fontsize=7.4, loc="lower center", ncol=2, frameon=True,
              framealpha=0.96, edgecolor="none")

    keep2 = (IDX >= 70) & (IDX <= 82)
    x2 = np.arange(keep2.sum())
    ax2.bar(x2 - w / 2, (EM_CO - EM_NT)[keep2], w, color=ORANGE, edgecolor=INK,
            linewidth=0.5, label="CRISPRoff, EM-seq")
    ax2.bar(x2 + w / 2, (EM_ZFP - EM_NT)[keep2], w, color=BLUE, edgecolor=INK,
            linewidth=0.5, label="ZFPoff, EM-seq")
    for i in np.where(np.isin(IDX[keep2], fp["cpg_indices"]))[0]:
        ax2.axvspan(i - 0.5, i + 0.5, color=ORANGE, alpha=0.10, lw=0)
    zfp_cpgs = [int(r["cpg_index"]) for r in T
                if z["target_rel_to_TSS"][0] <= int(r["rel_to_TSS"]) <= z["target_rel_to_TSS"][1]]
    for i in np.where(np.isin(IDX[keep2], zfp_cpgs))[0]:
        ax2.axvspan(i - 0.5, i + 0.5, facecolor="none", edgecolor=BLUE, lw=0.8, ls="--")
    ax2.set_xticks(x2)
    ax2.set_xticklabels([f"{i}" for i in IDX[keep2]], fontsize=7.2)
    ax2.set_xlim(-0.8, len(x2) - 0.2)
    ax2.set_ylabel("methylation gained, pp\n(editor minus control)")
    ax2.set_xlabel("CpG index (orange shading: CRISPRoff footprint; dashed blue outline: ZFPoff target)")
    ax2.set_title("B   Each editor spares its own site: at CpG_77, inside the CRISPRoff PAM but "
                  f"outside the ZFP target, CRISPRoff adds {fp['emseq_gain_pp'][3]:.0f} pp and "
                  f"ZFPoff {z['gain_pp_at_footprint_cpgs'][3]:.0f} pp", fontsize=8.6)
    ax2.legend(fontsize=7.4, loc="lower left", frameon=True, framealpha=0.96,
               edgecolor="none")
    fig.tight_layout()
    save(fig, "eo5_footprint")


def fig_what_changed():
    """Why the uncorrected comparison read as a disagreement."""
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(7.4, 3.0),
                                  gridspec_kw={"width_ratios": [1.15, 1]})
    cov = F["coverage"]
    g = F["global"]
    groups = ["control", "CRISPRoff"]
    x = np.arange(2)
    w = 0.26
    em = [g["emseq_unweighted_mean_91"]["NT"], g["emseq_unweighted_mean_91"]["CRISPRoff"]]
    on91 = [g["ont_pileup_coverage_weighted_91"]["NT"], g["ont_pileup_coverage_weighted_91"]["CRISPRoff"]]
    on137 = [(cov["ont_nt_pileup_mean_inside"] * cov["n_inside"] +
              cov["ont_nt_pileup_mean_outside"] * cov["n_outside"]) / 137,
             (cov["ont_crisproff_pileup_mean_inside"] * cov["n_inside"] +
              cov["ont_crisproff_pileup_mean_outside"] * cov["n_outside"]) / 137]
    for i, (vals, col, hatch, lab) in enumerate([
            (em, ORANGE, "", "EM-seq, its 91 CpGs"),
            (on91, BLUE, "", "nanopore, the same 91 CpGs"),
            (on137, BLUE, "///", "nanopore, all 137 CpGs")]):
        ax.bar(x + (i - 1) * w, vals, w, color="white" if hatch else col,
               edgecolor=col if hatch else INK, linewidth=0.9 if hatch else 0.5,
               hatch=hatch, label=lab)
        for xi, v in zip(x + (i - 1) * w, vals):
            ax.text(xi, v + 1.6, f"{v:.1f}", ha="center", fontsize=7.0, color=INK)
    ax.set_xticks(x)
    ax.set_xticklabels(groups)
    ax.set_ylim(0, 100)
    ax.set_ylabel("% CpG methylation")
    ax.set_title("A   Matching the CpGs, not the averages", fontsize=8.8)
    ax.legend(fontsize=7.0, loc="upper left")

    ax2.bar([0, 1], [cov["ont_nt_pileup_mean_inside"], cov["ont_nt_pileup_mean_outside"]],
            0.52, color=[BLUE, MUT], edgecolor=INK, linewidth=0.5)
    for xi, v in zip([0, 1], [cov["ont_nt_pileup_mean_inside"], cov["ont_nt_pileup_mean_outside"]]):
        ax2.text(xi, v + 1.6, f"{v:.1f}%", ha="center", fontsize=7.6, color=INK)
    ax2.set_xticks([0, 1])
    ax2.set_xticklabels([f"inside the amplicon\n{cov['n_inside']} CpGs",
                         f"outside it\n{cov['n_outside']} CpGs"], fontsize=7.6)
    ax2.set_ylim(0, 100)
    ax2.set_ylabel("nanopore % methylation, control")
    ax2.set_title("B   The flanks EM-seq never sees are the methylated ones", fontsize=8.8)
    fig.tight_layout()
    save(fig, "eo6_what_changed")


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    fig_map()
    fig_profiles()
    fig_scatter()
    fig_agreement()
    fig_footprint()
    fig_what_changed()
    print(f"six figures written to {OUT}")


if __name__ == "__main__":
    main()
