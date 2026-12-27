#!/usr/bin/env python3
"""Build every main figure of the epiCme / CD55 manuscript from the primary data.

One module, one style, one palette. Each panel is computed from the per-molecule
nanopore arrays, the verified coordinate table or a recorded facts file - never
copied off a rendered web page.

    fig1_tcells.png        CRISPRoff writes methylation across the ROI (T cells)
    fig2_singlemolecule    A-C: one molecule is classifiable (D is comethylation.py)
    fig3_emseq.png         orthogonal chemistry on the same donor and day
    fig4_k562.png          sorted K562 fractions, and cross-system reproducibility
    fig5_position.png      editor footprint, PAM, occupancy, sequence preference
    fig6_expression.png    montage of the same-donor expression panels

Conventions, held across every panel:
  * Red Hat Text throughout, like the manuscript. Red Hat Text has no glyph for
    phi, Delta, >=, ->, alpha or rho, so those are written as words rather than
    rendered as empty boxes.
  * Two hues only, carrying the biology: blue = low methylation / unedited /
    active, orange = high methylation / edited / silenced. Blue against orange
    scores dE 92-127 under protan, deutan and tritan simulation. Anything else a
    panel needs to separate is carried by line style, marker, hatch or position,
    never by a third hue.
  * Methylation is never averaged into windows. One column per CpG, all 137.
  * Every percentage from a nanopore array is a FLOOR estimate: the arrays encode
    a confident methylated call as 1 and everything else - unmethylated and
    uncallable alike - as missing. Panels say so where it matters.

Run:  ~/miniconda3/envs/cd55mo/bin/python manuscript_figures.py
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "epiEditData"
OUT = HERE / "figures"
REF = Path.home() / "code/ml_models/ml_epiCD55_model/data/reference/cd55_137cpgs_hg38_t2t.csv"
EMSEQ = Path.home() / "code/ml_models/ml_epiCD55_model/results/emseq_ont_comparison.json"
CD55MO_FIGS = Path.home() / "code/cd55-multiomics/figures"
# ENCODE whole-genome bisulfite for K562, already aligned to our 137 CpGs by the
# tf-k562 stage. This is K562 that was never electroporated and never passaged for
# sixteen days, which is the one thing the Day 2 mock cannot be.
TFK562_PER_CPG = Path.home() / "code/cd55-multiomics/data/tfk562/per_cpg.csv"
FONTS = Path.home() / "code/epicme.bio/manuscript/fonts"

RNG = np.random.default_rng(20261130)

BLUE, ORANGE = "#0072B2", "#E69F00"      # low / high methylation
INK, MUT, GRID = "#14211C", "#55615B", "#C9D2CC"

# verified constants (README of ml_epiCD55_model; see that repo for provenance)
TSS = 207_321_678
PROTO = (207_321_713, 207_321_732)        # CRISPRoff spacer, +35..+54
PAM = (207_321_733, 207_321_735)          # CGG, read from the hg38 reference, +55..+57
ZFP = (207_321_707, 207_321_726)          # ZFP_CD55 clone B4, +29..+48
# An et al. 2024's five predicted paired-CACCC (KLF) clusters are deliberately NOT drawn on
# panel C. They cannot be placed: that paper never states the anchor its coordinates are
# counted from, and our reading of it (cd55-multiomics/research_notes/CD55 transcriptional
# regulation review/promoter_architecture_and_TFs.md) makes an ATG-relative numbering more
# likely than a TSS-relative one, which moves every site 86 bp. Drawing a literature element
# at base-pair precision on a 6,361 bp axis, when 86 bp of its position is unknown and nothing
# downstream of this panel uses it, is a claim the panel cannot support and does not need.
# The KLF4 geometry this paper does rely on is computed, not quoted: the JASPAR matches in
# Fig 11I, anchored to our own TSS.
CTCF_CPG, NRF1_CPG = (43, 86), (13, 43)   # ENCODE K562, provisional (see Methods)

GROUPS = {
    "d6_un":   "T_cells/Day_6/Unedited_T_cells_Day_6/**/CG_137_*mCthresh{t}_*.npy",
    "d6_cr":   "T_cells/Day_6/CRISPRoff/**/CG_137_*mCthresh{t}_*.npy",
    "d28_un":  "T_cells/Day_28/Unedited_T_cells_D28/**/CG_137_*mCthresh{t}_*.npy",
    "d28_cr":  "T_cells/Day_28/CRISPRoff/**/CG_137_*mCthresh{t}_*.npy",
    "d35_un":  "T_cells/Day_35/UNedited/**/CG_137_*mCthresh{t}_*.npy",
    "d35_cr":  "T_cells/Day_35/CRISPRoff/**/CG_137_*mCthresh{t}_*.npy",
    "k_low":   "K562/ZFPoff/LOW_post_sort_ZFP_Day_16/**/CG_137_*mCthresh{t}_*.npy",
    "k_high":  "K562/ZFPoff/HIGH_post_sort_ZFP_Day_16/**/CG_137_*mCthresh{t}_*.npy",
    "k_base":  "K562/Unedited_K562_cells_Day_2/**/CG_137_*mCthresh{t}_*.npy",
}
LABEL = {"d6_un": "unedited", "d6_cr": "CRISPRoff",
         "d28_un": "unedited", "d28_cr": "CRISPRoff", "d35_un": "unedited",
         "d35_cr": "CRISPRoff", "k_low": "CD55-LOW", "k_high": "CD55-HIGH",
         "k_base": "mock baseline"}

FACTS: dict = {}


# ------------------------------------------------------------------------ data
def reference() -> dict[str, np.ndarray]:
    rows = sorted(csv.DictReader(REF.open(encoding="utf-8")), key=lambda r: int(r["CpG Index"]))
    assert len(rows) == 137
    return {"start": np.array([int(r["start_hg38"]) for r in rows]),
            "rel": np.array([int(r["rel_to_TSS_hg38"]) for r in rows])}


def load(key: str, thr: str = "0.995") -> np.ndarray:
    hits = [h for h in DATA.glob(GROUPS[key].format(t=thr)) if f"mCthresh{thr}_" in h.name]
    assert len(hits) == 1, f"{key} @ {thr}: {len(hits)} matches"
    a = np.load(hits[0])
    assert a.shape[1] == 137
    return (np.nan_to_num(a, nan=0.0) > 0.5).astype(np.float64)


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


def save(fig, name: str):
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"{name}.{ext}", dpi=200, bbox_inches="tight")
    print(f"  wrote {name}.png")


def heatmap(ax, mat, title, cap=400):
    """One row per molecule, one column per CpG, sorted by methylation density.

    Every panel in a row gets the SAME cap, set by the smallest group in that
    row, so one drawn row is one molecule everywhere and the four panels can be
    compared by eye. Equal panel heights holding unequal numbers of molecules is
    what the earlier version did, and it invited exactly the wrong comparison.
    """
    m = mat
    if m.shape[0] > cap:
        m = m[RNG.choice(m.shape[0], cap, replace=False)]
    title += f"\n{m.shape[0]:,} of {mat.shape[0]:,} molecules"
    m = m[np.argsort(-m.mean(axis=1))]
    ax.imshow(m, aspect="auto", cmap="binary", interpolation="nearest", vmin=0, vmax=1)
    ax.set_title(title, fontsize=7.6)
    ax.set_yticks([])
    ax.grid(False)
    return m.shape[0]


def bh(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values (statsmodels is not in this env)."""
    p = np.asarray(p, float)
    n = p.size
    order = np.argsort(p)
    adj = np.empty(n)
    prev = 1.0
    for rank, idx in zip(range(n, 0, -1), order[::-1]):
        prev = min(prev, p[idx] * n / rank)
        adj[idx] = prev
    return adj


def per_cpg_fisher(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    from scipy.stats import fisher_exact
    q = np.empty(137)
    for j in range(137):
        x, y = a[:, j].sum(), b[:, j].sum()
        q[j] = fisher_exact([[x, len(a) - x], [y, len(b) - y]])[1]
    return bh(q)


# ----------------------------------------------------------------------- fig 1
def fig1(plt, ref):
    fig = plt.figure(figsize=(11.6, 10.6))
    gs = fig.add_gridspec(4, 4, height_ratios=[0.95, 1.25, 1.45, 1.0],
                          hspace=0.95, wspace=0.34)

    # ---- A: the locus, to scale
    ax = fig.add_subplot(gs[0, :])
    rel = ref["rel"]
    ax.set_xlim(rel.min() - 120, rel.max() + 120)
    ax.set_ylim(0, 1)
    ax.vlines(rel, 0.60, 0.74, color=MUT, lw=0.55)
    ax.text(rel.min(), 0.80, "137 CpGs", fontsize=8, color=MUT)
    ax.axvline(0, color=INK, lw=1.1)
    ax.text(0, 0.90, "TSS", fontsize=8.4, ha="center", color=INK)
    ax.add_patch(plt.Rectangle((PROTO[0] - TSS, 0.34), PROTO[1] - PROTO[0], 0.16,
                               color=ORANGE, alpha=0.9))
    ax.add_patch(plt.Rectangle((PAM[0] - TSS, 0.34), PAM[1] - PAM[0], 0.16,
                               facecolor="none", edgecolor=ORANGE, lw=1.1, hatch="///"))
    ax.text(PAM[1] - TSS + 90, 0.38,
            "CRISPRoff protospacer +35..+54, PAM CGG +55..+57",
            fontsize=7.6, color=ORANGE, va="center")
    ax.set_yticks([])
    ax.set_xlabel("bp relative to the transcription start site (hg38 chr1:207,321,678)")
    ax.set_title("C   The sequenced region: 6,361 bp, 137 CpGs, with the editor target", fontsize=9.4)
    ax.grid(False)
    for s in ("left", "right", "top"):
        ax.spines[s].set_visible(False)

    # ---- B: global floor estimate, both thresholds
    ax = fig.add_subplot(gs[1, 0:2])
    keys = ["d6_un", "d6_cr", "d35_un", "d35_cr"]
    w, xs = 0.38, np.arange(4)
    vals = {}
    for i, thr in enumerate(("0.7", "0.995")):
        v = [load(k, thr).mean() * 100 for k in keys]
        vals[thr] = v
        ax.bar(xs + (i - 0.5) * w, v, w, label=f"threshold {thr}",
               color=[BLUE if "un" in k else ORANGE for k in keys],
               alpha=1.0 if thr == "0.995" else 0.45,
               edgecolor=INK, linewidth=0.5, hatch="" if thr == "0.995" else "//")
        for x, y in zip(xs + (i - 0.5) * w, v):
            ax.text(x, y + 0.8, f"{y:.1f}", ha="center", fontsize=6.8, color=MUT)
    ax.set_xticks(xs)
    ax.set_xticklabels(["unedited\nDay 6", "CRISPRoff\nDay 6", "unedited\nDay 35", "CRISPRoff\nDay 35"],
                       fontsize=7.8)
    ax.set_ylabel("percent of CpG x molecule positions\nwith a confident methylated call")
    ax.set_title("D   Overall signal (a floor estimate, not a per-site frequency)")
    ax.legend(fontsize=7.2, loc="upper left")
    FACTS["fig1B_percent_methylated"] = {t: dict(zip(keys, [round(x, 2) for x in v]))
                                         for t, v in vals.items()}

    # ---- C: per-CpG profile, both timepoints
    ax = fig.add_subplot(gs[1, 2:])
    for k, ls, mk in (("d6_un", "-", None), ("d6_cr", "-", None),
                      ("d35_un", "--", None), ("d35_cr", "--", None)):
        prof = load(k).mean(axis=0) * 100
        ax.plot(ref["rel"], prof, ls, lw=1.3, color=BLUE if "un" in k else ORANGE,
                label=f"{LABEL[k]} · Day {'6' if 'd6' in k else '35'}")
    ax.axvspan(PROTO[0] - TSS, PAM[1] - TSS, color=MUT, alpha=0.18, lw=0)
    ax.annotate("editor footprint", xy=(PAM[1] - TSS, 4), xytext=(1500, 66),
                fontsize=7.0, color=MUT, ha="center",
                arrowprops=dict(arrowstyle="->", color=MUT, lw=0.7,
                                connectionstyle="arc3,rad=-0.2"))
    ax.set_xlabel("bp relative to the TSS")
    ax.set_ylabel("molecules with a methylated call (%)")
    ax.set_title("E   Every one of the 137 CpGs, never binned")
    ax.legend(fontsize=7, ncol=2, loc="upper center", bbox_to_anchor=(0.5, -0.26))

    # ---- D: single molecules
    mol_keys = ["d6_un", "d6_cr", "d35_un", "d35_cr"]
    mol = {k: load(k) for k in mol_keys}
    mol_cap = min(v.shape[0] for v in mol.values())     # the smallest group sets the row
    for i, k in enumerate(mol_keys):
        ax = fig.add_subplot(gs[2, i])
        head = "F   " if i == 0 else ""
        heatmap(ax, mol[k], f"{head}{LABEL[k]} · Day {'6' if 'd6' in k else '35'}", cap=mol_cap)
        ax.set_xlabel("CpG 1 to 137", fontsize=7.4)
        if i == 0:
            ax.set_ylabel("one row = one molecule", fontsize=7.6)


    # ---- E: per-molecule load
    ax = fig.add_subplot(gs[3, :2])
    for k in ("d6_un", "d6_cr"):
        ax.hist(load(k).mean(axis=1) * 100, bins=40, range=(0, 100), alpha=0.62,
                color=BLUE if "un" in k else ORANGE, label=f"{LABEL[k]} · Day 6",
                edgecolor="white", linewidth=0.3)
    ax.set_xlabel("percent of the 137 CpGs methylated on that molecule")
    ax.set_ylabel("molecules")
    ax.set_title("G   Graded, or switch-like? The per-molecule distribution")
    ax.legend(fontsize=7.4)

    ax = fig.add_subplot(gs[3, 2:])
    for k in ("k_low", "k_high"):
        ax.hist(load(k).mean(axis=1) * 100, bins=40, range=(0, 100), alpha=0.62,
                color=BLUE if k == "k_low" else ORANGE, label=f"K562 {LABEL[k]} · Day 16",
                edgecolor="white", linewidth=0.3)
    ax.set_xlabel("percent of the 137 CpGs methylated on that molecule")
    ax.set_ylabel("molecules")
    ax.set_title("H   The same question in the sorted K562 fractions")
    ax.legend(fontsize=7.4)

    save(fig, "fig1_tcells")
    plt.close(fig)


# ----------------------------------------------------------------------- fig 2
def fig2(plt, ref):
    from sklearn.ensemble import GradientBoostingClassifier, RandomForestClassifier
    from sklearn.linear_model import LogisticRegression
    from sklearn.model_selection import train_test_split
    from sklearn.neural_network import MLPClassifier
    from sklearn.tree import DecisionTreeClassifier

    def models():
        return {
            "GLM": LogisticRegression(max_iter=4000),
            "Tree": DecisionTreeClassifier(random_state=0),
            "RF": RandomForestClassifier(n_estimators=400, random_state=0),
            "GBM": GradientBoostingClassifier(random_state=0),
            "NN": MLPClassifier(hidden_layer_sizes=(64,), max_iter=1500, random_state=0),
            "Sparse GLM": LogisticRegression(l1_ratio=1.0, solver="liblinear", C=0.5, max_iter=4000),
        }

    def run(un, cr, seed=0):
        n = min(len(un), len(cr))
        rng = np.random.default_rng(seed)
        X = np.vstack([un[rng.choice(len(un), n, replace=False)],
                       cr[rng.choice(len(cr), n, replace=False)]])
        y = np.r_[np.zeros(n), np.ones(n)]
        Xtr, Xte, ytr, yte = train_test_split(X, y, test_size=0.25, random_state=seed, stratify=y)
        out, coef = {}, None
        for name, m in models().items():
            m.fit(Xtr, ytr)
            out[name] = m.score(Xte, yte) * 100
            if name == "Sparse GLM":
                coef = m.coef_.ravel()
        return out, coef, len(yte)

    fig = plt.figure(figsize=(11.2, 6.4))
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 1], hspace=0.55, wspace=0.3)

    # ---- A: the scheme
    ax = fig.add_subplot(gs[0, 0])
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
    ax.set_title("I   One molecule = one observation", fontsize=9.4)
    for i, (yy, col, lab) in enumerate([(0.74, BLUE, "unedited"), (0.52, ORANGE, "CRISPRoff")]):
        for j in range(12):
            v = (j in (3, 9)) if i == 0 else (j not in (1, 5, 6, 10))
            ax.add_patch(plt.Rectangle((0.10 + j * 0.055, yy), 0.05, 0.1,
                                       facecolor=col if v else "white",
                                       edgecolor=col, lw=0.7))
        ax.text(0.10, yy - 0.07, lab, fontsize=7.8, color=col)
    ax.text(0.10, 0.34, "137 binary features per molecule", fontsize=7.6, color=MUT)
    ax.text(0.10, 0.25, "classes balanced by downsampling", fontsize=7.6, color=MUT)
    ax.text(0.10, 0.16, "75 / 25 train-test split, 6 model families", fontsize=7.6, color=MUT)
    ax.text(0.10, 0.05, "chance accuracy is therefore 50 percent", fontsize=7.6, color=INK)

    # ---- B: accuracies
    ax = fig.add_subplot(gs[0, 1:])
    res = {}
    for tp, un, cr in (("Day 6", "d6_un", "d6_cr"), ("Day 35", "d35_un", "d35_cr")):
        for thr in ("0.7", "0.995"):
            acc, coef, nte = run(load(un, thr), load(cr, thr))
            res[f"{tp} · {thr}"] = (acc, nte)
            if tp == "Day 6" and thr == "0.995":
                sparse_coef = coef
    names = list(models().keys())
    xs = np.arange(len(names))
    w = 0.2
    for i, (k, (acc, nte)) in enumerate(res.items()):
        ax.bar(xs + (i - 1.5) * w, [acc[n] for n in names], w, label=f"{k}  (n={nte})",
               color=ORANGE if "0.995" in k else BLUE,
               alpha=1.0 if "Day 6" in k else 0.5,
               hatch="" if "Day 6" in k else "//", edgecolor=INK, linewidth=0.4)
    ax.axhline(50, color=INK, lw=1.0, ls=":")
    ax.text(len(names) - 0.4, 51.5, "chance", fontsize=7, color=INK, ha="right")
    ax.set_xticks(xs); ax.set_xticklabels(names, fontsize=7.8)
    ax.set_ylim(45, 103)
    ax.set_ylabel("held-out test accuracy (%)")
    ax.set_title("J   Six model families, two timepoints, two calling thresholds")
    ax.legend(fontsize=6.8, ncol=4, loc="upper center",
              bbox_to_anchor=(0.5, -0.13), columnspacing=1.0)
    FACTS["fig2B_accuracy"] = {k: {n: round(a[n], 2) for n in names} for k, (a, _) in res.items()}

    # ---- C: which CpGs the sparse model keeps
    ax = fig.add_subplot(gs[1, :])
    keep = np.abs(sparse_coef) > 1e-8
    ax.vlines(ref["rel"][keep], 0, sparse_coef[keep], color=ORANGE, lw=1.5)
    ax.plot(ref["rel"][~keep], np.zeros((~keep).sum()), "o", ms=2.2, color=MUT,
            label=f"dropped by the L1 penalty ({(~keep).sum()} of 137)")
    ax.axhline(0, color=INK, lw=0.8)
    ax.axvspan(PROTO[0] - TSS, PAM[1] - TSS, color=MUT, alpha=0.18, lw=0)
    ax.set_xlabel("bp relative to the TSS")
    ax.set_ylabel("L1 logistic regression\ncoefficient")
    ax.set_title(f"K   The sparse model keeps {int(keep.sum())} of 137 CpGs "
                 f"(Day 6, threshold 0.995); grey band = editor footprint")
    ax.legend(fontsize=7.2)
    FACTS["fig2C_sparse_kept_cpgs"] = int(keep.sum())

    save(fig, "fig2_singlemolecule")
    plt.close(fig)


# ----------------------------------------------------------------------- fig 3
def fig3(plt):
    d = json.loads(EMSEQ.read_text())
    fig, axes = plt.subplots(1, 3, figsize=(11.2, 3.5), gridspec_kw={"wspace": 0.34})

    # A: the three conditions by EM-seq
    ax = axes[0]
    conds = ["unedited", "CRISPRoff", "ZFPoff"]
    vals = [d["emseq_pct"][c] for c in conds]
    ax.bar(conds, vals, color=[BLUE, ORANGE, ORANGE], edgecolor=INK, linewidth=0.5,
           hatch=["", "", "//"])
    for i, v in enumerate(vals):
        ax.text(i, v + 1.5, f"{v}%", ha="center", fontsize=8.4)
    ax.set_ylim(0, 78)
    ax.set_ylabel("CpG methylation (%), coverage weighted")
    ax.set_title("K   EM-seq, one donor, Day 35\n91 CpGs over 1,418 bp", fontsize=8.8)

    # B: per-position significance
    ax = axes[1]
    sig = {"CRISPRoff\nvs unedited": (91, 91), "ZFPoff\nvs unedited": (90, 91),
           "CRISPRoff\nvs ZFPoff": (79, 91)}
    ax.barh(list(sig)[::-1], [v[0] for v in list(sig.values())[::-1]],
            color=ORANGE, edgecolor=INK, linewidth=0.5)
    for i, (k, v) in enumerate(list(sig.items())[::-1]):
        ax.text(v[0] - 3, i, f"{v[0]}/{v[1]}", va="center", ha="right",
                fontsize=8, color="white", fontweight="bold")
    ax.set_xlim(0, 95)
    ax.set_xlabel("CpG positions significant, Fisher exact with BH at 5% FDR")
    ax.set_title("L   Almost every position moves", fontsize=8.8)

    # C: the two platforms, full window vs the range the amplicon covers
    ax = axes[2]
    lo, hi = d["core_range"]
    xs = np.arange(2); w = 0.26
    series = [("EM-seq", [d["emseq_pct"]["unedited"], d["emseq_pct"]["CRISPRoff"]], ORANGE, ""),
              (f"nanopore, CpG {lo}-{hi}", [d["ont_core_pct"]["unedited"],
                                            d["ont_core_pct"]["CRISPRoff"]], BLUE, ""),
              ("nanopore, all 137", [d["ont_full_pct"]["unedited"],
                                     d["ont_full_pct"]["CRISPRoff"]], BLUE, "//")]
    for i, (lab, v, col, h) in enumerate(series):
        ax.bar(xs + (i - 1) * w, v, w, label=lab, color=col, hatch=h,
               alpha=1.0 if i < 2 else 0.5, edgecolor=INK, linewidth=0.5)
        for x, y in zip(xs + (i - 1) * w, v):
            ax.text(x, y + 1.2, f"{y:.1f}", ha="center", fontsize=6.6, color=MUT)
    ax.set_xticks(xs); ax.set_xticklabels(["unedited", "CRISPRoff"])
    ax.set_ylim(0, 78)
    ax.set_ylabel("methylation (%)")
    ax.set_title("M   Restricting nanopore to the amplicon's own\nCpGs closes most of the gap", fontsize=8.8)
    ax.legend(fontsize=6.8, loc="upper left")
    FACTS["fig3C"] = {"emseq": d["emseq_pct"], "ont_core": d["ont_core_pct"],
                      "ont_full": d["ont_full_pct"], "core_range": d["core_range"]}

    save(fig, "fig3_emseq")
    plt.close(fig)


# ----------------------------------------------------------------------- fig 4
def fig4(plt, ref):
    from sklearn.ensemble import RandomForestClassifier
    from sklearn.linear_model import LogisticRegression
    from sklearn.model_selection import cross_val_score

    low, high, base = load("k_low"), load("k_high"), load("k_base")
    wgbs = (pd.read_csv(TFK562_PER_CPG).sort_values("idx")["wgbs_k562"].to_numpy() * 100)
    assert wgbs.size == 137
    fig = plt.figure(figsize=(11.6, 8.4))
    gs = fig.add_gridspec(3, 3, height_ratios=[1.15, 1.35, 1.1], hspace=0.95, wspace=0.34)

    # A: design
    ax = fig.add_subplot(gs[0, 0]); ax.axis("off")
    ax.set_title("E   Same day, same procedure,\n      split only by the sort gate", fontsize=9.4)
    ax.text(0.0, 0.99, "K562 + ZFPoff, Day 16", fontsize=8.6, color=INK, va="top")
    ax.text(0.0, 0.88, "sorted on surface CD55", fontsize=7.8, color=MUT, va="top")
    ax.add_patch(plt.Rectangle((0.0, 0.57), 0.46, 0.13, color=BLUE, alpha=0.85))
    ax.text(0.02, 0.615, f"CD55-LOW  n = {len(low):,}", fontsize=7.0, color="white")
    ax.add_patch(plt.Rectangle((0.52, 0.57), 0.46, 0.13, color=ORANGE, alpha=0.9))
    ax.text(0.54, 0.615, f"CD55-HIGH  n = {len(high):,}", fontsize=7.0, color="white")
    ax.text(0.0, 0.49, f"Day 2 mock, nanopore   n = {len(base)}", fontsize=7.4, color=MUT,
            va="top")
    ax.text(0.0, 0.40, "unedited K562, ENCODE bisulfite", fontsize=7.4, color=MUT, va="top")
    ax.text(0.0, 0.28, "Two baselines, neither clean on its own: the\n"
                       "mock confounds editing with time and procedure,\n"
                       "the ENCODE sample was never edited but is a\n"
                       "different chemistry. They agree, so CD55-LOW\n"
                       "against CD55-HIGH is what the figure relies on.",
            fontsize=7.0, color=INK, linespacing=1.45, va="top")

    # B: per-CpG profile
    ax = fig.add_subplot(gs[0, 1:])
    ax.fill_between(ref["rel"], 0, wgbs, color=MUT, alpha=0.20, lw=0,
                    label=f"unedited K562, ENCODE WGBS ({wgbs.mean():.1f}%)")
    for m, col, ls, lab in ((low, BLUE, "-", f"CD55-LOW ({low.mean()*100:.1f}%)"),
                            (high, ORANGE, "-", f"CD55-HIGH ({high.mean()*100:.1f}%)"),
                            (base, MUT, ":", f"Day 2 mock ({base.mean()*100:.1f}%)")):
        ax.plot(ref["rel"], m.mean(axis=0) * 100, ls, lw=1.3, color=col, label=lab)
    ax.axvspan(PROTO[0] - TSS, PAM[1] - TSS, color=MUT, alpha=0.18, lw=0)
    ax.set_xlabel("bp relative to the TSS")
    ax.set_ylabel("molecules with a\nmethylated call (%)")
    ax.set_title("F   The sorted fractions differ in the direction the canonical model predicts")
    ax.legend(fontsize=7.0, ncol=2, loc="upper center", bbox_to_anchor=(0.5, -0.30))
    ax.text(0.995, 0.96, "shaded: true beta, bisulfite.  lines: floor estimates, nanopore",
            transform=ax.transAxes, ha="right", va="top", fontsize=6.6, color=MUT)
    from scipy import stats as _st
    _b = base.mean(axis=0) * 100
    FACTS["fig4F_unedited_k562"] = {
        "source": "ENCODE whole-genome bisulfite, K562, the same biosample set as Fig 6",
        "wgbs_mean_pct": float(wgbs.mean()),
        "mock_mean_pct": float(_b.mean()),
        "low_mean_pct": float(low.mean() * 100), "high_mean_pct": float(high.mean() * 100),
        "wgbs_vs_mock_pearson_r": float(_st.pearsonr(wgbs, _b)[0]),
        "wgbs_vs_mock_median_abs_diff_pp": float(np.median(np.abs(wgbs - _b))),
        "island_wgbs_pct": float(wgbs[(ref["rel"] > -480) & (ref["rel"] < 345)].mean()),
        "island_high_pct": float(high[:, (ref["rel"] > -480) & (ref["rel"] < 345)].mean() * 100),
        "island_mock_pct": float(_b[(ref["rel"] > -480) & (ref["rel"] < 345)].mean())}

    # C: molecules
    k562_cap = min(low.shape[0], high.shape[0], base.shape[0])
    for i, (m, lab) in enumerate(((low, "CD55-LOW"), (high, "CD55-HIGH"), (base, "mock baseline"))):
        ax = fig.add_subplot(gs[1, i])
        heatmap(ax, m, ("G   " if i == 0 else "") + lab, cap=k562_cap)
        ax.set_xlabel("CpG 1 to 137", fontsize=7.4)
        if i == 0:
            ax.set_ylabel("one row = one molecule", fontsize=7.6)


    # D: significance + AUC
    ax = fig.add_subplot(gs[2, 0:2])
    q = per_cpg_fisher(high, low)
    ax.plot(ref["rel"], -np.log10(np.clip(q, 1e-300, 1)), "o", ms=2.6, color=ORANGE)
    ax.axhline(-np.log10(0.05), color=INK, lw=0.9, ls=":")
    ax.text(ref["rel"].max(), -np.log10(0.05) + 0.6, "5% FDR", fontsize=7, ha="right", color=INK)
    ax.set_xlabel("bp relative to the TSS")
    ax.set_ylabel("significance,\nminus log10 adjusted p")
    nsig = int((q < 0.05).sum())
    ax.set_title(f"H   CD55-HIGH vs CD55-LOW: {nsig} of 137 CpGs pass 5% FDR")

    ax = fig.add_subplot(gs[2, 2])
    pairs = {"HIGH\nvs LOW": (high, low), "HIGH\nvs mock": (high, base), "LOW\nvs mock": (low, base)}
    aucs = {}
    for k, (a, b) in pairs.items():
        X = np.vstack([a, b]); y = np.r_[np.ones(len(a)), np.zeros(len(b))]
        aucs[k] = (cross_val_score(LogisticRegression(l1_ratio=1.0, solver="liblinear",
                                                      C=0.5, max_iter=4000),
                                   X, y, cv=5, scoring="roc_auc").mean(),
                   cross_val_score(RandomForestClassifier(n_estimators=300, random_state=0),
                                   X, y, cv=5, scoring="roc_auc").mean())
    xs = np.arange(len(aucs))
    ax.bar(xs - 0.2, [v[0] for v in aucs.values()], 0.4, label="L1 logistic",
           color=ORANGE, edgecolor=INK, linewidth=0.5)
    ax.bar(xs + 0.2, [v[1] for v in aucs.values()], 0.4, label="random forest",
           color=BLUE, edgecolor=INK, linewidth=0.5)
    ax.axhline(0.5, color=INK, ls=":", lw=0.9)
    ax.set_xticks(xs); ax.set_xticklabels(list(aucs), fontsize=7.4)
    ax.set_ylim(0.4, 1.02); ax.set_ylabel("AUC, 5-fold CV")
    ax.set_title("I   Separability", fontsize=9.0)
    ax.legend(fontsize=6.8, loc="lower center", bbox_to_anchor=(0.5, -0.56), ncol=2)
    FACTS["fig4"] = {"n_significant_high_vs_low": nsig,
                     "auc": {k: [round(v[0], 3), round(v[1], 3)] for k, v in aucs.items()},
                     "percent_methylated": {"low": round(low.mean() * 100, 2),
                                            "high": round(high.mean() * 100, 2),
                                            "mock": round(base.mean() * 100, 2)}}
    save(fig, "fig4_k562")
    plt.close(fig)

    # ---- E lives on its own: cross-system reproducibility
    fig, ax = plt.subplots(figsize=(4.6, 4.3))
    dk = (high.mean(axis=0) - low.mean(axis=0)) * 100
    dt = (load("d6_cr").mean(axis=0) - load("d6_un").mean(axis=0)) * 100
    r = float(np.corrcoef(dk, dt)[0, 1])
    ax.axhline(0, color=GRID, lw=0.8); ax.axvline(0, color=GRID, lw=0.8)
    ax.plot(dk, dt, "o", ms=4, color=ORANGE, alpha=0.78, markeredgecolor="white", markeredgewidth=0.4)
    lim = [min(dk.min(), dt.min()) - 4, max(dk.max(), dt.max()) + 4]
    ax.plot(lim, lim, ":", color=MUT, lw=0.9)
    ax.set_xlim(lim); ax.set_ylim(lim)
    ax.set_xlabel("K562, CD55-HIGH minus CD55-LOW (percentage points)")
    ax.set_ylabel("T cells, CRISPRoff minus unedited\nDay 6 (percentage points)")
    ax.set_title(f"J   The same CpGs move, in two systems\n      Pearson r = {r:.3f}, all 137 positions",
                 fontsize=9.2)
    FACTS["fig4E_cross_system_r"] = round(r, 4)
    save(fig, "fig4e_cross_system")
    plt.close(fig)


# ----------------------------------------------------------------------- fig 5
def fig5(plt, ref):
    import subprocess
    lo, hi = ref["start"][0] - 6, ref["start"][-1] + 8
    fa = subprocess.run(["samtools", "faidx",
                         str(Path.home() / "code/cd55-multiomics/data/reference/hg38.chr1.fa.gz"),
                         f"chr1:{lo}-{hi}"], capture_output=True, text=True).stdout
    seq = "".join(fa.splitlines()[1:]).upper()
    plus2 = np.array([seq[s - lo + 3] for s in ref["start"]])

    delta = (load("d6_cr").mean(axis=0) - load("d6_un").mean(axis=0)) * 100
    rel = ref["rel"]
    foot = (rel >= PROTO[0] - TSS) & (rel <= PAM[1] - TSS)

    fig = plt.figure(figsize=(11.2, 7.0))
    gs = fig.add_gridspec(3, 2, height_ratios=[1.0, 1.15, 1.0], hspace=0.62, wspace=0.28)

    # A: zoom on the footprint
    ax = fig.add_subplot(gs[0, :])
    sel = (rel > -40) & (rel < 200)
    ax.bar(rel[sel], delta[sel], width=2.4,
           color=[ORANGE if not f else BLUE for f in foot[sel]], edgecolor="none")
    ax.add_patch(plt.Rectangle((PROTO[0] - TSS, -4), PROTO[1] - PROTO[0], 2.6,
                               color=MUT, alpha=0.5))
    ax.add_patch(plt.Rectangle((PAM[0] - TSS, -4), PAM[1] - PAM[0], 2.6,
                               facecolor="none", edgecolor=INK, lw=1.0, hatch="///"))
    ax.text(45, -9, "protospacer +35..+54", fontsize=7.2, ha="center", color=MUT)
    ax.axvline(0, color=INK, lw=0.9)
    ax.text(0, 0.97, " TSS", fontsize=7.4, color=INK, va="top",
            transform=ax.get_xaxis_transform())
    ax.text(PAM[1] - TSS, 0.97, " PAM CGG", fontsize=7.0, color=INK, va="top",
            transform=ax.get_xaxis_transform())
    ax.set_xlabel("bp relative to the TSS")
    ax.set_ylabel("methylation gained\n(percentage points)")
    _ins = delta[foot]
    _nb = float(np.median(delta[(rel > -40) & (rel < 200) & ~foot]))
    ax.set_title(f"C   The footprint, measured: the four CpGs under the protospacer and PAM (blue) "
                 f"gain {_ins.min():.1f}-{_ins.max():.1f} pp against a neighbour median of {_nb:.1f} pp")
    inside, outside = delta[foot], delta[(rel > -40) & (rel < 200) & ~foot]
    FACTS["fig5A_footprint"] = {
        "cpgs_inside": [int(i + 1) for i in np.flatnonzero(foot)],
        "rel_inside": [int(x) for x in rel[foot]],
        "gain_inside_pp": [round(float(x), 1) for x in inside],
        "gain_neighbours_pp_median": round(float(np.median(outside)), 1),
        "fold": round(float(np.median(outside) / max(np.median(inside), 1e-9)), 2)}

    # B: distance from the PAM
    ax = fig.add_subplot(gs[1, 0])
    dist = rel - (PAM[1] - TSS)
    ax.axvspan(-(PAM[1] - PROTO[0]), 0, color=MUT, alpha=0.2, lw=0)
    ax.plot(dist, delta, "o", ms=3, color=ORANGE, alpha=0.8)
    ax.plot(dist[foot], delta[foot], "o", ms=5.5, color=BLUE,
            markeredgecolor=INK, markeredgewidth=0.5, label="under the footprint")
    ax.axvline(0, color=INK, lw=0.9, ls=":")
    ax.set_xlim(-400, 600)
    ax.set_xlabel("bp from the 3' end of the PAM")
    ax.set_ylabel("methylation gained (pp)")
    ax.set_title("D   Re-plotted against the editor, not the TSS")
    ax.legend(fontsize=7.2)

    # C: occupancy
    ax = fig.add_subplot(gs[1, 1])
    q = per_cpg_fisher(load("k_high"), load("k_low"))
    ax.plot(rel, -np.log10(np.clip(q, 1e-300, 1)), "o", ms=2.4, color=ORANGE)
    for (a, b), nm, yy in ((CTCF_CPG, "CTCF", 0.93), (NRF1_CPG, "NRF1", 0.80)):
        x0, x1 = rel[a - 1], rel[b - 1]
        ax.add_patch(plt.Rectangle((x0, yy * ax.get_ylim()[1]), x1 - x0,
                                   0.07 * ax.get_ylim()[1], color=BLUE, alpha=0.5))
        ax.text(x1 + 40, yy * ax.get_ylim()[1], nm, fontsize=7.4, color=BLUE, va="bottom")
    ax.axhline(-np.log10(0.05), color=INK, lw=0.9, ls=":")
    ax.set_xlabel("bp relative to the TSS")
    ax.set_ylabel("significance,\nminus log10 adjusted p")
    ax.set_title("E   ENCODE K562 occupancy over the block (provisional)")

    # D: flanking preference
    ax = fig.add_subplot(gs[2, :])
    order = ["C", "T", "A", "G"]
    data = [delta[plus2 == b] for b in order]
    bp = ax.boxplot(data, tick_labels=[f"{b}\nn={len(d)}" for b, d in zip(order, data)],
                    patch_artist=True, widths=0.55,
                    medianprops=dict(color=INK, lw=1.3),
                    flierprops=dict(marker="o", ms=2.4, markerfacecolor=MUT,
                                    markeredgecolor="none", alpha=0.6))
    for patch, b in zip(bp["boxes"], order):
        patch.set_facecolor(ORANGE if b in "CT" else BLUE)
        patch.set_alpha(0.65)
        patch.set_edgecolor(INK)
    ax.set_xlabel("base immediately 3' of the CpG (position +2) · orange = pyrimidine, blue = purine")
    ax.set_ylabel("methylation gained (pp)")
    _med = {b: float(np.median(d)) for b, d in zip(order, data)}
    _pyr = np.concatenate([data[0], data[1]]); _pur = np.concatenate([data[2], data[3]])
    from scipy.stats import mannwhitneyu
    _p = mannwhitneyu(_pyr, _pur).pvalue
    ax.set_title("F   No flanking preference at +2 is detectable here: pyrimidine (orange) median "
                 f"{np.median(_pyr):.1f} pp against purine (blue) {np.median(_pur):.1f} pp, "
                 f"Mann-Whitney p = {_p:.2f}")
    FACTS["fig5D_pyrimidine_vs_purine"] = {
        "median_pp": {b: round(v, 1) for b, v in _med.items()},
        "pyrimidine_median_pp": round(float(np.median(_pyr)), 1),
        "purine_median_pp": round(float(np.median(_pur)), 1),
        "mannwhitney_p": round(float(_p), 4),
        "reading": "the DNMT3A +2 pyrimidine preference (mechanism M2) is NOT supported by this "
                   "dataset; reported as a negative result"}
    FACTS["fig5D_plus2_median_gain_pp"] = {b: round(float(np.median(d)), 1)
                                           for b, d in zip(order, data)}

    save(fig, "fig5_position")
    plt.close(fig)


# ----------------------------------------------------------------------- fig 6
def fig6(plt):
    """Montage of the same-donor expression panels already produced by cd55-multiomics."""
    import matplotlib.image as mpimg
    panels = [("A", "regulatory_v1/a2_donors.png", "46 ENCODE samples, 19 donors"),
              ("B", "summary_v2/v11_region_means_vs_expression.png",
               "region methylation against relative CD55 expression"),
              ("C", "regulatory_v1/f1_layer_ranking.png", "139 features ranked, 11 pass 5% FDR"),
              ("D", "regulatory_v1/d3_scan_methylation.png", "unbiased positional scan"),
              ("E", "regulatory_v1/f5_predicted_vs_measured.png",
               "predicted against measured, donor held out"),
              ("F", "summary_v3_models/m7_predictions_for_edited_cells.png",
               "the edited cells sit outside the natural range")]
    have = [(k, CD55MO_FIGS / p, c) for k, p, c in panels if (CD55MO_FIGS / p).exists()]
    if not have:
        print("  fig6 skipped: no source panels found")
        return
    rows = (len(have) + 1) // 2
    fig, axes = plt.subplots(rows, 2, figsize=(11.2, 3.5 * rows))
    for ax, (k, p, cap) in zip(np.atleast_1d(axes).ravel(), have):
        ax.imshow(mpimg.imread(p))
        ax.set_title(f"{k}   {cap}", fontsize=8.6)
        ax.axis("off")
    for ax in np.atleast_1d(axes).ravel()[len(have):]:
        ax.axis("off")
    FACTS["fig6_panels"] = [str(p.relative_to(CD55MO_FIGS)) for _, p, _ in have]
    save(fig, "fig6_expression")
    plt.close(fig)


def fig4e_timecourse(plt, ref):
    """Figure 4E: the per-timepoint statistics that the source draft left as a box.

    The test is the one already used elsewhere in the paper - Fisher exact per
    CpG, CRISPRoff against unedited, Benjamini-Hochberg over the 137 - run
    separately at each timepoint instead of once.

    Day 28 is drawn pale because it is 12 edited molecules against 24, two
    orders of magnitude below the other two. It is drawn at all because the
    answer turned out not to be the expected one: the effect there is large
    enough that half the CpGs still clear a corrected 0.05. Shallow is not the
    same as uninformative, and the figure should show which it is.
    """
    thr = "0.7"
    days = [("Day 6", "d6_un", "d6_cr", BLUE, "-", "donor 1"),
            ("Day 28", "d28_un", "d28_cr", MUT, ":", "donor 2"),
            ("Day 35", "d35_un", "d35_cr", ORANGE, "-", "donor 2")]
    fig = plt.figure(figsize=(12.4, 4.4))
    gs = fig.add_gridspec(1, 4, width_ratios=[2.4, 2.4, 1.0, 1.0], wspace=0.55)
    axq = fig.add_subplot(gs[0, 0])
    axd = fig.add_subplot(gs[0, 1], sharex=axq)
    axn = fig.add_subplot(gs[0, 2])
    axp = fig.add_subplot(gs[0, 3])

    rows, counts = [], []
    for name, ku, kc, col, ls, donor in days:
        un, cr = load(ku, thr), load(kc, thr)
        q = per_cpg_fisher(cr, un)
        d = (cr.mean(axis=0) - un.mean(axis=0)) * 100
        sig = int((q < 0.05).sum())
        counts.append(dict(day=name, donor=donor, n_unedited=len(un), n_crisproff=len(cr),
                           n_significant=sig,
                           median_gain=float(np.median(d)),
                           min_q=float(q.min())))
        lab = f"{name}, {donor}  (n = {len(cr):,} / {len(un):,})"
        axq.plot(ref["rel"], -np.log10(np.maximum(q, 1e-300)), ls,
                 lw=1.3, color=col, label=lab,
                 alpha=0.95 if name != "Day 28" else 0.55)
        axd.plot(ref["rel"], d, ls, lw=1.3, color=col, alpha=0.95 if name != "Day 28" else 0.55)
        rows.append((name, q, d))

    # the target is 23 bp on a 6,400 bp axis, so it is marked, not shaded
    target = (PROTO[0] + PAM[1]) / 2 - TSS
    for ax in (axq, axd):
        ax.axvline(target, color=INK, lw=0.9, ls=(0, (2, 2)), alpha=0.6, zorder=1)
        ax.annotate("editor target, 23 bp", xy=(target, 0.985),
                    xycoords=("data", "axes fraction"), xytext=(3, 0),
                    textcoords="offset points", ha="left", va="top", rotation=90,
                    fontsize=6.6, color=INK,
                    bbox=dict(facecolor="white", edgecolor="none", pad=0.9))
        ax.set_xlabel("bp relative to the TSS")

    axq.set_yscale("symlog", linthresh=2.0)
    axq.set_ylim(0, 600)
    axq.set_yticks([0, 1, 2, 10, 100, 300])
    axq.set_yticklabels(["0", "1", "2", "10", "100", "300"])
    axq.axhline(300, color=MUT, lw=0.8, ls=(0, (1, 2)))
    axq.text(ref["rel"].min(), 300, " q underflows here", fontsize=6.6, color=MUT,
             va="bottom", ha="left")
    axq.axhline(-np.log10(0.05), color=INK, lw=0.8, ls=(0, (4, 3)))
    axq.text(ref["rel"].max(), -np.log10(0.05), "q = 0.05 ", fontsize=7.0, color=INK,
             va="bottom", ha="right")
    axq.set_ylabel("minus log10 q, symlog\n(Fisher, BH over 137)")
    axq.set_title("E   Tested separately at each timepoint")
    axq.legend(fontsize=6.8, loc="lower left", bbox_to_anchor=(0.0, 0.015),
               frameon=True, framealpha=0.92, edgecolor="none")
    axd.axhline(0, color=INK, lw=0.8)
    axd.set_ylabel("methylation gained\n(percentage points, floor estimate)")
    axd.set_title("     The same, as an effect size")

    cnt = pd.DataFrame(counts)
    from matplotlib.colors import to_rgba
    bars = [to_rgba(BLUE, 0.95), to_rgba(MUT, 0.55), to_rgba(ORANGE, 0.95)]
    axn.bar(range(len(cnt)), cnt.n_significant, color=bars)
    axn.set_xticks(range(len(cnt)))
    axn.set_xticklabels([d.replace(" ", chr(10)) for d in cnt.day], fontsize=7.2)
    axn.set_ylabel("CpGs with q < 0.05")
    axn.set_ylim(0, 150)
    axn.set_title("     CpGs that clear it")
    for i, r in enumerate(cnt.itertuples()):
        axn.text(i, r.n_significant, f" {r.n_significant}", ha="center", va="bottom",
                 fontsize=7.4, color=INK)

    axp.bar(range(len(cnt)), cnt.n_crisproff, color=bars)
    axp.set_yscale("log")
    axp.set_ylim(8, 9000)
    axp.set_xticks(range(len(cnt)))
    axp.set_xticklabels([d.replace(" ", chr(10)) for d in cnt.day], fontsize=7.2)
    axp.set_ylabel("edited molecules sequenced")
    axp.set_title("     Molecules behind it")
    for i, r in enumerate(cnt.itertuples()):
        axp.text(i, r.n_crisproff, f" {r.n_crisproff:,}", ha="center", va="bottom",
                 fontsize=7.4, color=INK)

    FACTS["fig4e_timecourse"] = dict(threshold=thr, per_day=counts)
    save(fig, "fig4e_timecourse_stats")


def main():
    OUT.mkdir(exist_ok=True)
    plt = style()
    ref = reference()
    print("building manuscript figures")
    fig1(plt, ref)
    fig2(plt, ref)
    fig3(plt)
    fig4(plt, ref)
    fig4e_timecourse(plt, ref)
    fig5(plt, ref)
    fig6(plt)
    (OUT / "facts_manuscript_figures.json").write_text(json.dumps(FACTS, indent=2), encoding="utf-8")
    print(f"  wrote facts_manuscript_figures.json")


if __name__ == "__main__":
    main()
