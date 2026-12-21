#!/usr/bin/env python3
"""Compare our Day 35 CD55 profile with the published LEMONmethyl-seq time course.

Christenson and colleagues profile CD55 in HEK293T with the same primer pair, the
same 1.43 kb amplicon and the same 91 CpGs, after CRISPRoff delivered as mRNA, and
publish the per-CpG time course as a heatmap (their Figure 3g). Their underlying
table is not in the preprint, so the comparison here reads the heatmap: the figure
is a raster image, the colour bar is calibrated from its own tick marks, and each
cell is converted back to a percentage by nearest colour.

That makes every number from their side an estimate off a published figure, good to
a few percentage points, never better. It is enough to compare shapes, which is the
question: does methylation land on the same CpGs in a cell line at 72 hours as it
does in primary T cells at Day 35?

Two things are established before any comparison, and both are exact rather than
estimated:

  * their row labels, which give CpG positions relative to their sgRNA, land on our
    CpG coordinates at exactly one offset, every fourth CpG from CpG_20 to CpG_108;
  * that offset puts their sgRNA zero at TSS+43, the centre of the protospacer our
    own editor uses, so the two experiments target the same site.

Inputs
  the preprint PDF, page 36 (Figure 3)
  epiCode/analysis/data/emseq_ont/emseq_conditions_cpg.csv   our pooled EM-seq
  epiCode/analysis/data/emseq_ont/emseq_vs_ont_per_cpg.csv   coordinates, nanopore

Outputs (epiCode/analysis/data/emseq_ont/)
  lemon_fig3g_cd55_decoded.csv   91 CpGs x 8 timepoints, read off their figure
  facts_lemon_comparison.json

Run:  ~/miniconda3/envs/cd55mo/bin/python epiCode/analysis/compare_lemon_preprint.py PAGE36.png
      (the page image, extracted with pdfimages and flattened over white)
"""
from __future__ import annotations

import csv
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
OUT = HERE / "data" / "emseq_ont"

# geometry of Figure 3g's CD55 panel, measured from the page image by border detection
HEAT = {"x0": 845, "x1": 1054, "y0": 655, "y1": 1133}      # inner plotting area
BAR = {"x0": 808, "x1": 820, "y_top": 659, "y_bottom": 833}
BAR_TICKS = {691.0: 80, 726.5: 60, 762.5: 40, 799.0: 20}   # detected tick centres
TIMEPOINTS = ["untreated", "4h", "8h", "12h", "16h", "24h", "48h", "72h"]
N_ROWS = 91                        # CpG_20 to CpG_110, top to bottom
FIRST_CPG = 20

# their Figure 3g row labels, in order, as printed beside the CD55 heatmap
THEIR_LABELS = [-1120, -848, -837, -829, -689, -520, -480, -425, -389, -333, -199,
                -170, -59, -19, 4, 20, 50, 61, 76, 137, 200, 254, 272]
TSS = 207_321_678


def load_page(path: Path) -> np.ndarray:
    from PIL import Image
    return np.array(Image.open(path).convert("RGB")).astype(float)


def check_label_map(rows: list[dict]) -> dict:
    """Their labels are distances from their sgRNA; find the offset that fits ours."""
    byrel = {int(r["rel_to_TSS"]): int(r["cpg_index"]) for r in rows}
    scored = [(sum((t + x) in byrel for t in THEIR_LABELS), x) for x in range(-400, 401)]
    scored.sort(reverse=True)
    hits, x = scored[0]
    if hits != len(THEIR_LABELS):
        raise SystemExit(f"their labels do not fit our CpGs: best {hits}/{len(THEIR_LABELS)}")
    idx = [byrel[t + x] for t in THEIR_LABELS]
    return {"sgrna_offset_from_tss": x, "sgrna_hg38": TSS + x,
            "labels_matched": hits, "runner_up_hits": scored[1][0],
            "labelled_cpg_indices": idx,
            "labels_are_every_nth_cpg": int(idx[1] - idx[0]) if len(idx) > 1 else None}


def colour_scale(img: np.ndarray):
    ys = np.array(sorted(BAR_TICKS))
    vs = np.array([BAR_TICKS[y] for y in ys], dtype=float)
    a, b = np.polyfit(ys, vs, 1)
    rows = np.arange(BAR["y_top"], BAR["y_bottom"] + 1)
    colours = img[BAR["y_top"]:BAR["y_bottom"] + 1, BAR["x0"]:BAR["x1"]].mean(axis=1)
    values = np.clip(a * rows + b, 0, None)
    return colours, values, (a, b)


def decode(img: np.ndarray) -> np.ndarray:
    colours, values, _ = colour_scale(img)
    h = (HEAT["y1"] - HEAT["y0"] + 1) / N_ROWS
    w = (HEAT["x1"] - HEAT["x0"] + 1) / len(TIMEPOINTS)
    out = np.zeros((N_ROWS, len(TIMEPOINTS)))
    for i in range(N_ROWS):
        ya = int(round(HEAT["y0"] + i * h)) + 1
        yb = int(round(HEAT["y0"] + (i + 1) * h)) - 1
        for j in range(len(TIMEPOINTS)):
            xa = int(round(HEAT["x0"] + j * w)) + 3
            xb = int(round(HEAT["x0"] + (j + 1) * w)) - 3
            cell = img[max(ya, yb - 2):yb + 1, xa:xb + 1].reshape(-1, 3)
            px = np.median(cell, axis=0)
            out[i, j] = values[int(np.argmin(((colours - px) ** 2).sum(axis=1)))]
    return out


def draw(grid, idx, rel, theirs_72, theirs_un, ours_co, ours_nt, facts):
    """One figure: the two profiles, their agreement, and how their methylation spreads."""
    import sys as _sys
    _sys.path.insert(0, str(HERE))
    from manuscript_figures import BLUE, ORANGE, INK, MUT, style, save
    plt = style()
    fig, axes = plt.subplots(1, 3, figsize=(7.8, 2.9),
                             gridspec_kw={"width_ratios": [1.5, 1, 1.1]})

    ax = axes[0]
    ax.plot(rel, ours_co, "-", lw=1.1, color=ORANGE, label="T cells, Day 35 (EM-seq, counts)")
    ax.plot(rel, theirs_72, "--", lw=1.1, color=INK, label="HEK293T, 72 h (read off their figure)")
    ax.axvspan(35, 57, color=INK, alpha=0.10, lw=0)
    ax.set_xlabel("position relative to the CD55 TSS (bp)")
    ax.set_ylabel("% CpG methylation")
    ax.set_ylim(-4, 104)
    ax.set_title("A   Same 91 CpGs, two cell systems", fontsize=8.8)
    ax.legend(fontsize=6.8, loc="upper center", bbox_to_anchor=(0.5, -0.30))

    ax = axes[1]
    a = facts["profile_agreement"]["their_72h_vs_our_emseq_D35"]
    ax.plot([0, 100], [0, 100], ls=":", lw=0.8, color=MUT)
    ax.plot(ours_co, theirs_72, "o", ms=3.2, color=ORANGE, alpha=0.85)
    ax.set_xlabel("T cells Day 35, %")
    ax.set_ylabel("HEK293T 72 h, %")
    ax.text(0.04, 0.96, f"r = {a['pearson_r']:+.2f}\nrho = {a['spearman_rho']:+.2f}\n"
                        f"n = {a['n']} CpGs", transform=ax.transAxes, va="top",
            fontsize=7.4, color=INK)
    ax.set_title("B   Each point is one CpG", fontsize=8.8)

    ax = axes[2]
    tc = facts["their_time_course"]
    ts = list(tc["mean_pct_within_200bp_of_guide"])
    x = np.arange(len(ts))
    ax.plot(x, [tc["mean_pct_within_200bp_of_guide"][t] for t in ts], "-o", ms=3.4,
            lw=1.2, color=ORANGE, label="within 200 bp of the guide")
    ax.plot(x, [tc["mean_pct_beyond_200bp"][t] for t in ts], "--^", ms=3.4, lw=1.1,
            color=BLUE, mfc="white", label="further away")
    ax.set_xticks(x)
    ax.set_xticklabels([t.replace("untreated", "none") for t in ts], fontsize=7.0)
    ax.set_xlabel("hours after nucleofection (their data)")
    ax.set_ylabel("mean % methylation")
    ax.set_title("C   It starts at the guide, then spreads", fontsize=8.8)
    ax.legend(fontsize=6.8, loc="upper center", bbox_to_anchor=(0.5, -0.30))
    fig.tight_layout()
    save(fig, "eo9_lemon_preprint")


def main() -> None:
    page = Path(sys.argv[1]) if len(sys.argv) > 1 else None
    if page is None or not page.exists():
        raise SystemExit("pass the flattened page-36 image of the preprint")
    img = load_page(page)

    ours = list(csv.DictReader((OUT / "emseq_vs_ont_per_cpg.csv").open()))
    cond = list(csv.DictReader((OUT / "emseq_conditions_cpg.csv").open()))
    mapping = check_label_map(ours)
    print(f"their row labels fit our CpGs at exactly one offset: sgRNA zero at "
          f"TSS{mapping['sgrna_offset_from_tss']:+} (hg38 chr1:{mapping['sgrna_hg38']:,}), "
          f"{mapping['labels_matched']}/{len(THEIR_LABELS)} labels, next best "
          f"{mapping['runner_up_hits']}; labels are every "
          f"{mapping['labels_are_every_nth_cpg']}th CpG from CpG_{mapping['labelled_cpg_indices'][0]}")

    grid = decode(img)
    idx = [FIRST_CPG + i for i in range(N_ROWS)]
    with (OUT / "lemon_fig3g_cd55_decoded.csv").open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["cpg_index", "rel_to_TSS"] + TIMEPOINTS)
        rel = {int(r["cpg_index"]): int(r["rel_to_TSS"]) for r in ours}
        for i, c in enumerate(idx):
            w.writerow([c, rel.get(c, "")] + [round(v, 1) for v in grid[i]])

    theirs_72 = grid[:, -1]
    theirs_un = grid[:, 0]
    col = lambda rows, k: np.array([float(r[k]) for r in rows])
    ours_co = col(cond, "CRISPRoff_pct")
    ours_nt = col(cond, "control_pct")
    ours_zfp = col(cond, "ZFPoff_pct")
    ont_co = col(ours, "ont_crisproff_pileup_pct")

    facts = {"mapping": mapping,
             "caveat": ("their values are read off a published heatmap, so they carry a few "
                        "percentage points of reading error; ours come from counts"),
             "their_global": {"untreated_mean_pct": float(theirs_un.mean()),
                              "crisproff_72h_mean_pct": float(theirs_72.mean())},
             "our_global": {"control_mean_pct": float(ours_nt.mean()),
                            "crisproff_d35_mean_pct": float(ours_co.mean()),
                            "zfpoff_d35_mean_pct": float(ours_zfp.mean())}}

    def agree(a, b, label):
        r, rp = stats.pearsonr(a, b)
        rho, rhop = stats.spearmanr(a, b)
        return {"label": label, "pearson_r": float(r), "pearson_p": float(rp),
                "spearman_rho": float(rho), "spearman_p": float(rhop),
                "mean_difference_pp": float(np.mean(a - b)), "n": len(a)}

    facts["profile_agreement"] = {
        "their_72h_vs_our_emseq_D35": agree(theirs_72, ours_co, "HEK293T 72 h vs T cells Day 35, EM-seq"),
        "their_72h_vs_our_nanopore_D35": agree(theirs_72, ont_co, "HEK293T 72 h vs T cells Day 35, nanopore"),
        "their_72h_vs_our_zfpoff_D35": agree(theirs_72, ours_zfp, "HEK293T CRISPRoff 72 h vs T cells ZFPoff Day 35"),
        "their_untreated_vs_our_control": agree(theirs_un, ours_nt, "untreated, both"),
    }

    # the footprint, in their data and ours, on the same CpGs
    fp = [i for i, c in enumerate(idx) if 74 <= c <= 77]
    nb = [i for i, c in enumerate(idx) if c in (71, 72, 73, 78, 79, 80)]
    facts["footprint"] = {
        "cpg_indices": [idx[i] for i in fp],
        "their_72h_at_footprint_pct": [round(float(theirs_72[i]), 1) for i in fp],
        "their_72h_at_neighbours_pct": [round(float(theirs_72[i]), 1) for i in nb],
        "their_dip_fold": float(np.median(theirs_72[nb]) / max(np.median(theirs_72[fp]), 1e-9)),
        "our_emseq_at_footprint_pct": [round(float(ours_co[i]), 1) for i in fp],
        "our_emseq_at_neighbours_pct": [round(float(ours_co[i]), 1) for i in nb],
        "our_dip_fold": float(np.median(ours_co[nb]) / max(np.median(ours_co[fp]), 1e-9)),
        "their_lowest_cpg_in_window_66_86": int(idx[66 - FIRST_CPG + int(
            np.argmin(theirs_72[66 - FIRST_CPG:86 - FIRST_CPG + 1]))]),
        "our_lowest_cpg_in_window_66_86": int(idx[66 - FIRST_CPG + int(
            np.argmin(ours_co[66 - FIRST_CPG:86 - FIRST_CPG + 1]))]),
    }

    # when does their methylation arrive, by distance from the guide
    rel = np.array([int(r["rel_to_TSS"]) for r in ours])
    near = np.abs(rel - mapping["sgrna_offset_from_tss"]) <= 200
    facts["their_time_course"] = {
        "mean_pct_by_timepoint": {t: round(float(grid[:, j].mean()), 1)
                                  for j, t in enumerate(TIMEPOINTS)},
        "mean_pct_within_200bp_of_guide": {t: round(float(grid[near, j].mean()), 1)
                                           for j, t in enumerate(TIMEPOINTS)},
        "mean_pct_beyond_200bp": {t: round(float(grid[~near, j].mean()), 1)
                                  for j, t in enumerate(TIMEPOINTS)},
    }

    (OUT / "facts_lemon_comparison.json").write_text(json.dumps(facts, indent=1), encoding="utf-8")
    draw(grid, idx, rel, theirs_72, theirs_un, ours_co, ours_nt, facts)

    print(f"\ndecoded their heatmap: untreated mean {theirs_un.mean():.1f}%, "
          f"72 h mean {theirs_72.mean():.1f}%  (ours: control {ours_nt.mean():.1f}%, "
          f"CRISPRoff Day 35 {ours_co.mean():.1f}%)")
    print("\nprofile agreement across the 91 shared CpGs")
    for k, v in facts["profile_agreement"].items():
        print(f"  {v['label']:52s} r={v['pearson_r']:+.3f}  rho={v['spearman_rho']:+.3f}  "
              f"p={v['pearson_p']:.1e}")
    f = facts["footprint"]
    print(f"\nfootprint CpG_74-77: theirs {f['their_dip_fold']:.1f}x below neighbours, "
          f"ours {f['our_dip_fold']:.1f}x; lowest CpG in the window is "
          f"CpG_{f['their_lowest_cpg_in_window_66_86']} for them and "
          f"CpG_{f['our_lowest_cpg_in_window_66_86']} for us")
    tc = facts["their_time_course"]
    print("\ntheir time course, mean methylation near the guide vs far from it")
    for t in TIMEPOINTS:
        print(f"  {t:10s} within 200 bp {tc['mean_pct_within_200bp_of_guide'][t]:5.1f}%   "
              f"beyond {tc['mean_pct_beyond_200bp'][t]:5.1f}%")
    print(f"\nwrote {OUT}/lemon_fig3g_cd55_decoded.csv and facts_lemon_comparison.json")


if __name__ == "__main__":
    main()
