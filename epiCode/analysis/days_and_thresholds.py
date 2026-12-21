#!/usr/bin/env python3
"""Which nanopore threshold to quote against EM-seq, and how Day 35 differs from Day 6.

Two questions, one script, because both are answered from the same arrays.

1. Threshold. The project keeps every nanopore readout at two call thresholds, 0.7
   and 0.995, and the pileups can be made at either. EM-seq, which measures the same
   molecules by converting them, is the only outside standard available, so the
   thresholds can be judged rather than argued about: take each nanopore variant,
   compare it to EM-seq at the 91 CpGs they share, and look at the bias.

2. Time. Day 6, Day 28 and Day 35 exist as processed arrays. Day 28 has 12 edited
   and 24 control molecules, which is too few for a per-CpG statement and is
   reported as a level only. Day 6 and Day 35 are deep enough to compare profile
   against profile.

A caveat the files cannot settle: Day 6 comes from a December 2024 run and Day 35
from September and October 2025, so they are different experiments. Whether they
are the same donor has to come from the lab notebook, and the report says so.

Outputs (epiCode/analysis/data/emseq_ont/)
  facts_days_thresholds.json
  figures/eo11_days_thresholds.png

Run:  ~/miniconda3/envs/cd55mo/bin/python epiCode/analysis/days_and_thresholds.py
"""
from __future__ import annotations

import csv
import json
import re
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
OUT = HERE / "data" / "emseq_ont"
EPICAUS = Path("/home/michalula/code/epiCausality/epiCode/analyze_ont_data/T2T_v2.0_mapped/T_cells")

# one canonical array per condition and threshold; chosen by molecule count in the name
ARRAYS = {
    ("day6", "CRISPRoff", 0.7): ("day_6/croff", "*mC0.7_*modBaseQ10*numFWD802*"),
    ("day6", "CRISPRoff", 0.995): ("day_6/croff", "*mC0.995_*modBaseQ10*numFWD802*"),
    ("day6", "control", 0.7): ("day_6/unedited", "*mC0.7_*numFWD490*"),
    ("day6", "control", 0.995): ("day_6/unedited", "*mC0.995_*numFWD490*"),
    ("day28", "CRISPRoff", 0.7): ("day_28/croff", "*mC0.7_*numFWD6_numRVS6*"),
    ("day28", "control", 0.7): ("day_28/unedited", "*mC0.7_*numFWD6_numRVS18*"),
    ("day35", "CRISPRoff", 0.7): ("day_35/croff/replica_1", "*mC0.7_*numFWD104*"),
    ("day35", "CRISPRoff", 0.995): ("day_35/croff/replica_1", "*mC0.995_*numFWD104*"),
    ("day35", "CRISPRoff_rep2b", 0.7): ("day_35/croff/replica_2b", "*mC0.7_*numFWD78*"),
    ("day35", "control", 0.7): ("day_35/unedited/merged_2libraries", "*mC0.7_*numFWD87*"),
    ("day35", "control", 0.995): ("day_35/unedited/merged_2libraries", "*mC0.995_*numFWD87*"),
}
PILEUPS = {("control", "pileup 0.7"): "day35_NT_thr0.7.bed",
           ("control", "pileup 0.995"): "day35_NT_thr0.995.bed",
           ("control", "pileup unfiltered"): "day35_NT_nofilter.bed",
           ("CRISPRoff", "pileup 0.7"): "day35_CRISPRoff_thr0.7.bed",
           ("CRISPRoff", "pileup 0.995"): "day35_CRISPRoff_thr0.995.bed",
           ("CRISPRoff", "pileup unfiltered"): "day35_CRISPRoff_nofilter.bed"}
FOOTPRINT, NEIGHBOURS = (74, 77), (71, 72, 73, 78, 79, 80)


def find(spec) -> Path | None:
    d, pat = spec
    hits = sorted((EPICAUS / d).rglob("CG_137_padded_reads_" + pat + ".npy"))
    return hits[0] if hits else None


def floor_profile(path: Path) -> tuple[np.ndarray, int]:
    a = np.load(path)
    return 100.0 * np.nansum(a == 1, axis=0) / a.shape[0], a.shape[0]


def pileup_profile(path: Path, cmap, order) -> np.ndarray:
    d = {}
    for line in path.open():
        f = line.split("\t")
        if int(f[9]):
            d[int(f[1]) + 1] = 100 * int(f[11]) / int(f[9])
    return np.array([d.get(int(cmap[p]["t2t_start"]), np.nan) for p in order])


def retention(path: Path) -> float:
    """Share of calls the threshold throws away, from the pileup's own columns."""
    mod = canon = fail = 0
    for line in path.open():
        f = line.split("\t")
        mod += int(f[11]); canon += int(f[12]); fail += int(f[15])
    return 100.0 * fail / max(mod + canon + fail, 1)


def agree(x, y) -> dict:
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    return {"n": int(ok.sum()), "pearson_r": float(np.corrcoef(x, y)[0, 1]),
            "spearman_rho": float(stats.spearmanr(x, y).statistic),
            "bias_pp": float(np.mean(y - x)),
            "median_abs_diff_pp": float(np.median(np.abs(y - x))),
            "rmse_pp": float(np.sqrt(np.mean((y - x) ** 2)))}


def dip(profile, idx_of) -> float:
    fp = [profile[idx_of[c]] for c in range(FOOTPRINT[0], FOOTPRINT[1] + 1) if c in idx_of]
    nb = [profile[idx_of[c]] for c in NEIGHBOURS if c in idx_of]
    return float(np.median(nb) / max(np.median(fp), 1e-9))


def main() -> None:
    cmap = {int(r["amplicon_pos"]): r for r in
            csv.DictReader((OUT / "emseq_vs_ont_per_cpg.csv").open())}
    order = sorted(cmap)
    keep = [int(cmap[p]["cpg_index"]) - 1 for p in order]
    idx_of = {int(cmap[p]["cpg_index"]): i for i, p in enumerate(order)}
    cond_rows = list(csv.DictReader((OUT / "emseq_conditions_cpg.csv").open()))
    emseq = {c: np.array([float(r[f"{c}_pct"]) for r in cond_rows])
             for c in ("control", "CRISPRoff", "ZFPoff")}

    prof, nmol = {}, {}
    for key, spec in ARRAYS.items():
        f = find(spec)
        if f is None:
            print(f"  no array for {key}")
            continue
        p, n = floor_profile(f)
        prof[key], nmol[key] = p, n

    facts = {"threshold_choice": {}, "days": {}}

    # ---- 1. which nanopore variant sits closest to EM-seq, at Day 35
    for cond in ("control", "CRISPRoff"):
        rows = {}
        for thr in (0.7, 0.995):
            k = ("day35", cond, thr)
            if k in prof:
                rows[f"filtered array {thr}"] = agree(emseq[cond], prof[k][keep]) | {
                    "n_molecules": nmol[k]}
        for (c, label), fname in PILEUPS.items():
            if c != cond or not (OUT / fname).exists():
                continue
            pr = pileup_profile(OUT / fname, cmap, order)
            rows[label] = agree(emseq[cond], pr) | {
                "calls_discarded_pct": round(retention(OUT / fname), 1)}
        facts["threshold_choice"][cond] = rows

    # ---- 2. the days
    for day in ("day6", "day28", "day35"):
        entry = {}
        for cond in ("control", "CRISPRoff", "CRISPRoff_rep2b"):
            for thr in (0.7, 0.995):
                k = (day, cond, thr)
                if k in prof:
                    entry[f"{cond} {thr}"] = {
                        "n_molecules": nmol[k],
                        "mean_pct_137": float(prof[k].mean()),
                        "mean_pct_91": float(prof[k][keep].mean())}
        for thr in (0.7, 0.995):
            kc, ku = (day, "CRISPRoff", thr), (day, "control", thr)
            if kc in prof and ku in prof:
                gain = prof[kc][keep] - prof[ku][keep]
                entry[f"gain {thr}"] = {"mean_pp": float(gain.mean()),
                                        "footprint_dip_fold": dip(gain, idx_of)}
        facts["days"][day] = entry

    # profile agreement between days, at 0.7, on the 91 CpGs
    pairs = {}
    for cond in ("control", "CRISPRoff"):
        a, b = ("day6", cond, 0.7), ("day35", cond, 0.7)
        if a in prof and b in prof:
            pairs[f"{cond}, Day 6 vs Day 35"] = agree(prof[a][keep], prof[b][keep])
    ga = {d: prof[(d, "CRISPRoff", 0.7)][keep] - prof[(d, "control", 0.7)][keep]
          for d in ("day6", "day35") if (d, "CRISPRoff", 0.7) in prof and (d, "control", 0.7) in prof}
    if len(ga) == 2:
        pairs["gain profile, Day 6 vs Day 35"] = agree(ga["day6"], ga["day35"])
    facts["between_days"] = pairs
    facts["caveat_donor"] = ("Day 6 comes from a December 2024 run and Day 35 from September and "
                             "October 2025; whether they share a donor is not in the files")

    (OUT / "facts_days_thresholds.json").write_text(json.dumps(facts, indent=1), encoding="utf-8")

    print("1. Nanopore against EM-seq at Day 35, over the 91 shared CpGs")
    for cond, rows in facts["threshold_choice"].items():
        print(f"  {cond}")
        for label, v in rows.items():
            extra = (f", {v['calls_discarded_pct']}% of calls discarded"
                     if "calls_discarded_pct" in v else f", {v['n_molecules']} molecules")
            print(f"    {label:22s} bias {v['bias_pp']:+6.1f} pp   r {v['pearson_r']:+.3f}   "
                  f"median diff {v['median_abs_diff_pp']:5.1f} pp{extra}")

    print("\n2. The days, floor estimates over all 137 CpGs")
    for day, e in facts["days"].items():
        bits = [f"{k} = {v['mean_pct_137']:.1f}% ({v['n_molecules']} mol)"
                for k, v in e.items() if "n_molecules" in v and k.endswith("0.7")]
        print(f"  {day:6s} " + ";  ".join(bits))
        for k, v in e.items():
            if k.startswith("gain"):
                print(f"         {k}: {v['mean_pp']:+.1f} pp, footprint dip "
                      f"{v['footprint_dip_fold']:.1f}x")
    print("\n3. Profiles between days")
    for k, v in pairs.items():
        print(f"  {k:32s} r={v['pearson_r']:+.3f}  rho={v['spearman_rho']:+.3f}  "
              f"bias {v['bias_pp']:+.1f} pp")

    draw(facts, prof, keep, order, cmap, emseq, ga)
    print(f"\nwrote {OUT}/facts_days_thresholds.json")


def draw(facts, prof, keep, order, cmap, emseq, ga):
    import sys as _sys
    _sys.path.insert(0, str(HERE))
    from manuscript_figures import BLUE, ORANGE, INK, MUT, style, save
    plt = style()
    fig, axes = plt.subplots(1, 3, figsize=(8.2, 3.0),
                             gridspec_kw={"width_ratios": [1.25, 1.45, 1]})

    ax = axes[0]
    labels, biases, cols = [], [], []
    for cond, col in (("control", BLUE), ("CRISPRoff", ORANGE)):
        for label, v in facts["threshold_choice"][cond].items():
            labels.append(f"{'NT' if cond == 'control' else 'CRoff'}  {label}")
            biases.append(v["bias_pp"])
            cols.append(col)
    y = np.arange(len(labels))
    ax.barh(y, biases, 0.68, color=cols, edgecolor=INK, linewidth=0.5)
    ax.axvline(0, color=INK, lw=1.0)
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=6.6)
    ax.invert_yaxis()
    ax.set_xlabel("nanopore minus EM-seq, pp")
    ax.set_title("A   Which nanopore number to quote", fontsize=8.8)

    ax = axes[1]
    rel = np.array([int(cmap[p]["rel_to_TSS"]) for p in order])
    if "day6" in ga:
        ax.plot(rel, ga["day6"], "-", lw=1.1, color=BLUE, label="Day 6 gain")
    if "day35" in ga:
        ax.plot(rel, ga["day35"], "-", lw=1.1, color=ORANGE, label="Day 35 gain")
    ax.plot(rel, emseq["CRISPRoff"] - emseq["control"], ":", lw=1.1, color=INK,
            label="Day 35 gain, EM-seq")
    ax.axvspan(35, 57, color=INK, alpha=0.10, lw=0)
    ax.axhline(0, color=MUT, lw=0.8)
    ax.set_xlabel("position relative to the TSS (bp)")
    ax.set_ylabel("methylation gained, pp")
    ax.set_title("B   The same shape, six days or five weeks in", fontsize=8.8)
    ax.legend(fontsize=6.8, loc="upper center", bbox_to_anchor=(0.5, -0.28), ncol=3)

    ax = axes[2]
    if len(ga) == 2:
        v = facts["between_days"]["gain profile, Day 6 vs Day 35"]
        ax.plot([-10, 100], [-10, 100], ls=":", lw=0.8, color=MUT)
        ax.plot(ga["day6"], ga["day35"], "o", ms=3.2, color=ORANGE, alpha=0.85)
        ax.text(0.05, 0.95, f"r = {v['pearson_r']:+.2f}\nbias = {v['bias_pp']:+.1f} pp",
                transform=ax.transAxes, va="top", fontsize=7.4, color=INK)
    ax.set_xlabel("Day 6 gain, pp")
    ax.set_ylabel("Day 35 gain, pp")
    ax.set_title("C   Gain at each CpG", fontsize=8.8)
    fig.tight_layout()
    save(fig, "eo11_days_thresholds")


if __name__ == "__main__":
    main()
