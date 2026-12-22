#!/usr/bin/env python3
"""The two Day 35 CRISPRoff nanopore libraries, compared on their own.

One donor, Day 35, CRISPRoff, sequenced twice: replicate 1 from the September 2025
run and replicate 2B from the October 2025 run. Everything else in this project
treats them as interchangeable or uses only the first. This asks directly whether
they are the same measurement, at four levels.

  reads       how much data each library actually contributes, and of what quality
  positions   methylation at each CpG, by three statistics and both strands
  tests       which CpGs differ more than counting noise allows
  molecules   the distributions behind the means, not just the means

Nothing here needs EM-seq; it is a self-contained comparison of two nanopore
libraries. Where EM-seq appears it is only as a reference line.

Outputs (epiCode/analysis/data/emseq_ont/)
  rep1_vs_rep2_per_cpg.csv     one row per CpG, both replicates, every statistic
  facts_rep1_vs_rep2.json
  figures/eo12_rep1_vs_rep2.png

Run:  ~/miniconda3/envs/cd55mo/bin/python epiCode/analysis/rep1_vs_rep2.py
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
OUT = HERE / "data" / "emseq_ont"
EPICAUS = Path("/home/michalula/code/epiCausality/epiCode/analyze_ont_data/T2T_v2.0_mapped/"
               "T_cells/day_35")
READS = {"rep1": EPICAUS / "croff/replica_1/analyze_single_reads/indels_mismatches_count.csv",
         "rep2": EPICAUS / "croff/replica_2b/analyze_single_reads/indels_mismatches_count.csv"}
ARRAYS = {("rep1", 0.7): ("croff/replica_1", "*mC0.7_*numFWD104*"),
          ("rep1", 0.995): ("croff/replica_1", "*mC0.995_*numFWD104*"),
          ("rep2", 0.7): ("croff/replica_2b", "*mC0.7_*numFWD78*"),
          ("rep2", 0.995): ("croff/replica_2b", "*mC0.995_*numFWD78*")}
PILEUPS = {("rep1", "0.7"): "day35_CRISPRoff_thr0.7.bed",
           ("rep1", "0.995"): "day35_CRISPRoff_thr0.995.bed",
           ("rep1", "unfiltered"): "day35_CRISPRoff_nofilter.bed",
           ("rep2", "0.7"): "day35_CRISPRoff_rep2_thr0.7.bed",
           ("rep2", "0.995"): "day35_CRISPRoff_rep2_thr0.995.bed",
           ("rep2", "unfiltered"): "day35_CRISPRoff_rep2_nofilter.bed"}
BYSTRAND = {"rep1": "day35_CRISPRoff_thr0.7_bystrand.bed",
            "rep2": "day35_CRISPRoff_rep2_thr0.7_bystrand.bed"}
FOOTPRINT = (74, 77)


def bh(p):
    p = np.asarray(p, float)
    n, order = p.size, np.argsort(p)
    adj, run = np.empty(n), 1.0
    for rank, i in zip(range(n, 0, -1), order[::-1]):
        run = min(run, p[i] * n / rank)
        adj[i] = run
    return adj


def read_counts(path: Path) -> dict:
    """Per-CpG counts from a bedMethyl, keyed by 1-based position."""
    d = {}
    for line in path.open():
        f = line.split("\t")
        d[int(f[1]) + 1] = {"mod": int(f[11]), "canon": int(f[12]), "valid": int(f[9]),
                            "fail": int(f[15])}
    return d


def main() -> None:
    cmap = {int(r["amplicon_pos"]): r for r in
            csv.DictReader((OUT / "emseq_vs_ont_per_cpg.csv").open())}
    order = sorted(cmap)
    t2t = [int(cmap[p]["t2t_start"]) for p in order]
    idx = [int(cmap[p]["cpg_index"]) for p in order]
    rel = np.array([int(cmap[p]["rel_to_TSS"]) for p in order])
    cond_rows = list(csv.DictReader((OUT / "emseq_conditions_cpg.csv").open()))
    emseq = np.array([float(r["CRISPRoff_pct"]) for r in cond_rows])

    facts = {"design": {
        "replicate_1": "20250908_nCATs_T_CRoff_Day_35, two libraries, MinION R9",
        "replicate_2b": "20251028_D35_repl2B_CRoff_Tcel_1368ngDNA, two libraries, 1368 ng input",
        "same_donor_same_day": "one donor, Day 35 after electroporation, parallel cultures",
        "caveat": "the 2B label is read from the run folder name",
    }}

    # ---------------------------------------------------------------- reads
    reads = {}
    for k, path in READS.items():
        rows = list(csv.DictReader(path.open()))
        ln = np.array([float(r["read_lengths"]) for r in rows])
        ov = np.array([float(r["fraction_overlap_aligned"]) for r in rows])
        mm = np.array([float(r["fraction_mismatches"]) for r in rows])
        ins = np.array([float(r["fraction_inserts"]) for r in rows])
        mq = np.array([float(r["mapping_qualities"]) for r in rows])
        bq = np.array([float(r["avg_base_qualities"]) for r in rows])
        reads[k] = {"n_reads": len(rows), "median_length_bp": float(np.median(ln)),
                    "median_fraction_of_roi_covered": float(np.median(ov)),
                    "pct_reads_covering_over_90pct_of_roi": float(100 * (ov > 0.9).mean()),
                    "median_mismatch_rate": float(np.median(mm)),
                    "median_insert_rate": float(np.median(ins)),
                    "median_mapq": float(np.median(mq)),
                    "median_avg_base_quality": float(np.median(bq))}
    facts["reads"] = reads

    # ------------------------------------------------------------ positions
    piles = {k: read_counts(OUT / v) for k, v in PILEUPS.items() if (OUT / v).exists()}
    prof = {}
    for (rep, mode), d in piles.items():
        prof[(rep, mode)] = np.array([100 * d[t]["mod"] / d[t]["valid"]
                                      if t in d and d[t]["valid"] else np.nan for t in t2t])
    depth = {rep: np.array([piles[(rep, "0.7")].get(t, {}).get("valid", 0) for t in t2t])
             for rep in ("rep1", "rep2") if (rep, "0.7") in piles}
    for (rep, thr), (d, pat) in ARRAYS.items():
        hits = sorted((EPICAUS / d).rglob("CG_137_padded_reads_" + pat + ".npy"))
        if hits:
            a = np.load(hits[0])
            f = 100.0 * np.nansum(a == 1, axis=0) / a.shape[0]
            prof[(rep, f"array {thr}")] = np.array([f[i - 1] for i in idx])

    def agree(a, b):
        ok = np.isfinite(a) & np.isfinite(b)
        x, y = a[ok], b[ok]
        d = y - x
        return {"n": int(ok.sum()), "pearson_r": float(np.corrcoef(x, y)[0, 1]),
                "spearman_rho": float(stats.spearmanr(x, y).statistic),
                "mean_diff_pp": float(d.mean()), "median_abs_diff_pp": float(np.median(np.abs(d))),
                "loa_pp": [float(d.mean() - 1.96 * d.std(ddof=1)),
                           float(d.mean() + 1.96 * d.std(ddof=1))],
                "n_cpgs_over_10pp": int((np.abs(d) > 10).sum()),
                "rep1_mean_pct": float(x.mean()), "rep2_mean_pct": float(y.mean())}

    facts["per_cpg"] = {}
    for mode in ("0.7", "0.995", "unfiltered", "array 0.7", "array 0.995"):
        if ("rep1", mode) in prof and ("rep2", mode) in prof:
            facts["per_cpg"][mode] = agree(prof[("rep1", mode)], prof[("rep2", mode)])

    # strands, separately
    def bystrand(name):
        d = {"+": {}, "-": {}}
        for line in (OUT / name).open():
            f = line.split("\t")
            if int(f[9]):
                d[f[5]][int(f[1]) + 1] = 100 * int(f[11]) / int(f[9])
        return d
    if all((OUT / v).exists() for v in BYSTRAND.values()):
        s1, s2 = bystrand(BYSTRAND["rep1"]), bystrand(BYSTRAND["rep2"])
        facts["per_cpg_by_strand"] = {}
        for strand, shift in (("+", 0), ("-", 1)):
            a = np.array([s1[strand].get(t + shift, np.nan) for t in t2t])
            b = np.array([s2[strand].get(t + shift, np.nan) for t in t2t])
            facts["per_cpg_by_strand"]["top" if strand == "+" else "bottom"] = agree(a, b)

    # ------------------------------------------------------------- the test
    ps, diffs = [], []
    for t in t2t:
        a, b = piles[("rep1", "0.7")].get(t), piles[("rep2", "0.7")].get(t)
        if not a or not b or not a["valid"] or not b["valid"]:
            ps.append(1.0); diffs.append(np.nan); continue
        ps.append(stats.fisher_exact([[a["mod"], a["canon"]], [b["mod"], b["canon"]]])[1])
        diffs.append(100 * b["mod"] / b["valid"] - 100 * a["mod"] / a["valid"])
    q = bh(ps)
    diffs = np.array(diffs)
    facts["fisher_rep1_vs_rep2"] = {
        "threshold": 0.7, "n_cpgs": len(t2t),
        "n_significant_q05": int((q < 0.05).sum()),
        "significant_cpgs": [{"cpg_index": idx[i], "rel_to_TSS": int(rel[i]),
                              "diff_pp": round(float(diffs[i]), 1), "q": float(q[i])}
                             for i in np.argsort(q)[:8] if q[i] < 0.05],
        "note": "Fisher exact on the pileup counts, Benjamini-Hochberg over the 91 CpGs",
    }

    # ------------------------------------------- is the difference structured
    d07 = prof[("rep2", "0.7")] - prof[("rep1", "0.7")]
    ok = np.isfinite(d07)
    mean_level = (prof[("rep1", "0.7")] + prof[("rep2", "0.7")])[ok] / 2
    facts["structure"] = {
        "difference_vs_position_r": float(stats.pearsonr(rel[ok], d07[ok]).statistic),
        "difference_vs_methylation_level_r": float(stats.pearsonr(mean_level, d07[ok]).statistic),
        "difference_vs_rep2_depth_r": float(stats.pearsonr(depth["rep2"][ok], d07[ok]).statistic),
        "footprint_cpgs": [idx[i] for i in range(len(idx)) if FOOTPRINT[0] <= idx[i] <= FOOTPRINT[1]],
        "footprint_diff_pp": [round(float(d07[i]), 1) for i in range(len(idx))
                              if FOOTPRINT[0] <= idx[i] <= FOOTPRINT[1]],
        "by_region": {},
    }
    regions = {r["region"] for r in cmap.values()}
    for reg in sorted(regions):
        m = np.array([cmap[p]["region"] == reg for p in order]) & ok
        if m.sum():
            facts["structure"]["by_region"][reg] = {
                "n_cpgs": int(m.sum()), "mean_diff_pp": float(d07[m].mean()),
                "rep1_mean_pct": float(prof[("rep1", "0.7")][m].mean()),
                "rep2_mean_pct": float(prof[("rep2", "0.7")][m].mean())}

    # why the array and the pileup disagree about the gap between the libraries
    if all(("rep%s" % r, m) in facts["per_cpg"] for r in ("",) for m in ("0.7", "array 0.7")):
        pass
    if "0.7" in facts["per_cpg"] and "array 0.7" in facts["per_cpg"]:
        pil, arr = facts["per_cpg"]["0.7"], facts["per_cpg"]["array 0.7"]
        facts["floor_loss"] = {
            "rep1_array_over_pileup": arr["rep1_mean_pct"] / pil["rep1_mean_pct"],
            "rep2_array_over_pileup": arr["rep2_mean_pct"] / pil["rep2_mean_pct"],
            "reads_spanning_over_90pct_of_roi": {
                "rep1": facts["reads"]["rep1"]["pct_reads_covering_over_90pct_of_roi"],
                "rep2": facts["reads"]["rep2"]["pct_reads_covering_over_90pct_of_roi"]},
            "reading": ("the floor convention counts an uncalled slot as unmethylated, so a library "
                        "whose reads cover the window less completely loses more; replicate 2B "
                        "keeps a smaller share of its pileup value, and fewer of its reads span the "
                        "window"),
        }

    # --------------------------------------------------------- the molecules
    mol = {}
    for rep in ("rep1", "rep2"):
        key = (rep, 0.7)
        d, pat = ARRAYS[key]
        hits = sorted((EPICAUS / d).rglob("CG_137_padded_reads_" + pat + ".npy"))
        if not hits:
            continue
        a = np.load(hits[0])[:, [i - 1 for i in idx]]
        frac = 100.0 * np.nansum(a == 1, axis=1) / a.shape[1]
        mol[rep] = frac
    if len(mol) == 2:
        ks = stats.ks_2samp(mol["rep1"], mol["rep2"])
        facts["molecules"] = {
            rep: {"n": int(v.size), "mean_pct": float(v.mean()),
                  "median_pct": float(np.median(v)),
                  "pct_over_50": float(100 * (v > 50).mean()),
                  "pct_over_90": float(100 * (v > 90).mean()),
                  "pct_under_10": float(100 * (v < 10).mean())} for rep, v in mol.items()}
        facts["molecules"]["ks_statistic"] = float(ks.statistic)
        facts["molecules"]["ks_p"] = float(ks.pvalue)

    with (OUT / "rep1_vs_rep2_per_cpg.csv").open("w", newline="") as fh:
        w = csv.writer(fh)
        cols = sorted({m for (_, m) in prof})
        w.writerow(["cpg_index", "rel_to_TSS", "region"] +
                   [f"{r}_{m}" for m in cols for r in ("rep1", "rep2")] +
                   ["rep1_depth", "rep2_depth", "fisher_q", "emseq_pct"])
        for i, p in enumerate(order):
            row = [idx[i], rel[i], cmap[p]["region"]]
            for m in cols:
                for r in ("rep1", "rep2"):
                    v = prof.get((r, m))
                    row.append("" if v is None or not np.isfinite(v[i]) else round(float(v[i]), 2))
            row += [int(depth["rep1"][i]), int(depth["rep2"][i]), round(float(q[i]), 4),
                    round(float(emseq[i]), 2)]
            w.writerow(row)

    (OUT / "facts_rep1_vs_rep2.json").write_text(json.dumps(facts, indent=1), encoding="utf-8")

    r = facts["reads"]
    print("1. The reads that reach the analysis")
    for k in ("rep1", "rep2"):
        v = r[k]
        print(f"  {k}: {v['n_reads']} reads, median {v['median_length_bp']:.0f} bp, covering a "
              f"median {100*v['median_fraction_of_roi_covered']:.0f}% of the ROI, "
              f"{v['pct_reads_covering_over_90pct_of_roi']:.0f}% of reads span over 90% of it; "
              f"mismatch {100*v['median_mismatch_rate']:.1f}%, insert "
              f"{100*v['median_insert_rate']:.1f}%, mapQ {v['median_mapq']:.0f}")
    print("\n2. Methylation at each of the 91 CpGs")
    for mode, v in facts["per_cpg"].items():
        print(f"  {mode:12s} rep1 {v['rep1_mean_pct']:5.1f}%  rep2 {v['rep2_mean_pct']:5.1f}%  "
              f"r={v['pearson_r']:.3f}  difference {v['mean_diff_pp']:+5.1f} pp (median abs "
              f"{v['median_abs_diff_pp']:4.1f}), {v['n_cpgs_over_10pp']} CpGs over 10 pp apart")
    if "per_cpg_by_strand" in facts:
        for s, v in facts["per_cpg_by_strand"].items():
            print(f"  {s+' strand':12s} r={v['pearson_r']:.3f}  difference {v['mean_diff_pp']:+.1f} pp")
    f = facts["fisher_rep1_vs_rep2"]
    print(f"\n3. Fisher exact with BH: {f['n_significant_q05']} of {f['n_cpgs']} CpGs differ at q<0.05")
    for c in f["significant_cpgs"]:
        print(f"     CpG_{c['cpg_index']} ({c['rel_to_TSS']:+}) {c['diff_pp']:+.1f} pp, q={c['q']:.3g}")
    st = facts["structure"]
    print(f"\n4. Is the gap structured? difference vs position r={st['difference_vs_position_r']:+.2f}, "
          f"vs methylation level r={st['difference_vs_methylation_level_r']:+.2f}, "
          f"vs depth r={st['difference_vs_rep2_depth_r']:+.2f}")
    for reg, v in st["by_region"].items():
        print(f"     {reg:18s} {v['n_cpgs']:3d} CpGs  rep1 {v['rep1_mean_pct']:5.1f}%  "
              f"rep2 {v['rep2_mean_pct']:5.1f}%  {v['mean_diff_pp']:+5.1f} pp")
    if "floor_loss" in facts:
        fl = facts["floor_loss"]
        print(f"\n4b. Array keeps {100*fl['rep1_array_over_pileup']:.0f}% of the pileup value in "
              f"replicate 1 and {100*fl['rep2_array_over_pileup']:.0f}% in replicate 2B; reads "
              f"spanning over 90% of the window: "
              f"{fl['reads_spanning_over_90pct_of_roi']['rep1']:.0f}% and "
              f"{fl['reads_spanning_over_90pct_of_roi']['rep2']:.0f}%")
    if "molecules" in facts:
        m = facts["molecules"]
        print("\n5. The molecules")
        for k in ("rep1", "rep2"):
            print(f"  {k}: {m[k]['n']} molecules, mean {m[k]['mean_pct']:.1f}%, "
                  f"{m[k]['pct_over_90']:.0f}% above 90%, {m[k]['pct_over_50']:.0f}% above 50%, "
                  f"{m[k]['pct_under_10']:.0f}% below 10%")
        print(f"  distributions: KS={m['ks_statistic']:.3f}, p={m['ks_p']:.3f}")

    draw(facts, prof, mol, rel, depth, emseq, q, idx)
    print(f"\nwrote {OUT}/rep1_vs_rep2_per_cpg.csv and facts_rep1_vs_rep2.json")


def draw(facts, prof, mol, rel, depth, emseq, q, idx):
    import sys as _sys
    _sys.path.insert(0, str(HERE))
    from manuscript_figures import BLUE, ORANGE, INK, MUT, style, save
    plt = style()
    fig, axes = plt.subplots(2, 3, figsize=(8.2, 5.2))

    ax = axes[0][0]
    ax.plot(rel, prof[("rep1", "0.7")], "-", lw=1.1, color=ORANGE, label="replicate 1")
    ax.plot(rel, prof[("rep2", "0.7")], "--", lw=1.1, color=INK, label="replicate 2B")
    ax.plot(rel, emseq, ":", lw=1.0, color=BLUE, label="EM-seq")
    ax.axvspan(35, 57, color=INK, alpha=0.10, lw=0)
    ax.set_ylim(-4, 104)
    ax.set_xlabel("position relative to the TSS (bp)")
    ax.set_ylabel("% CpG methylation")
    ax.set_title("A   The two profiles", fontsize=8.8)
    ax.legend(fontsize=6.8, loc="lower center", ncol=3)

    ax = axes[0][1]
    v = facts["per_cpg"]["0.7"]
    ax.plot([0, 100], [0, 100], ls=":", lw=0.8, color=MUT)
    ax.plot(prof[("rep1", "0.7")], prof[("rep2", "0.7")], "o", ms=3.4, color=ORANGE, alpha=0.85)
    ax.text(0.04, 0.96, f"r = {v['pearson_r']:.3f}\n{v['mean_diff_pp']:+.1f} pp\n"
                        f"{v['n_cpgs_over_10pp']} CpGs over 10 pp",
            transform=ax.transAxes, va="top", fontsize=7.2, color=INK)
    ax.set_xlabel("replicate 1, %")
    ax.set_ylabel("replicate 2B, %")
    ax.set_title("B   Each CpG, pileup at 0.7", fontsize=8.8)

    ax = axes[0][2]
    d = prof[("rep2", "0.7")] - prof[("rep1", "0.7")]
    m = (prof[("rep1", "0.7")] + prof[("rep2", "0.7")]) / 2
    ax.axhline(0, color=MUT, lw=0.8, ls=":")
    ax.axhline(np.nanmean(d), color=INK, lw=1.1)
    for lim in facts["per_cpg"]["0.7"]["loa_pp"]:
        ax.axhline(lim, color=MUT, lw=0.8)
    sig = q < 0.05
    ax.plot(m[~sig], d[~sig], "o", ms=3.2, color=ORANGE, alpha=0.8)
    if sig.any():
        ax.plot(m[sig], d[sig], "^", ms=4.4, color=INK, label="q < 0.05")
        ax.legend(fontsize=6.8, loc="lower right")
    else:
        ax.text(0.97, 0.05, "no CpG differs at q < 0.05", transform=ax.transAxes,
                ha="right", fontsize=7.0, color=MUT)
    ax.set_xlabel("mean of the two, %")
    ax.set_ylabel("replicate 2B minus 1, pp")
    ax.set_title("C   Agreement, with the limits drawn", fontsize=8.8)

    ax = axes[1][0]
    for rep, col, ls in (("rep1", ORANGE, "-"), ("rep2", INK, "--")):
        if rep in mol:
            v = np.sort(mol[rep])
            ax.plot(v, np.linspace(0, 100, v.size), ls, lw=1.3, color=col,
                    label=f"{rep} (n={v.size})")
    ax.set_xlabel("methylation of one molecule, %")
    ax.set_ylabel("molecules at or below, %")
    ax.set_title("D   The molecules", fontsize=8.8)
    ax.legend(fontsize=7.0, loc="upper left")

    ax = axes[1][1]
    modes = [m for m in ("0.7", "0.995", "unfiltered", "array 0.7", "array 0.995")
             if m in facts["per_cpg"]]
    x = np.arange(len(modes))
    w = 0.38
    ax.bar(x - w/2, [facts["per_cpg"][m]["rep1_mean_pct"] for m in modes], w,
           color=ORANGE, edgecolor=INK, linewidth=0.5, label="replicate 1")
    ax.bar(x + w/2, [facts["per_cpg"][m]["rep2_mean_pct"] for m in modes], w,
           color="white", edgecolor=INK, linewidth=0.9, hatch="///", label="replicate 2B")
    ax.axhline(float(np.mean(emseq)), color=BLUE, lw=1.1, ls=":")
    ax.text(len(modes) - 0.5, float(np.mean(emseq)) + 2, "EM-seq", fontsize=6.8, color=BLUE,
            ha="right")
    ax.set_xticks(x)
    ax.set_xticklabels([m.replace(" ", "\n") for m in modes], fontsize=6.6)
    ax.set_ylabel("mean % over the 91 CpGs")
    ax.set_title("E   Both libraries, five statistics", fontsize=8.8)
    ax.legend(fontsize=6.8, loc="lower left")

    ax = axes[1][2]
    ax.plot(depth["rep1"], depth["rep2"], "o", ms=3.2, color=ORANGE, alpha=0.8)
    lim = max(depth["rep1"].max(), depth["rep2"].max()) * 1.05
    ax.plot([0, lim], [0, lim], ls=":", lw=0.8, color=MUT)
    ax.set_xlim(0, lim)
    ax.set_ylim(0, lim)
    ax.set_xlabel("replicate 1, calls at this CpG")
    ax.set_ylabel("replicate 2B, calls")
    ax.set_title("F   Depth per CpG", fontsize=8.8)
    fig.tight_layout()
    save(fig, "eo12_rep1_vs_rep2")


if __name__ == "__main__":
    main()
