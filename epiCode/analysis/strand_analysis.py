#!/usr/bin/env python3
"""Forward against reverse: what the two strands of each CpG say, and why it is one axis.

A CpG has two cytosines, one on each strand, and they can carry different
methylation: that is hemimethylation, and it is biology. A nanopore read sequences
one strand of the original duplex, so a forward-aligned read reports the top
cytosine and a reverse-aligned read reports the bottom one. In this data that
correspondence is exact, with no exceptions, so the biological question and the
technical one cannot be separated: any strand difference seen here is
hemimethylation, or a strand-specific quirk of the basecaller, and nothing in the
nanopore data alone can tell which.

What can tell is EM-seq, which amplifies one converted strand with one primer pair
and so measures the top strand only. If the bottom strand agrees with EM-seq as
well as the top strand does, there is no large strand artefact and no large
hemimethylation.

This module therefore does four things:
  counts the two strands separately at every CpG, in every sample;
  tests each CpG for a strand difference beyond counting noise;
  asks whether the difference has any positional structure, in particular at the
    editor site, where one strand is the protospacer and the other its complement;
  compares each strand with EM-seq.

Outputs (epiCode/analysis/data/emseq_ont/)
  strand_per_cpg.csv
  facts_strands.json
  figures/os1_strands.png

Run:  ~/miniconda3/envs/cd55mo/bin/python epiCode/analysis/strand_analysis.py
"""
from __future__ import annotations

import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
OUT = HERE / "data" / "emseq_ont"
CALLS = Path("/home/michalula/data/ont_roi_calls")
SAMPLES = ["d6_control", "d6_croff", "d28_control", "d28_croff",
           "d35_control", "d35_croff_rep1", "d35_croff_rep2b"]
THRESHOLD = 0.7
FOOTPRINT = (74, 77)


def bh(p):
    p = np.asarray(p, float)
    n, order = p.size, np.argsort(p)
    adj, run = np.empty(n), 1.0
    for rank, i in zip(range(n, 0, -1), order[::-1]):
        run = min(run, p[i] * n / rank)
        adj[i] = run
    return adj


def main() -> None:
    rows = sorted(csv.DictReader((OUT / "emseq_vs_ont_per_cpg.csv").open()),
                  key=lambda r: int(r["amplicon_pos"]))
    top_pos = {int(r["t2t_start"]): i for i, r in enumerate(rows)}      # the C on the + strand
    bottom_pos = {int(r["t2t_start"]) + 1: i for i, r in enumerate(rows)}  # the C on the - strand
    idx = [int(r["cpg_index"]) for r in rows]
    rel = np.array([int(r["rel_to_TSS"]) for r in rows])
    n = len(rows)
    cond_rows = list(csv.DictReader((OUT / "emseq_conditions_cpg.csv").open()))
    emseq = {c: np.array([float(r[f"{c}_pct"]) for r in cond_rows])
             for c in ("control", "CRISPRoff", "ZFPoff")}

    facts = {"design_note": (
        "every call in these files sits on the strand its read aligned to: forward reads report "
        "the top cytosine of the CpG, reverse reads the bottom one, with no exceptions, so strand "
        "and read orientation are one axis in nanopore data of this kind"),
        "threshold": THRESHOLD, "samples": {}}
    per_cpg_out = {}

    for sample in SAMPLES:
        path = CALLS / f"{sample}.calls.tsv"
        if not path.exists():
            continue
        mod = {"+": np.zeros(n), "-": np.zeros(n)}
        canon = {"+": np.zeros(n), "-": np.zeros(n)}
        per_read = defaultdict(lambda: [0, 0, None])      # meth, called, orientation
        with path.open() as fh:
            head = fh.readline().rstrip("\n").split("\t")
            c = {k: head.index(k) for k in
                 ("read_id", "ref_position", "call_prob", "call_code", "ref_mod_strand", "flag")}
            orientation_check = set()
            for line in fh:
                f = line.rstrip("\n").split("\t")
                p = int(f[c["ref_position"]]) + 1
                strand = f[c["ref_mod_strand"]]
                slot = top_pos.get(p) if strand == "+" else bottom_pos.get(p)
                if slot is None:
                    continue
                orientation_check.add((strand, f[c["flag"]]))
                if float(f[c["call_prob"]]) < THRESHOLD:
                    continue
                meth = f[c["call_code"]] == "m"
                (mod if meth else canon)[strand][slot] += 1
                r = per_read[f[c["read_id"]]]
                r[0] += int(meth)
                r[1] += 1
                r[2] = strand

        pct = {}
        for s in "+-":
            valid = mod[s] + canon[s]
            pct[s] = np.where(valid > 0, 100 * mod[s] / np.maximum(valid, 1), np.nan)
        ok = np.isfinite(pct["+"]) & np.isfinite(pct["-"])
        d = pct["-"][ok] - pct["+"][ok]
        ps = []
        for i in range(n):
            a, b = [mod["+"][i], canon["+"][i]], [mod["-"][i], canon["-"][i]]
            ps.append(stats.fisher_exact([a, b])[1] if (sum(a) and sum(b)) else 1.0)
        q = bh(ps)

        reads_fwd = [v for v in per_read.values() if v[2] == "+" and v[1] >= 20]
        reads_rev = [v for v in per_read.values() if v[2] == "-" and v[1] >= 20]
        frac = lambda rs: np.array([100 * m / c for m, c, _ in rs]) if rs else np.array([])
        ff, fr = frac(reads_fwd), frac(reads_rev)

        entry = {
            "orientation_strand_pairs": sorted(f"{s}/flag{fl}" for s, fl in orientation_check),
            "n_cpgs_both_strands": int(ok.sum()),
            "top_mean_pct": float(np.nanmean(pct["+"])),
            "bottom_mean_pct": float(np.nanmean(pct["-"])),
            "mean_difference_pp": float(d.mean()),
            "median_abs_difference_pp": float(np.median(np.abs(d))),
            "pearson_r": float(np.corrcoef(pct["+"][ok], pct["-"][ok])[0, 1]),
            "n_cpgs_significant_q05": int((q < 0.05).sum()),
            "significant_cpgs": [{"cpg_index": idx[i], "rel_to_TSS": int(rel[i]),
                                  "top_pct": round(float(pct["+"][i]), 1),
                                  "bottom_pct": round(float(pct["-"][i]), 1),
                                  "q": float(q[i])}
                                 for i in np.argsort(q)[:6] if q[i] < 0.05],
            "median_depth": {"top": float(np.median(mod["+"] + canon["+"])),
                             "bottom": float(np.median(mod["-"] + canon["-"]))},
            "reads": {"forward": len(reads_fwd), "reverse": len(reads_rev),
                      "forward_mean_read_pct": float(ff.mean()) if ff.size else None,
                      "reverse_mean_read_pct": float(fr.mean()) if fr.size else None,
                      "ks_p": float(stats.ks_2samp(ff, fr).pvalue) if ff.size and fr.size else None},
        }
        if ok.sum() > 3:
            entry["difference_vs_position_r"] = float(stats.pearsonr(rel[ok], d).statistic)
            lvl = (pct["+"][ok] + pct["-"][ok]) / 2
            entry["difference_vs_level_r"] = float(stats.pearsonr(lvl, d).statistic)
        fp = [i for i in range(n) if FOOTPRINT[0] <= idx[i] <= FOOTPRINT[1]
              and np.isfinite(pct["+"][i]) and np.isfinite(pct["-"][i])]
        if fp:
            entry["footprint"] = {"cpgs": [idx[i] for i in fp],
                                  "top_pct": [round(float(pct["+"][i]), 1) for i in fp],
                                  "bottom_pct": [round(float(pct["-"][i]), 1) for i in fp]}
        cond = "control" if "control" in sample else "CRISPRoff"
        if sample.startswith("d35"):
            for s, label in (("+", "top"), ("-", "bottom")):
                m = np.isfinite(pct[s])
                entry[f"{label}_vs_emseq"] = {
                    "bias_pp": float(np.mean(pct[s][m] - emseq[cond][m])),
                    "pearson_r": float(np.corrcoef(emseq[cond][m], pct[s][m])[0, 1])}
        facts["samples"][sample] = entry
        per_cpg_out[sample] = (pct["+"], pct["-"], mod, canon, q)

    with (OUT / "strand_per_cpg.csv").open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["sample", "cpg_index", "rel_to_TSS", "top_pct", "bottom_pct",
                    "top_calls", "bottom_calls", "fisher_q"])
        for sample, (pt, pb, mod, canon, q) in per_cpg_out.items():
            for i in range(n):
                w.writerow([sample, idx[i], rel[i],
                            "" if not np.isfinite(pt[i]) else round(float(pt[i]), 2),
                            "" if not np.isfinite(pb[i]) else round(float(pb[i]), 2),
                            int(mod["+"][i] + canon["+"][i]), int(mod["-"][i] + canon["-"][i]),
                            round(float(q[i]), 4)])

    # does the per-CpG strand difference repeat across independent samples?
    diffs = {}
    for sample, (pt, pb, *_rest) in per_cpg_out.items():
        ok = np.isfinite(pt) & np.isfinite(pb)
        if ok.sum() > 50:
            d = np.where(ok, pb - pt, np.nan)
            diffs[sample] = d
    repro = {}
    names = list(diffs)
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            a, b = diffs[names[i]], diffs[names[j]]
            m = np.isfinite(a) & np.isfinite(b)
            if m.sum() > 50:
                repro[f"{names[i]} vs {names[j]}"] = {
                    "pearson_r": float(np.corrcoef(a[m], b[m])[0, 1]),
                    "n_cpgs": int(m.sum())}
    facts["difference_reproducibility"] = {
        "note": ("if the same CpGs show the same strand difference in independent samples, the "
                 "difference is a property of the position rather than of the sample, which "
                 "points at sequence context and the basecaller rather than at hemimethylation "
                 "that varies with editing"),
        "pairs": repro}

    (OUT / "facts_strands.json").write_text(json.dumps(facts, indent=1), encoding="utf-8")

    print("forward reads carry the top cytosine, reverse reads the bottom one; "
          "the pairs seen in the data:")
    any_sample = next(iter(facts["samples"].values()))
    print("   " + ", ".join(any_sample["orientation_strand_pairs"]))
    print("\nstrand comparison at the 91 CpGs, threshold 0.7")
    for s, v in facts["samples"].items():
        print(f"  {s:16s} top {v['top_mean_pct']:5.1f}%  bottom {v['bottom_mean_pct']:5.1f}%  "
              f"difference {v['mean_difference_pp']:+5.1f} pp (median abs "
              f"{v['median_abs_difference_pp']:4.1f})  r={v['pearson_r']:.3f}  "
              f"{v['n_cpgs_significant_q05']:2d} CpGs differ at q<0.05  "
              f"depth {v['median_depth']['top']:.0f}/{v['median_depth']['bottom']:.0f}")
    print("\nagainst EM-seq, which reads the top strand only")
    for s, v in facts["samples"].items():
        if "top_vs_emseq" in v:
            print(f"  {s:16s} top {v['top_vs_emseq']['bias_pp']:+5.1f} pp (r "
                  f"{v['top_vs_emseq']['pearson_r']:.3f})   bottom "
                  f"{v['bottom_vs_emseq']['bias_pp']:+5.1f} pp (r "
                  f"{v['bottom_vs_emseq']['pearson_r']:.3f})")
    print("\ndoes the per-CpG strand difference repeat between samples?")
    for k, v in sorted(facts["difference_reproducibility"]["pairs"].items(),
                       key=lambda kv: -kv[1]["pearson_r"])[:8]:
        print(f"  {k:38s} r={v['pearson_r']:+.3f}  on {v['n_cpgs']} CpGs")
    draw(facts, per_cpg_out, rel, idx)
    print(f"\nwrote {OUT}/strand_per_cpg.csv and facts_strands.json")


def draw(facts, per_cpg_out, rel, idx):
    import sys as _sys
    _sys.path.insert(0, str(HERE))
    from manuscript_figures import BLUE, ORANGE, INK, MUT, style, save
    plt = style()
    show = [s for s in ("d6_croff", "d35_croff_rep1", "d35_control") if s in per_cpg_out]
    fig, axes = plt.subplots(1, 3, figsize=(8.0, 3.0))

    ax = axes[0]
    for s, col in zip(show, (INK, ORANGE, BLUE)):
        pt, pb, *_ = per_cpg_out[s]
        ok = np.isfinite(pt) & np.isfinite(pb)
        ax.plot(pt[ok], pb[ok], "o", ms=3.0, alpha=0.75, color=col, label=s.replace("_", " "))
    ax.plot([0, 100], [0, 100], ls=":", lw=0.8, color=MUT)
    ax.set_xlabel("top strand, %")
    ax.set_ylabel("bottom strand, %")
    ax.set_title("A   The two cytosines of each CpG", fontsize=8.8)
    ax.legend(fontsize=6.6, loc="upper left")

    ax = axes[1]
    for s, col in zip(show, (INK, ORANGE, BLUE)):
        pt, pb, *_ = per_cpg_out[s]
        ok = np.isfinite(pt) & np.isfinite(pb)
        v = np.sort(np.abs(pb[ok] - pt[ok]))
        ax.plot(v, np.linspace(0, 100, v.size), "-", lw=1.2, color=col)
    ax.set_xlabel("absolute strand difference, pp")
    ax.set_ylabel("CpGs at or below, %")
    ax.set_title("B   How large the differences get", fontsize=8.8)

    ax = axes[2]
    s = "d35_croff_rep1" if "d35_croff_rep1" in per_cpg_out else show[0]
    pt, pb, *_ = per_cpg_out[s]
    ok = np.isfinite(pt) & np.isfinite(pb)
    ax.axhline(0, color=MUT, lw=0.8)
    ax.plot(rel[ok], (pb - pt)[ok], "o", ms=3.0, color=ORANGE, alpha=0.8)
    ax.axvspan(35, 57, color=INK, alpha=0.10, lw=0)
    ax.set_xlabel("position relative to the TSS (bp)")
    ax.set_ylabel("bottom minus top, pp")
    ax.set_title("C   Where the differences sit", fontsize=8.8)
    fig.tight_layout()
    save(fig, "os1_strands")


if __name__ == "__main__":
    main()
