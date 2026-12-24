#!/usr/bin/env python3
"""Single-molecule allele facts for the manuscript, from the packed browser data.

allele_analysis.py phases the reads and reports per-CpG haplotype percentages.
This adds the per-molecule view the manuscript needs:

  does the editor methylate both copies of the gene, or one copy per cell?

Each read is one molecule, so one allele of one cell. If the editor acted on one
copy per cell, no more than half of all molecules could carry deposited
methylation, whichever copy each cell chose. That ceiling is testable on the
marginal rate alone, without pairing the two copies of one cell, which long reads
over a single locus cannot do.

Also recorded: the (GC)n/(CA)n repeat length per haplotype (rs145228184), because
the only consistent allelic methylation difference in the locus sits inside it and
the two donors differ in how far apart their haplotypes are there.

Input    docs/data/allele_molecules.js   (export_alleles_browser.py)
Output   epiCode/analysis/data/emseq_ont/facts_alleles_single_molecule.json

Run:  ~/miniconda3/envs/cd55mo/bin/python epiCode/analysis/allele_single_molecule_facts.py
"""
from __future__ import annotations

import base64, json
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
OUT = HERE / "data" / "emseq_ont"
PACKED = HERE.parents[1] / "docs" / "data" / "allele_molecules.js"
NOCALL, THRESHOLD, MIN_CALLS = 255, 0.70, 3
PEAK_CPGS = range(78, 84)          # the differential peak, TSS+58..+84
ORDER = ["d6_control", "d6_croff", "d28_control", "d35_control",
         "d35_croff_rep1", "d35_croff_rep2b"]
CONTROL_OF = {"d6_control": "d6_control", "d6_croff": "d6_control",
              "d28_control": "d28_control",
              "d35_control": "d35_control", "d35_croff_rep1": "d35_control",
              "d35_croff_rep2b": "d35_control"}


def load():
    raw = PACKED.read_text()
    d = json.loads(raw[raw.index("window.ALLELES = ") + 17:].rstrip().rstrip(";\n").rstrip(";"))
    n = len(d["cpgs"]["index"])
    calls = {k: np.frombuffer(base64.b64decode(v["calls"]), np.uint8).reshape(-1, n)
             for k, v in d["samples"].items() if v["n_reads"]}
    return d, n, calls


def scores(calls, key, slots):
    a = calls[key][:, slots].astype(np.int16)
    p = np.where(a == NOCALL, np.nan, a / 254.0)
    kept = np.fmax(p, 1 - p) >= THRESHOLD
    n = np.nansum(kept, axis=1)
    m = np.nansum(kept & (p > 0.5), axis=1)
    return np.where(n >= MIN_CALLS, m / np.maximum(n, 1), np.nan)


def main() -> None:
    D, N, CALLS = load()
    idx = {v: i for i, v in enumerate(D["cpgs"]["index"])}
    peak = [idx[c] for c in PEAK_CPGS]
    amplicon = [i for i in range(N) if D["cpgs"]["in_amplicon"][i]]

    facts = {"threshold": THRESHOLD, "min_calls_per_molecule": MIN_CALLS,
             "peak_cpgs": list(PEAK_CPGS), "n_amplicon_cpgs": len(amplicon),
             "monoallelic_ceiling": 0.5, "libraries": {}}

    thr_of = {}
    for k in ("d6_control", "d28_control", "d35_control"):
        v = scores(CALLS, k, peak); v = v[~np.isnan(v)]
        thr_of[k] = float(np.percentile(v, 95)) if len(v) >= 20 else None

    for k in ORDER:
        if k not in CALLS:
            continue
        s = D["samples"][k]
        hap = np.array(s["hap"])
        rec = {"label": s["label"], "day": s["day"], "condition": s["condition"],
               "donor": s["donor"]}
        for name, sl in (("peak", peak), ("amplicon", amplicon)):
            f = scores(CALLS, k, sl)
            ok = ~np.isnan(f)
            a, b = f[ok & (hap == 1)], f[ok & (hap == 2)]
            if len(a) < 2 or len(b) < 2:
                continue
            d = a.mean() - b.mean()
            se = float(np.sqrt(a.var(ddof=1) / len(a) + b.var(ddof=1) / len(b)))
            rec[name] = dict(
                n=int(len(a) + len(b)), n_hap1=int(len(a)), n_hap2=int(len(b)),
                pct_hap1=float(a.mean() * 100), pct_hap2=float(b.mean() * 100),
                diff_pp=float(d * 100), ci_pp=[float((d - 1.96 * se) * 100),
                                               float((d + 1.96 * se) * 100)],
                p=float(stats.mannwhitneyu(a, b, alternative="two-sided").pvalue))

        t = thr_of.get(CONTROL_OF[k])
        if t is not None:
            f = scores(CALLS, k, peak); ok = ~np.isnan(f)
            m = {"threshold": t}
            for lbl, sel in (("hap1", ok & (hap == 1)), ("hap2", ok & (hap == 2)), ("all", ok)):
                v = f[sel]; kk = int((v > t).sum()); nn = int(len(v))
                ci = stats.binomtest(kk, nn).proportion_ci()
                m[lbl] = dict(k=kk, n=nn, pct=float(100 * kk / nn),
                              ci_pct=[float(ci.low * 100), float(ci.high * 100)])
            m["sd_above_ceiling"] = float((m["all"]["pct"] / 100 - 0.5)
                                          / np.sqrt(0.25 / m["all"]["n"]))
            rec["edited_molecules"] = m

        rpt, ctl = np.array(s["rpt"]), np.array(s["rptctl"])
        def med(arr, sel):
            v = arr[sel & (arr >= 0)]
            return float(np.median(v)) if len(v) else None
        m1, m2 = med(rpt, hap == 1), med(rpt, hap == 2)
        c1, c2 = med(ctl, hap == 1), med(ctl, hap == 2)
        rec["repeat"] = dict(
            reference_bp=D["repeat_ref_len"], median_hap1=m1, median_hap2=m2,
            diff_bp=(None if m1 is None or m2 is None else float(m1 - m2)),
            control_diff_bp=(None if c1 is None or c2 is None else float(c1 - c2)),
            n_hap1=int(((hap == 1) & (rpt >= 0)).sum()),
            n_hap2=int(((hap == 2) & (rpt >= 0)).sum()))
        facts["libraries"][k] = rec

    facts["unphaseable"] = {
        "d28_croff": "13-18 reads at each variant; no read survives phasing"}
    facts["donors"] = {"day 6": 1, "day 28": 2, "day 35": 2}

    (OUT / "facts_alleles_single_molecule.json").write_text(
        json.dumps(facts, indent=1), encoding="utf-8")
    print(f"wrote {OUT / 'facts_alleles_single_molecule.json'}")
    for k, r in facts["libraries"].items():
        pk, em = r.get("peak", {}), r.get("edited_molecules", {})
        print(f"  {k:16s} donor {r['donor']}  peak hap1 {pk.get('pct_hap1', float('nan')):6.2f}% "
              f"hap2 {pk.get('pct_hap2', float('nan')):6.2f}%  diff {pk.get('diff_pp', float('nan')):+6.2f} pp  "
              f"edited {em.get('all', {}).get('pct', float('nan')):5.1f}%  "
              f"repeat {r['repeat']['diff_bp']:+.0f} bp")


if __name__ == "__main__":
    main()
