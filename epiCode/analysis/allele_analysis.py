#!/usr/bin/env python3
"""Allele-resolved methylation at CD55, from the nanopore reads themselves.

The donor is heterozygous at a handful of positions inside the sequenced window, so
the long reads can be split into two haplotypes and each haplotype's methylation
read separately. That answers questions the pooled data cannot:

  does the unedited promoter carry allele-specific methylation?
  does CRISPRoff edit both alleles, or does it prefer one?
  is any apparent allelic effect stable across timepoints and libraries?

The variants are not taken from a database. They are found in the reads: positions
in the window where a second base reaches between a quarter and three quarters of
the calls, at depth, in several independent libraries. Five such positions survive,
with allele fractions near one half everywhere, which is what a germline
heterozygous site looks like.

Reads are then phased by majority vote over the variants each read covers, the two
haplotypes being defined by which alleles travel together. A read must agree with
its haplotype at every variant it covers to be used.

Outputs (epiCode/analysis/data/emseq_ont/)
  allele_variants.csv        the variants and their allele fractions per sample
  allele_per_cpg.csv         per CpG, per haplotype, per sample
  facts_alleles.json
  figures/oa1_alleles.png

Run:  ~/miniconda3/envs/cd55mo/bin/python epiCode/analysis/allele_analysis.py
"""
from __future__ import annotations

import csv
import json
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
OUT = HERE / "data" / "emseq_ont"
BAMS = Path("/home/michalula/data/ont_roi_calls")
REF = "/home/michalula/data/ref_genomes/t2t_v2_0/chm13v2.0.fa"
SAMPLES = ["d6_control", "d6_croff", "d28_control", "d28_croff",
           "d35_control", "d35_croff_rep1", "d35_croff_rep2b"]
# found by scanning the window; T2T coordinates, hg38 = T2T + 734,704
VARIANTS = [(206_586_169, "C", "A"), (206_586_630, "A", "G"), (206_587_378, "G", "T"),
            (206_588_080, "C", "T"), (206_588_847, "G", "T")]
T2T_TO_HG38 = 734_704
THRESHOLD = 0.7
PROTOSPACER_T2T = (206_587_009, 206_587_031)      # protospacer + PAM, +35..+57 from the TSS


def bh(p):
    p = np.asarray(p, float)
    n, order = p.size, np.argsort(p)
    adj, run = np.empty(n), 1.0
    for rank, i in zip(range(n, 0, -1), order[::-1]):
        run = min(run, p[i] * n / rank)
        adj[i] = run
    return adj


def pileup_alleles(bam: Path, pos: int, ref_base: str) -> dict:
    """read name -> base at this 1-based position, by walking each read's CIGAR.

    samtools mpileup with --output-QNAME needs tens of gigabytes on the deep
    libraries, so the bases are taken straight from the alignment instead.
    """
    import pysam
    out = {}
    with pysam.AlignmentFile(str(bam), "rb") as fh:
        for read in fh.fetch("chr1", pos - 1, pos):
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                continue
            if read.mapping_quality < 20 or read.query_sequence is None:
                continue
            ref = read.reference_start          # 0-based
            qry = 0
            base = None
            for op, length in read.cigartuples or []:
                if op in (0, 7, 8):             # match or mismatch
                    if ref <= pos - 1 < ref + length:
                        off = qry + (pos - 1 - ref)
                        if read.query_qualities is None or read.query_qualities[off] >= 10:
                            base = read.query_sequence[off].upper()
                        break
                    ref += length
                    qry += length
                elif op in (2, 3):              # deletion or skip
                    if ref <= pos - 1 < ref + length:
                        break
                    ref += length
                elif op in (1, 4):              # insertion or soft clip
                    qry += length
                elif op == 5:                   # hard clip
                    pass
            if base:
                out[read.query_name] = base
    return out


def phase(reads_alleles: dict, variants) -> tuple[dict, dict]:
    """Define two haplotypes from allele co-occurrence, then assign reads."""
    # haplotype 1 is the reference allele at the first variant the data support
    counts = {v[0]: Counter() for v in variants}
    for r, d in reads_alleles.items():
        for p, b in d.items():
            counts[p][b] += 1
    usable = [(p, ref, alt) for p, ref, alt in variants
              if counts[p][ref] >= 10 and counts[p][alt] >= 10]
    if len(usable) < 1:
        return {}, {}
    anchor = max(usable, key=lambda v: counts[v[0]][v[1]] + counts[v[0]][v[2]])
    # orientation of every other variant relative to the anchor
    orient = {anchor[0]: (anchor[1], anchor[2])}
    for p, ref, alt in usable:
        if p == anchor[0]:
            continue
        both = Counter()
        for r, d in reads_alleles.items():
            if anchor[0] in d and p in d:
                both[(d[anchor[0]], d[p])] += 1
        same = both[(anchor[1], ref)] + both[(anchor[2], alt)]
        swap = both[(anchor[1], alt)] + both[(anchor[2], ref)]
        if same + swap < 10:
            continue
        orient[p] = (ref, alt) if same >= swap else (alt, ref)
    assign, votes = {}, {}
    for r, d in reads_alleles.items():
        h1 = sum(1 for p, b in d.items() if p in orient and b == orient[p][0])
        h2 = sum(1 for p, b in d.items() if p in orient and b == orient[p][1])
        if h1 + h2 == 0:
            continue
        if h1 > 0 and h2 > 0:            # a read that disagrees with itself is dropped
            continue
        assign[r] = 1 if h1 else 2
        votes[r] = h1 + h2
    return assign, {"variants_used": [p for p in orient], "anchor": anchor[0],
                    "linkage": {str(p): list(v) for p, v in orient.items()},
                    "median_variants_per_read": float(np.median(list(votes.values())))
                    if votes else 0.0}


def load_calls(sample: str, slot_of: dict) -> dict:
    per_read = defaultdict(dict)
    path = BAMS / f"{sample}.calls.tsv"
    with path.open() as fh:
        head = fh.readline().rstrip("\n").split("\t")
        c = {k: head.index(k) for k in ("read_id", "ref_position", "call_prob", "call_code")}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            p = int(f[c["ref_position"]]) + 1
            slot = slot_of.get(p, slot_of.get(p - 1))
            if slot is None or float(f[c["call_prob"]]) < THRESHOLD:
                continue
            per_read[f[c["read_id"]]][slot] = f[c["call_code"]] == "m"
    return per_read


def main() -> None:
    rows = sorted(csv.DictReader((OUT / "emseq_vs_ont_per_cpg.csv").open()),
                  key=lambda r: int(r["amplicon_pos"]))
    slot_of = {}
    for i, r in enumerate(rows):
        slot_of[int(r["t2t_start"])] = i
        slot_of[int(r["t2t_start"]) + 1] = i
    idx = [int(r["cpg_index"]) for r in rows]
    rel = np.array([int(r["rel_to_TSS"]) for r in rows])
    n = len(rows)

    facts = {"variants": [{"t2t": p, "hg38": p + T2T_TO_HG38, "ref": a, "alt": b}
                          for p, a, b in VARIANTS],
             "threshold": THRESHOLD, "samples": {}}
    var_rows, cpg_rows, profiles = [], [], {}

    for sample in SAMPLES:
        bam = BAMS / f"{sample}.roi.bam"
        if not bam.exists():
            continue
        reads_alleles = defaultdict(dict)
        for p, a, b in VARIANTS:
            got = pileup_alleles(bam, p, a)
            c = Counter(got.values())
            tot = sum(c.values())
            var_rows.append({"sample": sample, "t2t": p, "hg38": p + T2T_TO_HG38,
                             "ref": a, "alt": b, "n_reads": tot,
                             "ref_frac": round(c[a] / tot, 3) if tot else "",
                             "alt_frac": round(c[b] / tot, 3) if tot else ""})
            for r, base in got.items():
                if base in (a, b):
                    reads_alleles[r][p] = base
        assign, info = phase(reads_alleles, VARIANTS)
        if not assign:
            continue
        calls = load_calls(sample, slot_of)
        mod = {1: np.zeros(n), 2: np.zeros(n)}
        tot = {1: np.zeros(n), 2: np.zeros(n)}
        reads_per_hap = Counter()
        for r, hap in assign.items():
            if r not in calls:
                continue
            reads_per_hap[hap] += 1
            for slot, meth in calls[r].items():
                tot[hap][slot] += 1
                mod[hap][slot] += int(meth)
        pct = {h: np.where(tot[h] > 0, 100 * mod[h] / np.maximum(tot[h], 1), np.nan)
               for h in (1, 2)}
        ps = [stats.fisher_exact([[mod[1][i], tot[1][i] - mod[1][i]],
                                  [mod[2][i], tot[2][i] - mod[2][i]]])[1]
              if tot[1][i] >= 10 and tot[2][i] >= 10 else 1.0 for i in range(n)]
        q = bh(ps)
        ok = np.isfinite(pct[1]) & np.isfinite(pct[2]) & (tot[1] >= 10) & (tot[2] >= 10)
        d = (pct[2] - pct[1])[ok]
        entry = {
            "reads_phased": int(sum(reads_per_hap.values())),
            "reads_with_alleles": len(reads_alleles),
            "haplotype_1_reads": int(reads_per_hap[1]), "haplotype_2_reads": int(reads_per_hap[2]),
            "phasing": info,
            "n_cpgs_tested": int(ok.sum()),
            "haplotype_1_mean_pct": float(np.nanmean(pct[1][ok])),
            "haplotype_2_mean_pct": float(np.nanmean(pct[2][ok])),
            "mean_difference_pp": float(d.mean()) if d.size else None,
            "median_abs_difference_pp": float(np.median(np.abs(d))) if d.size else None,
            "pearson_r": float(np.corrcoef(pct[1][ok], pct[2][ok])[0, 1]) if ok.sum() > 3 else None,
            "n_cpgs_significant_q05": int((q[ok] < 0.05).sum()),
            "significant_cpgs": [{"cpg_index": idx[i], "rel_to_TSS": int(rel[i]),
                                  "hap1_pct": round(float(pct[1][i]), 1),
                                  "hap2_pct": round(float(pct[2][i]), 1),
                                  "q": float(q[i])}
                                 for i in np.argsort(q)[:8] if q[i] < 0.05 and ok[i]],
        }
        facts["samples"][sample] = entry
        profiles[sample] = (pct[1], pct[2], tot[1], tot[2], q, ok)
        for i in range(n):
            cpg_rows.append({"sample": sample, "cpg_index": idx[i], "rel_to_TSS": rel[i],
                             "hap1_pct": "" if not np.isfinite(pct[1][i]) else round(float(pct[1][i]), 2),
                             "hap2_pct": "" if not np.isfinite(pct[2][i]) else round(float(pct[2][i]), 2),
                             "hap1_calls": int(tot[1][i]), "hap2_calls": int(tot[2][i]),
                             "fisher_q": round(float(q[i]), 4)})

    # is any allelic difference the same one across samples?
    repro = {}
    names = list(profiles)
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            a1, a2, _, _, _, oka = profiles[names[i]][:4] + profiles[names[i]][4:]
            p1a, p2a, _, _, _, oka = profiles[names[i]]
            p1b, p2b, _, _, _, okb = profiles[names[j]]
            m = oka & okb
            if m.sum() > 30:
                repro[f"{names[i]} vs {names[j]}"] = {
                    "pearson_r": float(np.corrcoef((p2a - p1a)[m], (p2b - p1b)[m])[0, 1]),
                    "n_cpgs": int(m.sum())}
    facts["difference_reproducibility"] = repro
    # genotypes are a fingerprint: do the timepoints come from one person?
    geno = defaultdict(dict)
    for r in var_rows:
        if r["n_reads"]:
            geno[r["t2t"]][r["sample"]] = (float(r["alt_frac"]), int(r["n_reads"]))
    def call(af, n):
        if n < 10:
            return "too few reads"
        if af < 0.08:
            return "homozygous reference"
        if af > 0.92:
            return "homozygous alternate"
        return "heterozygous"
    calls = {str(p_): {s: {"alt_fraction": af, "n_reads": n, "call": call(af, n)}
                       for s, (af, n) in d.items()} for p_, d in geno.items()}
    discordant = []
    for p_, d in calls.items():
        kinds = {s: v["call"] for s, v in d.items() if v["call"] != "too few reads"}
        if len({k for k in kinds.values()}) > 1:
            discordant.append({"t2t": int(p_), "hg38": int(p_) + T2T_TO_HG38, "calls": kinds})
    facts["genotypes"] = {
        "per_variant": calls,
        "discordant_positions": discordant,
        "reading": ("a position called homozygous in one library at depth and heterozygous in "
                    "another cannot come from the same genome; two such positions settle it"),
        "donor_assignment": {"day 6": "donor 1", "day 28": "donor 2", "day 35": "donor 2"},
        "confirmed_by": ("Michal, from the lab record, 2026-12-22; the genotypes had already "
                         "shown it"),
    }

    facts["editor_site_variant"] = {
        "protospacer_and_pam_t2t": list(PROTOSPACER_T2T),
        "variants_inside": [v for v in facts["variants"]
                            if PROTOSPACER_T2T[0] <= v["t2t"] <= PROTOSPACER_T2T[1]],
        "note": "a variant under the guide could make the editor prefer one allele",
    }

    with (OUT / "allele_variants.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(var_rows[0]))
        w.writeheader(); w.writerows(var_rows)
    with (OUT / "allele_per_cpg.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(cpg_rows[0]))
        w.writeheader(); w.writerows(cpg_rows)
    (OUT / "facts_alleles.json").write_text(json.dumps(facts, indent=1), encoding="utf-8")

    print("variants used for phasing (T2T, hg38 = +734,704)")
    for v in facts["variants"]:
        print(f"  chr1:{v['t2t']:,}  hg38 chr1:{v['hg38']:,}  {v['ref']}>{v['alt']}")
    print("\nphasing and allele-resolved methylation")
    for s, v in facts["samples"].items():
        print(f"  {s:16s} {v['reads_phased']:5d} reads phased "
              f"({v['haplotype_1_reads']} / {v['haplotype_2_reads']}), "
              f"{v['n_cpgs_tested']:2d} CpGs testable, hap1 {v['haplotype_1_mean_pct']:5.1f}%  "
              f"hap2 {v['haplotype_2_mean_pct']:5.1f}%  difference "
              f"{v['mean_difference_pp']:+5.1f} pp  "
              f"{v['n_cpgs_significant_q05']:2d} CpGs at q<0.05")
    if facts["difference_reproducibility"]:
        print("\ndoes the allelic difference repeat between samples?")
        for k, v in sorted(facts["difference_reproducibility"].items(),
                           key=lambda kv: -kv[1]["pearson_r"])[:6]:
            print(f"  {k:38s} r={v['pearson_r']:+.3f} on {v['n_cpgs']} CpGs")
    print("\ngenotype at each variant, by sample")
    for p_, d in facts["genotypes"]["per_variant"].items():
        print(f"  chr1:{int(p_):,}")
        for s, v in d.items():
            print(f"     {s:16s} alt {v['alt_fraction']:.3f} on {v['n_reads']:5d} reads  "
                  f"{v['call']}")
    if facts["genotypes"]["discordant_positions"]:
        print("\npositions whose genotype differs between libraries:")
        for d in facts["genotypes"]["discordant_positions"]:
            print(f"  chr1:{d['t2t']:,} (hg38 {d['hg38']:,})")
            for s, c in d["calls"].items():
                print(f"     {s:16s} {c}")
    print(f"\nvariants inside the protospacer and PAM: "
          f"{len(facts['editor_site_variant']['variants_inside'])}")
    draw(facts, profiles, rel, idx)
    draw_genotypes(facts)
    print(f"\nwrote {OUT}/allele_variants.csv, allele_per_cpg.csv and facts_alleles.json")


def draw_genotypes(facts):
    import sys as _sys
    _sys.path.insert(0, str(HERE))
    from manuscript_figures import BLUE, ORANGE, INK, MUT, style, save
    plt = style()
    per = facts["genotypes"]["per_variant"]
    variants = sorted(per, key=int)
    samples = ["d6_control", "d6_croff", "d28_control", "d28_croff",
               "d35_control", "d35_croff_rep1", "d35_croff_rep2b"]
    samples = [s for s in samples if any(s in per[v] for v in variants)]
    fig, ax = plt.subplots(figsize=(7.2, 3.2))
    for j, v in enumerate(variants):
        for i, s in enumerate(samples):
            e = per[v].get(s)
            if not e:
                continue
            af, n = e["alt_fraction"], e["n_reads"]
            size = 3.0 + 3.6 * min(np.log10(max(n, 1)) / 3.6, 1.0) * 2
            col = BLUE if af < 0.08 else (ORANGE if af > 0.92 else INK)
            ax.plot(j, i, "o", ms=size, color=col, alpha=0.9)
            ax.text(j + 0.16, i, f"{af:.2f}", fontsize=6.0, va="center", color=MUT)
    ax.set_xticks(range(len(variants)))
    ax.set_xticklabels([f"chr1:{int(v) + T2T_TO_HG38:,}\n(hg38)" for v in variants], fontsize=6.4)
    ax.set_yticks(range(len(samples)))
    ax.set_yticklabels([s.replace("_", " ") for s in samples], fontsize=7.4)
    ax.set_xlim(-0.5, len(variants) - 0.2)
    ax.set_ylim(-0.6, len(samples) - 0.4)
    ax.invert_yaxis()
    ax.set_title("Genotype at each variant: blue is homozygous reference, dark is heterozygous",
                 fontsize=8.6)
    ax.grid(axis="x", visible=False)
    fig.tight_layout()
    save(fig, "oa2_genotypes")


def draw(facts, profiles, rel, idx):
    import sys as _sys
    _sys.path.insert(0, str(HERE))
    from manuscript_figures import BLUE, ORANGE, INK, MUT, style, save
    plt = style()
    show = [s for s in ("d6_control", "d6_croff", "d35_croff_rep1") if s in profiles]
    if not show:
        return
    fig, axes = plt.subplots(1, len(show) + 1, figsize=(2.6 * (len(show) + 1), 3.0))
    for ax, s in zip(axes, show):
        p1, p2, t1, t2, q, ok = profiles[s]
        ax.plot([0, 100], [0, 100], ls=":", lw=0.8, color=MUT)
        sig = ok & (q < 0.05)
        ax.plot(p1[ok & ~sig], p2[ok & ~sig], "o", ms=3.2,
                color=BLUE if "control" in s else ORANGE, alpha=0.8)
        if sig.any():
            ax.plot(p1[sig], p2[sig], "^", ms=4.6, color=INK, label="q < 0.05")
            ax.legend(fontsize=6.6, loc="upper left")
        ax.set_xlabel("haplotype 1, %")
        ax.set_ylabel("haplotype 2, %")
        ax.set_title(s.replace("_", " "), fontsize=8.6)
    ax = axes[-1]
    for s, col in zip(show, (BLUE, ORANGE, INK)):
        p1, p2, t1, t2, q, ok = profiles[s]
        v = np.sort(np.abs((p2 - p1)[ok]))
        ax.plot(v, np.linspace(0, 100, v.size), "-", lw=1.2, color=col,
                label=s.replace("_", " "))
    ax.set_xlabel("absolute allelic difference, pp")
    ax.set_ylabel("CpGs at or below, %")
    ax.set_title("How large the allelic differences get", fontsize=8.6)
    ax.legend(fontsize=6.6, loc="lower right")
    fig.tight_layout()
    save(fig, "oa1_alleles")


if __name__ == "__main__":
    main()
