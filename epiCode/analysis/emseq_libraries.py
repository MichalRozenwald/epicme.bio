#!/usr/bin/env python3
"""The EM-seq experiment from its own per-library counts, not from published percentages.

The ten Day 35 libraries are on the shared drive as one table each: position inside
the amplicon, methylated and unmethylated read counts, and whether the cytosine is
in a CpG or not. With those counts the comparison against nanopore stops being a
comparison of two summary numbers and becomes a comparison of two sets of
observations, each with its own depth.

What this adds over emseq_ont_coordinates.py, which had only the condition-level
percentages:

  * the amplicon reference itself, checked base by base against the genome, which
    fixes its length and its coordinates rather than inferring them;
  * coverage-weighted methylation per condition, recomputed from counts;
  * technical and biological replicate agreement, which says how much of the
    EM-seq signal is reproducible before it is compared to anything;
  * the non-CpG conversion rate per library, which is the assay's own control;
  * per-position Fisher exact tests with Benjamini-Hochberg correction, so the
    significance counts quoted in the manuscript can be reproduced here;
  * a count-based comparison with the nanopore pileup, where both sides carry a
    depth and a confidence interval.

Inputs
  /home/michalula/data/EM_seq_CD55_drive/tsv/*.tsv                 ten libraries
  /home/michalula/data/EM_seq_CD55_drive/reference/converted_CD55_AEC_Amplicon.fasta
  epiCode/analysis/data/emseq_ont/emseq_vs_ont_per_cpg.csv         the coordinate map
  epiCode/analysis/data/emseq_ont/day35_*_thr0.7.bed               nanopore pileups

Outputs (epiCode/analysis/data/emseq_ont/)
  emseq_per_library_cpg.csv     one row per library and CpG, with coordinates
  emseq_conditions_cpg.csv      one row per CpG: pooled counts for each condition
  facts_emseq_libraries.json    every number the report quotes from this layer

Run:  ~/miniconda3/envs/cd55mo/bin/python epiCode/analysis/emseq_libraries.py
"""
from __future__ import annotations

import csv
import json
import re
import subprocess
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
OUT = HERE / "data" / "emseq_ont"
DRIVE = Path("/home/michalula/data/EM_seq_CD55_drive")
TSV = DRIVE / "tsv"
AMPLICON_FA = DRIVE / "reference" / "converted_CD55_AEC_Amplicon.fasta"
BAMS = DRIVE / "bam"
T2T = Path("/home/michalula/data/ref_genomes/t2t_v2_0/chm13v2.0.fa")
HG38 = Path("/home/michalula/code/cd55-multiomics/data/reference/hg38.chr1.fa.gz")

# amplicon position 1, from emseq_ont_coordinates.py's fingerprint search
AMPLICON_START_T2T = 206_585_865
T2T_TO_HG38 = 734_704

# Both Day 35 CRISPRoff replicates were processed here, and the Day 35 control with them.
# epicme.bio carries replicate 1 only, and its copy is identical to this one.
EPICAUS = Path("/home/michalula/code/epiCausality/epiCode/analyze_ont_data/T2T_v2.0_mapped/"
               "T_cells/day_35")
ARRAYS = {
    "control": ("unedited/merged_2libraries/dimelo_v2_output", "CG_137_*mC0.7_*numFWD87*.npy"),
    "CRISPRoff_rep1": ("croff/replica_1/analyze_single_reads/dimelo_v2_output",
                       "CG_137_*mC0.7_*numFWD104*.npy"),
    "CRISPRoff_rep2b": ("croff/replica_2b/analyze_single_reads/dimelo_v2_output",
                        "CG_137_*mC0.7_*numFWD78*.npy"),
}

# The CD55 primer pair from the lab's oligo table for this protocol. Designed against
# converted DNA, so they contain no cytosine on the strand they prime. Checked against
# the amplicon reference below rather than trusted.
PRIMER_FWD = "TGGGTTGATGGGTGTAGTAAATTAT"
PRIMER_REV = "ACACAACAAAAACCCCAAATACTAA"

CONDITION = {"Coff": "CRISPRoff", "NT": "control", "ZFP": "ZFPoff"}
LIB = re.compile(r"^(Coff|NT|ZFP)_(\d)([AB]?)\.(\d)_barcode(\d+)$")


def parse_library(path: Path) -> dict:
    m = LIB.match(path.stem)
    if not m:
        raise SystemExit(f"cannot read a library name out of {path.name}")
    kind, bio, tube, tech, barcode = m.groups()
    rows = list(csv.DictReader(path.open(), delimiter="\t"))
    for r in rows:
        r["Pos"], r["Methylated"], r["Unmethylated"] = (int(r["Pos"]), int(r["Methylated"]),
                                                        int(r["Unmethylated"]))
    return {"name": path.stem, "condition": CONDITION[kind], "bio_rep": int(bio),
            "tube": tube or "-", "tech_rep": int(tech), "barcode": int(barcode),
            "cpg": [r for r in rows if r["C_Type"] == "CpG"],
            "cph": [r for r in rows if r["C_Type"] != "CpG"]}


def verify_amplicon() -> dict:
    """Check the converted reference against the genome, base by base, at our offset."""
    amp = "".join(l.strip() for l in AMPLICON_FA.open() if not l.startswith(">")).upper()
    out = {}
    for label, ref, start in (("t2t", T2T, AMPLICON_START_T2T),
                              ("hg38", HG38, AMPLICON_START_T2T + T2T_TO_HG38)):
        region = f"chr1:{start}-{start + len(amp) - 1}"
        fa = subprocess.run(["samtools", "faidx", str(ref), region],
                            capture_output=True, text=True, check=True).stdout
        g = "".join(fa.split("\n")[1:]).upper()
        converted = "".join("T" if b == "C" else b for b in g)
        out[f"{label}_start"] = start
        out[f"{label}_end"] = start + len(amp) - 1
        out[f"{label}_bases_matching"] = int(sum(a == b for a, b in zip(converted, amp)))
    out["length_bp"] = len(amp)
    out["length_bp_claimed_elsewhere"] = 1341
    out["n_bases"] = len(amp)

    # where the primers sit, and therefore what was actually amplified
    rc = amp[::-1].translate(str.maketrans("ACGT", "TGCA"))
    fwd = amp.find(PRIMER_FWD)
    rev = amp.find(PRIMER_REV[::-1].translate(str.maketrans("ACGT", "TGCA")))
    out["primer_fwd"] = PRIMER_FWD
    out["primer_rev"] = PRIMER_REV
    out["primer_fwd_at"] = fwd + 1 if fwd >= 0 else None
    out["primer_rev_site_at"] = rev + 1 if rev >= 0 else None
    out["primers_found"] = fwd == 0 and rev == len(amp) - len(PRIMER_REV)
    out["insert_between_primers_bp"] = (rev - (fwd + len(PRIMER_FWD))
                                        if fwd >= 0 and rev >= 0 else None)
    out["product_with_primers_bp"] = len(amp)
    out["insert_hg38_start"] = out["hg38_start"] + len(PRIMER_FWD)
    out["insert_hg38_end"] = out["hg38_end"] - len(PRIMER_REV)
    return out


def sequencing_stats() -> dict:
    """What the alignments themselves say about how the EM-seq side was read.

    The protocol is a colleague's, so rather than describe it from memory this reads
    it off the files: the aligner and its preset from the BAM header, the reference
    the reads were mapped to, and the read lengths. A minimap2 map-ont preset and
    UUID read names mean the converted amplicon was sequenced on nanopore, not on a
    short-read instrument.
    """
    out = {"per_library": {}}
    bams = sorted(BAMS.glob("*.bam"))
    if not bams:
        return {}
    for b in bams:
        hdr = subprocess.run(["samtools", "view", "-H", str(b)],
                             capture_output=True, text=True, check=True).stdout
        view = subprocess.run(["samtools", "view", "-F", "0x900", str(b)],
                              capture_output=True, text=True, check=True).stdout
        lens, rev = [], 0
        for line in view.splitlines():
            f = line.split("\t")
            lens.append(len(f[9]))
            rev += (int(f[1]) // 16) % 2
        lens.sort()
        name = b.stem
        out["per_library"][name] = {
            "n_reads": len(lens),
            "median_read_bp": lens[len(lens) // 2] if lens else 0,
            "n_reads_spanning_1400bp": sum(l >= 1400 for l in lens),
            "pct_reads_spanning_1400bp": 100 * sum(l >= 1400 for l in lens) / len(lens) if lens else 0,
            "n_reverse_strand": rev,
        }
        for line in hdr.splitlines():
            if line.startswith("@PG") and "minimap2" in line:
                cl = [x for x in line.split("\t") if x.startswith("CL:")]
                if cl:
                    out.setdefault("aligner_command", cl[0][3:].split("/")[-1])
                    out.setdefault("aligner_preset",
                                   "map-ont" if "map-ont" in cl[0] else "not map-ont")
            if line.startswith("@SQ"):
                d = dict(x.split(":", 1) for x in line.split("\t")[1:])
                out.setdefault("reference_name", d.get("SN"))
                out.setdefault("reference_length", int(d.get("LN", 0)))
    tot = sum(v["n_reads"] for v in out["per_library"].values())
    allspan = sum(v["n_reads_spanning_1400bp"] for v in out["per_library"].values())
    out["total_reads"] = tot
    out["pct_reads_spanning_amplicon"] = 100 * allspan / tot if tot else 0
    out["read_names_are_uuids"] = bool(re.match(
        r"^[0-9a-f]{8}-[0-9a-f]{4}-", view.splitlines()[0].split("\t")[0])) if view else None
    return out


def bh(pvals: list[float]) -> np.ndarray:
    """Benjamini-Hochberg adjusted p values."""
    p = np.asarray(pvals, dtype=float)
    n = p.size
    order = np.argsort(p)
    adj = np.empty(n)
    running = 1.0
    for rank, i in zip(range(n, 0, -1), order[::-1]):
        running = min(running, p[i] * n / rank)
        adj[i] = running
    return adj


def wilson(k: int, n: int) -> tuple[float, float]:
    if n == 0:
        return float("nan"), float("nan")
    lo, hi = stats.binomtest(k, n).proportion_ci(confidence_level=0.95, method="wilson")
    return 100 * lo, 100 * hi


def main() -> None:
    libs = [parse_library(p) for p in sorted(TSV.glob("*.tsv"))]
    if len(libs) != 10:
        print(f"  note: {len(libs)} libraries found, the experiment has ten")
    amp = verify_amplicon()
    print(f"primers: forward at position {amp['primer_fwd_at']}, reverse site at "
          f"{amp['primer_rev_site_at']}; product {amp['product_with_primers_bp']} bp with primers, "
          f"{amp['insert_between_primers_bp']} bp between them")
    print(f"amplicon reference {amp['length_bp']} bp, matches the genome after C to T at "
          f"{amp['hg38_bases_matching']}/{amp['n_bases']} bases: "
          f"hg38 chr1:{amp['hg38_start']:,}-{amp['hg38_end']:,}")
    if amp["hg38_bases_matching"] != amp["n_bases"]:
        raise SystemExit("the amplicon reference does not match the genome at this offset")

    # positions -> coordinates, from the map built by emseq_ont_coordinates.py
    cmap = {int(r["amplicon_pos"]): r for r in
            csv.DictReader((OUT / "emseq_vs_ont_per_cpg.csv").open())}
    positions = sorted(cmap)
    for lib in libs:
        got = [r["Pos"] for r in lib["cpg"]]
        if got != positions:
            raise SystemExit(f"{lib['name']} reports CpG positions that differ from the map")

    with (OUT / "emseq_per_library_cpg.csv").open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["library", "condition", "bio_rep", "tube", "tech_rep", "barcode",
                    "amplicon_pos", "cpg_index", "hg38_start", "rel_to_TSS",
                    "methylated", "unmethylated", "coverage", "pct_methylation"])
        for lib in libs:
            for r in lib["cpg"]:
                c = cmap[r["Pos"]]
                cov = r["Methylated"] + r["Unmethylated"]
                w.writerow([lib["name"], lib["condition"], lib["bio_rep"], lib["tube"],
                            lib["tech_rep"], lib["barcode"], r["Pos"], c["cpg_index"],
                            c["hg38_start"], c["rel_to_TSS"], r["Methylated"],
                            r["Unmethylated"], cov,
                            round(100 * r["Methylated"] / cov, 4) if cov else ""])

    # per library summaries, including the assay's own conversion control
    per_lib = {}
    for lib in libs:
        m = sum(r["Methylated"] for r in lib["cpg"])
        u = sum(r["Unmethylated"] for r in lib["cpg"])
        hm = sum(r["Methylated"] for r in lib["cph"])
        hu = sum(r["Unmethylated"] for r in lib["cph"])
        cov = np.array([r["Methylated"] + r["Unmethylated"] for r in lib["cpg"]], dtype=float)
        per_lib[lib["name"]] = {
            "condition": lib["condition"], "bio_rep": lib["bio_rep"], "tube": lib["tube"],
            "tech_rep": lib["tech_rep"], "barcode": lib["barcode"],
            "cpg_methylation_pct": 100 * m / (m + u),
            "cph_methylation_pct": 100 * hm / (hm + hu),
            "n_cph_positions": len(lib["cph"]),
            "median_coverage": float(np.median(cov)), "min_coverage": float(cov.min()),
            "max_coverage": float(cov.max()),
        }

    # pooled by condition, coverage weighted
    pooled = {c: {p: [0, 0] for p in positions} for c in CONDITION.values()}
    for lib in libs:
        for r in lib["cpg"]:
            pooled[lib["condition"]][r["Pos"]][0] += r["Methylated"]
            pooled[lib["condition"]][r["Pos"]][1] += r["Unmethylated"]

    with (OUT / "emseq_conditions_cpg.csv").open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["cpg_index", "amplicon_pos", "hg38_start", "rel_to_TSS"] +
                   [f"{c}_{k}" for c in ("control", "CRISPRoff", "ZFPoff")
                    for k in ("meth", "unmeth", "pct", "ci_lo", "ci_hi")])
        for p in positions:
            c = cmap[p]
            row = [c["cpg_index"], p, c["hg38_start"], c["rel_to_TSS"]]
            for cond in ("control", "CRISPRoff", "ZFPoff"):
                m, u = pooled[cond][p]
                lo, hi = wilson(m, m + u)
                row += [m, u, round(100 * m / (m + u), 3), round(lo, 2), round(hi, 2)]
            w.writerow(row)

    facts = {"amplicon": amp, "libraries": per_lib}
    seq = sequencing_stats()
    if seq:
        facts["sequencing"] = seq
        print(f"\nalignments: {seq['total_reads']:,} reads over {len(seq['per_library'])} libraries, "
              f"aligner preset {seq['aligner_preset']}, reference {seq['reference_name']} "
              f"({seq['reference_length']:,} bp), "
              f"{seq['pct_reads_spanning_amplicon']:.1f}% of reads span 1,400 bp or more")

    facts["conditions"] = {}
    for cond in ("control", "CRISPRoff", "ZFPoff"):
        m = sum(v[0] for v in pooled[cond].values())
        u = sum(v[1] for v in pooled[cond].values())
        lo, hi = wilson(m, m + u)
        facts["conditions"][cond] = {
            "coverage_weighted_pct": 100 * m / (m + u), "ci95": [lo, hi],
            "total_methylated": m, "total_calls": m + u,
            "n_libraries": sum(1 for lib in libs if lib["condition"] == cond),
        }
    facts["conditions"]["published_pct"] = {"control": 4.9, "CRISPRoff": 62.7, "ZFPoff": 66.0}

    # replicate agreement, per CpG
    def prof(name):
        lib = next(l for l in libs if l["name"] == name)
        return np.array([100 * r["Methylated"] / max(r["Methylated"] + r["Unmethylated"], 1)
                         for r in lib["cpg"]])
    names = [l["name"] for l in libs]
    pairs = {"technical": [], "biological": []}
    for a in names:
        for b in names:
            if a >= b:
                continue
            la = per_lib[a]
            lb = per_lib[b]
            if la["condition"] != lb["condition"]:
                continue
            kind = ("technical" if la["bio_rep"] == lb["bio_rep"] else "biological")
            r = float(np.corrcoef(prof(a), prof(b))[0, 1])
            d = float(np.median(np.abs(prof(a) - prof(b))))
            pairs[kind].append({"a": a, "b": b, "condition": la["condition"],
                                "pearson_r": r, "median_abs_diff_pp": d})
    facts["replicates"] = {
        k: {"n_pairs": len(v), "median_pearson_r": float(np.median([p["pearson_r"] for p in v])),
            "median_abs_diff_pp": float(np.median([p["median_abs_diff_pp"] for p in v])),
            "pairs": v}
        for k, v in pairs.items()}

    # per-position Fisher exact, the three contrasts the manuscript quotes
    facts["fisher"] = {}
    for label, (x, y) in {"CRISPRoff_vs_control": ("CRISPRoff", "control"),
                          "ZFPoff_vs_control": ("ZFPoff", "control"),
                          "CRISPRoff_vs_ZFPoff": ("CRISPRoff", "ZFPoff")}.items():
        ps = [stats.fisher_exact([pooled[x][p], pooled[y][p]])[1] for p in positions]
        q = bh(ps)
        facts["fisher"][label] = {
            "n_positions": len(positions), "n_significant_q05": int((q < 0.05).sum()),
            "not_significant_cpg_indices": [int(cmap[p]["cpg_index"])
                                            for p, qq in zip(positions, q) if qq >= 0.05],
        }

    # the assay reads one strand only, so compare against that strand as well
    bystrand = {}
    for cond, fname in (("control", "day35_NT_thr0.7_bystrand.bed"),
                        ("CRISPRoff", "day35_CRISPRoff_thr0.7_bystrand.bed")):
        path = OUT / fname
        if not path.exists():
            continue
        d = {"+": {}, "-": {}}
        for line in path.open():
            f = line.split("\t")
            d[f[5]][int(f[1]) + 1] = (int(f[11]), int(f[12]))
        bystrand[cond] = d
    if bystrand:
        facts["strands"] = {"note": ("LEMONmethyl-seq amplifies one converted strand, so its "
                                     "percentages are top-strand only; the nanopore pileup can be "
                                     "split the same way")}
        for cond in bystrand:
            plus, minus, em = [], [], []
            for p_ in positions:
                c = cmap[p_]
                t = int(c["t2t_start"])
                pm = bystrand[cond]["+"].get(t)
                mm = bystrand[cond]["-"].get(t + 1)      # the CpG's G, on the minus strand
                if pm is None or mm is None or sum(pm) == 0 or sum(mm) == 0:
                    continue
                plus.append(100 * pm[0] / sum(pm))
                minus.append(100 * mm[0] / sum(mm))
                m, u = pooled[cond][p_]
                em.append(100 * m / (m + u))
            plus, minus, em = np.array(plus), np.array(minus), np.array(em)
            facts["strands"][cond] = {
                "n_cpgs_both_strands": len(plus),
                "plus_vs_emseq_r": float(np.corrcoef(em, plus)[0, 1]),
                "minus_vs_emseq_r": float(np.corrcoef(em, minus)[0, 1]),
                "plus_vs_emseq_bias_pp": float(np.mean(plus - em)),
                "minus_vs_emseq_bias_pp": float(np.mean(minus - em)),
                "plus_minus_r": float(np.corrcoef(plus, minus)[0, 1]),
                "median_abs_strand_difference_pp": float(np.median(np.abs(plus - minus))),
                "n_cpgs_strand_difference_over_20pp": int((np.abs(plus - minus) > 20).sum()),
            }

    # EM-seq against the nanopore pileup, both as counts
    ont = {}
    for cond, fname in (("control", "day35_NT_thr0.7.bed"),
                        ("CRISPRoff", "day35_CRISPRoff_thr0.7.bed")):
        d = {}
        for line in (OUT / fname).open():
            f = line.split("\t")
            d[int(f[1]) + 1] = (int(f[11]), int(f[12]))       # n_mod, n_canonical
        ont[cond] = d
    facts["vs_nanopore"] = {}
    for cond in ("control", "CRISPRoff"):
        diffs, ps, depths = [], [], []
        for p in positions:
            c = cmap[p]
            em_m, em_u = pooled[cond][p]
            on_m, on_u = ont[cond][int(c["t2t_start"])]
            diffs.append(100 * on_m / (on_m + on_u) - 100 * em_m / (em_m + em_u))
            ps.append(stats.fisher_exact([[em_m, em_u], [on_m, on_u]])[1])
            depths.append(on_m + on_u)
        q = bh(ps)
        diffs = np.array(diffs)
        facts["vs_nanopore"][cond] = {
            "n_cpgs": len(positions),
            "median_diff_pp": float(np.median(diffs)),
            "n_within_5pp": int((np.abs(diffs) <= 5).sum()),
            "n_within_10pp": int((np.abs(diffs) <= 10).sum()),
            "n_significant_q05": int((q < 0.05).sum()),
            "emseq_median_depth": float(np.median([sum(pooled[cond][p]) for p in positions])),
            "nanopore_median_depth": float(np.median(depths)),
        }

    # the second nanopore CRISPRoff replicate, if its pileup has been made
    def _pileup(path):
        d = {}
        for line in path.open():
            f = line.split("\t")
            d[int(f[1]) + 1] = {"n_mod": int(f[11]), "n_canonical": int(f[12]),
                                "n_valid": int(f[9]),
                                "pct": 100 * int(f[11]) / int(f[9]) if int(f[9]) else float("nan")}
        return d

    # the processed single-molecule arrays, both replicates, as the project pipeline makes them
    def _floor(key):
        d, pat = ARRAYS[key]
        a = np.load(next((EPICAUS / d).glob(pat)))
        if a.shape[1] != 137:
            raise SystemExit(f"{key}: {a.shape[1]} columns, expected 137")
        return a, 100.0 * np.nansum(a == 1, axis=0) / a.shape[0]

    try:
        a_nt, f_nt = _floor("control")
        a_r1, f_r1 = _floor("CRISPRoff_rep1")
        a_r2, f_r2 = _floor("CRISPRoff_rep2b")
    except (StopIteration, FileNotFoundError):
        a_nt = None
    if a_nt is not None:
        keep = [int(cmap[p_]["cpg_index"]) - 1 for p_ in positions]
        g1, g2 = f_r1[keep] - f_nt[keep], f_r2[keep] - f_nt[keep]
        fpm = [i for i, p_ in enumerate(positions) if 74 <= int(cmap[p_]["cpg_index"]) <= 77]
        nbm = [i for i, p_ in enumerate(positions)
               if int(cmap[p_]["cpg_index"]) in (71, 72, 73, 78, 79, 80)]
        facts["nanopore_replicate_arrays"] = {
            "source": str(EPICAUS),
            "threshold": "mC0.7, filterMode10_NoFullyUnmeth_ovrlap0.9_mismat0.7_mapQ60",
            "molecules": {"control": int(a_nt.shape[0]), "rep1": int(a_r1.shape[0]),
                          "rep2b": int(a_r2.shape[0])},
            "floor_mean_pct_91": {"control": float(f_nt[keep].mean()),
                                  "rep1": float(f_r1[keep].mean()),
                                  "rep2b": float(f_r2[keep].mean())},
            "rep1_vs_rep2_floor_r": float(np.corrcoef(f_r1[keep], f_r2[keep])[0, 1]),
            "rep1_vs_rep2_floor_median_abs_diff_pp": float(np.median(np.abs(f_r1[keep] - f_r2[keep]))),
            "gain_over_control_mean_pp": {"rep1": float(g1.mean()), "rep2b": float(g2.mean())},
            "gain_profiles_r": float(np.corrcoef(g1, g2)[0, 1]),
            "gain_dip_fold": {"rep1": float(np.median(g1[nbm]) / max(np.median(g1[fpm]), 1e-9)),
                              "rep2b": float(np.median(g2[nbm]) / max(np.median(g2[fpm]), 1e-9))},
            "note": ("one Day 35 control run serves both replicates, so the two gains share it and "
                     "are not independent on the control side"),
        }

    rep2_path = OUT / "day35_CRISPRoff_rep2_thr0.7.bed"
    if rep2_path.exists():
        rep2 = _pileup(rep2_path)
        rep1 = _pileup(OUT / "day35_CRISPRoff_thr0.7.bed")
        a, b, em, cov2 = [], [], [], []
        for p_ in positions:
            c = cmap[p_]
            t = int(c["t2t_start"])
            if t not in rep1 or t not in rep2 or rep2[t]["n_valid"] == 0:
                continue
            a.append(rep1[t]["pct"]); b.append(rep2[t]["pct"])
            cov2.append(rep2[t]["n_valid"])
            m, u = pooled["CRISPRoff"][p_]
            em.append(100 * m / (m + u))
        a, b, em = np.array(a), np.array(b), np.array(em)
        kept = [p_ for p_ in positions
                if int(cmap[p_]["t2t_start"]) in rep1 and int(cmap[p_]["t2t_start"]) in rep2
                and rep2[int(cmap[p_]["t2t_start"])]["n_valid"] > 0]
        fp_idx = [i for i, p_ in enumerate(kept) if 74 <= int(cmap[p_]["cpg_index"]) <= 77]
        nb_idx = [i for i, p_ in enumerate(kept)
                  if int(cmap[p_]["cpg_index"]) in (71, 72, 73, 78, 79, 80)]
        gain2 = b  # replicate 2 has no matched control run; absolute levels only
        facts["nanopore_replicates"] = {
            "replicate_1_run": "20250908_nCATs_T_CRoff_Day_35",
            "replicate_2_run": "20251028_D35_repl2B_CRoff_Tcel_1368ngDNA (all_2libs)",
            "note": ("replicate 2 was aligned but never processed into arrays; it has no EM-seq "
                     "counterpart, because the EM-seq round covered biological replicates 1 and 3"),
            "n_cpgs": len(a),
            "rep1_mean_pct": float(a.mean()), "rep2_mean_pct": float(b.mean()),
            "rep2_median_depth": float(np.median(cov2)),
            "rep1_vs_rep2_pearson_r": float(np.corrcoef(a, b)[0, 1]),
            "rep1_vs_rep2_median_abs_diff_pp": float(np.median(np.abs(a - b))),
            "rep1_vs_rep2_bias_pp": float(np.mean(b - a)),
            "rep2_vs_emseq_pearson_r": float(np.corrcoef(em, b)[0, 1]),
            "rep2_vs_emseq_bias_pp": float(np.mean(b - em)),
            "rep2_footprint_pct": [round(float(b[i]), 1) for i in fp_idx],
            "rep2_neighbour_pct": [round(float(b[i]), 1) for i in nb_idx],
            "rep2_footprint_dip_fold": float(np.median(b[nb_idx]) / max(np.median(b[fp_idx]), 1e-9)),
            "rep1_footprint_dip_fold": float(np.median(a[nb_idx]) / max(np.median(a[fp_idx]), 1e-9)),
        }

    (OUT / "facts_emseq_libraries.json").write_text(json.dumps(facts, indent=1), encoding="utf-8")

    print("\nper condition, coverage weighted from counts (published value in brackets)")
    for cond in ("control", "CRISPRoff", "ZFPoff"):
        c = facts["conditions"][cond]
        print(f"  {cond:10s} {c['coverage_weighted_pct']:5.2f}%  "
              f"[{c['ci95'][0]:.2f}, {c['ci95'][1]:.2f}]  "
              f"({facts['conditions']['published_pct'][cond]}%)  "
              f"{c['total_calls']:,} calls over {c['n_libraries']} libraries")
    print("\nreplicate agreement, per CpG")
    for k in ("technical", "biological"):
        v = facts["replicates"][k]
        print(f"  {k:12s} {v['n_pairs']} pairs, median r = {v['median_pearson_r']:.3f}, "
              f"median difference {v['median_abs_diff_pp']:.1f} pp")
    print("\nconversion control, non-CpG methylation per library: " +
          ", ".join(f"{v['cph_methylation_pct']:.2f}%" for v in per_lib.values()))
    print("\nFisher exact with BH correction")
    for k, v in facts["fisher"].items():
        print(f"  {k:24s} {v['n_significant_q05']}/{v['n_positions']} significant")
    print("\nEM-seq against the nanopore pileup, per CpG")
    for cond, v in facts["vs_nanopore"].items():
        print(f"  {cond:10s} median difference {v['median_diff_pp']:+.1f} pp, "
              f"{v['n_within_10pp']}/{v['n_cpgs']} CpGs within 10 pp, depth "
              f"{v['emseq_median_depth']:.0f} vs {v['nanopore_median_depth']:.0f}")
    if "strands" in facts:
        print("\nby strand, at the matched CpGs (the assay reads the top strand only)")
        for cond in ("control", "CRISPRoff"):
            v = facts["strands"].get(cond)
            if v:
                print(f"  {cond:10s} top strand vs EM-seq r={v['plus_vs_emseq_r']:.3f} "
                      f"bias={v['plus_vs_emseq_bias_pp']:+.1f} pp; bottom strand "
                      f"r={v['minus_vs_emseq_r']:.3f} bias={v['minus_vs_emseq_bias_pp']:+.1f} pp; "
                      f"the two strands differ by {v['median_abs_strand_difference_pp']:.1f} pp "
                      f"(median), {v['n_cpgs_strand_difference_over_20pp']} CpGs over 20 pp")
    if "nanopore_replicate_arrays" in facts:
        v = facts["nanopore_replicate_arrays"]
        m, fl, g = v["molecules"], v["floor_mean_pct_91"], v["gain_over_control_mean_pp"]
        print(f"\nprocessed arrays (mC0.7), control {m['control']} molecules, "
              f"CRISPRoff rep1 {m['rep1']}, rep2b {m['rep2b']}")
        print(f"  floor means over the 91 CpGs: control {fl['control']:.1f}%, "
              f"rep1 {fl['rep1']:.1f}%, rep2b {fl['rep2b']:.1f}%")
        print(f"  rep1 vs rep2b: r={v['rep1_vs_rep2_floor_r']:.3f}, median difference "
              f"{v['rep1_vs_rep2_floor_median_abs_diff_pp']:.1f} pp")
        print(f"  gain over the shared control: {g['rep1']:+.1f} and {g['rep2b']:+.1f} pp, "
              f"profiles r={v['gain_profiles_r']:.3f}; footprint dip in gain "
              f"{v['gain_dip_fold']['rep1']:.1f}x and {v['gain_dip_fold']['rep2b']:.1f}x")

    if "nanopore_replicates" in facts:
        v = facts["nanopore_replicates"]
        print(f"\nnanopore CRISPRoff replicates at the matched CpGs: rep1 {v['rep1_mean_pct']:.1f}% "
              f"vs rep2 {v['rep2_mean_pct']:.1f}% (median depth {v['rep2_median_depth']:.0f}), "
              f"r={v['rep1_vs_rep2_pearson_r']:.3f}, median difference "
              f"{v['rep1_vs_rep2_median_abs_diff_pp']:.1f} pp; rep2 vs EM-seq r="
              f"{v['rep2_vs_emseq_pearson_r']:.3f} bias {v['rep2_vs_emseq_bias_pp']:+.1f} pp; "
              f"footprint dip {v['rep2_footprint_dip_fold']:.1f}x in rep2 against "
              f"{v['rep1_footprint_dip_fold']:.1f}x in rep1")
    print(f"\nwrote {OUT}/facts_emseq_libraries.json and two CSVs")


if __name__ == "__main__":
    main()
