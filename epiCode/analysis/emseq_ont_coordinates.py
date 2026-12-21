#!/usr/bin/env python3
"""Put EM-seq and nanopore on the same genomic coordinates, then compare them.

Until now the two Day 35 readouts of the CD55 promoter could only be compared as
global percentages. The EM-seq amplicon reports 91 CpG positions numbered inside
the read (33..1450 bp), the nanopore window reports 137 CpGs numbered 1..137, and
nothing on disk connected the two numberings. Earlier attempts interpolated both
profiles onto a shared "relative position in the window" axis, which produced a
correlation of essentially zero -- an artefact of the axis, not a disagreement
between the chemistries.

This script closes that gap in three steps.

  1. It finds where the amplicon sits in the genome, without being told. Every
     EM-seq position is the C of a CpG, so the 91 positions carry a spacing
     fingerprint. The script slides that fingerprint along CHM13v2.0 chr1 around
     the ROI, both orientations, and keeps the offset at which the positions land
     on real CpGs. The match is decisive or the script fails: 91 of 91 at the best
     offset against at most a handful anywhere else.

  2. It joins the mapped coordinates to the canonical 137-CpG reference table, so
     each EM-seq position gains a CpG index, an hg38 coordinate and a distance
     from the TSS.

  3. It reads nanopore methylation at those same CpGs three ways -- a modkit
     pileup of every read at a 0.7 call threshold, the same pileup with no
     filtering, and the filtered single-molecule arrays the earlier figures used --
     and writes one tidy table plus a facts JSON.

Nothing here is typed from memory: coordinates come from the reference FASTA and
the 137-CpG table, EM-seq values from the page that published them, nanopore
values from the BAMs and arrays. Every claim the report makes is a key in the
facts JSON.

Inputs
  docs/day35-emseq.html                   the 91-position EM-seq table
  data/ref_genomes/t2t_v2_0/chm13v2.0.fa  for the CpG fingerprint search
  ml_epiCD55_model/data/reference/cd55_137cpgs_hg38_t2t.csv
  epiCode/analysis/data/emseq_ont/day35_*.bed   modkit pileups (see make_pileups.sh)
  tellmemore/epiCode/epiEditData/T_cells/Day_35/...npy   filtered arrays

Outputs (epiCode/analysis/data/emseq_ont/)
  emseq_91_positions.csv      the EM-seq table, extracted from the page
  emseq_to_137_cpgs.csv       the coordinate map, one row per EM-seq position
  emseq_vs_ont_per_cpg.csv    the comparison table, one row per matched CpG
  ont_all_137_cpgs.csv        nanopore at all 137 CpGs, amplicon flag included
  facts_emseq_ont.json        every number the report quotes

Run:  ~/miniconda3/envs/cd55mo/bin/python epiCode/analysis/emseq_ont_coordinates.py
"""
from __future__ import annotations

import csv
import json
import re
import subprocess
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent                      # epicme.bio
OUT = HERE / "data" / "emseq_ont"
HTML = REPO / "docs" / "day35-emseq.html"
REF_FA = Path("/home/michalula/data/ref_genomes/t2t_v2_0/chm13v2.0.fa")
CPG137 = Path("/home/michalula/code/ml_models/ml_epiCD55_model/data/reference/cd55_137cpgs_hg38_t2t.csv")
NPY_DIR = Path("/home/michalula/code/tellmemore/epiCode/epiEditData/T_cells/Day_35")

T2T_TO_HG38 = 734_704          # checked at both ends on all 137 CpGs (ml_epiCD55_model)
TSS_HG38 = 207_321_678         # settled 2026-11-30
SEARCH = ("chr1", 206_578_000, 206_596_000)    # T2T slice for the fingerprint search
FOOTPRINT = (74, 77)           # CpG indices inside the CRISPRoff protospacer + PAM

NPY = {
    "NT": NPY_DIR / "UNedited/dimelo_v2_output/CG_137_padded_reads_Tcells_NT_Day35_postEP_R9minion_threshold_mC0.7_T2Tv2_0_filterMode10_NoFullyUnmeth_ovrlap0.9_mismat0.7_mapQ60_mCthresh0.7_T2Tv2_0_chr1:206583354-206589854_2026-07-29_units_combined_numFWD87_numRVS115.npy",
    "CRISPRoff": NPY_DIR / "CRISPRoff/replica_1/dimelo_v2_output/CG_137_padded_reads_Tcells_CRISPRoff_Day35_postEP_R9minion_threshold_mC0.7_T2Tv2_0_filterMode10_NoFullyUnmeth_ovrlap0.9_mismat0.7_mapQ60_mCthresh0.7_T2Tv2_0_chr1:206583354-206589854_2026-07-29_units_combined_numFWD104_numRVS222.npy",
}


# ------------------------------------------------------------------ EM-seq in
def read_emseq() -> dict:
    """The 91-position EM-seq table, as published on the project page."""
    src = HTML.read_text(encoding="utf-8")
    m = re.search(r"const EMSEQ = (\{.*?\});", src, re.S)
    if not m:
        raise SystemExit(f"no EMSEQ table found in {HTML}")
    em = json.loads(m.group(1))
    n = len(em["pos"])
    for k in ("nt", "coff", "zfp"):
        if len(em[k]) != n:
            raise SystemExit(f"EM-seq {k} has {len(em[k])} values for {n} positions")
    return em


def read_ont_site_profiles() -> dict:
    """The 137-value nanopore profiles the page plots, for a reproduction check."""
    src = HTML.read_text(encoding="utf-8")
    m = re.search(r"const ONT = (\{.*?\});", src, re.S)
    if not m:
        return {}
    raw = m.group(1).replace('"idx": Array.from({length:137}, (_,i)=>i+1), ', "")
    return json.loads(raw)


# --------------------------------------------------------- coordinate mapping
def cpg_positions(chrom: str, lo: int, hi: int) -> tuple[list[int], str]:
    """1-based genomic position of the C of every CpG in a reference slice."""
    fa = subprocess.run(["samtools", "faidx", REF_FA, f"{chrom}:{lo}-{hi}"],
                        capture_output=True, text=True, check=True).stdout
    seq = "".join(fa.split("\n")[1:]).upper()
    return [lo + i for i in range(len(seq) - 1) if seq[i : i + 2] == "CG"], seq


def locate_amplicon(pos: list[int]) -> dict:
    """Slide the CpG spacing fingerprint along the reference; keep the best offset.

    Returns the offset, the orientation, and the runner-up score, so the caller can
    see that the match is unique rather than merely the maximum of a flat landscape.
    """
    chrom, lo, hi = SEARCH
    cpg, _ = cpg_positions(chrom, lo, hi)
    cpgset = set(cpg)
    scored = []
    for strand in "+-":
        for anchor in cpg:
            off = anchor - pos[0] if strand == "+" else anchor + pos[0]
            hits = sum((off + p if strand == "+" else off - p) in cpgset for p in pos)
            scored.append((hits, strand, off))
    scored.sort(reverse=True)
    best, runner = scored[0], scored[1]
    if best[0] != len(pos):
        raise SystemExit(f"fingerprint search matched only {best[0]}/{len(pos)} positions "
                         f"-- refusing to guess a coordinate map")
    if runner[0] >= len(pos) * 0.5:
        raise SystemExit(f"fingerprint search is ambiguous: runner-up scores {runner[0]}")
    return {"strand": best[1], "offset": best[2], "exact_hits": best[0],
            "runner_up_hits": runner[0], "n_cpg_in_search_slice": len(cpg),
            "search_region": f"{chrom}:{lo}-{hi}"}


def join_137(pos: list[int], loc: dict) -> list[dict]:
    """Attach CpG index, hg38 coordinate and distance from the TSS to each position."""
    ref = {int(r["start_t2t"]): r for r in csv.DictReader(CPG137.open())}
    rows = []
    for p in pos:
        g = loc["offset"] + p if loc["strand"] == "+" else loc["offset"] - p
        r = ref.get(g)
        if r is None:
            raise SystemExit(f"EM-seq position {p} maps to T2T {g}, which is not one "
                             f"of the 137 reference CpGs")
        rows.append({"amplicon_pos": p, "cpg_index": int(r["CpG Index"]), "cpg_id": r["cpg_id"],
                     "t2t_start": g, "hg38_start": int(r["start_hg38"]),
                     "rel_to_TSS": int(r["rel_to_TSS_hg38"]), "region": r["region"]})
    idx = [r["cpg_index"] for r in rows]
    if idx != sorted(idx) or idx != list(range(min(idx), max(idx) + 1)):
        raise SystemExit(f"matched CpG indices are not a contiguous run: {idx}")
    return rows


# ----------------------------------------------------------------- nanopore in
def read_pileup(path: Path) -> dict[int, dict]:
    """modkit bedMethyl -> {1-based CpG start: counts}. --combine-strands assumed."""
    out = {}
    with path.open() as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            start = int(f[1]) + 1            # bed is 0-based, the reference table is 1-based
            n_valid, n_mod, n_canon = int(f[9]), int(f[11]), int(f[12])
            n_fail, n_nocall = int(f[15]), int(f[17])
            out[start] = {"n_valid": n_valid, "n_mod": n_mod, "n_canonical": n_canon,
                          "n_fail": n_fail, "n_nocall": n_nocall,
                          "pct": 100.0 * n_mod / n_valid if n_valid else float("nan")}
    return out


def floor_profile(path: Path) -> np.ndarray:
    """Per-CpG percentage from a filtered single-molecule array.

    1 means a confident methylated call; NaN conflates "not covered" with "called
    below threshold". The earlier figures counted NaN as unmethylated, which makes
    every percentage a floor estimate. Reproduced here unchanged so the report can
    show what that choice costs.
    """
    a = np.load(path)
    if a.shape[1] != 137:
        raise SystemExit(f"{path.name} has {a.shape[1]} columns, expected 137")
    return 100.0 * np.nansum(a == 1, axis=0) / a.shape[0]


# -------------------------------------------------------------------- compare
def stats(x: np.ndarray, y: np.ndarray) -> dict:
    """Agreement between two per-CpG profiles, x = EM-seq, y = nanopore."""
    from scipy import stats as st
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    d = y - x
    r, rp = st.pearsonr(x, y)
    rho, rhop = st.spearmanr(x, y)
    slope, intercept = np.polyfit(x, y, 1)
    return {"n": int(ok.sum()), "pearson_r": float(r), "pearson_p": float(rp),
            "spearman_rho": float(rho), "spearman_p": float(rhop),
            "mean_bias_pp": float(d.mean()), "median_abs_diff_pp": float(np.median(np.abs(d))),
            "rmse_pp": float(np.sqrt((d ** 2).mean())),
            "loa_lower_pp": float(d.mean() - 1.96 * d.std(ddof=1)),
            "loa_upper_pp": float(d.mean() + 1.96 * d.std(ddof=1)),
            "ols_slope": float(slope), "ols_intercept": float(intercept),
            "emseq_mean_pct": float(x.mean()), "ont_mean_pct": float(y.mean())}


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    em = read_emseq()
    pos = em["pos"]
    print(f"EM-seq: {len(pos)} positions, {pos[0]}..{pos[-1]} bp inside the read "
          f"({pos[-1] - pos[0] + 1} bp between the first and last CpG)")

    loc = locate_amplicon(pos)
    print(f"fingerprint search: {loc['exact_hits']}/{len(pos)} CpGs matched on the "
          f"{loc['strand']} strand at offset {loc['offset']}; best rival offset matched "
          f"{loc['runner_up_hits']}")

    mapped = join_137(pos, loc)
    first, last = mapped[0], mapped[-1]
    span_t2t = (first["t2t_start"], last["t2t_start"] + 1)
    print(f"amplicon CpGs span T2T chr1:{span_t2t[0]:,}-{span_t2t[1]:,} = "
          f"hg38 chr1:{first['hg38_start']:,}-{last['hg38_start'] + 1:,}")
    print(f"they are CpG_{first['cpg_index']}..CpG_{last['cpg_index']} of 137 "
          f"({first['rel_to_TSS']:+,} to {last['rel_to_TSS']:+,} bp from the TSS)")

    with (OUT / "emseq_91_positions.csv").open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["amplicon_pos", "pct_nt", "pct_crisproff", "pct_zfpoff"])
        for i, p in enumerate(pos):
            w.writerow([p, em["nt"][i], em["coff"][i], em["zfp"][i]])

    with (OUT / "emseq_to_137_cpgs.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(mapped[0]))
        w.writeheader()
        w.writerows(mapped)

    # nanopore, three ways
    pile = {f"{cond}_{mode}": read_pileup(OUT / f"day35_{cond}_{mode}.bed")
            for cond in ("NT", "CRISPRoff") for mode in ("thr0.7", "nofilter")}
    floor = {cond: floor_profile(p) for cond, p in NPY.items()}
    site = read_ont_site_profiles()

    ref137 = sorted(csv.DictReader(CPG137.open()), key=lambda r: int(r["CpG Index"]))
    in_amplicon = {r["cpg_index"] for r in mapped}
    with (OUT / "ont_all_137_cpgs.csv").open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["cpg_index", "hg38_start", "rel_to_TSS", "region", "in_emseq_amplicon",
                    "ont_nt_pileup_pct", "ont_crisproff_pileup_pct",
                    "ont_nt_floor_pct", "ont_crisproff_floor_pct",
                    "ont_nt_valid", "ont_crisproff_valid"])
        for r in ref137:
            i, t = int(r["CpG Index"]), int(r["start_t2t"])
            w.writerow([i, r["start_hg38"], r["rel_to_TSS_hg38"], r["region"], int(i in in_amplicon),
                        pile["NT_thr0.7"].get(t, {}).get("pct", ""),
                        pile["CRISPRoff_thr0.7"].get(t, {}).get("pct", ""),
                        round(float(floor["NT"][i - 1]), 4), round(float(floor["CRISPRoff"][i - 1]), 4),
                        pile["NT_thr0.7"].get(t, {}).get("n_valid", ""),
                        pile["CRISPRoff_thr0.7"].get(t, {}).get("n_valid", "")])

    cols = ["cpg_index", "cpg_id", "amplicon_pos", "hg38_start", "t2t_start", "rel_to_TSS",
            "region", "emseq_nt_pct", "emseq_crisproff_pct", "emseq_zfpoff_pct",
            "ont_nt_pileup_pct", "ont_crisproff_pileup_pct",
            "ont_nt_nofilter_pct", "ont_crisproff_nofilter_pct",
            "ont_nt_floor_pct", "ont_crisproff_floor_pct",
            "ont_nt_valid", "ont_crisproff_valid", "ont_nt_fail", "ont_crisproff_fail"]
    table = []
    for i, r in enumerate(mapped):
        t = r["t2t_start"]
        row = dict(r)
        row.update({
            "emseq_nt_pct": em["nt"][i], "emseq_crisproff_pct": em["coff"][i],
            "emseq_zfpoff_pct": em["zfp"][i],
            "ont_nt_pileup_pct": pile["NT_thr0.7"][t]["pct"],
            "ont_crisproff_pileup_pct": pile["CRISPRoff_thr0.7"][t]["pct"],
            "ont_nt_nofilter_pct": pile["NT_nofilter"][t]["pct"],
            "ont_crisproff_nofilter_pct": pile["CRISPRoff_nofilter"][t]["pct"],
            "ont_nt_floor_pct": float(floor["NT"][r["cpg_index"] - 1]),
            "ont_crisproff_floor_pct": float(floor["CRISPRoff"][r["cpg_index"] - 1]),
            "ont_nt_valid": pile["NT_thr0.7"][t]["n_valid"],
            "ont_crisproff_valid": pile["CRISPRoff_thr0.7"][t]["n_valid"],
            "ont_nt_fail": pile["NT_thr0.7"][t]["n_fail"],
            "ont_crisproff_fail": pile["CRISPRoff_thr0.7"][t]["n_fail"],
        })
        table.append(row)
    with (OUT / "emseq_vs_ont_per_cpg.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(table)

    col = lambda k: np.array([r[k] for r in table], dtype=float)

    facts = {"mapping": loc | {
        "n_positions": len(pos),
        "amplicon_pos_first": pos[0], "amplicon_pos_last": pos[-1],
        "cpg_index_first": first["cpg_index"], "cpg_index_last": last["cpg_index"],
        "t2t_first": first["t2t_start"], "t2t_last": last["t2t_start"] + 1,
        "hg38_first": first["hg38_start"], "hg38_last": last["hg38_start"] + 1,
        "rel_to_TSS_first": first["rel_to_TSS"], "rel_to_TSS_last": last["rel_to_TSS"],
        "span_bp": last["hg38_start"] + 1 - first["hg38_start"],
        "amplicon_length_claimed_bp": 1341,
        "regions_covered": sorted({r["region"] for r in mapped}),
    }}

    facts["agreement"] = {
        cond: {
            "pileup_thr0.7": stats(col(f"emseq_{k}_pct"), col(f"ont_{k}_pileup_pct")),
            "pileup_nofilter": stats(col(f"emseq_{k}_pct"), col(f"ont_{k}_nofilter_pct")),
            "filtered_floor_arrays": stats(col(f"emseq_{k}_pct"), col(f"ont_{k}_floor_pct")),
        } for cond, k in (("NT", "nt"), ("CRISPRoff", "crisproff"))
    }
    facts["delta"] = {
        "pileup_thr0.7": stats(col("emseq_crisproff_pct") - col("emseq_nt_pct"),
                               col("ont_crisproff_pileup_pct") - col("ont_nt_pileup_pct")),
        "filtered_floor_arrays": stats(col("emseq_crisproff_pct") - col("emseq_nt_pct"),
                                       col("ont_crisproff_floor_pct") - col("ont_nt_floor_pct")),
        "emseq_mean_delta_pp": float((col("emseq_crisproff_pct") - col("emseq_nt_pct")).mean()),
        "ont_pileup_mean_delta_pp": float((col("ont_crisproff_pileup_pct") - col("ont_nt_pileup_pct")).mean()),
        "ont_floor_mean_delta_pp": float((col("ont_crisproff_floor_pct") - col("ont_nt_floor_pct")).mean()),
    }

    # what the amplicon leaves out, which is what the old global comparison tripped on
    allrows = list(csv.DictReader((OUT / "ont_all_137_cpgs.csv").open()))
    inside = [r for r in allrows if r["in_emseq_amplicon"] == "1"]
    outside = [r for r in allrows if r["in_emseq_amplicon"] == "0"]
    f = lambda rs, k: float(np.mean([float(r[k]) for r in rs if r[k] != ""]))
    facts["coverage"] = {
        "n_inside": len(inside), "n_outside": len(outside),
        "outside_cpg_indices": [int(r["cpg_index"]) for r in outside],
        "ont_nt_pileup_mean_inside": f(inside, "ont_nt_pileup_pct"),
        "ont_nt_pileup_mean_outside": f(outside, "ont_nt_pileup_pct"),
        "ont_crisproff_pileup_mean_inside": f(inside, "ont_crisproff_pileup_pct"),
        "ont_crisproff_pileup_mean_outside": f(outside, "ont_crisproff_pileup_pct"),
        "ont_nt_floor_mean_inside": f(inside, "ont_nt_floor_pct"),
        "ont_nt_floor_mean_outside": f(outside, "ont_nt_floor_pct"),
    }

    # global percentages, each platform on its own terms and then on matched CpGs
    def weighted(cond_key, mode):
        tot_mod = sum(r[f"ont_{cond_key}_valid"] * r[f"ont_{cond_key}_{mode}_pct"] / 100 for r in table)
        tot_val = sum(r[f"ont_{cond_key}_valid"] for r in table)
        return 100.0 * tot_mod / tot_val
    facts["global"] = {
        "emseq_published_pct": {"NT": 4.9, "CRISPRoff": 62.7, "ZFPoff": 66.0},
        "emseq_unweighted_mean_91": {"NT": float(col("emseq_nt_pct").mean()),
                                     "CRISPRoff": float(col("emseq_crisproff_pct").mean()),
                                     "ZFPoff": float(col("emseq_zfpoff_pct").mean())},
        "ont_pileup_coverage_weighted_91": {"NT": weighted("nt", "pileup"),
                                            "CRISPRoff": weighted("crisproff", "pileup")},
        "ont_pileup_unweighted_mean_91": {"NT": float(col("ont_nt_pileup_pct").mean()),
                                          "CRISPRoff": float(col("ont_crisproff_pileup_pct").mean())},
        "ont_floor_unweighted_mean_91": {"NT": float(col("ont_nt_floor_pct").mean()),
                                         "CRISPRoff": float(col("ont_crisproff_floor_pct").mean())},
        "ont_reads": {cond: int(np.load(p).shape[0]) for cond, p in NPY.items()},
        "ont_pileup_median_depth": {"NT": float(np.median(col("ont_nt_valid"))),
                                    "CRISPRoff": float(np.median(col("ont_crisproff_valid")))},
    }

    # the editor footprint, now testable on both platforms
    lo, hi = FOOTPRINT
    fp = [r for r in table if lo <= r["cpg_index"] <= hi]
    nb = [r for r in table if r["cpg_index"] in
          (lo - 3, lo - 2, lo - 1, hi + 1, hi + 2, hi + 3)]
    facts["footprint"] = {
        "cpg_indices": [r["cpg_index"] for r in fp],
        "rel_to_TSS": [r["rel_to_TSS"] for r in fp],
        "neighbour_cpg_indices": [r["cpg_index"] for r in nb],
        "emseq_gain_pp": [round(r["emseq_crisproff_pct"] - r["emseq_nt_pct"], 2) for r in fp],
        "emseq_neighbour_gain_pp": [round(r["emseq_crisproff_pct"] - r["emseq_nt_pct"], 2) for r in nb],
        "ont_gain_pp": [round(r["ont_crisproff_pileup_pct"] - r["ont_nt_pileup_pct"], 2) for r in fp],
        "ont_neighbour_gain_pp": [round(r["ont_crisproff_pileup_pct"] - r["ont_nt_pileup_pct"], 2) for r in nb],
    }
    for plat, key in (("emseq", "emseq"), ("ont", "ont")):
        g = facts["footprint"][f"{key}_gain_pp"]
        n = facts["footprint"][f"{key}_neighbour_gain_pp"]
        facts["footprint"][f"{plat}_median_gain_pp"] = float(np.median(g))
        facts["footprint"][f"{plat}_neighbour_median_gain_pp"] = float(np.median(n))
        facts["footprint"][f"{plat}_dip_fold"] = float(np.median(n) / np.median(g)) if np.median(g) else None

    # ZFPoff is EM-seq only, but it has its own footprint to look for
    zfp_gain = col("emseq_zfpoff_pct") - col("emseq_nt_pct")
    co_gain = col("emseq_crisproff_pct") - col("emseq_nt_pct")
    fp_mask = np.isin(col("cpg_index", ), facts["footprint"]["cpg_indices"])
    nb_mask = np.isin(col("cpg_index"), facts["footprint"]["neighbour_cpg_indices"])
    facts["zfpoff"] = {
        "target_hg38": [207_321_707, 207_321_726], "target_rel_to_TSS": [29, 48],
        "editor_vs_editor_pearson_r": float(np.corrcoef(co_gain, zfp_gain)[0, 1]),
        "gain_pp_at_footprint_cpgs": [round(float(v), 2) for v in zfp_gain[fp_mask]],
        "median_gain_pp_at_footprint": float(np.median(zfp_gain[fp_mask])),
        "median_gain_pp_neighbours": float(np.median(zfp_gain[nb_mask])),
        "mean_gain_pp_all_91": float(zfp_gain.mean()),
    }
    facts["zfpoff"]["dip_fold"] = (facts["zfpoff"]["median_gain_pp_neighbours"] /
                                   facts["zfpoff"]["median_gain_pp_at_footprint"])
    facts["zfpoff"]["per_cpg_gain_71_80"] = [
        {"cpg_index": r["cpg_index"], "rel_to_TSS": r["rel_to_TSS"],
         "in_crisproff_footprint": bool(74 <= r["cpg_index"] <= 77),
         "in_zfp_target": bool(29 <= r["rel_to_TSS"] <= 48),
         "crisproff_gain_pp": round(r["emseq_crisproff_pct"] - r["emseq_nt_pct"], 1),
         "zfpoff_gain_pp": round(r["emseq_zfpoff_pct"] - r["emseq_nt_pct"], 1),
         "nanopore_crisproff_gain_pp": round(r["ont_crisproff_pileup_pct"] - r["ont_nt_pileup_pct"], 1)}
        for r in table if 71 <= r["cpg_index"] <= 80]

    # does the published 137-value nanopore profile reproduce from the arrays?
    if site:
        facts["reproduction_check"] = {
            cond: {"max_abs_diff_pp": float(np.max(np.abs(np.array(site[k]) - floor[cond])))}
            for cond, k in (("NT", "nt"), ("CRISPRoff", "coff")) if k in site
        }

    (OUT / "facts_emseq_ont.json").write_text(json.dumps(facts, indent=1), encoding="utf-8")

    a = facts["agreement"]
    print("\nper-CpG agreement across the 91 matched CpGs (EM-seq vs nanopore)")
    for cond in ("NT", "CRISPRoff"):
        for mode in ("pileup_thr0.7", "filtered_floor_arrays"):
            s = a[cond][mode]
            print(f"  {cond:10s} {mode:22s} r={s['pearson_r']:+.3f}  rho={s['spearman_rho']:+.3f}  "
                  f"bias={s['mean_bias_pp']:+6.1f} pp  median|diff|={s['median_abs_diff_pp']:5.1f} pp")
    d = facts["delta"]
    print(f"  delta profile  pileup r={d['pileup_thr0.7']['pearson_r']:+.3f} "
          f"(p={d['pileup_thr0.7']['pearson_p']:.2e})   floor arrays "
          f"r={d['filtered_floor_arrays']['pearson_r']:+.3f}")
    g = facts["global"]
    print(f"\nglobal on the 91 matched CpGs: EM-seq NT {g['emseq_unweighted_mean_91']['NT']:.1f}% / "
          f"CRISPRoff {g['emseq_unweighted_mean_91']['CRISPRoff']:.1f}%   "
          f"nanopore pileup NT {g['ont_pileup_coverage_weighted_91']['NT']:.1f}% / "
          f"CRISPRoff {g['ont_pileup_coverage_weighted_91']['CRISPRoff']:.1f}%")
    fp = facts["footprint"]
    print(f"footprint CpG_{fp['cpg_indices'][0]}-{fp['cpg_indices'][-1]}: gain "
          f"{fp['emseq_median_gain_pp']:.1f} pp EM-seq vs {fp['emseq_neighbour_median_gain_pp']:.1f} pp "
          f"in neighbours ({fp['emseq_dip_fold']:.1f}x dip); nanopore {fp['ont_median_gain_pp']:.1f} vs "
          f"{fp['ont_neighbour_median_gain_pp']:.1f} pp ({fp['ont_dip_fold']:.1f}x)")
    print(f"\nwrote {OUT}/facts_emseq_ont.json and four CSVs")


if __name__ == "__main__":
    main()
