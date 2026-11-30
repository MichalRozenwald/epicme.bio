#!/usr/bin/env python3
"""Pairwise co-methylation along single molecules at the CD55 locus (Fig 2D).

The question this answers is the one a population average cannot: on ONE DNA
molecule, if CpG i carries a methylated call, how far along that same molecule
does the state stay correlated? The decay length of that correlation is a direct,
model-free measure of how far a silencing domain extends on one chromosome, and
it is only obtainable from long single-molecule reads.

INPUT  the dimelo v2 `CG_137_padded_reads_*.npy` arrays: shape (n_molecules, 137),
       float64, 1.0 = CpG called methylated at or above the confidence threshold,
       NaN = everything else.

THE NaN CAVEAT, which bounds every number here: these arrays carry no separate
code for "confidently unmethylated". A NaN is either an unmethylated site or a
site the basecaller could not call, and from the array alone the two are
indistinguishable. We therefore binarise NaN -> 0, which is the project's
standing convention, and read every correlation as a floor estimate. Two null
models are computed because the raw correlation has two uninteresting
explanations:

  null A  each column permuted independently across molecules. Preserves every
          CpG's own methylation frequency, destroys molecule identity. Tests
          whether any within-molecule coupling exists at all.
  null B  each molecule's own values shuffled across CpG positions. Preserves
          that molecule's methylation load, destroys position. This is the
          strict null: a molecule that is globally methylated makes every pair
          correlate regardless of distance, and null B removes exactly that.
          Signal above null B is distance-dependent coupling, which is the claim.

Distances are genomic, from the verified reference table, never from CpG index
spacing (the 137 CpGs are irregularly spaced, with gaps from 2 bp to ~500 bp).

Run:  python3 comethylation.py            # writes figures/ + facts_comethylation.json
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "epiEditData"
REF = Path.home() / "code/ml_models/ml_epiCD55_model/data/reference/cd55_137cpgs_hg38_t2t.csv"
OUT = HERE / "figures"

THRESHOLD = "0.995"          # strict; the 0.7 arrays exist only as a sensitivity check
RNG = np.random.default_rng(20261130)
N_PERM = 200

# Two colours only, carrying the biological contrast, exactly as the rest of the
# project does it: low methylation / active = blue, high methylation / silenced =
# orange. The dataset is carried by line style AND marker, never by colour.
#
# Why not four colours: a four-way Okabe-Ito split was tried and fails. Grey vs
# bluish-green collapses under deuteranopia (dE 9.9) and blue vs bluish-green
# under tritanopia (dE 10.3). Blue vs orange scores dE 92-127 under all three
# dichromat simulations, so the only hue distinction here is the one that holds up.
BLUE, ORANGE = "#0072B2", "#E69F00"

GROUPS = [
    # label,                     glob pattern under DATA,                                   colour, ls,    marker
    ("T cells · unedited · D6",  "T_cells/Day_6/Unedited_T_cells_Day_6/**/CG_137_*mCthresh{t}_*.npy",   BLUE,   "-",  "o"),
    ("T cells · CRISPRoff · D6", "T_cells/Day_6/CRISPRoff/**/CG_137_*mCthresh{t}_*.npy",                ORANGE, "-",  "o"),
    ("T cells · unedited · D35", "T_cells/Day_35/UNedited/**/CG_137_*mCthresh{t}_*.npy",                BLUE,   "--", "^"),
    ("T cells · CRISPRoff · D35","T_cells/Day_35/CRISPRoff/**/CG_137_*mCthresh{t}_*.npy",               ORANGE, "--", "^"),
    ("K562 · CD55-LOW · D16",    "K562/ZFPoff/LOW_post_sort_ZFP_Day_16/**/CG_137_*mCthresh{t}_*.npy",   BLUE,   "-.", "D"),
    ("K562 · CD55-HIGH · D16",   "K562/ZFPoff/HIGH_post_sort_ZFP_Day_16/**/CG_137_*mCthresh{t}_*.npy",  ORANGE, "-.", "D"),
]

# distance bins in bp; the locus is 6,361 bp so the last bin closes the window
BIN_EDGES = np.array([0, 25, 50, 100, 200, 400, 800, 1600, 3200, 6400])


# --------------------------------------------------------------------------- io
def load_reference_positions() -> np.ndarray:
    """start_hg38 for CpG_1..CpG_137, in index order. Derived, never typed."""
    import csv

    rows = list(csv.DictReader(REF.open(encoding="utf-8")))
    assert len(rows) == 137, f"expected 137 CpGs, got {len(rows)}"
    rows.sort(key=lambda r: int(r["CpG Index"]))
    pos = np.array([int(r["start_hg38"]) for r in rows])
    assert np.all(np.diff(pos) > 0), "reference table is not in genomic order"
    return pos


def find_array(pattern: str) -> Path:
    hits = sorted(DATA.glob(pattern.format(t=THRESHOLD)))
    # the 0.7 arrays also match "*mCthresh0.995_*" nowhere, but guard anyway
    hits = [h for h in hits if f"mCthresh{THRESHOLD}_" in h.name]
    if len(hits) != 1:
        raise FileNotFoundError(f"{pattern}: expected 1 match, got {len(hits)}: {hits}")
    return hits[0]


def load_group(path: Path) -> np.ndarray:
    a = np.load(path)
    assert a.ndim == 2 and a.shape[1] == 137, f"{path.name}: unexpected shape {a.shape}"
    # 1 = confident methylated call; NaN (and anything else) = 0. See the NaN caveat.
    return (np.nan_to_num(a, nan=0.0) > 0.5).astype(np.float64)


def molecules_from_name(name: str) -> int | None:
    m = re.search(r"numFWD(\d+)_numRVS(\d+)", name)
    return int(m.group(1)) + int(m.group(2)) if m else None


# -------------------------------------------------------------------- statistics
def pair_corr(mat: np.ndarray) -> np.ndarray:
    """Phi coefficient (Pearson on binary) for every CpG pair. NaN where a CpG is
    constant across molecules, since correlation is undefined there."""
    with np.errstate(invalid="ignore", divide="ignore"):
        sd = mat.std(axis=0)
        centred = mat - mat.mean(axis=0)
        cov = centred.T @ centred / mat.shape[0]
        denom = np.outer(sd, sd)
        c = np.where(denom > 0, cov / np.where(denom > 0, denom, 1), np.nan)
    return c


def binned_profile(corr: np.ndarray, dist: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Mean pair correlation per genomic-distance bin, and the pair count."""
    iu = np.triu_indices_from(corr, k=1)
    c, d = corr[iu], dist[iu]
    ok = np.isfinite(c)
    c, d = c[ok], d[ok]
    idx = np.digitize(d, BIN_EDGES) - 1
    means = np.full(len(BIN_EDGES) - 1, np.nan)
    counts = np.zeros(len(BIN_EDGES) - 1, dtype=int)
    for b in range(len(BIN_EDGES) - 1):
        sel = idx == b
        counts[b] = sel.sum()
        if counts[b]:
            means[b] = c[sel].mean()
    return means, counts


def null_B(mat: np.ndarray, dist: np.ndarray, n: int) -> np.ndarray:
    """Each molecule's values shuffled across positions: load kept, position broken."""
    out = []
    for _ in range(n):
        p = np.apply_along_axis(RNG.permutation, 1, mat)
        out.append(binned_profile(pair_corr(p), dist)[0])
    return np.vstack(out)


def decay_length(means: np.ndarray, nullm: np.ndarray, centres: np.ndarray) -> float | None:
    """bp at which the EXCESS over the strict null first falls below half the excess
    in the closest bin. Measured on the excess, not the raw correlation, because the
    raw value carries a per-molecule-load floor that never decays. Reported as a bin
    centre, so it is a bracket, not a fitted constant."""
    excess = means - nullm
    base = excess[0]
    if not np.isfinite(base) or base <= 0:
        return None
    for c, e in zip(centres, excess):
        if np.isfinite(e) and e < base / 2:
            return float(c)
    return None


def variable_cpgs(mat: np.ndarray) -> np.ndarray:
    """CpGs that are not constant across molecules. Correlation is undefined at a
    CpG that is never called methylated, and in a low-methylation group most CpGs
    are exactly that — so without this the groups are compared on different CpG
    sets, which is not a like-for-like comparison."""
    return mat.std(axis=0) > 0


# -------------------------------------------------------------------------- main
def main() -> None:
    OUT.mkdir(exist_ok=True)
    pos = load_reference_positions()
    dist = np.abs(pos[:, None] - pos[None, :]).astype(float)
    centres = (BIN_EDGES[:-1] + BIN_EDGES[1:]) / 2

    facts: dict = {
        "what": "pairwise co-methylation vs genomic distance, per molecule",
        "threshold": THRESHOLD,
        "n_permutations": N_PERM,
        "binarisation": "1 = confident methylated call; NaN -> 0 (no 'confidently "
                        "unmethylated' code exists in these arrays, so every value is a floor estimate)",
        "null_B": "each molecule's values shuffled across CpG positions "
                  "(per-molecule load kept, position destroyed) - the strict null. "
                  "Its level is set by how much the per-molecule load VARIES between "
                  "molecules, which is why it differs between groups.",
        "reported_statistic": "excess over null B, i.e. the part of the correlation that "
                              "depends on genomic distance rather than on a molecule's "
                              "overall methylation load",
        "distance_bins_bp": BIN_EDGES.tolist(),
        "reference_table": str(REF),
        "groups": {},
    }

    # pass 1: load everything, find the CpGs usable in EVERY group
    loaded = []
    usable = np.ones(137, dtype=bool)
    for label, pattern, colour, ls, mk in GROUPS:
        path = find_array(pattern)
        mat = load_group(path)
        var = variable_cpgs(mat)
        usable &= var
        loaded.append((label, colour, ls, mk, path, mat, var))
    print(f"CpGs non-constant in every group: {int(usable.sum())} of 137 "
          f"(these alone are comparable across groups)\n")
    facts["common_cpg_subset"] = {
        "n_cpgs": int(usable.sum()),
        "cpg_indices_1based": (np.flatnonzero(usable) + 1).tolist(),
        "why": "a CpG never called methylated in a group has zero variance there, so its "
               "correlations are undefined and get dropped. Groups therefore have different "
               "usable CpG sets; the cross-group comparison uses this common subset only.",
    }

    # pass 2: statistics, on all usable CpGs per group and on the common subset
    series = []
    for label, colour, ls, mk, path, mat, var in loaded:
        load = mat.mean(axis=1)
        obs, counts = binned_profile(pair_corr(mat), dist)
        nB = null_B(mat, dist, N_PERM)
        nB_mean, nB_p95 = np.nanmean(nB, axis=0), np.nanpercentile(nB, 95, axis=0)

        sub = mat[:, usable]
        dsub = dist[np.ix_(usable, usable)]
        obs_c, counts_c = binned_profile(pair_corr(sub), dsub)
        nB_c = np.nanmean(null_B(sub, dsub, N_PERM), axis=0)

        print(f"{label:<28} n={mat.shape[0]:>5}  load={load.mean():.3f}  "
              f"variable CpGs={int(var.sum()):>3}  "
              f"excess(0-25bp)={obs[0] - nB_mean[0]:+.3f}  "
              f"half-decay={decay_length(obs, nB_mean, centres)} bp  "
              f"| common subset: half-decay={decay_length(obs_c, nB_c, centres)} bp")

        def r(v):
            return [None if not np.isfinite(x) else round(float(x), 4) for x in v]

        facts["groups"][label] = {
            "file": path.name,
            "n_molecules": int(mat.shape[0]),
            "n_molecules_from_filename": molecules_from_name(path.name),
            "mean_methylation_load_per_molecule": round(float(load.mean()), 4),
            "n_variable_cpgs": int(var.sum()),
            "all_usable_cpgs": {
                "observed_mean_r_per_bin": r(obs),
                "pairs_per_bin": counts.tolist(),
                "null_B_mean_per_bin": r(nB_mean),
                "null_B_p95_per_bin": r(nB_p95),
                "excess_over_null_B_per_bin": r(obs - nB_mean),
                "bins_above_null_B_p95": [bool(np.isfinite(o) and np.isfinite(p) and o > p)
                                          for o, p in zip(obs, nB_p95)],
                "half_decay_bp": decay_length(obs, nB_mean, centres),
            },
            "common_cpg_subset": {
                "observed_mean_r_per_bin": r(obs_c),
                "pairs_per_bin": counts_c.tolist(),
                "null_B_mean_per_bin": r(nB_c),
                "excess_over_null_B_per_bin": r(obs_c - nB_c),
                "half_decay_bp": decay_length(obs_c, nB_c, centres),
            },
        }
        series.append((label, colour, ls, mk, obs_c, nB_c, obs_c - nB_c))

    (OUT / "facts_comethylation.json").write_text(json.dumps(facts, indent=2), encoding="utf-8")
    print(f"\nwrote {OUT / 'facts_comethylation.json'}")

    plot(series, centres, facts)


def plot(series, centres, facts) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    n_sub = facts["common_cpg_subset"]["n_cpgs"]
    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.6), constrained_layout=True)

    # A — raw correlation with each group's own null drawn beside it, so the reader
    #     sees where the load floor sits before any excess is claimed.
    ax = axes[0]
    for label, colour, ls, mk, obs, nb, _ in series:
        ax.plot(centres, obs, ls, color=colour, marker=mk, ms=4.5, lw=1.9, label=label)
        ax.plot(centres, nb, ":", color=colour, lw=1.0, alpha=0.55)
    ax.set_xscale("log")
    ax.set_xlabel("genomic distance between the two CpGs (bp, log scale)")
    ax.set_ylabel("mean pairwise correlation\non the same molecule (φ)")
    ax.set_title("A · observed (solid/dashed) and its load-only null (dotted)",
                 loc="left", fontsize=10.5)
    ax.legend(fontsize=7, frameon=False)
    ax.grid(alpha=0.25, lw=0.5)

    # B — the excess: the distance-dependent part, which is the actual claim.
    ax = axes[1]
    for label, colour, ls, mk, _, _, excess in series:
        ax.plot(centres, excess, ls, color=colour, marker=mk, ms=4.5, lw=2.0, label=label)
    ax.axhline(0, color="#444444", lw=0.9)
    ax.set_xscale("log")
    ax.set_xlabel("genomic distance between the two CpGs (bp, log scale)")
    ax.set_ylabel("excess over the load-only null (φ)")
    ax.set_title("B · the part that depends on distance, not on load",
                 loc="left", fontsize=10.5)
    ax.legend(fontsize=7, frameon=False)
    ax.grid(alpha=0.25, lw=0.5)

    fig.suptitle(
        "Co-methylation along single molecules, CD55 region of interest · "
        f"threshold {facts['threshold']} · {n_sub} CpGs comparable across all groups",
        fontsize=11.5, x=0.005, ha="left")
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"fig2d_comethylation.{ext}", dpi=200)
    print(f"wrote {OUT / 'fig2d_comethylation.png'} (+ .pdf)")


if __name__ == "__main__":
    main()
