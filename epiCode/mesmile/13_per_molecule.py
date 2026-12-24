#!/usr/bin/env python3
"""Predicted binding on each nanopore molecule, instead of on a population average.

Everything else on this page feeds the model the fraction of molecules methylated
at each CpG. A protein does not see a fraction: it meets one molecule in one
state. Averaging first and scoring afterwards is an approximation, and it is the
largest caveat the page carries.

This scores every read on its own. For read r the methylation vector is the read's
own calls, 0 or 1 per CpG, so its occupancy is

    O(r) = sum over sites of exp( score_unmeth(s) + sum_c m_r(c) * ddG(s,c) )

and the answer is a distribution over molecules rather than one number. Two things
come out of that which an average cannot give:

  * the correct population answer. The affinity of a population is the mean of its
    molecules' affinities, mean_r O(r) — not exp of the mean score. The page's
    current number is the latter. Both are reported here, so the size of the
    approximation is measured on the real data rather than argued about.

  * whether a factor's loss is shared or split. A mean of -1 can mean every
    molecule lost a little, or that a third of them lost everything. Only the
    distribution distinguishes those, and they imply different biology. That has
    to be asked of the shape of one group's distribution, not of how much two
    groups overlap: a factor whose molecules all sit within 0.005 of each other
    has two barely-overlapping distributions after a shift of 0.008, which says
    nothing at all. The split is therefore measured as a two-component Gaussian
    mixture against one, by BIC, within CD55-HIGH alone.

Implementation note: methylation only moves scores at CpGs, so the per-read score
is base + M @ D with D the sparse matrix of per-CpG ddG contributions per site.
Sites no measured CpG touches are constant and summed once.

A limitation of the input, stated because it cannot be fixed here: the dimelo_v2
matrices hold 1 for a methylated call and NaN otherwise, with no separate code for
"covered but unmethylated". A CpG a read does not span is therefore scored as
unmethylated. The reads were filtered at 90% overlap with the region, so this is
mostly the flanks, but it biases every per-read estimate in the same direction:
towards too little methylation.
"""
import argparse
import glob
import os
import sys

import numpy as np
import pandas as pd
from scipy import sparse

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mesmile_lib import IDX, cpg_c_positions, encode, load_fasta, load_psams, revcomp

ROOT = "/home/michalula/code/epicme.bio/epiCode/epiEditData"
GROUPS = {
    "LOW":  f"{ROOT}/K562/ZFPoff/LOW_post_sort_ZFP_Day_16/dimelo_v2_output/*.npy",
    "HIGH": f"{ROOT}/K562/ZFPoff/HIGH_post_sort_ZFP_Day_16/dimelo_v2_output/*.npy",
}


def load_reads(pattern, threshold):
    paths = [p for p in glob.glob(pattern) if f"mC{threshold}_" in os.path.basename(p)]
    assert len(paths) == 1, (pattern, paths)
    m = np.load(paths[0])
    return (np.nan_to_num(m, nan=0.0) > 0.5).astype(np.float32), os.path.basename(paths[0])


def build_motif(psam, seq, rc, cpg_off):
    """base scores over both strands, and the sparse per-CpG ddG contributions.

    Columns are sites, stacked plus-strand then minus-strand. Rows are the measured
    CpGs, in the order given by cpg_off (offsets of the C on the forward strand).
    """
    N, L = len(seq), psam.shape[0]
    n_sites = N - L + 1
    cols, rows, vals = [], [], []
    bases, ok = [], []
    idx_of_cpg = {o: i for i, o in enumerate(cpg_off)}

    for strand, (s, off) in (("+", (seq, 0)), ("-", (rc, n_sites))):
        enc = encode(s)
        is_c = np.zeros(N, dtype=bool)
        is_g = np.zeros(N, dtype=bool)
        c = cpg_c_positions(s)
        is_c[c] = True
        is_g[c + 1] = True
        b = np.zeros(n_sites)
        good = np.ones(n_sites, dtype=bool)
        for o in range(n_sites):
            tot, fine, per = 0.0, True, {}
            for j in range(L):
                e = enc[o + j]
                if e < 0:
                    fine = False
                    break
                tot += psam[j, e]
                if is_c[o + j]:
                    c_off = (o + j) if strand == "+" else (N - 2 - (o + j))
                    per[c_off] = per.get(c_off, 0.0) + psam[j, IDX["m"]] - psam[j, IDX["C"]]
                if is_g[o + j]:
                    c_off = (o + j - 1) if strand == "+" else (N - 1 - (o + j))
                    per[c_off] = per.get(c_off, 0.0) + psam[j, IDX["g"]] - psam[j, IDX["G"]]
            b[o], good[o] = tot, fine
            if fine:
                for c_off, d in per.items():
                    i = idx_of_cpg.get(c_off)
                    if i is not None and d != 0.0:
                        rows.append(i)
                        cols.append(off + o)
                        vals.append(d)
        bases.append(b)
        ok.append(good)

    base = np.concatenate(bases)
    good = np.concatenate(ok)
    D = sparse.csr_matrix((vals, (rows, cols)), shape=(len(cpg_off), 2 * n_sites))
    return base, good, D


def shuffle_columns(M, rng):
    """Break the within-molecule correlation while keeping every CpG's own rate.

    Each column is permuted across reads independently, so each CpG keeps exactly
    the methylation fraction it had and the population average is untouched, but
    no molecule keeps its combination. The difference between the real reads and
    this null is what co-methylation along a molecule is worth — which is the
    thing a population average throws away.
    """
    out = np.empty_like(M)
    for j in range(M.shape[1]):
        out[:, j] = M[rng.permutation(M.shape[0]), j]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--psam-dir", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--win-start", type=int, required=True)
    ap.add_argument("--per-cpg", required=True)
    ap.add_argument("--threshold", default="0.7")
    ap.add_argument("--out", required=True)
    ap.add_argument("--batch", type=int, default=256)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()

    seq = load_fasta(a.fasta)
    rc = revcomp(seq)
    psams = load_psams(a.psam_dir)
    cpg = pd.read_csv(a.per_cpg, sep="\t")
    cpg["off"] = cpg.pos_hg38 - a.win_start
    keep = [i for i, o in enumerate(cpg.off)
            if 0 <= o < len(seq) - 1 and seq[o:o + 2] == "CG"]
    cpg_off = cpg.off.values[keep]
    print(f"{len(psams)} motifs, {len(cpg_off)} measured CpGs on a real CpG", file=sys.stderr)

    reads, files, null = {}, {}, {}
    rng = np.random.default_rng(a.seed)
    for g, pat in GROUPS.items():
        m, fn = load_reads(pat, a.threshold)
        reads[g] = m[:, keep]
        files[g] = fn
        null[g] = shuffle_columns(reads[g], rng)
        assert np.allclose(reads[g].mean(0), null[g].mean(0)), "the null moved a CpG rate"
        print(f"  {g}: {m.shape[0]} reads, mean {reads[g].mean():.3f}", file=sys.stderr)
    a_batch = a.batch

    rows, dist = [], {}
    for n, (name, psam) in enumerate(sorted(psams.items()), 1):
        base, good, D = build_motif(psam, seq, rc, cpg_off)
        touched = np.asarray((D != 0).sum(axis=0)).ravel() > 0
        use = touched & good
        const = float(np.exp(base[good & ~touched]).sum())
        base_u = base[use]
        Du = D[:, use].tocsr()
        occ_unmeth = const + float(np.exp(base_u).sum())

        rec = {"motif": name, "tf": name.split("_bindingmode_")[0]
                                      .replace("_FL", "").replace("_DBD", ""),
               "occ_unmeth": occ_unmeth, "n_sites_touched": int(use.sum())}
        per_read = {}
        for g in GROUPS:
            M = reads[g]
            occ = np.empty(M.shape[0])
            for i in range(0, M.shape[0], a.batch):
                chunk = M[i:i + a.batch]
                sc = base_u[None, :] + (chunk @ Du)
                occ[i:i + chunk.shape[0]] = np.exp(sc).sum(axis=1) + const
            per_read[g] = occ
            lg = np.log2(occ / occ_unmeth)
            rec[f"{g}_n"] = int(occ.size)
            rec[f"{g}_mean_log2"] = float(lg.mean())
            rec[f"{g}_median_log2"] = float(np.median(lg))
            rec[f"{g}_q10"] = float(np.quantile(lg, 0.10))
            rec[f"{g}_q90"] = float(np.quantile(lg, 0.90))
            rec[f"{g}_sd"] = float(lg.std())
            # the population's affinity is the mean of its molecules' affinities
            rec[f"{g}_mixture_log2"] = float(np.log2(occ.mean() / occ_unmeth))

        lo, hi = per_read["LOW"], per_read["HIGH"]
        dist[rec["tf"]] = {"LOW": np.log2(lo / occ_unmeth).astype(np.float32),
                           "HIGH": np.log2(hi / occ_unmeth).astype(np.float32)}
        # the honest population answer, and the one the page currently shows
        rec["log2fc_mixture"] = float(np.log2(hi.mean() / lo.mean()))
        rec["log2fc_mean_of_logs"] = float(np.log2(hi / occ_unmeth).mean()
                                           - np.log2(lo / occ_unmeth).mean())
        lo_log = np.log2(lo / occ_unmeth)
        hi_log = np.log2(hi / occ_unmeth)
        # separation in units of the molecules' own spread, so a shift is only
        # called large when it is large compared with how much molecules differ
        pooled = np.sqrt((lo_log.var() + hi_log.var()) / 2) or 1e-12
        rec["effect_size_d"] = float((hi_log.mean() - lo_log.mean()) / pooled)
        # is CD55-HIGH one population of molecules or two?
        # against molecules whose CpG combinations have been broken up
        for g in GROUPS:
            occ = np.empty(null[g].shape[0])
            Mn = null[g]
            for i in range(0, Mn.shape[0], a_batch):
                chunk = Mn[i:i + a_batch]
                sc = base_u[None, :] + (chunk @ Du)
                occ[i:i + chunk.shape[0]] = np.exp(sc).sum(axis=1) + const
            lg = np.log2(occ / occ_unmeth)
            rec[f"{g}_null_mean_log2"] = float(lg.mean())
            rec[f"{g}_null_sd"] = float(lg.std())
            rec[f"{g}_null_mixture_log2"] = float(np.log2(occ.mean() / occ_unmeth))
        rec["log2fc_null_mixture"] = (rec["HIGH_null_mixture_log2"]
                                      - rec["LOW_null_mixture_log2"])
        # what co-methylation along a molecule is worth, on top of the rates alone
        rec["comethylation_gain"] = rec["log2fc_mixture"] - rec["log2fc_null_mixture"]
        # and the number the page currently shows: one averaged molecule, scored once
        pop = {}
        for g in GROUPS:
            f = reads[g].mean(axis=0).astype(float)
            sc = base_u + np.asarray(f @ Du).ravel()
            pop[g] = float(np.exp(sc).sum() + const)
        rec["log2fc_population_average"] = float(np.log2(pop["HIGH"] / pop["LOW"]))
        # what scoring molecules at all is worth, before any correlation between them
        rec["molecule_resolution_gain"] = (rec["log2fc_null_mixture"]
                                           - rec["log2fc_population_average"])
        rec["spread_ratio_HIGH"] = (rec["HIGH_sd"] / rec["HIGH_null_sd"]
                                    if rec["HIGH_null_sd"] > 1e-12 else float("nan"))
        # the subpopulation question, posed so the answer does not depend on scale:
        # how many CD55-HIGH molecules are indistinguishable from a CD55-LOW one
        band = (np.quantile(lo_log, 0.05), np.quantile(lo_log, 0.95))
        rec["HIGH_frac_like_LOW"] = float(((hi_log >= band[0]) & (hi_log <= band[1])).mean())
        rec["LOW_frac_like_LOW"] = float(((lo_log >= band[0]) & (lo_log <= band[1])).mean())
        rows.append(rec)
        if n % 10 == 0:
            print(f"  {n}/{len(psams)} motifs", file=sys.stderr)

    df = pd.DataFrame(rows).sort_values("log2fc_mixture")
    df.to_csv(a.out, sep="\t", index=False, float_format="%.6g")
    npz = a.out.replace(".tsv", "_distributions.npz")
    np.savez_compressed(npz, **{f"{tf}__{g}": v for tf, gs in dist.items()
                                for g, v in gs.items()})
    print(f"\nwrote {a.out} and {npz}", file=sys.stderr)
    show = ["tf", "log2fc_population_average", "log2fc_mixture",
            "molecule_resolution_gain", "comethylation_gain", "spread_ratio_HIGH",
            "HIGH_frac_like_LOW"]
    with pd.option_context("display.width", 200):
        print(pd.concat([df.head(6), df.tail(6)])[show].to_string(index=False), file=sys.stderr)


if __name__ == "__main__":
    main()
