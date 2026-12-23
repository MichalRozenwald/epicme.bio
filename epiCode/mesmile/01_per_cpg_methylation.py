#!/usr/bin/env python3
"""Per-CpG methylation fractions for K562 CD55-LOW vs CD55-HIGH (ZFPoff Day 16).

Reads the single-molecule dimelo_v2 matrices (reads x 137 padded CpG positions,
1 = methylated call, NaN = not called methylated) and writes a per-CpG table
with hg38 coordinates taken from the CD55_info coordinate CSV.

Usage:  01_per_cpg_methylation.py OUT.tsv [THRESHOLD]

THRESHOLD picks which methylation-call cutoff to read, 0.7 or 0.995. Each group
has one file per cutoff; they are the same molecules scored at two confidence
levels, NOT two replicates, so exactly one is used and they are never pooled.
The looser 0.7 calls more cytosines methylated and so reports higher absolute
methylation; the direction and the shape of the profile barely move between them
(per-CpG delta correlates r = 0.95).
"""
import sys, glob, os
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

ROOT = "/home/michalula/code/epicme.bio/epiCode/epiEditData"
OUT = sys.argv[1] if len(sys.argv) > 1 else "/tmp/per_cpg.tsv"
THRESHOLD = sys.argv[2] if len(sys.argv) > 2 else "0.7"
assert THRESHOLD in ("0.7", "0.995"), f"unknown threshold {THRESHOLD!r}, expected 0.7 or 0.995"
THRESH = f"mC{THRESHOLD}_"   # the trailing _ keeps mC0.7 from matching mC0.995 files

def bh(p):
    """Benjamini-Hochberg FDR, same convention as statsmodels fdr_bh."""
    n = p.size
    order = np.argsort(p)
    ranked = p[order] * n / (np.arange(n) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    q = np.empty(n); q[order] = np.minimum(ranked, 1.0)
    return q


def load(group_glob):
    paths = [p for p in glob.glob(group_glob) if THRESH in os.path.basename(p)]
    assert len(paths) == 1, (group_glob, paths)
    m = np.load(paths[0])
    return paths[0], m

groups = {
    "LOW":  f"{ROOT}/K562/ZFPoff/LOW_post_sort_ZFP_Day_16/dimelo_v2_output/*.npy",
    "HIGH": f"{ROOT}/K562/ZFPoff/HIGH_post_sort_ZFP_Day_16/dimelo_v2_output/*.npy",
    "BASE": f"{ROOT}/K562/Unedited_K562_cells_Day_2/dimelo_v2_output/*.npy",
}

mats, frac, nreads = {}, {}, {}
for g, pat in groups.items():
    path, m = load(pat)
    meth = np.nan_to_num(m, nan=0.0) > 0.5          # 1 = methylated call
    mats[g] = meth
    nreads[g] = meth.shape[0]
    frac[g] = meth.mean(axis=0)
    print(f"{g:5s} shape={m.shape} reads={meth.shape[0]} mean_meth={meth.mean():.4f}  {os.path.basename(path)[:60]}...",
          file=sys.stderr)

# hg38 coordinates of the 137 padded CpG positions
coords = pd.read_csv(
    f"{ROOT}/CD55_info/20260716_mCG_COORDINATED_FRACTIONS_D6_CROff_vs_Unedited_Tcells_0995thresh_filtered.csv",
    sep="\t")
assert len(coords) == frac["LOW"].shape[0], (len(coords), frac["LOW"].shape)

df = pd.DataFrame({
    "cpg_index": np.arange(1, len(coords) + 1),
    "chrom": coords["chrom"].values,
    "pos_hg38": coords["start"].values,          # 0-based start of the C
    "name": coords["name"].values,
    "frac_LOW": frac["LOW"], "frac_HIGH": frac["HIGH"], "frac_BASE": frac["BASE"],
})
df["delta_HIGH_minus_LOW"] = df["frac_HIGH"] - df["frac_LOW"]
TSS = 207321678
df["dist_to_tss"] = df["pos_hg38"] - TSS

# Fisher's exact test per CpG, LOW vs HIGH
pvals = []
for i in range(len(df)):
    a = int(mats["HIGH"][:, i].sum()); b = nreads["HIGH"] - a
    c = int(mats["LOW"][:, i].sum());  d = nreads["LOW"] - c
    pvals.append(fisher_exact([[a, b], [c, d]])[1])
df["p_fisher"] = pvals
df["q_bh"] = bh(np.asarray(pvals))
df["significant"] = df["q_bh"] < 0.05

df.to_csv(OUT, sep="\t", index=False, float_format="%.6g")
print(f"\nwrote {OUT}: {len(df)} CpGs, {int(df.significant.sum())} significant (q<0.05)", file=sys.stderr)
print(f"threshold mC{THRESHOLD}: mean methylation  LOW={df.frac_LOW.mean():.3f}  "
      f"HIGH={df.frac_HIGH.mean():.3f}  BASE={df.frac_BASE.mean():.3f}", file=sys.stderr)
