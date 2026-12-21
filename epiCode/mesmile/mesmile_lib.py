"""Shared core for the meSMiLE-seq ddG analysis.

A ProBound PSAM entry is -ddG/RT: larger = stronger binding, and the score of a
site is the sum of the entries of its bases, so relative affinity is exp(score).
A methylated CpG uses the extended alphabet: 'm' for the methylated C, 'g' for
the G that pairs with the methylated C on the other strand. CpG methylation is
symmetric, so the same substitution applies on both strands.
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

ALPHA = ["A", "C", "G", "T", "m", "g"]
IDX = {b: i for i, b in enumerate(ALPHA)}
COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}


# ---------------------------------------------------------------- loading ---
def load_psams(psam_dir):
    out = {}
    for path in sorted(glob.glob(os.path.join(psam_dir, "*.csv"))):
        df = pd.read_csv(path, index_col=0)
        missing = [c for c in ALPHA if c not in df.columns]
        if missing:
            print(f"  skip {os.path.basename(path)}: missing {missing}", file=sys.stderr)
            continue
        name = os.path.basename(path).replace(".csv", "")
        out[name] = df[ALPHA].to_numpy(dtype=float)
    return out


def load_fasta(path):
    seq = "".join(l.strip() for l in open(path) if not l.startswith(">"))
    return seq.upper()


def encode(seq):
    """Unmethylated base index per position; N -> -1."""
    return np.array([IDX.get(b, -1) for b in seq], dtype=np.int64)


def cpg_c_positions(seq):
    """0-based offsets of the C of every CpG dinucleotide."""
    return np.array([i for i in range(len(seq) - 1) if seq[i] == "C" and seq[i + 1] == "G"],
                    dtype=np.int64)


def revcomp(seq):
    return "".join(COMP.get(b, "N") for b in reversed(seq))


# ---------------------------------------------------------------- scoring ---
def score_all_sites(psam, enc, meth_idx_c, meth_idx_g, f):
    """Vectorised scan of one PSAM over one encoded strand.

    Returns (score_unmeth, ddg_full, score_f) each of length N-L+1, where
      score_unmeth : score of the fully unmethylated site
      ddg_full     : sum of ddG_meth over all CpGs inside the site (full methylation)
      score_f      : score at the per-CpG methylation fractions in `f`
    `meth_idx_c` / `meth_idx_g` are boolean arrays marking positions that are the
    C and the G of a CpG; `f` is the methylation fraction at each position
    (both bases of a CpG carry that CpG's fraction; non-CpG positions are 0).
    """
    L, N = psam.shape[0], enc.shape[0]
    n_sites = N - L + 1
    if n_sites <= 0:
        return (np.full(0, np.nan),) * 3

    offs = np.arange(n_sites)[:, None] + np.arange(L)[None, :]   # (n_sites, L)
    base = enc[offs]                                             # unmethylated index
    valid = (base >= 0).all(axis=1)

    rows = np.arange(L)[None, :]
    b = np.where(base < 0, 0, base)
    s_unmeth = psam[rows, b].sum(axis=1)

    # per-position ddG of methylation: C -> m, G -> g
    ddg_pos = np.zeros((n_sites, L))
    is_c = meth_idx_c[offs]
    is_g = meth_idx_g[offs]
    dC = psam[:, IDX["m"]] - psam[:, IDX["C"]]
    dG = psam[:, IDX["g"]] - psam[:, IDX["G"]]
    ddg_pos += np.where(is_c, dC[None, :], 0.0)
    ddg_pos += np.where(is_g, dG[None, :], 0.0)

    ddg_full = ddg_pos.sum(axis=1)
    s_f = s_unmeth + (ddg_pos * f[offs]).sum(axis=1)

    s_unmeth[~valid] = np.nan
    ddg_full[~valid] = np.nan
    s_f[~valid] = np.nan
    return s_unmeth, ddg_full, s_f


def intrinsic_sensitivity(psam):
    """CpG-methylation sensitivity of a PSAM itself, independent of any sequence.

    For every position pair (j, j+1) that could hold a CpG, the ddG of methylating
    it is [m_j + g_{j+1}] - [C_j + G_{j+1}]. Reported as the most positive and the
    most negative such value over the motif, i.e. the best methylation-preferring
    and the best methylation-averse CpG placement the motif allows.
    """
    dC = psam[:, IDX["m"]] - psam[:, IDX["C"]]
    dG = psam[:, IDX["g"]] - psam[:, IDX["G"]]
    pair = dC[:-1] + dG[1:]
    if pair.size == 0:
        return np.nan, np.nan, -1
    return float(pair.max()), float(pair.min()), int(np.argmax(np.abs(pair)))


def consensus_strings(psam):
    """Unmethylated consensus (argmax over A,C,G,T) and extended consensus
    (argmax over A,C,G,T,m,g), plus the ddG of methylating the CpGs that the
    unmethylated consensus itself contains.

    The extended consensus is the single highest-affinity sequence the model
    allows: if it carries 'mg' the motif's optimum is a methylated CpG, which is
    the sharpest statement of methylation preference a PSAM can make.
    """
    uncons = "".join(ALPHA[i] for i in psam[:, :4].argmax(axis=1))
    extcons = "".join(ALPHA[i] for i in psam.argmax(axis=1))
    dC = psam[:, IDX["m"]] - psam[:, IDX["C"]]
    dG = psam[:, IDX["g"]] - psam[:, IDX["G"]]
    on_cons, n_cpg = 0.0, 0
    for j in range(len(uncons) - 1):
        if uncons[j] == "C" and uncons[j + 1] == "G":
            on_cons += dC[j] + dG[j + 1]
            n_cpg += 1
    return uncons, extcons, (on_cons if n_cpg else np.nan), n_cpg


def dinuc_shuffle(seq, rng):
    """Altschul-Erikson dinucleotide-preserving shuffle (Eulerian path method)."""
    if len(seq) < 3:
        return seq
    letters = sorted(set(seq))
    edges = {a: [] for a in letters}
    for a, b in zip(seq[:-1], seq[1:]):
        edges[a].append(b)
    last = seq[-1]
    # pick, for every vertex but `last`, a last-edge forming a tree rooted at `last`
    while True:
        last_edge = {}
        for a in letters:
            if a != last and edges[a]:
                last_edge[a] = edges[a][rng.integers(len(edges[a]))]
        ok = True
        for a in last_edge:
            seen, cur = {a}, a
            while cur != last:
                cur = last_edge.get(cur)
                if cur is None or cur in seen:
                    ok = False
                    break
                seen.add(cur)
            if not ok:
                break
        if ok:
            break
    rest = {}
    for a in letters:
        pool = list(edges[a])
        if a in last_edge:
            pool.remove(last_edge[a])
        rng.shuffle(pool)
        if a in last_edge:
            pool.append(last_edge[a])
        rest[a] = pool
    out, cur = [seq[0]], seq[0]
    ptr = {a: 0 for a in letters}
    for _ in range(len(seq) - 1):
        nxt = rest[cur][ptr[cur]]
        ptr[cur] += 1
        out.append(nxt)
        cur = nxt
    return "".join(out)


