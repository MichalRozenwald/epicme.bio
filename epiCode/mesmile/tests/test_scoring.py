#!/usr/bin/env python3
"""Correctness checks for the ddG scoring core. No network, no large inputs.

The load-bearing one is strand symmetry: the extended alphabet makes it easy to get
'm' and 'g' the wrong way round on the minus strand, and nothing downstream would
look obviously wrong if that happened. Scoring a site with the forward matrix must
equal scoring the reverse-complemented sequence with the reverse-complemented
matrix, where reverse-complementing a matrix swaps A<->T, C<->G and m<->g.
"""
import importlib.util
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location(
    "mesmile_lib", os.path.join(HERE, "..", "mesmile_lib.py"))
L = importlib.util.module_from_spec(spec)
spec.loader.exec_module(L)
I = L.IDX

failures = []


def check(label, ok, detail=""):
    print(f"{'PASS' if ok else 'FAIL'}  {label}" + (f"  — {detail}" if detail else ""))
    if not ok:
        failures.append(label)


def rc_psam(p):
    q = p[::-1].copy()
    out = np.empty_like(q)
    for a, b in [("A", "T"), ("T", "A"), ("C", "G"), ("G", "C"), ("m", "g"), ("g", "m")]:
        out[:, I[a]] = q[:, I[b]]
    return out


def strand_arrays(seq):
    n = len(seq)
    is_c = np.zeros(n, dtype=bool)
    is_g = np.zeros(n, dtype=bool)
    c = L.cpg_c_positions(seq)
    is_c[c] = True
    is_g[c + 1] = True
    return L.encode(seq), is_c, is_g, c


def main():
    rng = np.random.default_rng(7)
    seq = "".join(rng.choice(list("ACGT"), 400))
    n = len(seq)
    rc = L.revcomp(seq)
    enc_f, isc, isg, cpg = strand_arrays(seq)
    enc_r, iscr, isgr, _ = strand_arrays(rc)

    f = np.zeros(n)
    for o in cpg:                       # symmetric fraction on both bases of a CpG
        v = rng.random()
        f[o] = f[o + 1] = v
    f_r = f[::-1].copy()

    worst = 0.0
    for _ in range(25):
        Lm = int(rng.integers(6, 15))
        P = rng.normal(size=(Lm, 6))
        a = L.score_all_sites(P, enc_f, isc, isg, f)
        b = L.score_all_sites(rc_psam(P), enc_r, iscr, isgr, f_r)
        mirror = n - np.arange(a[0].size) - Lm
        for x, y in zip(a, b):
            worst = max(worst, float(np.nanmax(np.abs(x - y[mirror]))))
    check("strand symmetry over 25 random matrices", worst < 1e-9,
          f"max |difference| = {worst:.2e}")

    # hand-computed site
    Lm = 4
    P = rng.normal(size=(Lm, 6))
    su, dfull, sf = L.score_all_sites(P, enc_f, isc, isg, f)
    o = 11
    man = sum(P[j, I[seq[o + j]]] for j in range(Lm))
    check("site score equals the sum of its bases' entries", abs(man - su[o]) < 1e-12)
    man_d = sum((P[j, I["m"]] - P[j, I["C"]]) * isc[o + j] +
                (P[j, I["g"]] - P[j, I["G"]]) * isg[o + j] for j in range(Lm))
    check("ddG of full methylation matches the per-position definition",
          abs(man_d - dfull[o]) < 1e-12)
    man_f = man + sum(((P[j, I["m"]] - P[j, I["C"]]) * isc[o + j] +
                       (P[j, I["g"]] - P[j, I["G"]]) * isg[o + j]) * f[o + j]
                      for j in range(Lm))
    check("fractional score interpolates linearly in methylation",
          abs(man_f - sf[o]) < 1e-12)

    # a site with no CpG must be unaffected by methylation
    clean = "AAATTTAAATTTAAATTT"
    e2, c2, g2, _ = strand_arrays(clean)
    _, d2, _ = L.score_all_sites(rng.normal(size=(6, 6)), e2, c2, g2, np.zeros(len(clean)))
    check("a CpG-free site has zero methylation ddG", np.nanmax(np.abs(d2)) < 1e-12)

    # scoring at f = 0 must equal the unmethylated score exactly
    su0, _, sf0 = L.score_all_sites(P, enc_f, isc, isg, np.zeros(n))
    check("f = 0 reproduces the unmethylated score",
          np.nanmax(np.abs(su0 - sf0)) < 1e-12)

    # dinucleotide shuffle
    from collections import Counter
    def dinuc(s):
        return Counter(s[i:i + 2] for i in range(len(s) - 1))
    sh = L.dinuc_shuffle(seq, rng)
    check("dinucleotide shuffle preserves length and all dinucleotide counts",
          len(sh) == len(seq) and dinuc(sh) == dinuc(seq))
    check("dinucleotide shuffle actually permutes the sequence", sh != seq)

    # consensus helpers
    P = np.full((4, 6), -1.0)
    for j, b in enumerate("ACGT"):
        P[j, I[b]] = 1.0
    uncons, extcons, on_cons, ncpg = L.consensus_strings(P)
    check("consensus reads the argmax over A/C/G/T", uncons == "ACGT", uncons)
    check("extended consensus reads the argmax over all six letters",
          extcons == "ACGT", extcons)
    P2 = np.full((2, 6), -1.0)
    P2[0, I["C"]] = 1.0; P2[1, I["G"]] = 1.0
    P2[0, I["m"]] = 2.0; P2[1, I["g"]] = 2.0
    u2, e2s, on2, n2 = L.consensus_strings(P2)
    check("a CpG in the consensus is detected and its ddG summed",
          u2 == "CG" and n2 == 1 and abs(on2 - 2.0) < 1e-12, f"{u2} {n2} {on2}")
    check("extended consensus shows 'mg' when methylation is preferred",
          e2s == "mg", e2s)

    # ---- the single-molecule footprint statistic ----
    import importlib.util as _il
    _sp = _il.spec_from_file_location(
        "tcf", os.path.join(HERE, "..", "15_tcell_footprints.py"))
    TC = _il.module_from_spec(_sp)
    _sp.loader.exec_module(TC)
    rng = np.random.default_rng(1)

    # 41 CpGs 50 bp apart, so the +/- 200 bp neighbourhood is four CpGs each side,
    # plus one CpG parked 5 kb away with no neighbours at all. CpG 20 is never
    # methylated, its eight neighbours always are, everything else is a coin flip
    # so that a read lands inside the 10-90 % band and is kept.
    pos = np.concatenate([np.arange(41) * 50.0, [10000.0]])
    M = rng.random((600, 42)) < 0.5
    M[:, 16:25] = True
    M[:, 20] = False
    sc, lo, hi, _, nmol = TC.footprint_scores(M, pos, rng, n_boot=80)
    check("a CpG kept clear on every molecule scores a full footprint",
          abs(sc[20] - 1.0) < 1e-9 and nmol == 600, f"{sc[20]:.6f}, {nmol} molecules")
    check("its neighbours take the mirror-image hit, never a footprint of their own",
          sc[19] < -0.05 and sc[21] < -0.05, f"{sc[19]:.3f} / {sc[21]:.3f}")
    check("the bootstrap interval on a deterministic footprint has no width",
          abs(hi[20] - lo[20]) < 1e-9)
    check("a CpG with no neighbours is refused rather than guessed",
          not np.isfinite(sc[41]) and np.isfinite(sc[:41]).all(),
          f"{int(np.isfinite(sc).sum())} of 42 CpGs scored")

    # one uniform methylation rate everywhere leaves no footprint anywhere
    M2 = rng.random((4000, 42)) < 0.5
    sc2, _, _, _, _ = TC.footprint_scores(M2, pos, rng, n_boot=40)
    worst = np.nanmax(np.abs(sc2))
    check("random methylation at one rate leaves no footprint at any CpG",
          worst < 0.05, f"largest |score| {worst:.4f}")

    # molecules outside 10-90 % are dropped: all-methylated reads must not count
    M3 = np.concatenate([M, np.ones((2000, 42), bool)])
    sc3, _, _, _, nmol3 = TC.footprint_scores(M3, pos, rng, n_boot=20)
    check("fully methylated molecules are excluded, so they cannot dilute a footprint",
          nmol3 == 600 and abs(sc3[20] - 1.0) < 1e-9, f"{nmol3} molecules kept")

    # the circular shift is a real shift: a track moved by the window length returns
    iv = [(TC.W0 + 100, TC.W0 + 160), (TC.W0 + 900, TC.W0 + 980)]
    cov = TC.cover_array(iv)
    L_ = TC.W1 - TC.W0
    rel = np.array([120, 500, 940]) 
    check("shifting a track by a whole window is the identity",
          (cov[(rel - L_) % L_] == cov[rel]).all())
    check("and shifting it by 50 bp moves the covered set",
          not (cov[(rel - 50) % L_] == cov[rel]).all())

    print()
    if failures:
        print(f"{len(failures)} FAILED: {failures}")
        return 1
    print("all checks passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
