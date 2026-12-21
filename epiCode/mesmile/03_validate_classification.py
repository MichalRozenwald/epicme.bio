#!/usr/bin/env python3
"""Do the released ddG matrices reproduce the paper's own methylation classes?

meSMiLE-seq measures one thing: a TF choosing between a methylated library (mLib)
and an unmethylated one (uLib) in the same tube. That competition is emulated here
on a synthetic random library -- uniform A/C/G/T, so CpGs occur at the same ~1/16
rate as in the paper's 24-nt random region -- by scoring every site of the library
twice, once with every CpG methylated and once with none, and taking the ratio of
total affinity:

    log2FC_mLib_vs_uLib = log2( sum_s exp(score_meth(s)) / sum_s exp(score_unmeth(s)) )

A TF with a positive value prefers methylated DNA, a negative one avoids it. The
value is then compared with the paper's hand-assigned class (Supplementary Data 5).
This is the control for everything downstream: if the matrices reproduce the
paper's classes here, the same machinery can be pointed at a real locus.

Reported: per-TF log2FC, the rank-ordering against the class labels (Spearman),
and the AUC of separating methyl-plus from methyl-minus TFs.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, mannwhitneyu

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mesmile_lib import (cpg_c_positions, encode, load_psams, revcomp,
                         score_all_sites)

# ordinal encoding of the paper's classes, methylation-averse -> methylation-preferring
ORDINAL = {
    "methyl minus": -2, "weak methyl minus": -1,
    "little effect": 0, "no CG": 0,
    "weak methyl plus": 1, "methyl plus": 2,
}


def library_log2fc(psams, length, chunk, seed):
    """Total-affinity ratio between a fully methylated and an unmethylated random
    library, accumulated over chunks so the gather arrays stay small."""
    rng = np.random.default_rng(seed)
    acc = {name: [0.0, 0.0] for name in psams}          # [methylated, unmethylated]
    done = 0
    while done < length:
        n = min(chunk, length - done)
        seq = "".join(rng.choice(list("ACGT"), n))
        rc = revcomp(seq)
        for s in (seq, rc):
            enc = encode(s)
            c = cpg_c_positions(s)
            is_c = np.zeros(n, dtype=bool)
            is_g = np.zeros(n, dtype=bool)
            is_c[c] = True
            is_g[c + 1] = True
            f0 = np.zeros(n)
            f1 = np.zeros(n)
            f1[c] = 1.0
            f1[c + 1] = 1.0
            for name, psam in psams.items():
                _, _, s_un = score_all_sites(psam, enc, is_c, is_g, f0)
                _, _, s_me = score_all_sites(psam, enc, is_c, is_g, f1)
                acc[name][0] += float(np.nansum(np.exp(s_me)))
                acc[name][1] += float(np.nansum(np.exp(s_un)))
        done += n
        print(f"  library {done}/{length} bp", file=sys.stderr)
    return {name: np.log2(m / u) for name, (m, u) in acc.items()}


def auc_from_u(x_pos, x_neg):
    """AUC via the Mann-Whitney U statistic, with its two-sided p-value."""
    if len(x_pos) == 0 or len(x_neg) == 0:
        return np.nan, np.nan
    u, p = mannwhitneyu(x_pos, x_neg, alternative="two-sided")
    return u / (len(x_pos) * len(x_neg)), p


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--psam-dir", required=True)
    ap.add_argument("--classification", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--length", type=int, default=1_000_000)
    ap.add_argument("--chunk", type=int, default=100_000)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()

    psams = load_psams(a.psam_dir)
    print(f"{len(psams)} methylation-aware PSAMs", file=sys.stderr)
    fc = library_log2fc(psams, a.length, a.chunk, a.seed)

    rows = []
    for name, v in fc.items():
        tf_raw = name.split("_bindingmode_")[0]
        tf = tf_raw.replace("_FL", "").replace("_DBD", "")
        rows.append(dict(motif=name, tf=tf,
                         binding_mode=int(name.split("_bindingmode_")[1]),
                         log2fc_mLib_vs_uLib=v))
    df = pd.DataFrame(rows)

    cls = pd.read_csv(a.classification, sep="\t")
    cls["classification"] = cls["classification"].replace(
        {"*": "putative Z-DNA binder (ZHX2)"})
    df = df.merge(cls[["tf", "dbd", "classification", "misc"]], on="tf", how="left")
    df["paper_class_ordinal"] = df["classification"].map(ORDINAL)
    df = df.sort_values("log2fc_mLib_vs_uLib", ascending=False)
    df.to_csv(a.out, sep="\t", index=False, float_format="%.5g")

    ok = df.dropna(subset=["paper_class_ordinal"])
    rho, prho = spearmanr(ok["log2fc_mLib_vs_uLib"], ok["paper_class_ordinal"])
    pos = ok[ok.classification.isin(["methyl plus", "weak methyl plus"])]["log2fc_mLib_vs_uLib"]
    neg = ok[ok.classification.isin(["methyl minus", "weak methyl minus"])]["log2fc_mLib_vs_uLib"]
    auc, pauc = auc_from_u(pos, neg)
    strict_pos = ok[ok.classification == "methyl plus"]["log2fc_mLib_vs_uLib"]
    strict_neg = ok[ok.classification == "methyl minus"]["log2fc_mLib_vs_uLib"]
    auc_s, pauc_s = auc_from_u(strict_pos, strict_neg)

    print(f"\nmatched to a paper class: {len(ok)}/{len(df)} motifs", file=sys.stderr)
    print(f"Spearman(log2FC, class ordinal) = {rho:+.3f}  (p = {prho:.2g}, n = {len(ok)})",
          file=sys.stderr)
    print(f"AUC methyl-plus(+weak, n={len(pos)}) vs methyl-minus(+weak, n={len(neg)}) "
          f"= {auc:.3f}  (p = {pauc:.2g})", file=sys.stderr)
    print(f"AUC strict plus (n={len(strict_pos)}) vs strict minus (n={len(strict_neg)}) "
          f"= {auc_s:.3f}  (p = {pauc_s:.2g})", file=sys.stderr)
    print(f"\nwrote {a.out}", file=sys.stderr)
    with pd.option_context("display.width", 200):
        print(df[["tf", "classification", "log2fc_mLib_vs_uLib"]].to_string(index=False),
              file=sys.stderr)


if __name__ == "__main__":
    main()
