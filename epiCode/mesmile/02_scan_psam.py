#!/usr/bin/env python3
"""Scan the CD55 promoter window with meSMiLE-seq ProBound PSAMs (ddG matrices).

Input
  --psam-dir   directory of ProBound PSAM csv files (columns: A,C,G,T,m,g),
               as released in DeplanckeLab/meSMiLEseq (Motifs/psam)
  --fasta      one-record FASTA of the scanned window
  --win-start  1-based genomic coordinate of the first base of that FASTA
  --per-cpg    per-CpG methylation table from 01_per_cpg_methylation.py

Model
  A PSAM entry is -ddG/RT: larger = stronger binding. The score of a site is the
  sum of the entries of its bases; relative affinity is exp(score). A methylated
  CpG uses the extended alphabet: 'm' for the methylated C, 'g' for the G that
  pairs with the methylated C on the other strand. CpG methylation is symmetric,
  so the same substitution applies on both strands.

  For a site s and a CpG c inside it:
      ddG_meth(s, c) = [psam(j_C,'m') + psam(j_G,'g')] - [psam(j_C,'C') + psam(j_G,'G')]
  (only the term(s) for the position(s) actually inside the site are used).
  Positive = methylation strengthens binding, negative = methylation weakens it.

  With a measured methylation fraction f_c per CpG, the expected score is
      score(s | f) = score_unmeth(s) + sum_c f_c * ddG_meth(s, c)
  i.e. a linear interpolation in ddG between the fully unmethylated and fully
  methylated site. This assumes CpGs act independently and that a population
  average of f_c can stand in for the per-molecule state -- both are
  approximations, stated here so they are not mistaken for the paper's model.

  Window occupancy for a TF is the affinity sum  O = sum_s exp(score(s)),
  and the predicted binding change between two methylation states is
      log2FC = (log O_state2 - log O_state1) / ln 2.

Outputs (TSV, to --out-dir)
  motif_sensitivity.tsv   intrinsic CpG-methylation sensitivity of every PSAM
  window_hits.tsv         best sites of every PSAM in the window
  per_cpg_tf_ddg.tsv      CpG x TF ddG of methylation inside the best site
  tf_occupancy.tsv        per-TF occupancy in each methylation state + log2FC
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mesmile_lib import (ALPHA, IDX, consensus_strings, cpg_c_positions,
                         dinuc_shuffle, encode, intrinsic_sensitivity, load_fasta,
                         load_psams, revcomp, score_all_sites)

# ------------------------------------------------------------------- main ---
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--psam-dir", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--win-start", type=int, required=True)
    ap.add_argument("--per-cpg", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--n-shuffle", type=int, default=100)
    ap.add_argument("--top-per-tf", type=int, default=3)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)

    psams = load_psams(a.psam_dir)
    seq = load_fasta(a.fasta)
    N = len(seq)
    print(f"{len(psams)} PSAMs, window {N} bp from {a.win_start}", file=sys.stderr)

    cpg = pd.read_csv(a.per_cpg, sep="\t")
    cpg["win_off"] = cpg["pos_hg38"] - a.win_start          # 0-based offset of the C
    cpg_in = cpg[(cpg.win_off >= 0) & (cpg.win_off < N - 1)].copy()
    on_cpg = [seq[o:o + 2] == "CG" for o in cpg_in.win_off]
    cpg_in = cpg_in[on_cpg]
    print(f"{len(cpg_in)}/{len(cpg)} measured CpGs map onto a CpG in the window", file=sys.stderr)

    all_cpg_c = cpg_c_positions(seq)
    measured = dict(zip(cpg_in.win_off, cpg_in.cpg_index))

    # methylation-fraction vectors per state, one value per base position
    states = {"unmeth": None, "LOW": "frac_LOW", "HIGH": "frac_HIGH", "BASE": "frac_BASE",
              "full": None}
    fvec = {}
    for st, col in states.items():
        v = np.zeros(N)
        if col is not None:
            for off, val in zip(cpg_in.win_off, cpg_in[col]):
                v[off] = v[off + 1] = float(val)
        elif st == "full":
            for off in all_cpg_c:
                v[off] = v[off + 1] = 1.0
        fvec[st] = v

    is_c = np.zeros(N, dtype=bool)
    is_g = np.zeros(N, dtype=bool)
    is_c[all_cpg_c] = True
    is_g[all_cpg_c + 1] = True

    rc = revcomp(seq)
    enc_f, enc_r = encode(seq), encode(rc)
    is_c_r, is_g_r = np.zeros(N, dtype=bool), np.zeros(N, dtype=bool)
    rc_cpg_c = cpg_c_positions(rc)
    is_c_r[rc_cpg_c] = True
    is_g_r[rc_cpg_c + 1] = True
    fvec_r = {st: v[::-1].copy() for st, v in fvec.items()}

    # ---- background: dinucleotide shuffles, max score per shuffle per motif ----
    rng = np.random.default_rng(a.seed)
    shuffles = [dinuc_shuffle(seq, rng) for _ in range(a.n_shuffle)]
    enc_sh = [(encode(s), encode(revcomp(s))) for s in shuffles]
    print(f"{a.n_shuffle} dinucleotide-preserving shuffles for the background",
          file=sys.stderr)

    sens_rows, hit_rows, cpg_rows, occ_rows = [], [], [], []
    zeros = np.zeros(N)
    for k, (name, psam) in enumerate(psams.items(), 1):
        L = psam.shape[0]
        tf = name.split("_bindingmode_")[0]
        mode = int(name.split("_bindingmode_")[1])
        best_plus, best_minus, _ = intrinsic_sensitivity(psam)
        uncons, extcons, on_cons, n_cons_cpg = consensus_strings(psam)
        sens_rows.append(dict(motif=name, tf=tf, binding_mode=mode, length=L,
                              consensus=uncons, consensus_extended=extcons,
                              # only an adjacent 'mg' is a real methylated CpG: a lone
                              # 'm' or 'g' expresses a preference that CpG methylation
                              # cannot actually produce at that position
                              extended_consensus_has_meCpG=("mg" in extcons),
                              n_cpg_in_consensus=n_cons_cpg,
                              ddg_meth_on_consensus_cpg=on_cons,
                              ddg_meth_best_positive=best_plus,
                              ddg_meth_best_negative=best_minus,
                              consensus_score=float(psam[:, :4].max(axis=1).sum())))

        # forward and reverse scans for every methylation state
        res = {}
        for strand, (enc_s, icc, igg, fv) in (
                ("+", (enc_f, is_c, is_g, fvec)),
                ("-", (enc_r, is_c_r, is_g_r, fvec_r))):
            su, dfull, _ = score_all_sites(psam, enc_s, icc, igg, zeros)
            per_state = {}
            for st in states:
                _, _, sf = score_all_sites(psam, enc_s, icc, igg, fv[st])
                per_state[st] = sf
            res[strand] = dict(unmeth=su, ddg_full=dfull, state=per_state)

        # ---- occupancy per state (affinity sum over both strands) ----
        occ = {}
        for st in states:
            tot = 0.0
            for strand in ("+", "-"):
                s = res[strand]["state"][st]
                tot += np.nansum(np.exp(s))
            occ[st] = tot
        ln2 = np.log(2)
        occ_rows.append(dict(
            motif=name, tf=tf, binding_mode=mode,
            log_occ_unmeth=np.log(occ["unmeth"]), log_occ_LOW=np.log(occ["LOW"]),
            log_occ_HIGH=np.log(occ["HIGH"]), log_occ_BASE=np.log(occ["BASE"]),
            log_occ_full=np.log(occ["full"]),
            log2fc_HIGH_vs_LOW=(np.log(occ["HIGH"]) - np.log(occ["LOW"])) / ln2,
            log2fc_full_vs_unmeth=(np.log(occ["full"]) - np.log(occ["unmeth"])) / ln2))

        # ---- background max score ----
        sh_max = []
        for enc_sf, enc_sr in enc_sh:
            m = -np.inf
            for e, icc, igg in ((enc_sf, is_c, is_g), (enc_sr, is_c_r, is_g_r)):
                su_s, _, _ = score_all_sites(psam, e, icc, igg, np.zeros(N))
                if su_s.size:
                    m = max(m, np.nanmax(su_s))
            sh_max.append(m)
        sh_max = np.array(sh_max)

        # ---- top sites ----
        cand = []
        for strand in ("+", "-"):
            su = res[strand]["unmeth"]
            for o in np.argsort(np.where(np.isnan(su), -np.inf, su))[::-1][:a.top_per_tf]:
                cand.append((float(su[o]), strand, int(o)))
        cand.sort(reverse=True)
        for rank, (su_val, strand, o) in enumerate(cand[:a.top_per_tf], 1):
            if strand == "+":
                g0, g1 = o, o + L - 1
                site_seq = seq[o:o + L]
            else:
                g0, g1 = N - o - L, N - o - 1
                site_seq = rc[o:o + L]
            emp_p = (np.sum(sh_max >= su_val) + 1) / (a.n_shuffle + 1)
            row = dict(motif=name, tf=tf, binding_mode=mode, rank=rank, strand=strand,
                       start_hg38=a.win_start + g0, end_hg38=a.win_start + g1,
                       dist_to_tss=(a.win_start + g0) - 207321678,
                       site_seq=site_seq, length=L,
                       score_unmeth=su_val,
                       frac_of_consensus=su_val / float(psam[:, :4].max(axis=1).sum()),
                       ddg_full_meth=float(res[strand]["ddg_full"][o]),
                       emp_p_vs_dinuc_shuffle=emp_p)
            for st in states:
                row[f"score_{st}"] = float(res[strand]["state"][st][o])
            row["ddg_LOW_to_HIGH"] = row["score_HIGH"] - row["score_LOW"]
            hit_rows.append(row)

            # ---- per-CpG ddG inside the top site ----
            # Each motif position that sits on a CpG contributes either the 'm'
            # term (it is the methylated C on the scanned strand) or the 'g' term
            # (it pairs with the methylated C on the other strand). On the minus
            # strand those roles are swapped relative to the forward coordinates,
            # so the CpG the position belongs to is resolved per strand.
            if rank == 1:
                icc, igg = (is_c, is_g) if strand == "+" else (is_c_r, is_g_r)
                per_cpg_d = {}
                for jj in range(L):
                    oo = o + jj
                    if oo >= N:
                        break
                    if icc[oo]:
                        c_off = oo if strand == "+" else N - 2 - oo
                        per_cpg_d[c_off] = per_cpg_d.get(c_off, 0.0) + \
                            psam[jj, IDX["m"]] - psam[jj, IDX["C"]]
                    if igg[oo]:
                        c_off = oo - 1 if strand == "+" else N - 1 - oo
                        per_cpg_d[c_off] = per_cpg_d.get(c_off, 0.0) + \
                            psam[jj, IDX["g"]] - psam[jj, IDX["G"]]
                for c_off, d in sorted(per_cpg_d.items()):
                    if c_off not in measured or d == 0.0:
                        continue
                    r = cpg_in[cpg_in.win_off == c_off].iloc[0]
                    cpg_rows.append(dict(
                        motif=name, tf=tf, cpg_index=int(r.cpg_index),
                        pos_hg38=int(r.pos_hg38), dist_to_tss=int(r.dist_to_tss),
                        frac_LOW=float(r.frac_LOW), frac_HIGH=float(r.frac_HIGH),
                        delta_HIGH_minus_LOW=float(r.delta_HIGH_minus_LOW),
                        q_bh=float(r.q_bh), ddg_meth=d,
                        ddg_contrib_LOW_to_HIGH=d * float(r.delta_HIGH_minus_LOW)))
        if k % 20 == 0:
            print(f"  {k}/{len(psams)} motifs scanned", file=sys.stderr)

    pd.DataFrame(sens_rows).sort_values("ddg_meth_best_positive", ascending=False) \
        .to_csv(f"{a.out_dir}/motif_sensitivity.tsv", sep="\t", index=False, float_format="%.5g")
    pd.DataFrame(hit_rows).sort_values(["score_unmeth"], ascending=False) \
        .to_csv(f"{a.out_dir}/window_hits.tsv", sep="\t", index=False, float_format="%.5g")
    pd.DataFrame(cpg_rows).to_csv(f"{a.out_dir}/per_cpg_tf_ddg.tsv", sep="\t",
                                  index=False, float_format="%.5g")
    # more digits than the other tables: the explorer re-implements this scan in
    # JavaScript and checks itself against these numbers, so 5 significant figures
    # would put the rounding above the tolerance that a real error has to clear
    pd.DataFrame(occ_rows).sort_values("log2fc_HIGH_vs_LOW") \
        .to_csv(f"{a.out_dir}/tf_occupancy.tsv", sep="\t", index=False, float_format="%.10g")
    print(f"wrote 4 tables to {a.out_dir}", file=sys.stderr)


if __name__ == "__main__":
    main()
