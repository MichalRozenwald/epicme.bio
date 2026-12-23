#!/usr/bin/env python3
"""Export the compact JSON the site page renders, and build the methylation
benchmark for a sequence-to-function model.

Site JSON (--site-json)
  Everything docs/mesmile-cd55.html draws: the validation scatter, the ranked
  occupancy changes at CD55, the per-CpG ddG track, and the ENCODE cross-reference.

Benchmark (--bench-dir)
  meSMiLE-seq measures, in vitro and at single-motif resolution, something a
  methylation-conditioned sequence model also claims to know: whether methylating
  a CpG strengthens or weakens a TF's grip. That makes it an orthogonal test set.

  For every methylation-aware PSAM the benchmark emits probe pairs. A probe is the
  motif's own preferred site placed in a fixed random flank; the two members of a
  pair differ only in whether the CpGs inside the site are methylated. The expected
  answer is the sign and size of the ddG between them, which comes from the released
  matrix, not from us. A model is scored by how often it gets the sign right
  (sign accuracy) and how well its predicted change ranks against ddG (Spearman).

  Probes are emitted as a table plus a FASTA of the sequences and a per-CpG
  methylation mask, so a model that takes (sequence, methylation) can read them
  without knowing anything about PSAMs.
"""
import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mesmile_lib import ALPHA, IDX, consensus_strings, load_psams

FLANK = 93          # probe = FLANK + motif + FLANK, so ~200 bp
N_REPLICATE = 3     # independent flank draws per motif


def build_benchmark(psams, out_dir, seed=1234):
    os.makedirs(out_dir, exist_ok=True)
    rng = np.random.default_rng(seed)
    rows, fasta, masks = [], [], []
    for name, psam in sorted(psams.items()):
        tf = name.split("_bindingmode_")[0]
        uncons, extcons, _, _ = consensus_strings(psam)
        # the site to probe: the unmethylated consensus, so both members of the
        # pair have identical sequence and differ only in the methylation mask
        site = uncons
        cpgs = [j for j in range(len(site) - 1) if site[j] == "C" and site[j + 1] == "G"]
        if not cpgs:
            continue
        dC = psam[:, IDX["m"]] - psam[:, IDX["C"]]
        dG = psam[:, IDX["g"]] - psam[:, IDX["G"]]
        ddg = float(sum(dC[j] + dG[j + 1] for j in cpgs))
        for rep in range(N_REPLICATE):
            lf = "".join(rng.choice(list("ACGT"), FLANK))
            rf = "".join(rng.choice(list("ACGT"), FLANK))
            probe = lf + site + rf
            site_off = len(lf)
            # methylation mask: offsets of methylated C's, 0-based in the probe
            all_cpg = [i for i in range(len(probe) - 1)
                       if probe[i] == "C" and probe[i + 1] == "G"]
            meth_on = [site_off + j for j in cpgs]
            pid = f"{name}_rep{rep + 1}"
            rows.append(dict(
                probe_id=pid, motif=name, tf=tf, replicate=rep + 1,
                probe_length=len(probe), site_offset=site_off, site_seq=site,
                n_cpg_in_site=len(cpgs), n_cpg_in_probe=len(all_cpg),
                methylated_c_offsets=",".join(map(str, meth_on)),
                expected_ddg_meth_minus_unmeth=ddg,
                expected_sign=int(np.sign(ddg)),
                expected_direction="methylation strengthens binding" if ddg > 0
                                   else "methylation weakens binding"))
            fasta.append(f">{pid}\n{probe}")
            masks.append(dict(probe_id=pid, unmethylated_mask="",
                              methylated_mask=",".join(map(str, meth_on))))
    bench = pd.DataFrame(rows)
    bench.to_csv(f"{out_dir}/probes.tsv", sep="\t", index=False, float_format="%.5g")
    open(f"{out_dir}/probes.fa", "w").write("\n".join(fasta) + "\n")
    pd.DataFrame(masks).to_csv(f"{out_dir}/methylation_masks.tsv", sep="\t", index=False)
    return bench


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--psam-dir", required=True)
    ap.add_argument("--out-dir", required=True, help="directory holding the 0x outputs")
    ap.add_argument("--per-cpg", required=True)
    ap.add_argument("--encode-json", required=True)
    ap.add_argument("--site-json", help="optional dump of the result tables as one JSON; "
                                       "the page itself is driven by the model export in 10")
    ap.add_argument("--bench-dir", required=True)
    a = ap.parse_args()

    cand = pd.read_csv(f"{a.out_dir}/cd55_candidates.tsv", sep="\t")
    val = pd.read_csv(f"{a.out_dir}/library_validation.tsv", sep="\t")
    percpg_tf = pd.read_csv(f"{a.out_dir}/per_cpg_tf_ddg.tsv", sep="\t")
    cpg = pd.read_csv(a.per_cpg, sep="\t")
    enc = json.load(open(a.encode_json))

    # the classification sheet marks ZHX2 with a bare '*'; give it the same
    # readable label everywhere so the page needs only one set of class labels
    ZDNA = "putative Z-DNA binder (ZHX2)"
    for frame in (cand, val):
        frame["classification"] = frame["classification"].replace({"*": ZDNA})

    val = val.dropna(subset=["classification"])
    site = dict(
        region=dict(chrom="chr1", start=207318092, end=207324450, tss=207321678,
                    cluster=enc["cluster"], peak=enc["peak"], assembly="GRCh38/hg38"),
        validation=[dict(tf=r.tf, cls=r.classification,
                         log2fc=round(float(r.log2fc_mLib_vs_uLib), 4))
                    for r in val.itertuples()],
        candidates=[dict(tf=r.tf, cls=r.classification, dbd=r.dbd,
                         log2fc_lib=round(float(r.log2fc_mLib_vs_uLib), 4),
                         log2fc_hl=round(float(r.log2fc_HIGH_vs_LOW), 4),
                         log2fc_full=round(float(r.log2fc_full_vs_unmeth), 4),
                         start=int(r.start_hg38), end=int(r.end_hg38),
                         tss=int(r.dist_to_tss), strand=r.strand, seq=r.site_seq,
                         cons=round(float(r.frac_of_consensus), 3),
                         p=round(float(r.emp_p_vs_dinuc_shuffle), 4),
                         in_cluster=bool(r.in_significant_cluster))
                    for r in cand.itertuples()],
        per_cpg=[dict(i=int(r.cpg_index), pos=int(r.pos_hg38), tss=int(r.dist_to_tss),
                      low=round(float(r.frac_LOW), 4), high=round(float(r.frac_HIGH), 4),
                      d=round(float(r.delta_HIGH_minus_LOW), 4),
                      sig=bool(r.q_bh < 0.05))
                 for r in cpg.itertuples()],
        per_cpg_tf=[dict(tf=r.tf.replace("_FL", "").replace("_DBD", ""),
                         i=int(r.cpg_index), tss=int(r.dist_to_tss),
                         ddg=round(float(r.ddg_meth), 3),
                         contrib=round(float(r.ddg_contrib_LOW_to_HIGH), 4))
                    for r in percpg_tf.itertuples()],
        encode=dict(confirmed=[t["factor"] for t in enc["confirmed_tfs"]],
                    not_k562=[t["factor"] if isinstance(t, dict) else t
                              for t in enc["not_k562_tfs"]],
                    absent=[t if isinstance(t, str) else t["factor"]
                            for t in enc["absent_tfs"]]),
    )
    if a.site_json:
        with open(a.site_json, "w") as fh:
            json.dump(site, fh, separators=(",", ":"))
        print(f"wrote {a.site_json} ({os.path.getsize(a.site_json)} bytes)", file=sys.stderr)

    psams = load_psams(a.psam_dir)
    bench = build_benchmark(psams, a.bench_dir)
    print(f"benchmark: {len(bench)} probe pairs over {bench.motif.nunique()} motifs "
          f"({int((bench.expected_sign > 0).sum())} expect a gain, "
          f"{int((bench.expected_sign < 0).sum())} a loss)", file=sys.stderr)
    print(f"wrote {a.bench_dir}/probes.tsv, probes.fa, methylation_masks.tsv",
          file=sys.stderr)


if __name__ == "__main__":
    main()
