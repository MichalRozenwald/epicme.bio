#!/usr/bin/env python3
"""Cross-reference the meSMiLE-seq TF panel against what ENCODE already shows at
the CD55 promoter, and rank the methylation-sensitive candidates for this locus.

Two questions:

1. Does the paper's panel overlap the factors that actually have a ChIP-seq peak
   over the CD55 promoter window? The panel was chosen for poorly characterised
   TFs, so the answer decides whether meSMiLE-seq speaks to the factors already on
   our K562 page (CTCF, NRF1, ...) or adds a disjoint set of new candidates.

2. Which methylation-sensitive TFs have a site in this window at all, and how far
   does the measured CD55-LOW -> CD55-HIGH methylation change move their predicted
   occupancy? The ranking combines the paper's class, the site quality against a
   dinucleotide-shuffled background, and the predicted log2 occupancy change.

Inputs are the outputs of 02_scan_psam.py and 03_validate_classification.py plus
the ENCODE factor lists already curated on the site's k562-chipseq page.
"""
import argparse
import json
import os

import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--occupancy", required=True)
    ap.add_argument("--hits", required=True)
    ap.add_argument("--validation", required=True)
    ap.add_argument("--classification", required=True)
    ap.add_argument("--encode-json", required=True,
                    help="DATA block extracted from docs/k562-chipseq.html")
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)

    enc = json.load(open(a.encode_json))
    confirmed = [t["factor"] for t in enc["confirmed_tfs"]]
    not_k562 = [t["factor"] if isinstance(t, dict) else t for t in enc["not_k562_tfs"]]
    absent = [t["factor"] if isinstance(t, dict) else t for t in enc["absent_tfs"]]
    encode_all = set(confirmed) | set(not_k562) | set(absent)

    cls = pd.read_csv(a.classification, sep="\t")
    # the sheet marks ZHX2 with a bare '*'; use one readable label everywhere so
    # every published table and the page agree on the class names
    cls["classification"] = cls["classification"].replace(
        {"*": "putative Z-DNA binder (ZHX2)"})
    panel = set(cls.tf)

    overlap = sorted(panel & encode_all)
    with open(f"{a.out_dir}/overlap_summary.txt", "w") as fh:
        def w(s=""):
            print(s)
            fh.write(s + "\n")
        w("meSMiLE-seq panel vs ENCODE factors at the CD55 promoter window")
        w("=" * 62)
        w(f"TFs with a meSMiLE-seq binding model      : {len(panel)}")
        w(f"ENCODE factors curated for this window    : {len(encode_all)}")
        w(f"  with a peak confirmed in K562           : {len(confirmed)}  "
          f"({', '.join(confirmed)})")
        w(f"  peak only outside K562                  : {len(not_k562)}  "
          f"({', '.join(not_k562)})")
        w(f"  named in the literature, no peak found  : {len(absent)}  "
          f"({', '.join(absent)})")
        w(f"overlap between the two sets              : {len(overlap)}"
          + (f"  ({', '.join(overlap)})" if overlap else "  -- none"))
        w()
        if not overlap:
            w("No factor with a meSMiLE-seq model has a curated ENCODE peak in this")
            w("window, so the assay says nothing directly about CTCF or NRF1, the two")
            w("factors the site's mechanistic hypothesis rests on. What it supplies is")
            w("a disjoint set of candidates whose methylation sensitivity is measured")
            w("rather than assumed, and which have not been ChIP-ed at this locus.")

    occ = pd.read_csv(a.occupancy, sep="\t")
    hits = pd.read_csv(a.hits, sep="\t")
    val = pd.read_csv(a.validation, sep="\t")

    occ["tf_clean"] = occ.tf.str.replace("_FL", "", regex=False) \
                            .str.replace("_DBD", "", regex=False)
    best = hits[hits["rank"] == 1].set_index("motif")
    cand = occ.join(best[["strand", "start_hg38", "end_hg38", "dist_to_tss", "site_seq",
                          "score_unmeth", "frac_of_consensus",
                          "emp_p_vs_dinuc_shuffle", "ddg_full_meth"]], on="motif")
    cand = cand.merge(cls[["tf", "dbd", "classification", "misc"]],
                      left_on="tf_clean", right_on="tf", how="left", suffixes=("", "_cls"))
    cand = cand.merge(val[["motif", "log2fc_mLib_vs_uLib"]], on="motif", how="left")
    cand["encode_peak_in_window"] = cand.tf_clean.isin(encode_all)
    cand["in_significant_cluster"] = (cand.start_hg38 <= enc["cluster"]["end"]) & \
                                     (cand.end_hg38 >= enc["cluster"]["start"])
    cand["over_peak_of_signal"] = (cand.start_hg38 <= enc["peak"]["end"]) & \
                                  (cand.end_hg38 >= enc["peak"]["start"])

    cols = ["tf_clean", "dbd", "classification", "misc", "binding_mode",
            "log2fc_mLib_vs_uLib", "log2fc_HIGH_vs_LOW", "log2fc_full_vs_unmeth",
            "strand", "start_hg38", "end_hg38", "dist_to_tss", "site_seq",
            "score_unmeth", "frac_of_consensus", "emp_p_vs_dinuc_shuffle",
            "ddg_full_meth", "in_significant_cluster", "over_peak_of_signal",
            "encode_peak_in_window"]
    cand = cand[cols].rename(columns={"tf_clean": "tf"})
    cand.sort_values("log2fc_HIGH_vs_LOW").to_csv(
        f"{a.out_dir}/cd55_candidates.tsv", sep="\t", index=False, float_format="%.5g")

    print()
    print("Predicted occupancy change at CD55, CD55-LOW -> CD55-HIGH methylation state")
    print("(negative = methylation displaces the factor; positive = methylation recruits it)")
    print()
    show = cand.sort_values("log2fc_HIGH_vs_LOW")
    show = pd.concat([show.head(8), show.tail(8)])
    with pd.option_context("display.width", 200):
        print(show[["tf", "classification", "log2fc_HIGH_vs_LOW", "log2fc_full_vs_unmeth",
                    "dist_to_tss", "frac_of_consensus", "emp_p_vs_dinuc_shuffle",
                    "in_significant_cluster"]].to_string(index=False))
    n_sig = int((cand.emp_p_vs_dinuc_shuffle < 0.05).sum())
    print(f"\nmotifs whose best site in the window beats a dinucleotide-shuffled "
          f"background at p < 0.05: {n_sig}/{len(cand)}")
    print(f"wrote {a.out_dir}/cd55_candidates.tsv and overlap_summary.txt")


if __name__ == "__main__":
    main()
