#!/usr/bin/env python3
"""Export the model itself, so the explorer page can recompute rather than replay.

The narrative page ships finished numbers. The explorer has to answer questions
nobody precomputed -- what happens if only these three CpGs are methylated, what
does this factor lose at that site -- so it needs the model, not its output: the
window sequence, the 43 methylation-aware PSAMs, and our measured per-CpG
methylation. The scan is then re-implemented in JavaScript.

Re-implementing a scan is how two implementations quietly drift apart, so this
also exports, for every motif, the occupancy that the validated Python scan gets
in four methylation states. The page recomputes those four states at load and
refuses to show numbers it cannot reproduce, which turns a silent divergence into
a visible failure.

Output is a .js file assigning one global, matching how the other explorer pages
on the site load their data.
"""
import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mesmile_lib import ALPHA, consensus_strings, load_fasta, load_psams

ZDNA = "putative Z-DNA binder (ZHX2)"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--psam-dir", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--win-start", type=int, required=True)
    ap.add_argument("--per-cpg", required=True)
    ap.add_argument("--results", required=True)
    ap.add_argument("--classification", required=True)
    ap.add_argument("--overlap", help="encode_panel_overlap.json")
    ap.add_argument("--evidence", help="assay_evidence.json from 12")
    ap.add_argument("--out", required=True)
    ap.add_argument("--digits", type=int, default=6)
    a = ap.parse_args()

    seq = load_fasta(a.fasta)
    psams = load_psams(a.psam_dir)
    cpg = pd.read_csv(a.per_cpg, sep="\t")
    occ = pd.read_csv(f"{a.results}/tf_occupancy.tsv", sep="\t")
    cand = pd.read_csv(f"{a.results}/cd55_candidates.tsv", sep="\t")
    cls = pd.read_csv(a.classification, sep="\t")
    cls["classification"] = cls["classification"].replace({"*": ZDNA})
    cls_by_tf = dict(zip(cls.tf, cls.classification))
    dbd_by_tf = dict(zip(cls.tf, cls.dbd))
    occ_by_motif = occ.set_index("motif")
    p_by_motif = cand.set_index("tf")["emp_p_vs_dinuc_shuffle"].to_dict()

    # only CpGs that really sit on a CpG in the window are usable
    win_end = a.win_start + len(seq) - 1
    cpg = cpg[(cpg.pos_hg38 >= a.win_start) & (cpg.pos_hg38 < win_end)].copy()
    cpg["off"] = cpg.pos_hg38 - a.win_start
    cpg = cpg[[seq[o:o + 2] == "CG" for o in cpg.off]]

    r = lambda v: round(float(v), a.digits)
    motifs = []
    for name, psam in sorted(psams.items()):
        tf_raw = name.split("_bindingmode_")[0]
        tf = tf_raw.replace("_FL", "").replace("_DBD", "")
        uncons, extcons, _, _ = consensus_strings(psam)
        row = occ_by_motif.loc[name]
        motifs.append(dict(
            name=name, tf=tf, raw=tf_raw,
            mode=int(name.split("_bindingmode_")[1]),
            cls=cls_by_tf.get(tf, "unclassified"),
            dbd=(dbd_by_tf.get(tf) if isinstance(dbd_by_tf.get(tf), str) else ""),
            cons=uncons, ext=extcons,
            p=r(p_by_motif.get(tf, float("nan"))),
            psam=[[r(x) for x in rowv] for rowv in psam],
            # what the validated Python scan gets, for the page to check itself against
            expect=dict(unmeth=r(row.log_occ_unmeth), low=r(row.log_occ_LOW),
                        high=r(row.log_occ_HIGH), full=r(row.log_occ_full)),
        ))

    # the control: our recomputed mLib/uLib preference next to the paper's class
    val = pd.read_csv(f"{a.results}/library_validation.tsv", sep="\t").dropna(
        subset=["classification"])
    val["classification"] = val["classification"].replace({"*": ZDNA})
    validation = [dict(tf=x.tf, cls=x.classification,
                       log2fc=r(x.log2fc_mLib_vs_uLib)) for x in val.itertuples()]

    # which panel factors are actually ChIP-ed here, from the K562 binding catalogues
    overlap = json.load(open(a.overlap, encoding="utf-8")) if a.overlap else None
    # has anyone ever looked for this factor here, and where
    evidence = json.load(open(a.evidence, encoding="utf-8")) if a.evidence else None

    data = dict(
        alphabet=ALPHA,
        validation=validation,
        overlap=overlap,
        evidence=evidence,
        window=dict(chrom="chr1", start=a.win_start, end=win_end, tss=207321678,
                    assembly="GRCh38/hg38", seq=seq),
        cpgs=[dict(i=int(x.cpg_index), off=int(x.off), pos=int(x.pos_hg38),
                   tss=int(x.dist_to_tss), low=r(x.frac_LOW), high=r(x.frac_HIGH),
                   q=float(f"{x.q_bh:.3g}"), sig=bool(x.q_bh < 0.05))
              for x in cpg.itertuples()],
        motifs=motifs,
        source=dict(
            paper="Gralak et al., Nature Communications 17, 7771 (2026)",
            doi="10.1038/s41467-026-71387-y",
            matrices="github.com/DeplanckeLab/meSMiLEseq",
            methylation="K562 ZFPoff Day 16 sorted fractions, dimelo_v2, mC0.7 threshold",
        ),
    )

    js = ("// Generated by epiCode/mesmile/10_export_explorer.py - do not edit by hand.\n"
          "// The meSMiLE-seq ddG model over the CD55 promoter window: the window\n"
          "// sequence, the 43 methylation-aware PSAMs, and our measured per-CpG\n"
          "// methylation. mesmile-explorer.html recomputes binding from these.\n"
          "window.MESMILE = " + json.dumps(data, separators=(",", ":")) + ";\n")
    with open(a.out, "w", encoding="utf-8") as fh:
        fh.write(js)
    print(f"wrote {a.out}: {len(motifs)} motifs, {len(data['cpgs'])} CpGs, "
          f"{len(seq)} bp, {len(validation)} validation rows, "
          f"{len(overlap['panel_factors_with_peaks']) if overlap else 0} factors with a peak, "
          f"{len(evidence['factors']) if evidence else 0} evidence rows, "
          f"{os.path.getsize(a.out):,} bytes", file=sys.stderr)


if __name__ == "__main__":
    main()
