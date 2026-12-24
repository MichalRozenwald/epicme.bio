#!/usr/bin/env python3
"""For every factor in the panel: has anyone ever looked for it here, and where?

An empty lane on the figure is meaningless unless it says why it is empty, and
there are four different reasons. This walks every binding source available and
assigns each of the 48 panel factors one of them:

  bound      a ChIP-seq peak in the CD55 window in K562
  no_peak    assayed in K562, no peak in this window — a real negative
  elsewhere  never assayed in K562, but ChIP-ed in other cell types
  never      never ChIP-ed in any human cell type, so no evidence can exist

Sources, all from the sibling project cd55-multiomics:
  data/tfk562/*_peaks_roi.csv      ENCODE / ReMap / ChIP-Atlas peaks in the window, K562
  data/tfk562/tf_catalogue.csv     per-factor K562 assay counts, expression, peak quality
  data/tfatlas/external/hg38_tf.tab   the full ChIP-Atlas hg38 experiment list, every
                                      cell type — this is what makes "never assayed"
                                      a statement rather than an absence
  data/tfatlas/binding_by_tf.csv   cell types with a peak in the window, any line

The distinction matters in both directions. MBD1 has the largest predicted gain
and is a real negative here: assayed in K562, no peak. ZNF831 has the largest
predicted loss and has never been ChIP-ed anywhere, so nothing can be said.
"""
import argparse
import csv
import json
import os
import sys
from collections import Counter

import pandas as pd

K562_NAMES = {"K-562", "K562"}


def chipatlas_global(path, panel):
    """Experiments per factor across every cell type, from the full hg38 list."""
    anywhere, k562 = Counter(), Counter()
    cells = {t: set() for t in panel}
    if not os.path.exists(path):
        print(f"  {path} missing: 'never assayed' cannot be established", file=sys.stderr)
        return None, None, None
    with open(path, encoding="utf-8", errors="replace") as fh:
        for row in csv.reader(fh, delimiter="\t"):
            if len(row) < 6:
                continue
            ag = row[3].strip().upper()
            if ag not in panel:
                continue
            anywhere[ag] += 1
            cells[ag].add(row[5].strip())
            if row[5].strip().upper() in K562_NAMES:
                k562[ag] += 1
    return anywhere, k562, cells


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tfk562-dir", required=True)
    ap.add_argument("--tfatlas-dir", required=True)
    ap.add_argument("--classification", required=True)
    ap.add_argument("--overlap", required=True, help="encode_panel_overlap.json from 11")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    cls = pd.read_csv(a.classification, sep="\t")
    cls["tf"] = cls.tf.astype(str).str.upper()
    panel = list(cls.tf)
    panel_set = set(panel)
    cls_by_tf = dict(zip(cls.tf, cls.classification))

    ov = json.load(open(a.overlap))
    bound = {v["tf"] for v in ov["panel_factors_with_peaks"]}
    prev = {v["tf"]: v for v in ov.get("panel_assay_state", [])}

    anywhere, k562_ca, cells = chipatlas_global(
        os.path.join(a.tfatlas_dir, "external", "hg38_tf.tab"), panel_set)

    # cell types anywhere with a peak in the CD55 window
    binds_cells, binds_src = {}, {}
    bt = os.path.join(a.tfatlas_dir, "binding_by_tf.csv")
    if os.path.exists(bt):
        d = pd.read_csv(bt)
        d["tf"] = d.tf.astype(str).str.upper()
        binds_cells = dict(zip(d.tf, d.cells))
        binds_src = dict(zip(d.tf, d.source_list))

    rows = []
    for tf in panel:
        p = prev.get(tf, {})
        k562_assays = int(p.get("n_assays") or 0)
        any_exp = int(anywhere.get(tf, 0)) if anywhere is not None else None
        n_cells = len(cells[tf]) if cells is not None else None
        peak_cells = int(binds_cells.get(tf, 0) or 0)

        if tf in bound:
            state = "bound"
        elif k562_assays > 0 or (k562_ca is not None and k562_ca.get(tf, 0) > 0):
            state = "no_peak"
        elif any_exp:
            state = "elsewhere"
        else:
            state = "never"

        rows.append({
            "tf": tf, "cls": cls_by_tf.get(tf, "unclassified"), "state": state,
            "k562_assays": k562_assays,
            "assays_anywhere": any_exp, "cell_types_assayed": n_cells,
            "cell_types_with_peak": peak_cells,
            "peak_sources_anywhere": (binds_src.get(tf) if isinstance(binds_src.get(tf), str) else ""),
            "k562_tpm": p.get("k562_tpm"), "best_q": p.get("best_q"),
        })

    counts = Counter(r["state"] for r in rows)
    out = {
        "sources": [
            "cd55-multiomics/data/tfk562: ENCODE, ReMap 2022 and ChIP-Atlas peaks in the "
            "CD55 window, K562 only, plus tf_catalogue.csv for assay counts, K562 "
            "expression and peak quality",
            "cd55-multiomics/data/tfatlas/external/hg38_tf.tab: the full ChIP-Atlas hg38 "
            "experiment list, every cell type — the basis for saying a factor was never "
            "assayed rather than merely absent from one table",
            "cd55-multiomics/data/tfatlas/binding_by_tf.csv: cell types with a peak in the "
            "window across 1,312 lines and tissues",
        ],
        "legend": {
            "bound": "ChIP-seq peak in the CD55 window in K562",
            "no_peak": "assayed in K562, no peak in this window",
            "elsewhere": "never assayed in K562, but ChIP-ed in other cell types",
            "never": "never ChIP-ed in any human cell type",
        },
        "counts": dict(counts),
        "factors": rows,
    }
    json.dump(out, open(a.out, "w"), indent=1)
    print(f"wrote {a.out}", file=sys.stderr)
    for k in ("bound", "no_peak", "elsewhere", "never"):
        names = [r["tf"] for r in rows if r["state"] == k]
        print(f"  {k:10s} {len(names):2d}  {', '.join(names)}", file=sys.stderr)


if __name__ == "__main__":
    main()
