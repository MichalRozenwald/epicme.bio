#!/usr/bin/env python3
"""Which meSMiLE-seq panel factors actually have a ChIP-seq peak in the CD55 window.

A ddG prediction only means something for a factor that binds this stretch in these
cells, so the panel has to be checked against real binding data. The K562 catalogue
lives in the sibling project cd55-multiomics (ENCODE, ChIP-Atlas K-562 and
ReMap 2022, names harmonised to HGNC symbols); this reads its intersected peak
tables and writes the panel's share of them, with the peak intervals so the page
can draw measured binding next to the predicted site.

The site page must not depend on another project's working tree, so the result is
written into this directory as data/encode_panel_overlap.json and committed.
"""
import argparse
import json
import os
import sys

import pandas as pd

ZDNA = "putative Z-DNA binder (ZHX2)"
# symbol column is the harmonised name in all three tables
CATALOGUES = [("encode_peaks_roi.csv", "ENCODE"),
              ("remap_peaks_roi.csv", "ReMap"),
              ("chipatlas_peaks_roi.csv", "ChIP-Atlas")]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tfk562-dir", required=True,
                    help="cd55-multiomics/data/tfk562")
    ap.add_argument("--classification", required=True)
    ap.add_argument("--win-start", type=int, default=207318092)
    ap.add_argument("--win-end", type=int, default=207324450)
    ap.add_argument("--tss", type=int, default=207321678)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    cls_df = pd.read_csv(a.classification, sep="\t")
    cls_df["classification"] = cls_df["classification"].replace({"*": ZDNA})
    panel = set(cls_df.tf)
    cls = dict(zip(cls_df.tf, cls_df.classification))

    rows, all_symbols = {}, set()
    for fn, cat in CATALOGUES:
        path = os.path.join(a.tfk562_dir, fn)
        if not os.path.exists(path):
            print(f"  missing {fn}, skipped", file=sys.stderr)
            continue
        d = pd.read_csv(path)
        d["sym"] = d["symbol"].astype(str).str.upper()
        all_symbols |= set(d.sym)
        for tf, g in d[d.sym.isin(panel)].groupby("sym"):
            # peak intervals, clipped to the window so the page can draw them
            peaks = sorted({(max(int(s), a.win_start), min(int(e), a.win_end))
                            for s, e in zip(g["start0"], g["end"])})
            entry = rows.setdefault(tf, {"tf": tf, "cls": cls.get(tf, "unclassified"),
                                         "catalogues": [], "detail": {}, "peaks": []})
            if cat not in entry["catalogues"]:
                entry["catalogues"].append(cat)
            det = {"peaks": int(len(g)),
                   "nearest_tss_bp": int(min(abs(g["end"] - a.tss)))}
            if "experiment" in g:
                det["experiments"] = sorted(set(g["experiment"]))
            entry["detail"][cat] = det
            for s, e in peaks:
                entry["peaks"].append({"start": s, "end": e, "cat": cat})

    for v in rows.values():
        v["peaks"].sort(key=lambda p: p["start"])
        v["n_peaks"] = sum(x["peaks"] for x in v["detail"].values())
        v["nearest_tss_bp"] = min(x["nearest_tss_bp"] for x in v["detail"].values())

    out = {
        "window": {"chrom": "chr1", "start": a.win_start, "end": a.win_end, "tss": a.tss},
        "source": ("cd55-multiomics/data/tfk562: 770 ENCODE K562 TF ChIP-seq experiments, "
                   "ChIP-Atlas K-562 and ReMap 2022 K-562, peaks intersected with the CD55 "
                   "window; factor names harmonised to HGNC symbols"),
        "counts": {"factors_with_peak_in_window": len(all_symbols),
                   "mesmile_panel": len(panel),
                   "panel_factors_with_peak": len(rows)},
        "panel_factors_with_peaks": sorted(rows.values(), key=lambda x: x["tf"]),
    }
    with open(a.out, "w") as fh:
        json.dump(out, fh, indent=1)
    print(f"wrote {a.out}: {len(rows)} of {len(panel)} panel factors have a peak, "
          f"out of {len(all_symbols)} factors binding the window", file=sys.stderr)
    for v in out["panel_factors_with_peaks"]:
        print(f"  {v['tf']:8s} {v['cls']:18s} {v['n_peaks']:2d} peaks  "
              f"{', '.join(v['catalogues'])}", file=sys.stderr)


if __name__ == "__main__":
    main()
