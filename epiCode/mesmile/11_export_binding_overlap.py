#!/usr/bin/env python3
"""Which meSMiLE-seq panel factors actually have a ChIP-seq peak in the CD55 window.

A ddG prediction only means something for a factor that binds this stretch in these
cells, so the panel has to be checked against real binding data. The K562 catalogue
lives in the sibling project cd55-multiomics (ENCODE, ChIP-Atlas K-562 and
ReMap 2022, names harmonised to HGNC symbols); this reads its intersected peak
tables and writes the panel's share of them, with the peak intervals so the page
can draw measured binding next to the predicted site.

A blank row is ambiguous unless the figure says why it is blank, so every panel
factor also gets its assay state: bound here, assayed in K562 with no peak in this
window (a real negative), or never assayed at all (no evidence either way, which is
most of them). Expression in K562 and the best peak quality come along too, because
a peak from an unexpressed factor at q near 1 is not binding.

It also writes a second group: factors that bind here and whose methylation
sensitivity is known from somewhere else — CTCF, SP1, NRF1 and 48 others, from
Yin et al. 2017 methyl-SELEX and from single-factor literature. They have no ddG
matrix, so no prediction can be made for them, but leaving them off the figure
made it look as though the locus held only the 48 assayed factors. They are drawn
with their measured binding and their literature call, and nothing else.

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
    ap.add_argument("--catalogue",
                    help="cd55-multiomics/data/tfk562/tf_catalogue.csv: per-factor assay "
                         "counts and K562 expression, used to tell 'tested and absent' "
                         "from 'never tested'")
    ap.add_argument("--sensitivity",
                    help="cd55-multiomics/config/tf_methyl_sensitivity.csv: methylation "
                         "calls collected from the literature, used for the factors "
                         "that bind here but have no meSMiLE-seq matrix")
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

    # every factor's peaks, panel or not, so the second group can reuse them
    peak_by_tf = {}
    for fn, cat in CATALOGUES:
        path = os.path.join(a.tfk562_dir, fn)
        if not os.path.exists(path):
            continue
        d = pd.read_csv(path)
        d["sym"] = d["symbol"].astype(str).str.upper()
        for tf, g in d.groupby("sym"):
            e = peak_by_tf.setdefault(tf, {"catalogues": [], "detail": {}, "peaks": []})
            if cat not in e["catalogues"]:
                e["catalogues"].append(cat)
            e["detail"][cat] = {"peaks": int(len(g)),
                                "nearest_tss_bp": int(min(abs(g["end"] - a.tss)))}
            for st, en in sorted({(max(int(x), a.win_start), min(int(y), a.win_end))
                                  for x, y in zip(g["start0"], g["end"])}):
                e["peaks"].append({"start": st, "end": en, "cat": cat})
    for e in peak_by_tf.values():
        e["peaks"].sort(key=lambda p: p["start"])

    for v in rows.values():
        v["peaks"].sort(key=lambda p: p["start"])
        v["n_peaks"] = sum(x["peaks"] for x in v["detail"].values())
        v["nearest_tss_bp"] = min(x["nearest_tss_bp"] for x in v["detail"].values())

    # --- factors that bind here with a call from somewhere other than meSMiLE-seq --
    other = []
    if a.sensitivity and os.path.exists(a.sensitivity):
        sens = pd.read_csv(a.sensitivity)
        sens["tf"] = sens.tf.astype(str).str.upper()
        label = {"methyl_minus": "methyl minus", "methyl_plus": "methyl plus",
                 "little_effect": "little effect", "no_cg": "no CG"}
        # itertuples renames a column called "class", so records are used instead
        for r in sens.to_dict("records"):
            tf = r["tf"]
            if tf in panel or tf not in peak_by_tf:
                continue
            src = str(r.get("source", ""))
            short = src.split(" et al.")[0].split(",")[0].split(" ")[0]
            year = next((w[:4] for w in src.replace(",", " ").split()
                         if w[:4].isdigit() and w[:2] in ("19", "20")), "")
            det = peak_by_tf[tf]
            strength = r.get("strength")
            detail = r.get("detail")
            other.append({
                "tf": tf, "cls": label.get(str(r.get("class")), str(r.get("class"))),
                "strength": strength if isinstance(strength, str) else "",
                "source": f"{short} {year}".strip(), "source_full": src,
                "detail_text": detail if isinstance(detail, str) else "",
                "catalogues": det["catalogues"], "peaks": det["peaks"],
                "n_peaks": sum(x["peaks"] for x in det["detail"].values()),
                "nearest_tss_bp": min(x["nearest_tss_bp"] for x in det["detail"].values()),
            })
        other.sort(key=lambda v: v["tf"])
        print(f"  plus {len(other)} factors that bind here with a call from elsewhere "
              f"(CTCF, SP1, NRF1, ...)", file=sys.stderr)

    # --- assay state and expression for every panel factor ---------------------
    panel_state = []
    if a.catalogue and os.path.exists(a.catalogue):
        cat = pd.read_csv(a.catalogue)
        cat["tf"] = cat.tf.astype(str).str.upper()
        cat = cat.set_index("tf")
        # best peak quality per factor, as ENCODE's -log10 q
        bestq = {}
        enc_path = os.path.join(a.tfk562_dir, "encode_peaks_roi.csv")
        if os.path.exists(enc_path):
            e = pd.read_csv(enc_path)
            e["sym"] = e["symbol"].astype(str).str.upper()
            bestq = e.groupby("sym")["q"].max().to_dict()
        for tf in sorted(panel):
            row = cat.loc[tf] if tf in cat.index else None
            def num(col):
                if row is None:
                    return 0
                v = row[col]
                return 0 if pd.isna(v) else int(v)
            assayed = num("encode_assayed") + num("remap_datasets") + num("chipatlas_total")
            bound = tf in rows
            tpm = None
            if row is not None and not pd.isna(row["k562_tpm"]):
                tpm = round(float(row["k562_tpm"]), 2)
            panel_state.append({
                "tf": tf,
                "state": "bound" if bound else ("assayed" if assayed else "untested"),
                "n_assays": assayed,
                "k562_tpm": tpm,
                "best_q": (round(float(bestq[tf]), 2) if tf in bestq else None),
            })
        n = {k: sum(1 for v in panel_state if v["state"] == k)
             for k in ("bound", "assayed", "untested")}
        print(f"  panel assay state: {n['bound']} bound here, {n['assayed']} assayed in "
              f"K562 with no peak here, {n['untested']} never assayed", file=sys.stderr)

    out = {
        "window": {"chrom": "chr1", "start": a.win_start, "end": a.win_end, "tss": a.tss},
        "source": ("cd55-multiomics/data/tfk562: 770 ENCODE K562 TF ChIP-seq experiments, "
                   "ChIP-Atlas K-562 and ReMap 2022 K-562, peaks intersected with the CD55 "
                   "window; factor names harmonised to HGNC symbols"),
        "counts": {"factors_with_peak_in_window": len(all_symbols),
                   "mesmile_panel": len(panel),
                   "panel_factors_with_peak": len(rows),
                   "other_factors_with_known_call": len(other)},
        "panel_factors_with_peaks": sorted(rows.values(), key=lambda x: x["tf"]),
        "other_factors_with_peaks": other,
        "panel_assay_state": panel_state,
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
