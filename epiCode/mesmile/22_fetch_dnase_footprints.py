#!/usr/bin/env python3
"""DNase I footprints over the CD55 window, in T cells and in K562, from ENCODE.

Why this exists.  The footprint test in 15_tcell_footprints.py had exactly one
accessibility track, and it was the wrong cell type: Vierstra 2020 footprints
called in K562, used on T-cell reads.  Outside the CpG island those CpGs scored
protected in all four libraries, which is either a real result about T cells or
an artefact of borrowing K562's site list.  The way to tell is to run the same
test with footprints called in T cells.

ENCODE has 452 released DNase-seq experiments in T-lineage biosamples that carry
called footprints, against 29 in K562, so this replaces a single borrowed track
with a matched pair of panels.  Every experiment here also publishes its
footprints as bigBed, which is read by HTTP range request: only the bytes that
overlap the window cross the network, a few kilobytes per file rather than the
roughly 900 MB the plain BED files would cost.

What it does NOT do: it does not decide anything.  It writes the sites, with the
biosample each came from, and 15_tcell_footprints.py scores them through the
same three nulls as every other track, so the T-cell panel and the K562 panel
are tested identically.

Outputs (data/footprints/)
  dnase_footprints_window.csv   one row per footprint overlapping the window
  dnase_footprint_files.csv     the file and experiment each panel came from
"""
import argparse, collections, json, os, re, sys, time, urllib.parse, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
OUTD = os.path.join(HERE, "data", "footprints")

CHROM = "chr1"
W0, W1 = 207318092, 207324452      # the analysis window, hg38, same as every other script
API = "https://www.encodeproject.org/search/"
UA = "research-script/1.0"

# T-lineage biosample names as ENCODE spells them.  Kept as a pattern rather than
# a list because ENCODE adds biosamples; the NOT pattern is what keeps B cells,
# NK cells and myeloid lineages out, since several of their names contain "cell".
T_LINEAGE = re.compile(r"\bT.cell|CD4-positive|CD8-positive|T-helper|thymus|"
                       r"jurkat|regulatory T|gamma-delta T", re.I)
NOT_T = re.compile(r"\bB cell|natural killer|monocyte|macrophage|dendritic|"
                   r"lymphoblastoid|GM[0-9]{5}", re.I)


def api(params, fields, tries=4):
    """One ENCODE search, as JSON.  Retried, because the portal rate-limits."""
    q = [("format", "json"), ("limit", "all"), ("status", "released")]
    q += list(params.items()) + [("field", f) for f in fields]
    url = API + "?" + urllib.parse.urlencode(q)
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={"Accept": "application/json",
                                                       "User-Agent": UA})
            with urllib.request.urlopen(req, timeout=300) as r:
                return json.loads(r.read().decode())["@graph"]
        except Exception as exc:
            if i == tries - 1:
                raise
            print(f"   retry {i+1}: {exc}", file=sys.stderr)
            time.sleep(3 * (i + 1))


def panels():
    """(T-lineage, K562) experiment accessions that publish called footprints."""
    exps = api({"type": "Experiment", "assay_title": "DNase-seq",
                "files.output_type": "footprints"},
               ["accession", "biosample_ontology.term_name"])
    t, k = {}, {}
    for e in exps:
        name = e["biosample_ontology"]["term_name"]
        if name == "K562":
            k[e["accession"]] = name
        elif T_LINEAGE.search(name) and not NOT_T.search(name):
            t[e["accession"]] = name
    return t, k


def footprint_files(accs):
    """The bigBed footprint file for each experiment, largest first when there
    are several: the bigger file is the one called at the looser threshold, and
    taking the same rule for every experiment keeps the panel internally
    consistent even though the thresholds differ between labs."""
    files = api({"type": "File", "output_type": "footprints", "file_format": "bigBed",
                 "assembly": "GRCh38"},
                ["accession", "dataset", "file_size", "href",
                 "biosample_ontology.term_name"])
    by_exp = collections.defaultdict(list)
    for f in files:
        acc = f["dataset"].strip("/").split("/")[-1]
        if acc in accs:
            by_exp[acc].append(f)
    out = []
    for acc, fs in by_exp.items():
        fs.sort(key=lambda f: -(f.get("file_size") or 0))
        out.append(dict(experiment=acc, biosample=accs[acc], file=fs[0]["accession"],
                        size=fs[0].get("file_size") or 0,
                        href="https://www.encodeproject.org" + fs[0]["href"],
                        n_files_available=len(fs)))
    return sorted(out, key=lambda r: (r["biosample"], r["experiment"]))


def resolve(url):
    """ENCODE redirects a download to a signed S3 URL that pyBigWig can open."""
    req = urllib.request.Request(url, headers={"User-Agent": UA}, method="HEAD")
    with urllib.request.urlopen(req, timeout=120) as r:
        return r.url


def window_entries(href):
    """The footprints overlapping the window, by HTTP range request."""
    import pyBigWig
    bb = pyBigWig.open(resolve(href))
    try:
        if CHROM not in bb.chroms():
            return []
        ent = bb.entries(CHROM, W0, W1) or []
    finally:
        bb.close()
    return [(int(a), int(b)) for a, b, *_ in ent]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--limit", type=int, default=0, help="stop after N files (a smoke test)")
    ap.add_argument("--refetch", action="store_true", help="ignore the cached file list")
    a = ap.parse_args()
    os.makedirs(OUTD, exist_ok=True)
    fl_path = os.path.join(OUTD, "dnase_footprint_files.csv")

    import pandas as pd
    if os.path.exists(fl_path) and not a.refetch:
        fl = pd.read_csv(fl_path)
        print(f"file list from cache: {len(fl)} files", file=sys.stderr)
    else:
        print("== asking ENCODE which experiments publish footprints", file=sys.stderr)
        t, k = panels()
        print(f"   T-lineage {len(t)} experiments, K562 {len(k)}", file=sys.stderr)
        rows = [dict(panel="T-cell", **r) for r in footprint_files(t)]
        rows += [dict(panel="K562", **r) for r in footprint_files(k)]
        fl = pd.DataFrame(rows)
        fl.to_csv(fl_path, index=False)
        print(f"   {len(fl)} bigBed files "
              f"({(fl.panel == 'T-cell').sum()} T-cell, {(fl.panel == 'K562').sum()} K562)",
              file=sys.stderr)

    todo = fl if not a.limit else fl.head(a.limit)
    rows, failed = [], []
    for i, r in enumerate(todo.to_dict("records"), 1):
        try:
            ent = window_entries(r["href"])
        except Exception as exc:
            failed.append(dict(file=r["file"], error=str(exc)[:200]))
            print(f"  [{i}/{len(todo)}] FAILED {r['file']}  {str(exc)[:80]}", file=sys.stderr)
            continue
        for s, e in ent:
            rows.append(dict(start0=s, end=e, panel=r["panel"], file=r["file"],
                             experiment=r["experiment"], biosample=r["biosample"]))
        if i % 25 == 0 or i == len(todo):
            print(f"  [{i}/{len(todo)}] {len(rows)} footprints so far", file=sys.stderr)

    fp = pd.DataFrame(rows, columns=["start0", "end", "panel", "file", "experiment", "biosample"])
    fp.to_csv(os.path.join(OUTD, "dnase_footprints_window.csv"), index=False)
    print(f"\n{len(fp)} footprints in the window, {fp.file.nunique()} files, "
          f"{len(failed)} files failed", file=sys.stderr)
    if len(fp):
        for panel, g in fp.groupby("panel"):
            w = (g.end - g.start0)
            print(f"  {panel:7s} {len(g):6d} footprints  {g.file.nunique():3d} files  "
                  f"{g.biosample.nunique():2d} biosamples  width med {w.median():.0f} bp",
                  file=sys.stderr)
    if failed:
        pd.DataFrame(failed).to_csv(os.path.join(OUTD, "dnase_footprint_failures.csv"), index=False)


if __name__ == "__main__":
    main()
