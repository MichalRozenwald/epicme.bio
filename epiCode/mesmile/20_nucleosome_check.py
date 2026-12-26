#!/usr/bin/env python3
"""Is the +114..+208 gap a nucleosome?

The gap in the CRISPRoff methylation profile that distance from the target does
not explain sits where a +1 nucleosome would sit. Our own reads cannot tell a
nucleosome from a bound protein, because both are just DNA the methyltransferase
did not reach. Public accessibility data can, because the two look opposite:

  MNase-seq   a nucleosome protects its DNA from digestion, so reads pile up on
              it. High signal over the gap argues for a nucleosome.
  ATAC / DNase  a nucleosome blocks the enzyme, so signal drops over it, while a
              transcription-factor site sits inside an accessible stretch and
              leaves only a narrow footprint. Low signal over the gap argues for
              a nucleosome; high signal argues against.

ENCODE has no MNase-seq in T cells at all - two experiments exist, K562 and
GM12878 - so the nucleosome evidence proper is cross-cell-type, and the T-cell
evidence is accessibility. Both are reported rather than one chosen.

Outputs (results/)
  nucleosome_profiles.npz   per-base signal over the window, one row per track
  nucleosome_tracks.tsv     what each track is and where it came from
  nucleosome_facts.json     the test and the numbers quoted elsewhere
"""
import argparse, json, os, sys, urllib.request
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
OUTD = os.path.join(HERE, "results")
CACHE = os.path.join(HERE, "data", "nucleosome")

TSS = 207321678
W0, W1 = 207318092, 207324452
HG19_OFFSET = 173345          # Ensembl GRCh38 -> GRCh37 for this window, checked once
GAP = (TSS + 114, TSS + 208)  # the dip distance from the target does not explain
MIRROR = (TSS - 208, TSS - 114)
PROTO = (207321713, 207321732)
ISLAND = (207321199, 207322019)
UA = {"Accept": "application/json", "User-Agent": "research-script/1.0"}

# The MNase signal reads exactly zero over the gap, which for an assay that measures
# nucleosome protection means the opposite of a nucleosome. Before that zero can be
# read as biology it has to be told apart from an absence of data, so the audit below
# asks two questions of it: does the file distinguish no-data (NaN) from measured zero,
# and is the sequence under the zero uniquely alignable at the read lengths of the era?
# These are UCSC's own tracks and need no redirect.
MAPPABILITY = {
    "crg36": "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/encodeDCC/wgEncodeMapability/"
             "wgEncodeCrgMapabilityAlign36mer.bigWig",
    "crg50": "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/encodeDCC/wgEncodeMapability/"
             "wgEncodeCrgMapabilityAlign50mer.bigWig",
}

MNASE = [  # ENCODE's only two MNase-seq experiments, both hg19
    dict(assay="MNase-seq", biosample="K562", exp="ENCSR000CXQ", file="ENCFF000VNN",
         output="signal", assembly="hg19"),
    dict(assay="MNase-seq", biosample="GM12878", exp="ENCSR000CXP", file="ENCFF000VME",
         output="signal", assembly="hg19"),
]


def resolve(url):
    """ENCODE redirects downloads to a signed S3 URL that pyBigWig can open."""
    req = urllib.request.Request(url, headers={"User-Agent": UA["User-Agent"]}, method="HEAD")
    with urllib.request.urlopen(req, timeout=120) as r:
        return r.url


def window_signal(href, assembly):
    import pyBigWig
    lo, hi = (W0, W1) if assembly == "GRCh38" else (W0 + HG19_OFFSET, W1 + HG19_OFFSET)
    bw = pyBigWig.open(resolve(href))
    try:
        v = np.asarray(bw.values("chr1", lo, hi), dtype=float)
    finally:
        bw.close()
    return v


def load_tracks(track_json):
    tracks = list(MNASE)
    for t in tracks:
        t["href"] = f"https://www.encodeproject.org/files/{t['file']}/@@download/{t['file']}.bigWig"
    if track_json and os.path.exists(track_json):
        for t in json.load(open(track_json)):
            tracks.append(dict(assay=t["assay"], biosample=t["biosample"], exp=t["exp"],
                               file=t["file"], output=t["output"], assembly="GRCh38",
                               href=t["href"]))
    return tracks


def runs_of(mask, least=1):
    """Runs of True as (from, to, length), the ends relative to the TSS."""
    out, start = [], None
    for j, v in enumerate(mask):
        if v and start is None:
            start = j
        elif not v and start is not None:
            if j - start >= least:
                out.append((start + W0 - TSS, j - 1 + W0 - TSS, j - start))
            start = None
    if start is not None and len(mask) - start >= least:
        out.append((start + W0 - TSS, len(mask) - 1 + W0 - TSS, len(mask) - start))
    return out


def run_around(mask, pos):
    """The run of True that contains `pos` (absolute), or None."""
    for lo, hi, n in runs_of(mask):
        if lo <= pos - TSS <= hi:
            return dict(**{"from": lo, "to": hi}, length=n)
    return None


def mean_in(v, a, b):
    s = v[a - W0:b - W0]
    return float(np.nanmean(s)) if np.isfinite(s).any() else np.nan


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tracks", default=os.path.join(CACHE, "encode_tracks.json"))
    ap.add_argument("--refetch", action="store_true")
    a = ap.parse_args()
    os.makedirs(CACHE, exist_ok=True)
    os.makedirs(OUTD, exist_ok=True)
    npz = os.path.join(CACHE, "profiles.npz")

    tracks = load_tracks(a.tracks)
    have = dict(np.load(npz)) if (os.path.exists(npz) and not a.refetch) else {}
    for t in tracks:
        if t["file"] in have:
            continue
        try:
            have[t["file"]] = window_signal(t["href"], t["assembly"])
            print(f"  fetched {t['file']}  {t['assay']:9s} {t['biosample'][:44]}", file=sys.stderr)
        except Exception as exc:
            print(f"  FAILED  {t['file']}  {exc}", file=sys.stderr)
    for key, url in MAPPABILITY.items():
        if key in have:
            continue
        try:
            have[key] = window_signal(url, "hg19")
            print(f"  fetched {key}    mappability", file=sys.stderr)
        except Exception as exc:
            print(f"  FAILED  {key}  {exc}", file=sys.stderr)
    np.savez_compressed(npz, **have)
    tracks = [t for t in tracks if t["file"] in have]

    rows = []
    for t in tracks:
        v = have[t["file"]]
        isl = mean_in(v, *ISLAND)
        rows.append(dict(
            **{k: t[k] for k in ("assay", "biosample", "exp", "file", "output", "assembly")},
            gap=mean_in(v, *GAP), mirror=mean_in(v, *MIRROR), island=isl,
            protospacer=mean_in(v, *PROTO),
            gap_over_mirror=mean_in(v, *GAP) / mirrorsafe(mean_in(v, *MIRROR)),
            gap_over_island=mean_in(v, *GAP) / mirrorsafe(isl)))
    tr = pd.DataFrame(rows)

    # a null for "is the gap special": every window of the same width that fits
    # inside the island, so the comparison is against this promoter, not the genome
    width = GAP[1] - GAP[0]
    starts = np.arange(ISLAND[0], ISLAND[1] - width)
    nulls = {}
    for t in tracks:
        v = have[t["file"]]
        d = np.array([mean_in(v, s, s + width) for s in starts])
        obs = mean_in(v, *GAP)
        nulls[t["file"]] = dict(
            pct_of_island_windows_below=float(np.mean(d < obs)),
            island_window_median=float(np.nanmedian(d)))
    tr["pct_island_windows_below_gap"] = [nulls[f]["pct_of_island_windows_below"] for f in tr.file]

    # where each track peaks or bottoms out near the start site: a +1 nucleosome
    # puts the H3K4me3 summit a little downstream of the TSS and the accessibility
    # minimum on top of it
    for t in tracks:
        v = have[t["file"]]
        sl = slice(TSS - 400 - W0, TSS + 500 - W0)
        seg = v[sl]
        x = np.arange(TSS - 400, TSS + 500)
        if np.isfinite(seg).any():
            t["summit_rel_tss"] = int(x[np.nanargmax(seg)] - TSS)
            t["trough_rel_tss"] = int(x[np.nanargmin(seg)] - TSS)
    tr["summit_rel_tss"] = [t.get("summit_rel_tss") for t in tracks]
    tr["trough_rel_tss"] = [t.get("trough_rel_tss") for t in tracks]

    # the test that matters: across the CpGs of the island, does the methylation
    # CRISPRoff added track the signal? A nucleosome that keeps the enzyme off
    # predicts gain falls where H3K4me3 rises and where accessibility drops.
    from scipy.stats import spearmanr
    dips = pd.read_csv(f"{OUTD}/tcell_dips.tsv", sep="\t")
    isl = dips[dips.pos_hg38.between(*ISLAND)]
    idx = isl.pos_hg38.to_numpy() - W0
    dpro = isl.offset_from_target.abs().to_numpy().astype(float)

    def partial(a, b, c):
        """Spearman between a and b with c ranked out of both, which is what
        separates 'the editor needs open DNA' from 'the editor reaches less far'."""
        ra, rb, rc = (pd.Series(x).rank().to_numpy() for x in (a, b, c))
        ea = ra - np.polyval(np.polyfit(rc, ra, 1), rc)
        eb = rb - np.polyval(np.polyfit(rc, rb, 1), rc)
        r = spearmanr(ea, eb)
        return float(r.statistic), float(r.pvalue)

    rho = []
    for t in tracks:
        v = have[t["file"]][idx]
        ok = np.isfinite(v)
        r6 = spearmanr(v[ok], isl.gain_D6.to_numpy()[ok])
        r35 = spearmanr(v[ok], isl.gain_D35.to_numpy()[ok])
        pr, pp = partial(v[ok], isl.gain_D6.to_numpy()[ok], dpro[ok])
        rho.append(dict(file=t["file"], n_cpg=int(ok.sum()),
                        rho_gain_D6=float(r6.statistic), p_gain_D6=float(r6.pvalue),
                        rho_gain_D35=float(r35.statistic), p_gain_D35=float(r35.pvalue),
                        rho_partial_D6=pr, p_partial_D6=pp))
    tr = tr.merge(pd.DataFrame(rho), on="file")

    tr.to_csv(f"{OUTD}/nucleosome_tracks.tsv", sep="\t", index=False, float_format="%.6g")
    np.savez_compressed(f"{OUTD}/nucleosome_profiles.npz",
                        **{t["file"]: have[t["file"]] for t in tracks},
                        pos=np.arange(W0, W1))

    # --- can the MNase zero be read as biology? -------------------------------
    # The zero is only evidence of depletion if the file would have said NaN had it
    # held no data, and if the sequence underneath can be mapped at all.
    audit = {}
    for t in tracks:
        if t["assay"] != "MNase-seq":
            continue
        v = have[t["file"]]
        zero = run_around(np.nan_to_num(v, nan=-1.0) == 0.0, GAP[0])
        nan_runs = runs_of(np.isnan(v), least=5)
        e = dict(biosample=t["biosample"], file=t["file"],
                 n_nan=int(np.isnan(v).sum()), n_zero=int((v == 0).sum()),
                 nan_runs=[dict(**{"from": a_}, to=b_, length=n_) for a_, b_, n_ in nan_runs],
                 zero_run_at_gap=zero,
                 gap_is_nan=bool(np.isnan(v[GAP[0] - W0:GAP[1] - W0]).all()))
        for key in MAPPABILITY:
            if key not in have:
                continue
            m = have[key]
            seg = m[zero["from"] + TSS - W0: zero["to"] + TSS - W0 + 1] if zero else m[GAP[0] - W0:GAP[1] - W0]
            e[key] = dict(mean_over_zero_run=float(np.nanmean(seg)),
                          min_over_zero_run=float(np.nanmin(seg)),
                          mean_over_window=float(np.nanmean(m)),
                          frac_window_below_1=float(np.mean(np.nan_to_num(m, nan=0.0) < 1.0)))
        audit[t["biosample"]] = e
    # the verdict is read off the numbers, never typed
    uniquely_mappable = all(
        e.get(k, {}).get("min_over_zero_run", 0.0) >= 1.0
        for e in audit.values() for k in MAPPABILITY if k in e)
    distinguishes_nan = all(e["n_nan"] > 0 and not e["gap_is_nan"] for e in audit.values())
    mnase_verdict = (
        "measured depletion: the file marks no-data as NaN elsewhere in this window and "
        "the gap is not NaN, and the sequence under the zero run is uniquely alignable"
        if (uniquely_mappable and distinguishes_nan) else
        "cannot be read as depletion: either the zero is indistinguishable from missing "
        "data or the sequence under it is not uniquely alignable")

    atac = tr[tr.assay.isin(["ATAC-seq", "DNase-seq"])]
    mn = tr[tr.assay == "MNase-seq"]
    facts = dict(
        window=[W0, W1], tss=TSS, gap=list(GAP), mirror=list(MIRROR), island=list(ISLAND),
        hg19_offset=HG19_OFFSET,
        n_tracks=len(tr), n_accessibility=len(atac), n_mnase=len(mn),
        mnase=mn.to_dict("records"),
        mnase_audit=dict(tracks=audit, uniquely_mappable=uniquely_mappable,
                         distinguishes_nan_from_zero=distinguishes_nan, verdict=mnase_verdict),
        accessibility_summary=dict(
            n=len(atac),
            median_gap_over_mirror=float(atac.gap_over_mirror.median()),
            median_gap_over_island=float(atac.gap_over_island.median()),
            n_depleted_vs_mirror=int((atac.gap_over_mirror < 1).sum()),
            median_pct_island_windows_below=float(atac.pct_island_windows_below_gap.median()),
        ),
        by_assay={k: dict(n=len(g),
                          median_gap_over_mirror=float(g.gap_over_mirror.median()),
                          median_summit_rel_tss=float(g.summit_rel_tss.median()),
                          median_trough_rel_tss=float(g.trough_rel_tss.median()),
                          median_rho_gain_D6=float(g.rho_gain_D6.median()),
                          n_rho_significant=int((g.p_gain_D6 < 0.05).sum()),
                          median_rho_partial_D6=float(g.rho_partial_D6.median()),
                          n_partial_significant=int((g.p_partial_D6 < 0.05).sum()))
                  for k, g in tr.groupby("assay")},
        tracks=tr.to_dict("records"),
    )
    with open(f"{OUTD}/nucleosome_facts.json", "w") as fh:
        json.dump(facts, fh, indent=1, default=float)

    pd.set_option("display.width", 200)
    print("\n== is the MNase zero data or absence of data ==", file=sys.stderr)
    for name, e in audit.items():
        z = e["zero_run_at_gap"]
        print(f"  {name:8s} zero run {z['from']:+5d}..{z['to']:+5d} ({z['length']} bp), "
              f"NaN elsewhere {e['n_nan']} bp, gap itself NaN: {e['gap_is_nan']}, "
              f"36-mer alignability over the run min {e.get('crg36', {}).get('min_over_zero_run', float('nan')):.3f}",
              file=sys.stderr)
    print(f"  -> {mnase_verdict}", file=sys.stderr)

    print("\n== signal over the +114..+208 gap ==", file=sys.stderr)
    print(tr[["assay", "biosample", "gap", "mirror", "gap_over_mirror",
              "summit_rel_tss", "trough_rel_tss", "rho_gain_D6", "p_gain_D6"]].to_string(index=False),
          file=sys.stderr)
    print("\n== by assay ==", file=sys.stderr)
    for k, v in facts["by_assay"].items():
        print(f"  {k:10s} n={v['n']:2d}  gap/mirror {v['median_gap_over_mirror']:.2f}  "
              f"summit {v['median_summit_rel_tss']:+.0f}  trough {v['median_trough_rel_tss']:+.0f}  "
              f"rho vs gain {v['median_rho_gain_D6']:+.2f} "
              f"({v['n_rho_significant']}/{v['n']} sig)  "
              f"partial, target distance out {v['median_rho_partial_D6']:+.2f} "
              f"({v['n_partial_significant']}/{v['n']} sig)", file=sys.stderr)


def mirrorsafe(x):
    return x if (x and np.isfinite(x) and abs(x) > 1e-12) else np.nan


if __name__ == "__main__":
    main()
