#!/usr/bin/env python3
"""Does the MNase evidence at +114..+208 survive a look at how it was measured?

20_nucleosome_check.py reports zero MNase signal over the gap in both of ENCODE's
MNase-seq experiments, and the manuscript now says the nucleosome alternative is
excluded.  Two things about that evidence need testing before it carries weight.

1. The tracks are shallow.  The highest value anywhere in the 6,360 bp window is
   5 reads.  MNase fragments are about 150 bp long, so a 200 bp stretch of zero
   is one or two fragments that did not land - well inside chance.

2. The zero runs line up across the two cell types too well.  K562 and GM12878
   both go to zero at -2745..-2653 and at -1302..-1250, to the base.  Two
   independent experiments do not agree to the base by biology; they agree
   because of the reference.  If the gap's zero run has the same cause, it says
   nothing about nucleosomes.

So this script asks two questions the first one did not.  It fetches CRG 36-mer
alignability, which is what decides whether a read can be placed there at all,
and it fetches the deep Stanford nucleosome-occupancy tracks, which are the
tracks this question actually wants: tens of millions of reads rather than the
handful behind the raw MNase signal.

Everything is hg19, like the MNase files, and read over the window by HTTP range
request.

Outputs (results/)
  nucleosome_audit.json   the test and the numbers
  nucleosome_audit.tsv    per-track summary over the gap, its mirror and the island
"""
import json, os, sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
OUTD = os.path.join(HERE, "results")
CACHE = os.path.join(HERE, "data", "nucleosome")

TSS = 207321678
W0, W1 = 207318092, 207324452
HG19_OFFSET = 173345
GAP = (TSS + 114, TSS + 208)
MIRROR = (TSS - 208, TSS - 114)
ISLAND = (207321199, 207322019)
SEED = 20261226

UCSC = "https://hgdownload.soe.ucsc.edu"
TRACKS = [
    dict(name="CRG alignability 36mer", kind="mappability",
         url=f"{UCSC}/gbdb/hg19/bbi/wgEncodeCrgMapabilityAlign36mer.bw"),
    dict(name="Nucleosome occupancy K562", kind="nucleosome", biosample="K562",
         url=f"{UCSC}/goldenPath/hg19/encodeDCC/wgEncodeSydhNsome/wgEncodeSydhNsomeK562Sig.bigWig"),
    dict(name="Nucleosome occupancy GM12878", kind="nucleosome", biosample="GM12878",
         url=f"{UCSC}/goldenPath/hg19/encodeDCC/wgEncodeSydhNsome/wgEncodeSydhNsomeGm12878Sig.bigWig"),
]


def fetch(url):
    import pyBigWig
    bw = pyBigWig.open(url)
    try:
        return np.asarray(bw.values("chr1", W0 + HG19_OFFSET, W1 + HG19_OFFSET), dtype=float)
    finally:
        bw.close()


def mean_in(v, a, b):
    s = v[a - W0:b - W0]
    return float(np.nanmean(s)) if np.isfinite(s).any() else float("nan")


def runs_of_zero(v):
    """(start rel TSS, end rel TSS, length) for every maximal run of exact zeros."""
    z = np.nan_to_num(v) == 0
    out, s = [], None
    for i, b in enumerate(z):
        if b and s is None:
            s = i
        if not b and s is not None:
            out.append((W0 + s - TSS, W0 + i - 1 - TSS, i - s)); s = None
    if s is not None:
        out.append((W0 + s - TSS, W1 - 1 - TSS, len(z) - s))
    return out


def main():
    os.makedirs(CACHE, exist_ok=True)
    npz = os.path.join(CACHE, "audit_profiles.npz")
    have = dict(np.load(npz)) if os.path.exists(npz) else {}
    for t in TRACKS:
        if t["name"] in have:
            continue
        try:
            have[t["name"]] = fetch(t["url"])
            print(f"  fetched {t['name']}", file=sys.stderr)
        except Exception as exc:
            print(f"  FAILED  {t['name']}  {exc}", file=sys.stderr)
    np.savez_compressed(npz, **have)

    facts = {"gap": list(GAP), "mirror": list(MIRROR), "island": list(ISLAND), "tss": TSS}

    # ---------------------------------------------------------------- 1. mappability
    mp = have.get("CRG alignability 36mer")
    if mp is not None:
        # alignability is 1/(number of places a 36-mer matches); 1 means unique
        gapm = mp[GAP[0] - W0:GAP[1] - W0]
        facts["mappability"] = dict(
            gap_mean=float(np.nanmean(gapm)), gap_min=float(np.nanmin(gapm)),
            gap_frac_unique=float(np.nanmean(gapm >= 1.0)),
            mirror_mean=mean_in(mp, *MIRROR), island_mean=mean_in(mp, *ISLAND),
            window_mean=float(np.nanmean(mp)),
            window_frac_unique=float(np.nanmean(np.nan_to_num(mp) >= 1.0)))

    # ---------------------------------------------------- 2. are the MNase zeros news?
    # The run of zeros over the gap is compared with the rest of the same track,
    # and the two cell types are compared with each other.  A run that is matched
    # base for base in both is a property of the reference, not of chromatin.
    prof = os.path.join(OUTD, "nucleosome_profiles.npz")
    if os.path.exists(prof):
        d = np.load(prof)
        mn = {"K562": "ENCFF000VNN", "GM12878": "ENCFF000VME"}
        zr, shared = {}, None
        for cell, f in mn.items():
            if f not in d.files:
                continue
            v = d[f]
            rr = runs_of_zero(v)
            gap_run = [r for r in rr if r[0] <= GAP[0] - TSS and r[1] >= GAP[1] - 1 - TSS]
            width = GAP[1] - GAP[0]
            zr[cell] = dict(
                file=f, n_runs=len(rr), max_run=max((r[2] for r in rr), default=0),
                n_runs_at_least_gap_wide=sum(1 for r in rr if r[2] >= width),
                gap_inside_a_zero_run=bool(gap_run),
                gap_run=list(gap_run[0]) if gap_run else None,
                frac_window_zero=float(np.mean(np.nan_to_num(v) == 0)),
                max_signal=float(np.nanmax(v)),
                runs_at_least_40=[list(r) for r in rr if r[2] >= 40])
            zs = set()
            for r in rr:
                if r[2] >= 40:
                    zs.update(range(r[0], r[1] + 1))
            shared = zs if shared is None else (shared & zs)
        # how much of the two cell types' long zero runs is the same ground
        if len(zr) == 2 and shared is not None:
            a = set()
            for r in zr["K562"]["runs_at_least_40"]:
                a.update(range(r[0], r[1] + 1))
            facts["mnase_zero_runs"] = zr
            facts["mnase_zero_agreement"] = dict(
                bases_zero_in_both=len(shared),
                bases_zero_in_K562=len(a),
                frac_of_K562_long_zeros_shared=len(shared) / max(len(a), 1),
                n_shared_regions_outside_the_gap=sum(
                    1 for r in zr["K562"]["runs_at_least_40"]
                    if not (r[0] <= GAP[0] - TSS and r[1] >= GAP[1] - 1 - TSS)
                    and len(set(range(r[0], r[1] + 1)) & shared) > 20))

    # the alignability under each long zero run, so the prose can say which of them a
    # read could even have reached without the number being retyped
    if mp is not None and "mnase_zero_runs" in facts:
        bym = {}
        for r in facts["mnase_zero_runs"]["K562"]["runs_at_least_40"]:
            s = mp[(TSS + r[0]) - W0:(TSS + r[1] + 1) - W0]
            bym[f"{r[0]}:{r[1]}"] = float(np.nanmean(s)) if np.isfinite(s).any() else float("nan")
        facts["mappability_by_run"] = bym

    # ------------------------------- 2b. is the gap's zero run unusual where it can be?
    # The tracks are shallow, so the question is not "is this zero" but "is a zero this
    # long surprising here".  The comparison is against the window's other positions
    # that could have carried the same evidence: every stretch of the same width whose
    # bases are all uniquely alignable.  Positions that no read can reach are left out,
    # because a zero there means nothing and including them would make the gap look
    # ordinary for the wrong reason.
    if os.path.exists(prof) and mp is not None:
        d = np.load(prof)
        width = GAP[1] - GAP[0]
        uniq = np.nan_to_num(mp) >= 1.0
        depth = {}
        for cell, f in (("K562", "ENCFF000VNN"), ("GM12878", "ENCFF000VME")):
            if f not in d.files:
                continue
            v = np.nan_to_num(d[f])
            means, allmap = [], 0
            for s in range(0, len(v) - width):
                if not uniq[s:s + width].all():
                    continue
                allmap += 1
                means.append(v[s:s + width].mean())
            means = np.asarray(means)
            obs = v[GAP[0] - W0:GAP[1] - W0].mean()
            depth[cell] = dict(
                observed_gap_mean=float(obs),
                n_comparable_windows=int(allmap),
                n_at_or_below=int((means <= obs).sum()),
                p_among_mappable_windows=float((means <= obs).mean()),
                median_comparable_window=float(np.median(means)),
                frac_of_window_uniquely_alignable=float(uniq.mean()))
        facts["gap_vs_mappable_windows"] = depth

    # ------------------------------------------------- 3. the deep nucleosome tracks
    rows = []
    rng = np.random.default_rng(SEED)
    for t in TRACKS:
        v = have.get(t["name"])
        if v is None:
            continue
        width = GAP[1] - GAP[0]
        starts = np.arange(ISLAND[0], ISLAND[1] - width)
        null = np.array([mean_in(v, s, s + width) for s in starts])
        obs = mean_in(v, *GAP)
        rows.append(dict(
            track=t["name"], kind=t["kind"],
            gap=obs, mirror=mean_in(v, *MIRROR), island=mean_in(v, *ISLAND),
            window=float(np.nanmean(v)),
            gap_over_mirror=obs / mean_in(v, *MIRROR) if mean_in(v, *MIRROR) else np.nan,
            gap_over_island=obs / mean_in(v, *ISLAND) if mean_in(v, *ISLAND) else np.nan,
            pct_island_windows_below_gap=float(np.mean(null < obs)),
            island_window_median=float(np.nanmedian(null)),
            max_in_window=float(np.nanmax(v))))
        if t["kind"] == "nucleosome":
            # where the occupancy peaks between the start site and +400, which is
            # where a +1 nucleosome would put its centre
            seg = v[TSS - W0:TSS + 400 - W0]
            x = np.arange(0, 400)
            if np.isfinite(seg).any():
                rows[-1]["peak_rel_tss_0_to_400"] = int(x[np.nanargmax(seg)])
                rows[-1]["peak_value"] = float(np.nanmax(seg))
    tr = pd.DataFrame(rows)
    if len(tr):
        tr.to_csv(f"{OUTD}/nucleosome_audit.tsv", sep="\t", index=False, float_format="%.6g")
        facts["tracks"] = tr.to_dict("records")

    with open(f"{OUTD}/nucleosome_audit.json", "w") as fh:
        json.dump(facts, fh, indent=1, default=float)

    pd.set_option("display.width", 220)
    if len(tr):
        print("\n== over the gap ==", file=sys.stderr)
        print(tr.drop(columns=["kind"]).to_string(index=False), file=sys.stderr)
    if "mappability" in facts:
        m = facts["mappability"]
        print(f"\n== 36-mer alignability ==\n  gap mean {m['gap_mean']:.3f} "
              f"(min {m['gap_min']:.3f}, {100*m['gap_frac_unique']:.0f}% of bases unique)"
              f"   mirror {m['mirror_mean']:.3f}   island {m['island_mean']:.3f}"
              f"   whole window {m['window_mean']:.3f}", file=sys.stderr)
    if "gap_vs_mappable_windows" in facts:
        print("\n== is the gap's zero unusual among places a read could reach? ==", file=sys.stderr)
        for cell, r in facts["gap_vs_mappable_windows"].items():
            print(f"  {cell:8s} {r['n_at_or_below']} of {r['n_comparable_windows']} "
                  f"equally-wide, fully alignable windows are as empty "
                  f"(p = {r['p_among_mappable_windows']:.4f}); "
                  f"the typical such window holds {r['median_comparable_window']:.3f}",
                  file=sys.stderr)

    if "mnase_zero_agreement" in facts:
        z = facts["mnase_zero_agreement"]
        print(f"\n== the raw MNase zeros ==", file=sys.stderr)
        for cell, r in facts["mnase_zero_runs"].items():
            print(f"  {cell:8s} max signal {r['max_signal']:.0f} reads, "
                  f"{100*r['frac_window_zero']:.0f}% of the window is zero, "
                  f"{r['n_runs_at_least_gap_wide']} run(s) at least as wide as the gap",
                  file=sys.stderr)
        print(f"  long zero runs shared base for base by both cell types: "
              f"{z['bases_zero_in_both']} bp of {z['bases_zero_in_K562']} "
              f"({100*z['frac_of_K562_long_zeros_shared']:.0f}%), in "
              f"{z['n_shared_regions_outside_the_gap']} place(s) besides the gap",
              file=sys.stderr)


if __name__ == "__main__":
    main()
