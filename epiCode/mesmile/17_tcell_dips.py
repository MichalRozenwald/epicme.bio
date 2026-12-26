#!/usr/bin/env python3
"""Where CRISPRoff did NOT methylate, and what sits there.

CRISPRoff writes methylation across the CD55 island, but not evenly: the profile
has dips. The obvious one is the protospacer itself, where dCas9 holds the DNA
and the methyltransferase cannot reach. The question here is what the others are.

Method
  gain            per CpG, methylation after CRISPRoff minus before, at day 6 and
                  day 35, each with a binomial standard error from the read counts.
  dip             how far that CpG's gain falls below the mean gain of the CpGs
                  within +/- 200 bp of it. Positive means a dip.
  mirror control  the same distance from the protospacer, on the other side. The
                  editor's reach is roughly symmetric, so a dip that has no twin
                  in the mirror is not explained by distance from the target.
  annotation      every base-resolution binding site overlapping the dip: UniBind
                  in T cells, UniBind in K562, JASPAR motifs that sit inside a
                  DNase footprint, and our own meSMiLE panel sites.

Outputs (results/)
  tcell_dips.tsv            per-CpG gains, errors, dip score, mirror control
  tcell_dip_clusters.tsv    the dips grouped, with what each one maps to
  tcell_dip_annotation.tsv  one row per site overlapping a dip
  tcell_dip_facts.json      the numbers quoted on the page and in the report
"""
import glob, json, os, re, sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = "/home/michalula/code/epicme.bio/epiCode/epiEditData"
MO = "/home/michalula/code/cd55-multiomics/data"
OUTD = os.path.join(HERE, "results")

THRESHOLD = os.environ.get("MESMILE_THRESHOLD", "0.7")
THRESH = f"mC{THRESHOLD}_"
TSS = 207321678
PROTO = (207321713, 207321732)          # CRISPRoff protospacer, TSS +35..+54
ISLAND = (207321199, 207322019)
NB_BP = 200
MIRROR_BP = 30                          # how far a mirror CpG may be and still count
DIP_CUT = 0.10                          # a dip must clear this at BOTH time points
ELLA = set("CREB3L1 E2F1 EGR1 FOXK2 KLF1 MAX MXI1 NR2C2 NRF1 SP1 TAF1 THAP1 YY1 ZFX".split())

T_LINEAGE = re.compile(
    r"jurkat|cutll|dnd[-_ ]?41|loucy|molt|pf-382|ccrf|sup[-_ ]?t1|hut[-_ ]?78|"
    r"\bt[-_ ]?cell|\bt[-_ ]?cells|cd4|cd8|th1|th2|th17|treg|car-t|thymus|pbmc", re.I)
NOT_T = re.compile(r"gm[0-9]{5}|lymphoblastoid|\bLCL\b|nalm|karpas|raji|ramos|"
                   r"pre-b|naive b|b[-_ ]?cell|id000", re.I)

SAMPLES = {
    "D6_unedited":   f"{ROOT}/T_cells/Day_6/Unedited_T_cells_Day_6/dimelo_v2_output/CG_137_*.npy",
    "D6_CRISPRoff":  f"{ROOT}/T_cells/Day_6/CRISPRoff/dimelo_v2_output/CG_137_*.npy",
    "D35_unedited":  f"{ROOT}/T_cells/Day_35/UNedited/**/CG_137_*.npy",
    "D35_CRISPRoff": f"{ROOT}/T_cells/Day_35/CRISPRoff/**/CG_137_*.npy",
}


def load(pattern):
    paths = [p for p in glob.glob(pattern, recursive=True) if THRESH in os.path.basename(p)]
    assert len(paths) == 1, (pattern, paths)
    return np.nan_to_num(np.load(paths[0]), nan=0.0) > 0.5


def coords():
    c = pd.read_csv(f"{ROOT}/CD55_info/20260716_mCG_COORDINATED_FRACTIONS_"
                    f"D6_CROff_vs_Unedited_Tcells_0995thresh_filtered.csv", sep="\t")
    return c["start"].to_numpy()


def site_catalogue():
    """Every base-resolution binding site in the window, from four sources."""
    out = []
    u = pd.read_csv(f"{MO}/tfk562/unibind_sites_roi.csv")
    for r in u.to_dict("records"):
        out.append(dict(start0=int(r["start0"]), end=int(r["end"]), tf=r["symbol"],
                        source="UniBind K562", detail=f"{r['motif']} {r['strand']}"))
    j = pd.read_csv(f"{MO}/tfk562/jaspar_hits_roi.csv")
    for r in j[j.footprinted].to_dict("records"):
        out.append(dict(start0=int(r["start0"]), end=int(r["end"]), tf=r["symbol"],
                        source="JASPAR motif in a DNase footprint",
                        detail=f"{r['motif']} {r['strand']}"))
    ut = pd.read_parquet(f"{MO}/tfatlas/external/unibind_window.parquet")
    ut = ut[ut["cell"].map(lambda c: bool(T_LINEAGE.search(str(c)))
                           and not NOT_T.search(str(c)))]
    for r in ut.to_dict("records"):
        out.append(dict(start0=int(r["start0"]), end=int(r["end"]), tf=r["tf"],
                        source="UniBind T-cell", detail=str(r["cell"])))
    wh = pd.read_csv(f"{OUTD}/window_hits.tsv", sep="\t")
    for r in wh[wh["rank"] == 1].to_dict("records"):
        out.append(dict(start0=int(r["start_hg38"]), end=int(r["end_hg38"]), tf=r["tf"],
                        source="meSMiLE panel best site", detail=r["site_seq"]))
    d = pd.DataFrame(out)
    return d[(d.end > ISLAND[0] - 2000) & (d.start0 < ISLAND[1] + 2000)]


def main():
    pos = coords()
    posf = pos.astype(float)
    mats = {k: load(v) for k, v in SAMPLES.items()}

    df = pd.DataFrame({"cpg_index": np.arange(1, 138), "pos_hg38": pos,
                       "dist_to_tss": pos - TSS})
    df["in_island"] = (pos >= ISLAND[0]) & (pos < ISLAND[1])
    df["in_protospacer"] = (pos >= PROTO[0]) & (pos < PROTO[1])
    # signed offset from the protospacer: negative upstream, zero inside it
    mid = (PROTO[0] + PROTO[1]) / 2
    df["offset_from_target"] = np.where(df.in_protospacer, 0,
                                        np.where(pos < PROTO[0], pos - PROTO[0],
                                                 pos - PROTO[1] + 1))
    for k, m in mats.items():
        df[f"frac_{k}"] = m.mean(axis=0)
        df[f"n_{k}"] = m.shape[0]

    for day in ("D6", "D35"):
        a, b = df[f"frac_{day}_CRISPRoff"], df[f"frac_{day}_unedited"]
        na, nb = mats[f"{day}_CRISPRoff"].shape[0], mats[f"{day}_unedited"].shape[0]
        df[f"gain_{day}"] = a - b
        df[f"se_{day}"] = np.sqrt(a * (1 - a) / na + b * (1 - b) / nb)

    # the same locus in K562, edited with ZFPoff rather than CRISPRoff but aimed at
    # almost the same base (207,321,707-207,321,726). A different cell type and a
    # different effector: if a dip is a property of the place it should show there too.
    k = pd.read_csv(f"{OUTD}/per_cpg_methylation.tsv", sep="\t")
    df = df.merge(k[["cpg_index", "frac_LOW", "frac_HIGH", "frac_BASE"]], on="cpg_index")
    df["gain_K562"] = df.frac_HIGH - df.frac_BASE      # the methylated sorted fraction

    # dip: how far below the local mean gain this CpG sits
    d = np.abs(posf[:, None] - posf[None, :])
    nb_mask = (d <= NB_BP) & (d > 0)
    n_nb = nb_mask.sum(axis=1)
    for day in ("D6", "D35", "K562"):
        g = df[f"gain_{day}"].to_numpy()
        local = np.where(n_nb >= 3, (nb_mask * g[None, :]).sum(axis=1) / np.maximum(n_nb, 1),
                         np.nan)
        df[f"local_gain_{day}"] = local
        df[f"dip_{day}"] = local - g
    df["dip_both"] = df[["dip_D6", "dip_D35"]].min(axis=1)

    # mirror control: the same distance from the target, on the other side
    off = df["offset_from_target"].to_numpy().astype(float)
    for day in ("D6", "D35", "K562"):
        g = df[f"gain_{day}"].to_numpy()
        mir, nmir = [], []
        for i in range(len(df)):
            if off[i] == 0:
                mir.append(np.nan); nmir.append(0); continue
            m = (np.abs(off + off[i]) <= MIRROR_BP) & (np.sign(off) == -np.sign(off[i]))
            mir.append(g[m].mean() if m.sum() else np.nan)
            nmir.append(int(m.sum()))
        df[f"mirror_gain_{day}"] = mir
        df[f"n_mirror_{day}"] = nmir
        df[f"gain_minus_mirror_{day}"] = df[f"gain_{day}"] - df[f"mirror_gain_{day}"]

    # ---- call the dips, and group the ones that touch ----
    is_dip = (df.dip_D6 >= DIP_CUT) & (df.dip_D35 >= DIP_CUT) & df.in_island
    df["is_dip"] = is_dip
    # a dip breaks into a new cluster at a 40 bp gap, and always at the edge of the
    # protospacer: the CpGs dCas9 is sitting on are a different thing from the rest
    def on_target(i):
        return abs(df.offset_from_target.iloc[i]) <= 10
    cl, cid, last = [], 0, None
    for i in np.where(is_dip)[0]:
        if (last is None or pos[i] - pos[last] > 40
                or on_target(i) != on_target(last)):
            cid += 1
        cl.append(cid); last = i
    df.loc[is_dip, "dip_cluster"] = cl
    df["dip_cluster"] = df["dip_cluster"].fillna(0).astype(int)

    sites = site_catalogue()
    rows, ann = [], []
    for c, g in df[df.dip_cluster > 0].groupby("dip_cluster"):
        a, b = int(g.pos_hg38.min()) - 20, int(g.pos_hg38.max()) + 20
        hit = sites[(sites.end > a) & (sites.start0 < b)]
        on_target = bool(g.offset_from_target.abs().max() <= 10)
        for r in hit.to_dict("records"):
            ann.append(dict(cluster=c, **r, is_ella=r["tf"] in ELLA))
        by_src = {s: sorted(set(x.tf)) for s, x in hit.groupby("source")}
        rows.append(dict(
            cluster=c, n_cpg=len(g),
            start=a + 20, end=b - 20,
            tss_from=int(g.dist_to_tss.min()), tss_to=int(g.dist_to_tss.max()),
            offset_from=int(g.offset_from_target.min()), offset_to=int(g.offset_from_target.max()),
            on_target=on_target,
            gap_to_mirror_D6=float(g.gain_D6.mean() - np.nanmean(g.mirror_gain_D6)),
            gap_to_mirror_D35=float(g.gain_D35.mean() - np.nanmean(g.mirror_gain_D35)),
            gain_D6=float(g.gain_D6.mean()), gain_D35=float(g.gain_D35.mean()),
            gain_K562=float(g.gain_K562.mean()),
            mirror_gain_K562=float(np.nanmean(g.mirror_gain_K562)),
            dip_K562=float(g.dip_K562.mean()),
            local_gain_D6=float(g.local_gain_D6.mean()),
            mirror_gain_D6=float(np.nanmean(g.mirror_gain_D6)),
            mirror_gain_D35=float(np.nanmean(g.mirror_gain_D35)),
            dip_D6=float(g.dip_D6.mean()), dip_D35=float(g.dip_D35.mean()),
            max_se=float(max(g.se_D6.max(), g.se_D35.max())),
            n_sites=len(hit), n_factors=hit.tf.nunique(),
            tcell_sites=", ".join(by_src.get("UniBind T-cell", [])),
            k562_sites=", ".join(by_src.get("UniBind K562", [])),
            jaspar_footprinted=", ".join(by_src.get("JASPAR motif in a DNase footprint", [])),
            mesmile_sites=", ".join(by_src.get("meSMiLE panel best site", [])),
            ella_factors=", ".join(sorted({t for t in hit.tf if t in ELLA})),
        ))
    clusters = pd.DataFrame(rows)
    annot = pd.DataFrame(ann)

    df.to_csv(f"{OUTD}/tcell_dips.tsv", sep="\t", index=False, float_format="%.6g")
    clusters.to_csv(f"{OUTD}/tcell_dip_clusters.tsv", sep="\t", index=False, float_format="%.6g")
    annot.to_csv(f"{OUTD}/tcell_dip_annotation.tsv", sep="\t", index=False)

    facts = dict(
        threshold=THRESHOLD, tss=TSS, protospacer=list(PROTO), island=list(ISLAND),
        neighbourhood_bp=NB_BP, dip_cut=DIP_CUT, mirror_bp=MIRROR_BP,
        reads={k: int(m.shape[0]) for k, m in mats.items()},
        n_dip_cpg=int(is_dip.sum()), n_clusters=int(df.dip_cluster.max()),
        clusters=clusters.to_dict("records"),
        # the CpGs around the two editor targets, so prose about which ones the
        # protein shields can quote them rather than restate them by hand
        target_neighbourhood=df.loc[
            df.offset_from_target.abs() <= 40,
            ["cpg_index", "dist_to_tss", "offset_from_target", "in_protospacer",
             "gain_D6", "gain_D35", "is_dip"]].to_dict("records"),
        off_target_clusters=clusters[~clusters.on_target].to_dict("records"),
        asymmetry=dict(
            note="gain 60-210 bp each side of the protospacer",
            downstream_D6=float(df[(df.offset_from_target > 60) &
                                   (df.offset_from_target < 210)].gain_D6.mean()),
            upstream_D6=float(df[(df.offset_from_target < -60) &
                                 (df.offset_from_target > -210)].gain_D6.mean()),
            downstream_D35=float(df[(df.offset_from_target > 60) &
                                    (df.offset_from_target < 210)].gain_D35.mean()),
            upstream_D35=float(df[(df.offset_from_target < -60) &
                                  (df.offset_from_target > -210)].gain_D35.mean()),
            downstream_K562=float(df[(df.offset_from_target > 60) &
                                     (df.offset_from_target < 210)].gain_K562.mean()),
            upstream_K562=float(df[(df.offset_from_target < -60) &
                                   (df.offset_from_target > -210)].gain_K562.mean()),
            n_downstream=int(((df.offset_from_target > 60) &
                              (df.offset_from_target < 210)).sum()),
            n_upstream=int(((df.offset_from_target < -60) &
                            (df.offset_from_target > -210)).sum()),
        ),
    )
    with open(f"{OUTD}/tcell_dip_facts.json", "w") as fh:
        json.dump(facts, fh, indent=1, default=float)

    pd.set_option("display.width", 200)
    print(f"{int(is_dip.sum())} dip CpGs in {int(df.dip_cluster.max())} clusters "
          f"(dip >= {DIP_CUT} at both time points, largest standard error "
          f"{clusters.max_se.max():.3f})\n", file=sys.stderr)
    for r in clusters.to_dict("records"):
        tag = "ON TARGET" if r["on_target"] else "off target"
        print(f"cluster {r['cluster']} [{tag}]  TSS {r['tss_from']:+d}..{r['tss_to']:+d}  "
              f"{r['n_cpg']} CpG", file=sys.stderr)
        print(f"   gain {r['gain_D6']:.2f} (D6) / {r['gain_D35']:.2f} (D35) against "
              f"{r['local_gain_D6']:.2f} around it and {r['mirror_gain_D6']:.2f} at the "
              f"mirror position; K562 ZFPoff {r['gain_K562']:.2f} vs "
              f"{r['mirror_gain_K562']:.2f} at its mirror", file=sys.stderr)
        for k, lab in (("tcell_sites", "UniBind T-cell"), ("k562_sites", "UniBind K562"),
                       ("mesmile_sites", "meSMiLE panel"),
                       ("jaspar_footprinted", "JASPAR in a footprint")):
            if r[k]:
                print(f"   {lab:22s} {r[k]}", file=sys.stderr)
        print(file=sys.stderr)
    a = facts["asymmetry"]
    print(f"60-210 bp from the target ({a['n_upstream']} CpG up, {a['n_downstream']} down): "
          f"gain {a['upstream_D6']:.2f} upstream vs {a['downstream_D6']:.2f} downstream at "
          f"day 6, {a['upstream_D35']:.2f} vs {a['downstream_D35']:.2f} at day 35, and "
          f"{a['upstream_K562']:.2f} vs {a['downstream_K562']:.2f} in K562 ZFPoff",
          file=sys.stderr)


if __name__ == "__main__":
    main()
