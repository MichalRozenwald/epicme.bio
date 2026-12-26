#!/usr/bin/env python3
"""T-cell methylation hills, single-molecule footprints, and TF site locations.

Question: in our own T-cell nanopore data, do the places where a molecule is
locally unmethylated ("footprints") sit under the places where a transcription
factor binds?

Inputs
  epiEditData/T_cells/...        dimelo_v2 single-molecule matrices (reads x 137
                                 padded CpGs; 1 = methylated call, NaN = not).
  epiEditData/CD55_info/...csv   hg38 coordinates of the 137 CpGs.
  results/window_hits.tsv        best PSAM site per meSMiLE motif (43).
  cd55-multiomics tfatlas/...    UniBind sites and ChIP-Atlas peaks, all cell
                                 types, sliced to the window -> T-lineage only.
  cd55-multiomics tfk562/...     K562 UniBind sites and Vierstra DNase
                                 footprints, kept as cross-cell-type comparators.

Outputs (results/)
  tcell_per_cpg.tsv       per-CpG methylation per sample + hill/valley calls
  tcell_footprints.tsv    per-CpG footprint score with bootstrap CI
  tcell_tf_sites.tsv      every TF site/peak used, with its track
  tcell_enrichment.tsv    footprint-vs-TF test per track, two nulls
  tcell_per_tf.tsv        footprint depth under each T-cell factor
  tcell_facts.json        numbers quoted on the page and in the report
"""
import sys, os, glob, json, re
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = "/home/michalula/code/epicme.bio/epiCode/epiEditData"
MO   = "/home/michalula/code/cd55-multiomics/data"
OUTD = os.path.join(HERE, "results")

THRESHOLD = os.environ.get("MESMILE_THRESHOLD", "0.7")
assert THRESHOLD in ("0.7", "0.995"), THRESHOLD
THRESH = f"mC{THRESHOLD}_"          # trailing _ keeps mC0.7 from matching mC0.995

W0, W1   = 207318092, 207324452     # analysis window, hg38 (last CpG at 207324450)
TSS      = 207321678
ISLAND   = (207321199, 207322019)   # CpG island, hg38
PROTO    = (207321713, 207321732)   # CRISPRoff protospacer, TSS +35..+54
PROTO_PAD = 300                     # how far from it a CpG is dropped in the control
NB_BP    = 200                      # neighbourhood for the footprint statistic
MIN_NB   = 3                        # neighbours a read must have at a CpG
PART_LO, PART_HI = 0.10, 0.90       # partially methylated molecules only
N_BOOT   = 1000
N_PERM   = 10000
SEED     = 20261224

# ---------------------------------------------------------------- T-cell data

SAMPLES = {
    "D6_unedited":  f"{ROOT}/T_cells/Day_6/Unedited_T_cells_Day_6/dimelo_v2_output/CG_137_*.npy",
    "D6_CRISPRoff": f"{ROOT}/T_cells/Day_6/CRISPRoff/dimelo_v2_output/CG_137_*.npy",
    "D35_unedited": f"{ROOT}/T_cells/Day_35/UNedited/*/CG_137_*.npy",
    "D35_CRISPRoff": f"{ROOT}/T_cells/Day_35/CRISPRoff/*/dimelo_v2_output/CG_137_*.npy",
}
PRIMARY = "D6_unedited"             # deepest unedited T-cell sample


def load_matrix(pattern):
    paths = [p for p in glob.glob(pattern, recursive=True) if THRESH in os.path.basename(p)]
    if len(paths) != 1:
        # Day 35 unedited lives one directory deeper in some trees
        paths = [p for p in glob.glob(pattern.replace("/*/", "/**/"), recursive=True)
                 if THRESH in os.path.basename(p)]
    assert len(paths) == 1, (pattern, paths)
    m = np.load(paths[0])
    assert m.ndim == 2 and m.shape[1] == 137, (paths[0], m.shape)
    return os.path.basename(paths[0]), np.nan_to_num(m, nan=0.0) > 0.5


def coords():
    c = pd.read_csv(f"{ROOT}/CD55_info/20260716_mCG_COORDINATED_FRACTIONS_"
                    f"D6_CROff_vs_Unedited_Tcells_0995thresh_filtered.csv", sep="\t")
    assert len(c) == 137
    return c["start"].to_numpy()        # 0-based start of the C


# ------------------------------------------------------- footprint statistic

def footprint_scores(meth, pos, rng, n_boot=N_BOOT):
    """Per-CpG footprint depth on single molecules.

    For every read that is partially methylated over the window, and every CpG
    the read can be judged at, compare the call at that CpG with the mean of the
    same read's calls within +/- NB_BP. A positive value means this CpG is less
    methylated than its own molecular neighbourhood: a dip the length of a
    protein footprint, carried by one molecule rather than by the average.

    Returns (score, lo, hi, n_reads_used, n_mol) with percentile bootstrap CI.
    """
    n_cpg = meth.shape[1]
    frac = meth.mean(axis=1)
    use = (frac >= PART_LO) & (frac <= PART_HI)
    M = meth[use].astype(np.float64)
    n_mol = int(M.shape[0])

    # neighbour mask: |pos_i - pos_j| <= NB_BP, i != j
    d = np.abs(pos[:, None] - pos[None, :])
    nb = (d <= NB_BP) & (d > 0)
    n_nb = nb.sum(axis=1)
    ok = n_nb >= MIN_NB

    if n_mol == 0:
        z = np.full(n_cpg, np.nan)
        return z, z.copy(), z.copy(), np.zeros(n_cpg, int), 0

    # neighbour mean per read per CpG
    nbf = nb.astype(np.float64)
    nbmean = (M @ nbf.T) / np.maximum(n_nb, 1)[None, :]
    delta = nbmean - M                      # + = protected relative to flanks
    delta[:, ~ok] = np.nan

    score = np.nanmean(delta, axis=0)
    boot = np.empty((n_boot, n_cpg))
    for b in range(n_boot):
        idx = rng.integers(0, n_mol, n_mol)
        boot[b] = np.nanmean(delta[idx], axis=0)
    lo, hi = np.nanpercentile(boot, [2.5, 97.5], axis=0)
    return score, lo, hi, np.where(ok, n_mol, 0), n_mol


# -------------------------------------------------------------- TF site tracks

T_LINEAGE = re.compile(
    r"jurkat|cutll|dnd[-_ ]?41|loucy|molt|pf-382|ccrf|sup[-_ ]?t1|hut[-_ ]?78|"
    r"\bt[-_ ]?cell|\bt[-_ ]?cells|cd4|cd8|th1|th2|th17|treg|car-t|thymus|pbmc|"
    r"natural killer t", re.I)
# B-lymphoblastoid lines match "cell" patterns but are not T cells
NOT_T = re.compile(r"gm1[0-9]{4}|gm[0-9]{5}|lymphoblastoid|\bLCL\b|nalm|karpas|"
                   r"raji|ramos|pre-b|naive b|b[-_ ]?cell|id000", re.I)


def is_t_lineage(s):
    s = str(s)
    return bool(T_LINEAGE.search(s)) and not NOT_T.search(s)


def clip(df, a="start0", b="end"):
    df = df[(df[b] > W0) & (df[a] < W1)].copy()
    df[a] = df[a].clip(lower=W0)
    df[b] = df[b].clip(upper=W1)
    return df


def load_tracks():
    tr = []

    # 1. our meSMiLE panel: best PSAM site per motif
    wh = pd.read_csv(os.path.join(OUTD, "window_hits.tsv"), sep="\t")
    wh = wh[wh["rank"] == 1]
    for r in wh.to_dict("records"):
        tr.append(dict(track="meSMiLE best site", tf=r["tf"], cell="in vitro",
                       start0=int(r["start_hg38"]), end=int(r["end_hg38"]),
                       source="ProBound PSAM scan"))

    # 2. UniBind, T-lineage only (motif hit inside a ChIP peak, footprint-aware)
    u = clip(pd.read_parquet(f"{MO}/tfatlas/external/unibind_window.parquet"))
    ut = u[u["cell"].map(is_t_lineage)]
    for r in ut.to_dict("records"):
        tr.append(dict(track="UniBind T-cell", tf=r["tf"], cell=r["cell"],
                       start0=int(r["start0"]), end=int(r["end"]), source="UniBind DAMO"))

    # 3. ChIP-Atlas peaks, T-lineage only
    c = clip(pd.read_parquet(f"{MO}/tfatlas/external/chipatlas_window.parquet"))
    ct = c[c["cell_type"].map(is_t_lineage)]
    ct = ct[~ct["antigen"].isin(["Epitope tags", "Cas9", "GFP"])]
    for r in ct.to_dict("records"):
        tr.append(dict(track="ChIP-Atlas T-cell", tf=r["antigen"], cell=r["cell_type"],
                       start0=int(r["start0"]), end=int(r["end"]), source="ChIP-Atlas"))

    # 4. comparators from the K562 deep dive
    uk = clip(pd.read_csv(f"{MO}/tfk562/unibind_sites_roi.csv"))
    for r in uk.to_dict("records"):
        tr.append(dict(track="UniBind K562", tf=r["symbol"], cell="K562",
                       start0=int(r["start0"]), end=int(r["end"]), source="UniBind DAMO"))
    fp = clip(pd.read_csv(f"{MO}/tfk562/footprints_roi.csv"))
    for r in fp.to_dict("records"):
        tr.append(dict(track="DNase footprint K562", tf="(DNase)", cell="K562",
                       start0=int(r["start0"]), end=int(r["end"]), source=r["source"]))

    # 5. DNase footprints called in T cells themselves (22_fetch_dnase_footprints.py).
    #    The track above is the one the first version of this analysis had, and it is
    #    the wrong cell type: footprints called in K562, used on T-cell molecules. A
    #    single experiment's footprint calls are noisy, so the panel is also collapsed
    #    into consensus tracks - ground called a footprint in at least a quarter, and
    #    in at least half, of the experiments. Both thresholds are kept and tested
    #    separately rather than one being chosen, because the answer differs between
    #    them and that difference is the result.
    fpw = os.path.join(HERE, "data", "footprints", "dnase_footprints_window.csv")
    if os.path.exists(fpw):
        dn = clip(pd.read_csv(fpw))
        for panel, label in (("T-cell", "T-cell"), ("K562", "K562 ENCODE")):
            g = dn[dn.panel == panel]
            if not len(g):
                continue
            nfile = g.file.nunique()
            for r in g.to_dict("records"):
                tr.append(dict(track=f"DNase footprint {label}, any", tf="(DNase)",
                               cell=r["biosample"], start0=int(r["start0"]),
                               end=int(r["end"]), source=f"ENCODE {r['file']}"))
            cov = np.zeros(W1 - W0, dtype=np.int32)
            for s, e in zip(g.start0.astype(int), g.end.astype(int)):
                cov[max(0, s - W0):max(0, e - W0)] += 1
            for frac in (0.25, 0.50):
                need = max(1, int(np.ceil(frac * nfile)))
                for s, e in blocks(cov >= need):
                    tr.append(dict(track=f"DNase footprint {label}, {int(frac*100)}%",
                                   tf="(DNase)", cell=f"{nfile} ENCODE experiments",
                                   start0=W0 + s, end=W0 + e,
                                   source=f"consensus of >= {need} of {nfile}"))

    tr = pd.DataFrame(tr)
    # narrow variants: a wide ChIP peak covers nearly every CpG in the window and
    # so cannot be told apart from "anywhere in the promoter"
    for src, name in (("ChIP-Atlas T-cell", "ChIP-Atlas T-cell centre"),
                      ("UniBind T-cell", "UniBind T-cell +/-25bp"),
                      ("UniBind K562", "UniBind K562 +/-25bp")):
        g = tr[tr.track == src]
        if len(g) == 0:
            continue
        half = 75 if src.startswith("ChIP") else 25
        n = narrow(g, half)
        n["track"] = name
        tr = pd.concat([tr, n], ignore_index=True)
    return tr


def footprint_panels():
    """How big each ENCODE DNase panel is, so the text can say so without being told."""
    fpw = os.path.join(HERE, "data", "footprints", "dnase_footprints_window.csv")
    if not os.path.exists(fpw):
        return {}
    dn = pd.read_csv(fpw)
    out = {}
    for panel, g in dn.groupby("panel"):
        out[panel] = dict(n_experiments=int(g.file.nunique()),
                          n_biosamples=int(g.biosample.nunique()),
                          n_footprints=int(len(g)),
                          median_width=int((g.end - g.start0).median()))
    return out


def blocks(mask):
    """(start, end) of every maximal run of True, as offsets into the window."""
    out, s = [], None
    for i, b in enumerate(mask):
        if b and s is None:
            s = i
        if not b and s is not None:
            out.append((s, i)); s = None
    if s is not None:
        out.append((s, len(mask)))
    return out


def narrow(df, half=75):
    """Peak centre +/- half: ChIP peaks are hundreds of bp wide, which localises a
    factor no better than the promoter itself. The centre is the best guess at
    where the protein actually sat."""
    c = ((df["start0"] + df["end"]) // 2).astype(int)
    out = df.copy()
    out["start0"] = np.maximum(c - half, W0)
    out["end"] = np.minimum(c + half, W1)
    return out


def covered(intervals, pos):
    """Boolean per CpG: is the C inside any interval."""
    hit = np.zeros(pos.size, bool)
    for a, b in intervals:
        hit |= (pos >= a) & (pos < b)
    return hit


def cover_array(intervals):
    """Per-base coverage of the window, so a circular shift is one index lookup."""
    L = W1 - W0
    cov = np.zeros(L, bool)
    for a, b in intervals:
        cov[max(a - W0, 0):max(b - W0, 0)] = True
    return cov


def enrich(score, pos, intervals, rng, keep=None, strata=None, n_perm=N_PERM):
    """Mean footprint score under the track minus outside it, against three nulls.

    circular shift   - slide the whole set of sites around the window. Keeps how
                       many sites there are and how wide they are, but moves them
                       off the promoter, so it asks "is this place special".
    label permutation- shuffle the scores across the CpGs in play. Asks "is this
                       set of CpGs special", position ignored.
    stratified       - shuffle the labels only within CpGs that match on how many
                       neighbours they have and how far they sit from the
                       CRISPRoff protospacer. Those two are the ways a site could
                       look protected without a protein: a lone CpG is compared
                       with distant flanks, and the editor writes most strongly
                       near its own target.
    """
    L = W1 - W0
    ok = np.isfinite(score) if keep is None else (np.isfinite(score) & keep)
    iv = [(int(a), int(b)) for a, b in intervals]
    cov = cover_array(iv)
    rel = (pos - W0).astype(int)
    hit = cov[rel] & ok
    out = (~cov[rel]) & ok
    if hit.sum() < 3 or out.sum() < 3:
        return None
    obs = score[hit].mean() - score[out].mean()

    # null 1: circular shift
    null_s = np.empty(n_perm)
    for i in range(n_perm):
        d = int(rng.integers(0, L))
        h = cov[(rel - d) % L] & ok
        o = ok & ~h
        null_s[i] = (score[h].mean() - score[o].mean()) if (h.sum() >= 3 and o.sum() >= 3) else np.nan

    # null 2: free label permutation
    idx = np.where(ok)[0]
    sv, hv = score[idx], hit[idx]
    null_p = np.empty(n_perm)
    for i in range(n_perm):
        q = rng.permutation(sv)
        null_p[i] = q[hv].mean() - q[~hv].mean()

    # null 3: permutation inside matched strata
    null_m = None
    if strata is not None:
        st = strata[idx]
        null_m = np.empty(n_perm)
        groups = [np.where(st == u)[0] for u in np.unique(st)]
        for i in range(n_perm):
            q = sv.copy()
            for g in groups:
                q[g] = sv[rng.permutation(g)]
            null_m[i] = q[hv].mean() - q[~hv].mean()

    def pval(null):
        if null is None:
            return None
        null = null[np.isfinite(null)]
        if null.size == 0:
            return None
        c = np.nanmean(null)
        return float((1 + np.sum(np.abs(null - c) >= abs(obs - c))) / (1 + null.size))

    return dict(n_cpg_under=int(hit.sum()), n_cpg_outside=int(out.sum()),
                mean_under=float(score[hit].mean()), mean_outside=float(score[out].mean()),
                diff=float(obs),
                p_circular_shift=pval(null_s), p_label_permutation=pval(null_p),
                p_stratified=pval(null_m),
                null_shift_mean=float(np.nanmean(null_s)), null_shift_sd=float(np.nanstd(null_s)))


def bh(p):
    p = np.asarray(p, float); n = p.size
    o = np.argsort(p); r = p[o] * n / (np.arange(n) + 1)
    r = np.minimum.accumulate(r[::-1])[::-1]
    q = np.empty(n); q[o] = np.minimum(r, 1.0)
    return q


# ----------------------------------------------------------------- hills

def hills(pos, frac, sigma=120.0, grid=5):
    """Smooth the per-CpG profile in bp and split it into hills and valleys.

    A hill is a run of the smoothed profile above its own window median; the
    crest is the highest CpG inside it. Smoothing is a Gaussian in base pairs,
    so CpG density does not set the scale.
    """
    x = np.arange(W0, W1 + 1, grid, dtype=float)
    w = np.exp(-0.5 * ((x[:, None] - pos[None, :]) / sigma) ** 2)
    sm = (w * frac[None, :]).sum(axis=1) / w.sum(axis=1)
    med = np.median(sm)
    above = sm > med
    runs, i = [], 0
    while i < above.size:
        if above[i]:
            j = i
            while j + 1 < above.size and above[j + 1]:
                j += 1
            runs.append((x[i], x[j] + grid))
            i = j + 1
        else:
            i += 1
    out = []
    for a, b in runs:
        m = (pos >= a) & (pos < b)
        if m.sum() == 0:
            continue
        k = np.where(m)[0][np.argmax(frac[m])]
        out.append(dict(start=float(a), end=float(b), crest_pos=int(pos[k]),
                        crest_cpg=int(k + 1), crest_frac=float(frac[k]),
                        mean_frac=float(frac[m].mean()), n_cpg=int(m.sum())))
    return x, sm, float(med), out


def aggregate_profile(values, pos, centres, half=400, step=50):
    """Mean of `values` against distance from the nearest TF site centre.

    The classic footprint plot: if a factor keeps a methyl group off the DNA it
    sits on, the curve dips towards zero at the centre and recovers outwards.
    """
    edges = np.arange(-half, half + step, step)
    if len(centres) == 0:
        return []
    d = pos[:, None] - np.asarray(centres, float)[None, :]
    near = d[np.arange(pos.size), np.argmin(np.abs(d), axis=1)]
    out = []
    for a, b in zip(edges[:-1], edges[1:]):
        m = (near >= a) & (near < b) & np.isfinite(values)
        out.append(dict(lo=float(a), hi=float(b), mid=float((a + b) / 2),
                        n=int(m.sum()),
                        mean=float(values[m].mean()) if m.sum() else None,
                        sem=float(values[m].std(ddof=1) / np.sqrt(m.sum()))
                             if m.sum() > 1 else None))
    return out


# ------------------------------------------------------------------- main

def main():
    rng = np.random.default_rng(SEED)
    pos = coords()
    posf = pos.astype(float)
    os.makedirs(OUTD, exist_ok=True)

    mats, files = {}, {}
    for name, pat in SAMPLES.items():
        files[name], mats[name] = load_matrix(pat)
        print(f"{name:14s} {mats[name].shape[0]:5d} reads  {files[name][:62]}", file=sys.stderr)

    island = (pos >= ISLAND[0]) & (pos < ISLAND[1])
    per = pd.DataFrame({"cpg_index": np.arange(1, 138), "pos_hg38": pos,
                        "dist_to_tss": pos - TSS, "in_island": island})
    for name in SAMPLES:
        per[f"frac_{name}"] = mats[name].mean(axis=0)
    per["delta_CRISPRoff_D6"] = per["frac_D6_CRISPRoff"] - per["frac_D6_unedited"]
    per["delta_CRISPRoff_D35"] = per["frac_D35_CRISPRoff"] - per["frac_D35_unedited"]

    # hills, per sample
    hl_all, smooth = {}, {}
    for name in SAMPLES:
        gx, gsm, gmed, hl = hills(pos, per[f"frac_{name}"].to_numpy())
        hl_all[name] = dict(threshold=gmed, hills=hl)
        smooth[name] = np.interp(posf, gx, gsm)
        per[f"smoothed_{name}"] = smooth[name]
    hid = np.full(137, -1)
    for n, h in enumerate(hl_all[PRIMARY]["hills"], 1):
        hid[(pos >= h["start"]) & (pos < h["end"])] = n
    per["hill_D6_unedited"] = hid

    # footprints, per sample
    fp_tab = {"cpg_index": per["cpg_index"], "pos_hg38": pos, "dist_to_tss": pos - TSS,
              "in_island": island}
    fpd, detect = {}, {}
    for name in SAMPLES:
        s_, lo, hi, nr, nmol = footprint_scores(mats[name], posf, rng)
        fpd[name] = s_
        fp_tab[f"fp_{name}"] = s_
        fp_tab[f"fp_lo_{name}"] = lo
        fp_tab[f"fp_hi_{name}"] = hi
        isl_meth = float(per[f"frac_{name}"][island].mean())
        out_meth = float(per[f"frac_{name}"][~island].mean())
        detect[name] = dict(
            partial_molecules=int(nmol), island_methylation=isl_meth,
            outside_methylation=out_meth,
            outside_fp_span=float(np.nanmax(s_[~island]) - np.nanmin(s_[~island])),
            measurable_outside=bool(out_meth >= 0.15 and nmol >= 100),
            # a footprint needs methylated flanks: with no methyl marks inside the
            # island there is nothing for a bound factor to keep off
            island_fp_span=float(np.nanmax(s_[island]) - np.nanmin(s_[island])),
            measurable=bool(isl_meth >= 0.15 and nmol >= 100))
        fp_tab[f"fp_sig_{name}"] = lo > 0
        print(f"{name:14s} molecules 10-90% meth: {nmol:5d}   island meth "
              f"{isl_meth:.3f}   footprint span in island "
              f"{detect[name]['island_fp_span']:.3f}"
              f"   {'measurable' if detect[name]['measurable'] else 'NOT measurable'}",
              file=sys.stderr)
    fp = pd.DataFrame(fp_tab)

    sites = load_tracks()
    sites.to_csv(f"{OUTD}/tcell_tf_sites.tsv", sep="\t", index=False)

    # strata for the matched null: how many neighbours a CpG has, and how far it
    # sits from the CRISPRoff protospacer
    d = np.abs(posf[:, None] - posf[None, :])
    n_nb = ((d <= NB_BP) & (d > 0)).sum(axis=1)
    d_proto = np.minimum(np.abs(pos - PROTO[0]), np.abs(pos - PROTO[1]))
    per["n_neighbours_200bp"] = n_nb
    per["dist_to_protospacer"] = d_proto

    def tert(v, m):
        q = np.quantile(v[m], [1/3, 2/3])
        return np.digitize(v, q)
    far_from_proto = d_proto > PROTO_PAD
    strata = tert(n_nb.astype(float), island) * 3 + tert(d_proto.astype(float), island)

    # enrichment: every sample x track x scope
    rows = []
    for name in SAMPLES:
        score = fpd[name]
        for track, g in sites.groupby("track"):
            iv = list(zip(g.start0.astype(int), g.end.astype(int)))
            for scope, keep in (("whole window", None),
                                ("CpG island only", island),
                                ("outside the island (natural methylation)", ~island),
                                ("island, away from the protospacer",
                                 island & far_from_proto)):
                r = enrich(score, posf, iv, rng, keep, strata=strata)
                if r is None:
                    continue
                r.update(sample=name, track=track, scope=scope, n_sites=len(g),
                         n_tf=g.tf.nunique(), measurable=detect[name]["measurable"])
                rows.append(r)
    en = pd.DataFrame(rows)
    for (sm_, sc_), g in en.groupby(["sample", "scope"]):
        en.loc[g.index, "q_shift_bh"] = bh(g["p_circular_shift"].to_numpy())
        en.loc[g.index, "q_perm_bh"] = bh(g["p_label_permutation"].to_numpy())
        en.loc[g.index, "q_strat_bh"] = bh(g["p_stratified"].fillna(1).to_numpy())
    en = en[["sample", "track", "scope", "measurable", "n_sites", "n_tf",
             "n_cpg_under", "n_cpg_outside", "mean_under", "mean_outside", "diff",
             "p_circular_shift", "q_shift_bh", "p_label_permutation", "q_perm_bh",
             "p_stratified", "q_strat_bh", "null_shift_mean", "null_shift_sd"]].sort_values(
             ["sample", "scope", "p_circular_shift"])

    # the same test on the methylation level itself, not the footprint: in the
    # unedited cells that is the only thing with any dynamic range
    rows = []
    for name in SAMPLES:
        val = per[f"frac_{name}"].to_numpy()
        for track, g in sites.groupby("track"):
            iv = list(zip(g.start0.astype(int), g.end.astype(int)))
            for scope, keep in (("whole window", None), ("CpG island only", island)):
                r = enrich(val, posf, iv, rng, keep)
                if r is None:
                    continue
                r.update(sample=name, track=track, scope=scope, n_sites=len(g),
                         n_tf=g.tf.nunique())
                rows.append(r)
    enm = pd.DataFrame(rows)
    for (sm_, sc_), g in enm.groupby(["sample", "scope"]):
        enm.loc[g.index, "q_shift_bh"] = bh(g["p_circular_shift"].to_numpy())
    enm = enm.sort_values(["sample", "scope", "p_circular_shift"])

    # aggregate profiles around site centres
    prof = {}
    for track in ("UniBind T-cell", "ChIP-Atlas T-cell centre", "UniBind K562",
                  "meSMiLE best site", "DNase footprint K562",
                  "DNase footprint T-cell, any", "DNase footprint T-cell, 25%",
                  "DNase footprint T-cell, 50%", "DNase footprint K562 ENCODE, any"):
        g = sites[sites.track == track]
        if len(g) == 0:
            continue
        ctr = ((g.start0 + g.end) // 2).to_numpy()
        prof[track] = {
            "centres": int(len(ctr)),
            "methylation": {n: aggregate_profile(per[f"frac_{n}"].to_numpy(), posf, ctr)
                            for n in SAMPLES},
            "footprint": {n: aggregate_profile(fpd[n], posf, ctr) for n in SAMPLES},
        }

    # per-factor, T-cell tracks
    pt = []
    for track in ("UniBind T-cell", "ChIP-Atlas T-cell centre"):
        g = sites[sites.track == track]
        for tf, gg in g.groupby("tf"):
            hit = covered(list(zip(gg.start0.astype(int), gg.end.astype(int))), posf)
            if hit.sum() < 3:
                continue
            row = dict(track=track, tf=tf, n_sites=len(gg), n_cpg=int(hit.sum()),
                       n_cpg_island=int((hit & island).sum()),
                       width_bp=int((gg.end - gg.start0).sum()),
                       cells=", ".join(sorted(set(gg.cell))[:3]))
            for n in SAMPLES:
                row[f"fp_{n}"] = float(np.nanmean(fpd[n][hit]))
                row[f"meth_{n}"] = float(per[f"frac_{n}"].to_numpy()[hit].mean())
            row["meth_gain_D6"] = row["meth_D6_CRISPRoff"] - row["meth_D6_unedited"]
            row["meth_gain_D35"] = row["meth_D35_CRISPRoff"] - row["meth_D35_unedited"]
            pt.append(row)
    pt = pd.DataFrame(pt).sort_values("fp_D6_CRISPRoff", ascending=False)

    per.to_csv(f"{OUTD}/tcell_per_cpg.tsv", sep="\t", index=False, float_format="%.6g")
    fp.to_csv(f"{OUTD}/tcell_footprints.tsv", sep="\t", index=False, float_format="%.6g")
    en.to_csv(f"{OUTD}/tcell_enrichment.tsv", sep="\t", index=False, float_format="%.6g")
    enm.to_csv(f"{OUTD}/tcell_enrichment_methylation.tsv", sep="\t", index=False,
               float_format="%.6g")
    pt.to_csv(f"{OUTD}/tcell_per_tf.tsv", sep="\t", index=False, float_format="%.6g")

    facts = dict(
        threshold=THRESHOLD, window=[W0, W1], tss=TSS, island=list(ISLAND),
        neighbourhood_bp=NB_BP, min_neighbours=MIN_NB,
        partial_range=[PART_LO, PART_HI], n_permutations=N_PERM, n_bootstrap=N_BOOT,
        primary=PRIMARY,
        samples={k: dict(file=files[k], reads=int(mats[k].shape[0]),
                         mean_meth=float(mats[k].mean()),
                         island_meth=float(per[f"frac_{k}"][island].mean()),
                         outside_meth=float(per[f"frac_{k}"][~island].mean()),
                         **detect[k]) for k in SAMPLES},
        hills=hl_all,
        footprint_panels=footprint_panels(),
        tracks={t: dict(sites=int(len(g)), tfs=int(g.tf.nunique()),
                        bp=int((g.end - g.start0).sum()),
                        median_width=int((g.end - g.start0).median()),
                        cpgs_covered=int(covered(list(zip(g.start0.astype(int),
                                                          g.end.astype(int))), posf).sum()),
                        cpgs_on_a_hill=int((covered(list(zip(g.start0.astype(int),
                                                             g.end.astype(int))), posf)
                                            & (hid > 0)).sum()),
                        tf_list=sorted(set(g.tf))[:80],
                        cells=sorted(set(g.cell))[:12])
                for t, g in sites.groupby("track")},
        protospacer=list(PROTO), protospacer_pad=PROTO_PAD,
        site_distance_to_protospacer={
            t: dict(median=float(np.median(np.abs(((g.start0 + g.end) / 2) - np.mean(PROTO)))),
                    within_300bp=int((np.abs(((g.start0 + g.end) / 2) - np.mean(PROTO)) <= 300).sum()),
                    n=int(len(g)))
            for t, g in sites.groupby("track")},
        enrichment_footprint=en.to_dict("records"),
        enrichment_methylation=enm.to_dict("records"),
        profiles=prof,
        top_footprints_CRISPRoff=fp.nlargest(10, "fp_D6_CRISPRoff")[
            ["cpg_index", "pos_hg38", "dist_to_tss", "fp_D6_CRISPRoff",
             "fp_lo_D6_CRISPRoff", "fp_hi_D6_CRISPRoff"]].to_dict("records"),
        per_tf=pt.to_dict("records"),
    )
    with open(f"{OUTD}/tcell_facts.json", "w") as fh:
        json.dump(facts, fh, indent=1, default=float)

    for name in (PRIMARY, "D6_CRISPRoff"):
        print(f"\n== hills, {name} ==", file=sys.stderr)
        for n, h in enumerate(hl_all[name]["hills"], 1):
            print(f"  hill {n}: {int(h['start'])}-{int(h['end'])} ({h['n_cpg']} CpG, "
                  f"crest CpG #{h['crest_cpg']} at {h['crest_pos'] - TSS:+d} bp, "
                  f"{h['crest_frac']:.0%})", file=sys.stderr)
    print("\n== footprint vs TF sites (measurable samples, island) ==", file=sys.stderr)
    m = en[(en.scope == "CpG island only") & en.measurable]
    print(m[["sample", "track", "n_cpg_under", "mean_under", "mean_outside", "diff",
             "p_circular_shift", "q_shift_bh", "p_stratified"]].to_string(index=False),
          file=sys.stderr)
    print("\n== footprint vs TF sites OUTSIDE the island (no editing needed) ==", file=sys.stderr)
    mo = en[en.scope == "outside the island (natural methylation)"]
    mo = mo[mo["sample"].isin(["D6_unedited", "D6_CRISPRoff"])]
    print(mo[["sample", "track", "n_cpg_under", "mean_under", "mean_outside", "diff",
              "p_circular_shift", "q_shift_bh", "p_stratified"]].to_string(index=False),
          file=sys.stderr)
    print("\n== same test with the protospacer neighbourhood dropped ==", file=sys.stderr)
    mp = en[(en.scope == "island, away from the protospacer") & en.measurable]
    print(mp[["sample", "track", "n_cpg_under", "diff", "p_circular_shift",
              "p_stratified"]].to_string(index=False), file=sys.stderr)
    print("\n== methylation level vs TF sites, D6 unedited, island ==", file=sys.stderr)
    mm = enm[(enm["sample"] == "D6_unedited") & (enm.scope == "CpG island only")]
    print(mm[["track", "n_cpg_under", "mean_under", "mean_outside", "diff",
              "p_circular_shift", "q_shift_bh"]].to_string(index=False), file=sys.stderr)
    print("\n== deepest footprints under a T-cell factor (CRISPRoff D6) ==", file=sys.stderr)
    print(pt.head(12)[["track", "tf", "n_cpg", "fp_D6_CRISPRoff", "meth_D6_unedited",
                       "meth_D6_CRISPRoff", "meth_gain_D6", "cells"]].to_string(index=False),
          file=sys.stderr)


if __name__ == "__main__":
    main()
