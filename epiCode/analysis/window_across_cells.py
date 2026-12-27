#!/usr/bin/env python3
"""Is the 31 bp window the part of this region that differs between cell types?

The manuscript already treats the 31 bp window at chr1:207,320,867-207,320,897
(TSS -811 to -781) as a landmark: it carries CpG 24, the (GC)9 length
polymorphism, SP1's only CpG-bearing motif in the region and one of the two
GTEx eQTLs that destroy a CpG. What it has never been asked is whether that
window behaves differently from the rest of the region ACROSS cell types.

Three questions, each answered from a file already in the project:

  1. Across the 42 ENCODE biosamples that have WGBS and RNA-seq from the same
     biosample, how much does the window vary compared with the CpG island and
     with the rest of the region, and does its methylation track CD55?
  2. In four WGBS samples read at base resolution from bedMethyl, what is the
     window's beta, and how does it compare with the island beside it?
  3. Our own Jurkat nanopore run over the same CpGs, as a fourth chemistry.

The point of (1) is that (2) and (3) rest on one sample per cell type and a
handful of reads. If the window really is the variable part, 42 biosamples
should say so too; if they do not, the four-sample picture is an anecdote and
the manuscript must say that instead.

Writes figures/facts_window_across_cells.json.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy import stats

HERE = Path(__file__).resolve().parent
OUT = HERE / "figures" / "facts_window_across_cells.json"
MO = Path("/home/michalula/code/cd55-multiomics")
REGCFG = MO.parent / "ml_models/ml_epiCD55_model/config.yaml"

TSS = 207_321_678
WINDOW = (207_320_867, 207_320_897)          # the 31 bp window, TSS -811 to -781
ISLAND = (207_321_199, 207_322_019)          # UCSC CpG island
PROTO = (207_321_713, 207_321_732)           # CRISPRoff protospacer, +35 to +54


def r(x, n=4):
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return None
    return round(float(x), n)


def across_biosamples() -> dict:
    """The 42 paired ENCODE biosamples, per CpG, split into the three regions."""
    cfg = yaml.safe_load(open(REGCFG))
    M = pd.read_parquet(cfg["paths"]["matrix"])
    pos = pd.read_parquet(MO / "data/encode/encode_roi_exact.parquet").columns.astype(int).to_numpy()
    cpg = [f"cpg_{i:03d}" for i in range(1, len(pos) + 1)]
    assert len(pos) == 137 and set(cpg) <= set(M.columns), (len(pos), len(set(cpg) & set(M.columns)))

    inw = (pos >= WINDOW[0]) & (pos <= WINDOW[1])
    ini = (pos >= ISLAND[0]) & (pos < ISLAND[1])
    rest = ~inw & ~ini
    reg = {"window": inw, "island": ini, "rest": rest}

    V = M[cpg].astype(float).to_numpy()
    bio = M["biosample_term"].to_numpy()
    # Expression must be CD55 relative to the always-on genes, not raw TPM: these
    # libraries are polyA and total-RNA, the median TPM of the housekeeping genes
    # differs many-fold between them, and CD55 TPM follows it. This is the same
    # target regdata.py uses, and the paper states it as a method, so taking the
    # tpm column straight out of the per-biosample table would contradict it.
    S = pd.read_csv(MO / "data/samedonor/samples.csv").set_index("biosample_term")
    T = pd.read_parquet(MO / "data/samedonor/expression_tpm.parquet")
    hk = [v["gene_id"] for v in
          json.loads((MO / "data/samedonor/reference_genes.json").read_text()).values()]
    S["hk_tpm"] = T.loc[hk].median().reindex(S.index).astype(float)
    S["rel"] = np.log2((S.cd55_tpm + 0.5) / (S.hk_tpm + 0.5))
    expr = np.array([S["rel"].get(b, np.nan) for b in bio], float)
    raw = pd.read_csv(MO / "data/structure/regulation_by_biosample.csv").set_index("cell")["tpm"]
    rawv = np.array([raw.get(b, np.nan) for b in bio], float)

    out = {"n_biosamples": int(len(M)), "n_cpg": int(len(pos)),
           "n_cpg_window": int(inw.sum()), "n_cpg_island": int(ini.sum()),
           "n_cpg_rest": int(rest.sum()), "regions": {}}
    means = {}
    for name, m in reg.items():
        v = np.nanmean(V[:, m], axis=1)
        means[name] = v
        ok = np.isfinite(v) & np.isfinite(expr)
        rho, p = stats.spearmanr(v[ok], expr[ok])
        out["regions"][name] = {
            "mean": r(np.nanmean(v)), "sd": r(np.nanstd(v, ddof=1)),
            "min": r(np.nanmin(v)), "max": r(np.nanmax(v)),
            "iqr": r(np.nanpercentile(v, 75) - np.nanpercentile(v, 25)),
            "rho_vs_tpm": r(rho, 3), "p_vs_tpm": r(p, 5), "n_vs_tpm": int(ok.sum()),
        }
    # where the named cell lines sit, by rank among the 42
    w = means["window"]
    order = np.argsort(w)                    # ascending
    rank = {b: int(np.where(order == i)[0][0]) + 1 for i, b in enumerate(bio)}
    out["by_cell"] = {b: {"window": r(means["window"][i]), "island": r(means["island"][i]),
                          "rest": r(means["rest"][i]), "rank_window": rank[b],
                          "rel": r(expr[i], 2), "raw_tpm": r(rawv[i], 2)}
                      for i, b in enumerate(bio)}
    # where each cell sits on expression too, lowest first, so a claim about the
    # top of the window list can say how low those cells actually are
    erank = {b: int(k) + 1 for k, b in
             enumerate(np.array(bio)[np.argsort(np.where(np.isfinite(expr), expr, np.inf))])}
    out["top_window"] = [{"cell": str(bio[i]), "window": r(w[i]), "rel": r(expr[i], 2),
                          "raw_tpm": r(rawv[i], 2), "expr_rank_low_first": erank[bio[i]]}
                         for i in order[::-1][:5]]
    out["n_expr_ranked"] = int(np.isfinite(expr).sum())
    # the raw-TPM answer too, because it is the one an earlier pass reported and
    # it is materially different: keeping both on record stops it coming back
    for name, m in reg.items():
        v = means[name]
        ok = np.isfinite(v) & np.isfinite(rawv)
        rho, p = stats.spearmanr(v[ok], rawv[ok])
        out["regions"][name]["rho_vs_raw_tpm"] = r(rho, 3)
        out["regions"][name]["p_vs_raw_tpm"] = r(p, 5)
    out["expression_target"] = "log2((CD55 TPM + 0.5) / (median housekeeping TPM + 0.5))"
    # Coverage, because the window sits inside a (GC)9 repeat where short reads
    # map badly: sampling noise alone would inflate its spread without meaning
    # anything. Compare the spread we see against the spread binomial noise
    # would produce at the coverage we actually have.
    C = M[[f"cov_{i:03d}" for i in range(1, len(pos) + 1)]].astype(float).to_numpy()
    for name, m in reg.items():
        out["regions"][name]["median_cov"] = r(float(np.nanmedian(C[:, m])), 1)
        out["regions"][name]["min_cov"] = r(float(np.nanmin(C[:, m])), 1)
    pw = means["window"]
    nw = np.nanmean(C[:, inw], axis=1) * inw.sum()      # effective reads behind each mean
    noise_sd = float(np.sqrt(np.nanmean(pw * (1 - pw) / np.maximum(nw, 1))))
    out["noise_check"] = {
        "observed_sd": r(float(np.nanstd(pw, ddof=1))),
        "binomial_sd_at_this_coverage": r(noise_sd),
        "ratio": r(float(np.nanstd(pw, ddof=1)) / noise_sd, 2),
        "note": "observed spread divided by the spread sampling noise alone would give",
    }

    # HepG2 is the single largest value; the result must not be only HepG2
    keep = np.array([b != "HepG2" for b in bio])
    ok = keep & np.isfinite(pw) & np.isfinite(expr)
    rho, pv = stats.spearmanr(pw[ok], expr[ok])
    out["without_hepg2"] = {"rho": r(rho, 3), "p": r(pv, 4), "n": int(ok.sum())}
    deep = np.isfinite(pw) & np.isfinite(expr) & (np.nanmean(C[:, inw], axis=1) >= 10)
    rho, pv = stats.spearmanr(pw[deep], expr[deep])
    out["coverage_at_least_10"] = {"rho": r(rho, 3), "p": r(pv, 4), "n": int(deep.sum())}

    # is the window more variable than an equally sized set drawn from the rest?
    rng = np.random.default_rng(0)
    idx = np.where(rest)[0]
    draws = [np.nanstd(np.nanmean(V[:, rng.choice(idx, inw.sum(), replace=False)], axis=1), ddof=1)
             for _ in range(10_000)]
    out["sd_window_vs_random_rest"] = {
        "sd_window": r(np.nanstd(means["window"], ddof=1)),
        "median_sd_random": r(float(np.median(draws))),
        "p_empirical": r(float((np.array(draws) >= np.nanstd(means["window"], ddof=1)).mean()), 4),
        "n_draws": 10_000,
    }
    return out


def four_wgbs_and_jurkat() -> dict:
    """The base-resolution check: four ENCODE WGBS samples and our Jurkat run."""
    f = MO / "data/jurkat/jurkat_vs_wgbs.csv"
    if not f.exists():
        return {"available": False}
    d = pd.read_csv(f).drop_duplicates(subset=["cell"])
    bed = pd.read_csv(MO / "data/jurkat/jurkat_megalodon_roi.bed", sep="\t", header=None)
    # modkit bedMethyl: chrom start end code score strand ... then a space-joined tail.
    # The run is aligned to CHM13 v2.0, so lift it before cutting: hg38 = T2T +
    # 734,704 for this locus, the offset that lands exactly 137 CpGs in the ROI.
    # The pileup also runs past the region at both ends, and quoting a median
    # coverage over those extra CpGs would not be the 137 the paper reports.
    bed["hg38"] = bed[1] + 734_704
    bed = bed[(bed.hg38 >= 207_318_092) & (bed.hg38 <= 207_324_452)]
    cov = bed[4].astype(float).to_numpy()
    out = {"available": True,
           "wgbs": [{"cell": q["cell"], "window_beta": r(q["window_beta"]),
                     "window_cov": int(q["window_cov"]), "island_beta": r(q["island_beta"]),
                     "island_cov": int(q["island_cov"]),
                     "pearson_vs_jurkat": r(q["pearson_vs_jurkat"], 3),
                     "median_abs_diff": r(q["median_abs_diff"], 3),
                     "n_diff_over_0_3": int(q["n_diff_over_0.3"])}
                    for q in d.to_dict("records")],
           "n_matched_cpg": int(d.matched_cpg.iloc[0]),
           "jurkat_median_cov": r(float(np.median(cov)), 0),
           "jurkat_n_cpg": int(len(bed)),
           "jurkat_coords": "aligned to CHM13 v2.0; hg38 = T2T + 734,704 here"}
    # the same three regions, measured on our own reads
    beta = bed[10].astype(float).to_numpy() / 100.0      # modkit column 11 is percent modified
    for name, (lo, hi) in (("roi", (207_318_092, 207_324_452)), ("island", ISLAND),
                           ("window", WINDOW)):
        m = (bed.hg38 >= lo) & (bed.hg38 <= hi)
        out[f"jurkat_{name}_beta"] = r(float(np.average(beta[m], weights=cov[m])))
        # the unweighted per-CpG mean too: where the two disagree, the deep and
        # the shallow CpGs of that region are saying different things
        out[f"jurkat_{name}_beta_unweighted"] = r(float(np.mean(beta[m])))
        out[f"jurkat_{name}_cov"] = r(float(np.median(cov[m])), 0)
        out[f"jurkat_{name}_n"] = int(m.sum())
    out["wgbs_window_range"] = [r(d.window_beta.min()), r(d.window_beta.max())]
    out["wgbs_island_range"] = [r(d.island_beta.min()), r(d.island_beta.max())]
    out["wgbs_cov_range"] = [int(d.window_cov.min()), int(d.window_cov.max())]
    return out


#: The two elements the scan cannot separate.  Which of them ranks first depends on how
#: expression is measured, so neither may be addressed as "the best element": the facts below
#: are pinned to the accession, and the rank is a field like any other.
EL_CORR = "EH38E1416949"    # -2.46 kb, first once expression is housekeeping-relative
EL_SUPP = "EH38E1416937"    # -10.46 kb, first on raw TPM, and the one the other assays support


def element_dossier(ccre: str) -> dict:
    """Everything the regulation stage knows about one cCRE, found by accession.

    Reading `best_element` instead is how the earlier version of this file came to carry
    -10.46 kb's contact, occupancy and rE2G numbers under a heading that the next run would
    silently repoint at a different element.  Ask for the element by name.
    """
    f = MO / "data/structure/regulation.json"
    if not f.exists():
        return {"available": False}
    g = json.loads(f.read_text())
    # How many factors were assayed in each cell at all: 127 against 3 means nothing without it.
    assayed = {c: v["assayed"] for c, v in g["occupancy"].items()}
    if g["best_element"]["ccre"] == ccre:
        b, e, occ = g["best_element"], g["re2g_check"], {c: v["at_best_element"] for c, v in g["occupancy"].items()}
        d3, acc = g["element_3d"], (g.get("accessibility") or {}).get("vs_expression")
    elif (g.get("runner_up") or {}).get("ccre") == ccre:
        u = g["runner_up"]
        b, e, occ = u, u["re2g_check"], u["occupancy"]
        d3, acc = u["element_3d"], u.get("accessibility_vs_expression")
    else:
        return {"available": False, "ccre": ccre}
    return {"available": True, "ccre": b["ccre"], "type": b["type"],
            "start": b["start"], "end": b["end"], "rel_tss_kb": b["rel_tss_kb"],
            "rho": r(b["rho"], 3), "p": b["p"],
            # Both corrections, because the two write-ups were quoting different ones.
            "bonferroni_p": r(b["bonferroni_p"], 5),
            "bonferroni_p_varying": r(b["bonferroni_p_varying"], 5),
            "partial_rho": r(b["partial_rho"], 3), "partial_p": r(b.get("partial_p"), 5),
            "n_active_h3k27ac": b["n_active"],
            "n_elements_tested": g["elements_tested"], "n_elements_varying": g["elements_varying"],
            "rank_rel": 1 + [q["ccre"] for q in g["elements"]].index(ccre),
            "h3k27ac": {c: b[c] for c in ("K562", "HepG2", "GM12878", "HeLa-S3", "pancreas") if c in b},
            "re2g": {"n_biosamples_with_a_cd55_link": e["n_biosamples_with_a_cd55_link"],
                     "n_linking_the_element": e["n_linking_the_element"],
                     "n_where_it_ranks_first": e["n_where_it_ranks_first"],
                     "median_rank": e["median_rank"], "best_rank": e["best_rank"],
                     "k562_rank": (e["per_cell"].get("K562") or {}).get("rank"),
                     "hepg2_link": e["per_cell"].get("HepG2") is not None,
                     "gm12878_link": e["per_cell"].get("GM12878") is not None},
            "occupancy": {c: occ[c] for c in ("K562", "HepG2", "GM12878", "HeLa-S3") if c in occ},
            "factors_assayed": {c: assayed[c] for c in ("K562", "HepG2", "GM12878", "HeLa-S3") if c in assayed},
            "accessibility_vs_expression": acc,
            "three_d": {c: v for c, v in (d3 or {}).items() if c in ("K562", "HepG2", "GM12878")}}


def h3k27ac_elements() -> dict:
    """Rank every cCRE in the neighbourhood twice: on raw TPM and on the measure
    this paper actually uses. The element the earlier pass named first was first
    on raw TPM only, and that has to be on record rather than quietly corrected."""
    A = pd.read_csv(MO / "data/structure/regulation_h3k27ac_ccre.csv").set_index("cell")
    S = pd.read_csv(MO / "data/samedonor/samples.csv").set_index("biosample_term")
    T = pd.read_parquet(MO / "data/samedonor/expression_tpm.parquet")
    hk = [v["gene_id"] for v in
          json.loads((MO / "data/samedonor/reference_genes.json").read_text()).values()]
    S["hk_tpm"] = T.loc[hk].median().reindex(S.index).astype(float)
    rel = np.log2((S.cd55_tpm + 0.5) / (S.hk_tpm + 0.5)).reindex(A.index)
    raw = pd.read_csv(MO / "data/structure/regulation_by_biosample.csv"
                      ).set_index("cell")["tpm"].reindex(A.index)
    pos = {e["ccre"]: e for e in
           json.loads((MO / "data/structure/regulation.json").read_text())["elements"]}
    ok = rel.notna().to_numpy()
    rows = []
    for c in A.columns:
        v = A[c].to_numpy(float)
        if np.nanstd(v[ok]) == 0:
            continue                      # no variation: no correlation to have
        r1, p1 = stats.spearmanr(v[ok], rel[ok])
        r2, p2 = stats.spearmanr(v[ok], raw[ok])
        rows.append(dict(ccre=c, rho_rel=r1, p_rel=p1, rho_raw=r2, p_raw=p2,
                         n_active=int(np.nansum(v)),
                         rel_tss_kb=pos.get(c, {}).get("rel_tss_kb"),
                         type=pos.get(c, {}).get("type"),
                         start=pos.get(c, {}).get("start"), end=pos.get(c, {}).get("end")))
    d = pd.DataFrame(rows).sort_values("rho_rel", ascending=False).reset_index(drop=True)
    d["bonferroni_rel"] = (d.p_rel * len(d)).clip(upper=1)
    d["rank_rel"] = np.arange(1, len(d) + 1)
    d["rank_raw"] = d.rho_raw.rank(ascending=False).astype(int)
    # The same rank inside the family the regulation stage actually tests, so that the rank and the
    # corrected p quoted beside it are never counted over different sets of elements.
    tested = {e["ccre"] for e in json.loads((MO / "data/structure/regulation.json").read_text())["elements"]}
    t = d[d.ccre.isin(tested)].copy()
    t["rank_raw_tested"] = t.rho_raw.rank(ascending=False).astype(int)
    t["rank_rel_tested"] = t.rho_rel.rank(ascending=False).astype(int)
    d = d.merge(t[["ccre", "rank_raw_tested", "rank_rel_tested"]], on="ccre", how="left")
    keep = ["ccre", "rel_tss_kb", "type", "n_active", "rho_rel", "p_rel", "bonferroni_rel",
            "rank_rel", "rho_raw", "p_raw", "rank_raw",
            "rank_rel_tested", "rank_raw_tested", "start", "end"]
    out = {"n_biosamples": int(ok.sum()), "n_elements_with_variation": int(len(d)),
           "top5_rel": [{k: (r(v, 5) if isinstance(v, float) else v) for k, v in q.items()}
                        for q in d[keep].head(5).to_dict("records")]}
    for c in ("EH38E1416937", "EH38E1416949"):
        q = d[d.ccre == c]
        if len(q):
            out[c] = {k: (r(v, 5) if isinstance(v, float) else v)
                      for k, v in q[keep].iloc[0].to_dict().items()}
    return out


def main():
    facts = {"window_bp": list(WINDOW), "window_tss": [WINDOW[0] - TSS, WINDOW[1] - TSS],
             "island_bp": list(ISLAND), "protospacer_tss": [PROTO[0] - TSS, PROTO[1] - TSS],
             "across_biosamples": across_biosamples(),
             "base_resolution": four_wgbs_and_jurkat(),
             # Pinned by accession, both of them, so no sentence can inherit the wrong
             # element's contact or occupancy when the ranking moves again.
             "top_pair": json.loads((MO / "data/structure/regulation.json").read_text())["top_pair"],
             "distal_element": element_dossier(EL_SUPP),
             "element_first_on_rel": element_dossier(EL_CORR),
             "element_first_on_raw_tpm": element_dossier(EL_SUPP),
             "h3k27ac_elements": h3k27ac_elements()}
    # The two repositories correct the same test for multiplicity; if they ever stop agreeing
    # on how many elements that is, say so here rather than in two different p values.
    for tag, key in (("first on rel", "element_first_on_rel"), ("first on raw TPM", "element_first_on_raw_tpm")):
        d = facts[key]
        if not d.get("available"):
            print(f"  !! {tag}: {d.get('ccre')} is in neither slot of regulation.json")
            continue
        q = [e for e in facts["h3k27ac_elements"]["top5_rel"] if e["ccre"] == d["ccre"]]
        if q and abs(q[0]["bonferroni_rel"] - d["bonferroni_p_varying"]) > 5e-5:
            print(f"  !! {tag}: Bonferroni disagrees, {q[0]['bonferroni_rel']} here vs "
                  f"{d['bonferroni_p_varying']} in the regulation stage")
    if facts["h3k27ac_elements"]["n_elements_with_variation"] != facts["distal_element"].get("n_elements_varying"):
        print("  !! the two repositories disagree on how many elements vary at all")
    OUT.write_text(json.dumps(facts, indent=1), encoding="utf-8")
    a = facts["across_biosamples"]
    print(f"wrote {OUT}")
    for k, v in a["regions"].items():
        print(f"  {k:7s} mean {v['mean']:.3f}  sd {v['sd']:.3f}  "
              f"rho vs TPM {v['rho_vs_tpm']:+.3f} (p {v['p_vs_tpm']})")
    print("  sd test:", a["sd_window_vs_random_rest"])
    print("  top window:", a["top_window"])


if __name__ == "__main__":
    main()
