#!/usr/bin/env python3
"""Invariants of the published tables in results/ and data/.

These are the claims the site page makes. If a change to the pipeline quietly
breaks one of them, the page would still build and still look fine, so they are
asserted here rather than left to be noticed by eye.
"""
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, mannwhitneyu

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "..", "results")
D = os.path.join(HERE, "..", "data")
PLUS = ["methyl plus", "weak methyl plus"]
MINUS = ["methyl minus", "weak methyl minus"]

failures = []


def check(label, ok, detail=""):
    print(f"{'PASS' if ok else 'FAIL'}  {label}" + (f"  — {detail}" if detail else ""))
    if not ok:
        failures.append(label)


def main():
    # ---- the control: matrices vs the paper's own classes ----
    val = pd.read_csv(f"{R}/library_validation.tsv", sep="\t").dropna(subset=["classification"])
    pos = val[val.classification.isin(PLUS)].log2fc_mLib_vs_uLib
    neg = val[val.classification.isin(MINUS)].log2fc_mLib_vs_uLib
    auc = mannwhitneyu(pos, neg, alternative="two-sided")[0] / (len(pos) * len(neg))
    check("methyl-plus and methyl-minus are perfectly separated (AUC = 1)",
          auc == 1.0, f"AUC = {auc:.3f}, n = {len(pos)}/{len(neg)}")
    check("every methyl-plus matrix prefers methylated DNA", (pos > 0).all(),
          f"min = {pos.min():+.3f}")
    check("every methyl-minus matrix avoids methylated DNA", (neg < 0).all(),
          f"max = {neg.max():+.3f}")
    ordinal = {"methyl minus": -2, "weak methyl minus": -1, "little effect": 0,
               "no CG": 0, "weak methyl plus": 1, "methyl plus": 2}
    ok = val[val.classification.isin(ordinal)]
    rho = spearmanr(ok.log2fc_mLib_vs_uLib, ok.classification.map(ordinal))[0]
    check("rank agreement with the paper's classes stays high", rho > 0.80,
          f"Spearman rho = {rho:+.3f}, n = {len(ok)}")
    check("the controls land where the paper puts them",
          float(val.loc[val.tf == "MBD1", "log2fc_mLib_vs_uLib"].iloc[0]) > 0 and
          float(val.loc[val.tf == "CXXC4", "log2fc_mLib_vs_uLib"].iloc[0]) < 0,
          "MBD1 > 0 and CXXC4 < 0")

    # ---- the CD55 candidate table ----
    cand = pd.read_csv(f"{R}/cd55_candidates.tsv", sep="\t")
    check("every methylation-aware matrix is scored at CD55", len(cand) == 43,
          f"{len(cand)} rows")
    check("no missing predictions", cand.log2fc_HIGH_vs_LOW.notna().all())
    check("every row carries a class label", cand.classification.notna().all())
    gains = cand.nlargest(6, "log2fc_HIGH_vs_LOW")
    check("the six largest predicted gains are all methylation-preferring",
          gains.classification.isin(PLUS + ["putative Z-DNA binder (ZHX2)"]).all(),
          ", ".join(gains.tf))
    check("no predicted gain comes from a methyl-minus matrix",
          not (cand[cand.classification.isin(MINUS)].log2fc_HIGH_vs_LOW > 0).any())
    check("sites lie inside the scanned window",
          bool((cand.start_hg38 >= 207318092).all() and (cand.end_hg38 <= 207324450).all()))
    n_sig = int((cand.emp_p_vs_dinuc_shuffle < 0.05).sum())
    check("the window holds no strong site for this panel, as reported", n_sig <= 2,
          f"{n_sig}/43 beat the shuffled background at p < 0.05")

    # ---- our methylation measurement ----
    cpg = pd.read_csv(f"{R}/per_cpg_methylation.tsv", sep="\t")
    check("all 137 padded CpG positions are present", len(cpg) == 137)
    check("CD55-HIGH is hypermethylated relative to CD55-LOW",
          cpg.frac_HIGH.mean() > cpg.frac_LOW.mean(),
          f"{cpg.frac_HIGH.mean():.3f} vs {cpg.frac_LOW.mean():.3f}")
    # the published tables must come from one methylation-call cutoff, never from
    # the two pooled: pooling counts every molecule twice. mC0.7 gives these means,
    # mC0.995 gives 0.092 / 0.294, and pooling would give 0.129 / 0.399.
    check("the tables are built from a single threshold, mC0.7",
          abs(cpg.frac_LOW.mean() - 0.165) < 0.002 and
          abs(cpg.frac_HIGH.mean() - 0.504) < 0.002,
          f"LOW {cpg.frac_LOW.mean():.3f}, HIGH {cpg.frac_HIGH.mean():.3f} "
          f"(pooled would be 0.129 / 0.399)")
    c78 = cpg[cpg.cpg_index == 78].iloc[0]
    check("CpG #78 sits at +58 bp from the TSS", int(c78.dist_to_tss) == 58,
          f"{int(c78.dist_to_tss)} bp")
    # the page claims CpG #78 sits inside the measured peak, not that it is the
    # single maximum: it ranks third of 137, behind #82 and #79 from the same cluster
    rank78 = int((cpg.delta_HIGH_minus_LOW > c78.delta_HIGH_minus_LOW).sum()) + 1
    check("CpG #78 is among the very largest LOW-vs-HIGH differences", rank78 <= 5,
          f"rank {rank78} of {len(cpg)}, delta = {c78.delta_HIGH_minus_LOW:+.3f}")
    peak = cpg[cpg.cpg_index.between(78, 83)]
    check("the top differences all fall in the #78-83 cluster the K562 page found",
          set(cpg.nlargest(5, "delta_HIGH_minus_LOW").cpg_index) <= set(peak.cpg_index),
          ", ".join(f"#{i}" for i in cpg.nlargest(5, "delta_HIGH_minus_LOW").cpg_index))

    # ---- per-CpG attribution ----
    pc = pd.read_csv(f"{R}/per_cpg_tf_ddg.tsv", sep="\t")
    top = pc.loc[pc.ddg_contrib_LOW_to_HIGH.abs().idxmax()]
    check("the largest predicted per-CpG contribution falls on CpG #78",
          int(top.cpg_index) == 78, f"{top.tf}, contribution {top.ddg_contrib_LOW_to_HIGH:+.3f}")
    recomputed = pc.ddg_meth * pc.delta_HIGH_minus_LOW
    check("contribution equals ddG times the measured methylation change",
          bool(np.allclose(recomputed, pc.ddg_contrib_LOW_to_HIGH, atol=5e-4)))

    # ---- the ENCODE cross-reference ----
    cls = pd.read_csv(f"{D}/mesmile_classification.tsv", sep="\t")
    enc = json.load(open(f"{D}/encode_cd55_window.json"))
    encode_tfs = {t["factor"] for t in enc["confirmed_tfs"]} | \
                 {t["factor"] if isinstance(t, dict) else t for t in enc["not_k562_tfs"]} | \
                 {t if isinstance(t, str) else t["factor"] for t in enc["absent_tfs"]}
    check("the panel and the ENCODE factors at this locus do not overlap",
          not (set(cls.tf) & encode_tfs), str(sorted(set(cls.tf) & encode_tfs)))
    check("the classification table holds all 48 factors with a binding model",
          len(cls) == 48, f"{len(cls)} rows")
    counts = cls.classification.value_counts()
    check("the class counts reconcile the paper's 14 and 13",
          counts.get("methyl plus", 0) + counts.get("weak methyl plus", 0) == 14 and
          counts.get("methyl minus", 0) + counts.get("weak methyl minus", 0) == 13,
          "6+8 = 14 plus, 7+6 = 13 minus")

    # ---- the benchmark ----
    bench = pd.read_csv(f"{D}/benchmark/probes.tsv", sep="\t")
    fa, name = {}, None
    for line in open(f"{D}/benchmark/probes.fa"):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:]
        elif name:
            fa[name] = fa.get(name, "") + line
    check("every probe row has a sequence", set(bench.probe_id) == set(fa),
          f"{len(bench)} rows, {len(fa)} sequences")
    bad_len = [p for p in bench.itertuples() if len(fa[p.probe_id]) != p.probe_length]
    check("declared probe lengths match the sequences", not bad_len)
    bad_site = [p for p in bench.itertuples()
                if fa[p.probe_id][p.site_offset:p.site_offset + len(p.site_seq)] != p.site_seq]
    check("the site really sits at the declared offset", not bad_site)
    bad_mask = []
    for p in bench.itertuples():
        s = fa[p.probe_id]
        for off in map(int, str(p.methylated_c_offsets).split(",")):
            if not (0 <= off < len(s) - 1) or s[off:off + 2] != "CG":
                bad_mask.append((p.probe_id, off))
    check("every methylated offset points at a real CpG", not bad_mask, str(bad_mask[:3]))
    check("the expected sign matches the expected ddG",
          bool((np.sign(bench.expected_ddg_meth_minus_unmeth) == bench.expected_sign).all()))
    check("replicates of one matrix share one expected value",
          bench.groupby("motif").expected_ddg_meth_minus_unmeth.nunique().max() == 1)

    # ---- the model the page recomputes from ----
    js = open(f"{HERE}/../site/data/mesmile_model.js", encoding="utf-8").read()
    model = json.loads(js[js.index("{"):js.rstrip().rstrip(";").rindex("}") + 1])
    check("the model export carries every motif and measured CpG",
          len(model["motifs"]) == len(cand) and len(model["cpgs"]) == 136,
          f'{len(model["motifs"])} motifs, {len(model["cpgs"])} CpGs')
    check("it uses the same window as the rest of the site",
          model["window"]["start"] == 207318092 and model["window"]["end"] == 207324450 and
          model["window"]["tss"] == 207321678)
    check("it carries the reference occupancies the page checks itself against",
          all(set(m["expect"]) == {"unmeth", "low", "high", "full"} for m in model["motifs"]))
    check("it carries the validation row for every motif",
          len(model["validation"]) == len(cand))

    # ---- the corrected ENCODE overlap ----
    ov = json.load(open(f"{D}/encode_panel_overlap.json"))
    names = [v["tf"] for v in ov["panel_factors_with_peaks"]]
    check("seven panel factors have a real peak in the window",
          len(names) == 7, ", ".join(names))
    check("ZNF395 is among them, in more than one catalogue",
          "ZNF395" in names and
          len(next(v for v in ov["panel_factors_with_peaks"] if v["tf"] == "ZNF395")["catalogues"]) >= 2)
    check("every factor with a peak is in the panel", set(names) <= set(cls.tf))
    check("the overlap is reported against the full catalogue, not the narrow list",
          ov["counts"]["factors_with_peak_in_window"] > 300,
          f'{ov["counts"]["factors_with_peak_in_window"]} factors bind the window')

    # ---- T cells: hills, footprints and where the factors sit ----
    tc = json.load(open(f"{R}/tcell_facts.json"))
    tsm, ttr = tc["samples"], tc["tracks"]
    tper = pd.read_csv(f"{R}/tcell_per_cpg.tsv", sep="\t")
    ten = pd.read_csv(f"{R}/tcell_enrichment.tsv", sep="\t")

    check("all four T-cell libraries were read, and the day-6 ones are the deep ones",
          sorted(tsm) == ["D35_CRISPRoff", "D35_unedited", "D6_CRISPRoff", "D6_unedited"]
          and tsm["D6_unedited"]["reads"] > 1000 and tsm["D6_CRISPRoff"]["reads"] > 2000,
          ", ".join(f"{k} {v['reads']}" for k, v in sorted(tsm.items())))
    check("in unedited T cells the island is an order of magnitude below its flanks",
          all(tsm[k]["island_meth"] < 0.05 < 0.3 < tsm[k]["outside_meth"]
              for k in ("D6_unedited", "D35_unedited")),
          f"D6 {tsm['D6_unedited']['island_meth']:.3f} vs "
          f"{tsm['D6_unedited']['outside_meth']:.3f}")
    check("CRISPRoff puts methylation into the island in both time points",
          all(tsm[k]["island_meth"] > 0.3 for k in ("D6_CRISPRoff", "D35_CRISPRoff")),
          f"D6 {tsm['D6_CRISPRoff']['island_meth']:.3f}, "
          f"D35 {tsm['D35_CRISPRoff']['island_meth']:.3f}")
    # the claim the page rests its honesty on: unedited island cannot be footprinted
    check("a footprint is not measurable in the unedited island, and is after editing",
          (not tsm["D6_unedited"]["measurable"]) and (not tsm["D35_unedited"]["measurable"])
          and tsm["D6_CRISPRoff"]["measurable"] and tsm["D35_CRISPRoff"]["measurable"]
          and tsm["D6_unedited"]["island_fp_span"] < 0.2 < tsm["D6_CRISPRoff"]["island_fp_span"],
          f"span {tsm['D6_unedited']['island_fp_span']:.2f} unedited, "
          f"{tsm['D6_CRISPRoff']['island_fp_span']:.2f} after CRISPRoff")
    check("outside the island there is enough methylation to footprint without editing",
          all(tsm[k]["measurable_outside"] for k in tsm),
          ", ".join(f"{k} {tsm[k]['outside_methylation']:.2f}" for k in sorted(tsm)))

    check("no CpG under a T-cell factor site sits on a methylation hill",
          ttr["UniBind T-cell"]["cpgs_on_a_hill"] == 0
          and ttr["ChIP-Atlas T-cell centre"]["cpgs_on_a_hill"] == 0,
          f"{ttr['UniBind T-cell']['cpgs_covered']} UniBind and "
          f"{ttr['ChIP-Atlas T-cell centre']['cpgs_covered']} ChIP-Atlas CpGs, all in the valley")
    check("the T-cell site sets really are T-cell, not borrowed from K562",
          ttr["UniBind T-cell"]["tfs"] >= 8 and ttr["ChIP-Atlas T-cell"]["tfs"] >= 50
          and not any("K562" in c for c in ttr["ChIP-Atlas T-cell"]["cells"]),
          f"{ttr['UniBind T-cell']['tfs']} UniBind factors, "
          f"{ttr['ChIP-Atlas T-cell']['tfs']} ChIP-Atlas antigens")

    OUT = "outside the island (natural methylation)"
    dn = ten[(ten.scope == OUT) & (ten.track == "DNase footprint K562")].set_index("sample")
    order = ["D6_unedited", "D35_unedited", "D6_CRISPRoff", "D35_CRISPRoff"]
    diffs = [float(dn.loc[k, "diff"]) for k in order]
    meths = [tsm[k]["outside_methylation"] for k in order]
    check("CpGs under a DNase footprint are protected in all four libraries",
          all(d > 0 for d in diffs), ", ".join(f"{d:+.3f}" for d in diffs))
    check("and the protection grows with how much methylation there is to exclude",
          all(b > a for a, b in zip(diffs, diffs[1:]))
          and all(b > a for a, b in zip(meths, meths[1:])),
          " < ".join(f"{m:.2f}" for m in meths) + "  ->  " +
          " < ".join(f"{d:.3f}" for d in diffs))
    check("the test rests on seven CpGs, and the page says so",
          set(dn["n_cpg_under"]) == {7}, f"n = {sorted(set(dn['n_cpg_under']))}")
    check("three nulls are reported for every row, not just the convenient one",
          ten[["p_circular_shift", "p_label_permutation"]].notna().all().all()
          and ten["p_stratified"].notna().mean() > 0.9)

    # the confound the page refuses to publish around
    ub = pd.read_csv(f"{R}/tcell_tf_sites.tsv", sep="\t")
    ub = ub[ub.track == "UniBind T-cell"]
    pos = tper.pos_hg38.to_numpy()
    hit = np.zeros(len(tper), bool)
    for a_, b_ in zip(ub.start0, ub.end):
        hit |= (pos >= a_) & (pos < b_)
    isl = tper.in_island.to_numpy()
    far = tper.dist_to_protospacer.to_numpy()
    check("every island CpG under a T-cell site is on top of the CRISPRoff target",
          (hit & isl).sum() == 13 and far[hit & isl].max() < 300,
          f"{int((hit & isl).sum())} CpGs, {int(far[hit & isl].min())}-"
          f"{int(far[hit & isl].max())} bp from the protospacer")
    isl_t = ten[(ten.scope == "CpG island only") & (ten.track == "UniBind T-cell")
                & ten.measurable]
    check("the island result is reported with its sign, which is anti-protection",
          (isl_t["diff"] < 0).all() and len(isl_t) == 2,
          ", ".join(f"{r['sample']} {r['diff']:+.3f}" for _, r in isl_t.iterrows()))

    # ---- where CRISPRoff did not write, and what sits there ----
    dp = json.load(open(f"{R}/tcell_dip_facts.json"))
    dcl = {r["cluster"]: r for r in dp["clusters"]}
    dips = pd.read_csv(f"{R}/tcell_dips.tsv", sep="\t")
    ann = pd.read_csv(f"{R}/tcell_dip_annotation.tsv", sep="\t")

    check("a dip has to hold at both time points, not just one",
          ((dips.is_dip) == ((dips.dip_D6 >= dp["dip_cut"]) &
                             (dips.dip_D35 >= dp["dip_cut"]) & dips.in_island)).all())
    check("the gains the dips are called from are far above their own noise",
          max(r["max_se"] for r in dp["clusters"]) < 0.05,
          f"largest standard error {max(r['max_se'] for r in dp['clusters']):.3f}")
    tgt = [r for r in dp["clusters"] if r["on_target"]]
    check("exactly one dip is the protospacer, and it is the deepest against its mirror",
          len(tgt) == 1 and tgt[0]["gap_to_mirror_D6"] ==
          min(r["gap_to_mirror_D6"] for r in dp["clusters"]
              if r["mirror_gain_D6"] == r["mirror_gain_D6"]),
          f"TSS {tgt[0]['tss_from']:+d}..{tgt[0]['tss_to']:+d}, "
          f"{tgt[0]['gain_D6']:.2f} against {tgt[0]['mirror_gain_D6']:.2f}")
    dn = dcl[5]
    check("the downstream dip is well away from the target",
          dn["offset_from"] >= 55 and not dn["on_target"],
          f"offsets {dn['offset_from']}..{dn['offset_to']} bp from the protospacer")
    check("it is below its mirror at both time points, so distance does not explain it",
          dn["gap_to_mirror_D6"] < -0.15 and dn["gap_to_mirror_D35"] < -0.1,
          f"D6 {dn['gap_to_mirror_D6']:+.3f}, D35 {dn['gap_to_mirror_D35']:+.3f}")
    a_ = dp["asymmetry"]
    check("the same asymmetry holds over the whole 60-210 bp band, both days",
          a_["downstream_D6"] < a_["upstream_D6"] and a_["downstream_D35"] < a_["upstream_D35"]
          and a_["n_upstream"] >= 5 and a_["n_downstream"] >= 5,
          f"D6 {a_['upstream_D6']:.2f} up vs {a_['downstream_D6']:.2f} down "
          f"({a_['n_upstream']}/{a_['n_downstream']} CpG)")
    check("and it reproduces in K562 with a different effector",
          dn["gain_K562"] < dn["mirror_gain_K562"]
          and a_["downstream_K562"] < a_["upstream_K562"],
          f"K562 {dn['gain_K562']:.2f} against {dn['mirror_gain_K562']:.2f} at its mirror")
    c5 = ann[ann.cluster == 5]
    check("the downstream dip carries a T-cell-called site and our own ZNF395 site",
          "REST" in set(c5[c5.source == "UniBind T-cell"].tf)
          and any("ZNF395" in t for t in c5[c5.source == "meSMiLE panel best site"].tf),
          f"{c5.tf.nunique()} factors over {len(c5)} sites")
    check("every dip's annotation really overlaps it",
          all(((ann.cluster == c).sum() == 0) or
              (ann[ann.cluster == c].end.min() >= r["start"] - 40 and
               ann[ann.cluster == c].start0.max() <= r["end"] + 40)
              for c, r in dcl.items()))
    check("the dips that the mirror explains are kept and shown, not dropped",
          any(r["gap_to_mirror_D6"] > -0.05 for r in dp["clusters"]),
          ", ".join(str(r["cluster"]) for r in dp["clusters"]
                    if r["gap_to_mirror_D6"] > -0.05))

    # ---- is the gap a nucleosome: public accessibility over the same window ----
    nu = json.load(open(f"{R}/nucleosome_facts.json"))
    ba = nu["by_assay"]
    nt = pd.read_csv(f"{R}/nucleosome_tracks.tsv", sep="\t")
    check("the accessibility evidence is in T cells and on the current assembly",
          (nt[nt.assay.isin(["ATAC-seq", "DNase"])].assembly == "GRCh38").all()
          and ba["ATAC-seq"]["n"] >= 10,
          f"{ba['ATAC-seq']['n']} ATAC + {ba.get('DNase', {}).get('n', 0)} DNase")
    check("the gap is the closed part of the promoter, in every ATAC library",
          (nt[nt.assay == "ATAC-seq"].gap_over_mirror < 0.5).all(),
          f"worst gap/mirror {nt[nt.assay == 'ATAC-seq'].gap_over_mirror.max():.2f}")
    check("H3K4me3 summits downstream of the gap, not over it",
          ba["H3K4me3"]["median_summit_rel_tss"] > nu["gap"][1] - nu["tss"],
          f"summit {ba['H3K4me3']['median_summit_rel_tss']:+.0f}, gap ends "
          f"{nu['gap'][1] - nu['tss']:+d}")
    check("accessibility predicts where the editor wrote, in every ATAC library",
          (nt[nt.assay == "ATAC-seq"].p_gain_D6 < 0.05).all()
          and (nt[nt.assay == "ATAC-seq"].rho_gain_D6 > 0).all(),
          f"median rho {ba['ATAC-seq']['median_rho_gain_D6']:+.2f}")
    check("and it still does with distance from the protospacer ranked out",
          ba["ATAC-seq"]["n_partial_significant"] == ba["ATAC-seq"]["n"]
          and ba["ATAC-seq"]["median_rho_partial_D6"] > 0.2,
          f"partial rho {ba['ATAC-seq']['median_rho_partial_D6']:+.2f}, "
          f"{ba['ATAC-seq']['n_partial_significant']}/{ba['ATAC-seq']['n']} significant")
    check("H3K4me3 runs the other way from accessibility",
          ba["H3K4me3"]["median_rho_partial_D6"] < 0
          and ba["H3K4me3"]["n_partial_significant"] == ba["H3K4me3"]["n"],
          f"partial rho {ba['H3K4me3']['median_rho_partial_D6']:+.2f}")
    check("the only two nucleosome maps there are, both reported with their assembly",
          ba["MNase-seq"]["n"] == 2
          and (nt[nt.assay == "MNase-seq"].assembly == "hg19").all(),
          "2 hg19 tracks, K562 and GM12878")
    check("both read zero over the gap, in agreement",
          (nt[nt.assay == "MNase-seq"].gap == 0).all(),
          "K562 and GM12878 both 0.00 over +114..+208")
    # The whole nucleosome conclusion rests on that zero being a measurement
    # rather than an absence, so the two things that would make it an absence
    # are checked here and not taken on trust.
    aud = nu["mnase_audit"]
    check("the zero is data, not missing data: these files do mark NaN, elsewhere",
          aud["distinguishes_nan_from_zero"]
          and all(t["n_nan"] > 0 and not t["gap_is_nan"] for t in aud["tracks"].values()),
          ", ".join(f"{k}: {t['n_nan']} NaN bases, none in the gap"
                    for k, t in aud["tracks"].items()))
    check("and the sequence under the zero run is uniquely alignable",
          aud["uniquely_mappable"]
          and all(t[k]["min_over_zero_run"] >= 1.0
                  for t in aud["tracks"].values() for k in ("crg36", "crg50")),
          "36-mer and 50-mer alignability 1.000 across the run, both cell types")
    check("the two cell types put the zero run in the same place",
          abs(aud["tracks"]["K562"]["zero_run_at_gap"]["from"]
              - aud["tracks"]["GM12878"]["zero_run_at_gap"]["from"]) <= 25
          and abs(aud["tracks"]["K562"]["zero_run_at_gap"]["to"]
                  - aud["tracks"]["GM12878"]["zero_run_at_gap"]["to"]) <= 25,
          f"K562 {aud['tracks']['K562']['zero_run_at_gap']['from']:+d}.."
          f"{aud['tracks']['K562']['zero_run_at_gap']['to']:+d}, GM12878 "
          f"{aud['tracks']['GM12878']['zero_run_at_gap']['from']:+d}.."
          f"{aud['tracks']['GM12878']['zero_run_at_gap']['to']:+d}")

    # ---- the report must not still propose work that is already done ----
    # The deck duplicates prose that also lives in the note, so it has twice
    # fallen behind it. These are the sentences that were stale; a blocklist is
    # blunt but it catches exactly the mistake that actually happened.
    STALE = [
        ("Redo it per molecule", "the per-molecule pass is done"),
        ("Redo the calculation per molecule", "the per-molecule pass is done"),
        ("Filter candidates by expression", "K562 TPM is carried for every panel factor"),
        ("Filter the candidates by expression", "K562 TPM is carried for every panel factor"),
        ("Expression in K562 is unchecked", "expression is checked"),
        # the phrase itself, not a fragment: the note legitimately says "which
        # reported no overlap at all" when describing the correction it carries
        ("None of the 48 factors with a meSMiLE-seq model has an",
         "seven panel factors do have a peak here"),
        ("In both sets", "the old zero-overlap table row"),
        # the T-cell footprint result must never be written up as established
        ("factors here are protected from methylation",
         "the test is seven CpGs with K562 footprints, reported as a lead"),
        ("bound factors attract the editor",
         "that reading is confounded with the protospacer and is not claimed"),
        ("no MNase or nucleosome map", "two nucleosome maps were read over this window"),
        ("the distinction stays open", "the nucleosome map settles that half of it"),
        ("is caused by REST", "REST is the leading candidate to test, not a result"),
        # The nucleosome reading was wrong: the MNase zero is a measurement over
        # uniquely alignable sequence, not a hole, and the gap carries no
        # nucleosome. None of the sentences that said otherwise may return.
        ("mappability hole", "the sequence under the zero run is uniquely alignable"),
        ("Every modern track says nucleosome", "the nucleosome map says there is none"),
        ("+1 nucleosome, not a bound factor",
         "nucleosome-free and still closed points the other way"),
        ("covered by the histone mark", "H3K4me3 summits downstream of the gap"),
        ("covered by H3K4me3", "H3K4me3 summits downstream of the gap"),
        ("Confirm the nucleosome", "there is no nucleosome there to confirm"),
        ("the +1 nucleosome would sit in exactly that stretch",
         "the nucleosome map puts the first nucleosome past it"),
    ]
    rep = os.path.join(HERE, "..", "report", "epicme_mesmile_cd55_report")
    texts = {}
    if os.path.exists(rep + ".md"):
        texts["note"] = open(rep + ".md", encoding="utf-8").read()
    if os.path.exists(rep + ".pptx"):
        try:
            from pptx import Presentation
            pr = Presentation(rep + ".pptx")
            texts["deck"] = "\n".join(sh.text_frame.text for sl in pr.slides
                                      for sh in sl.shapes if sh.has_text_frame)
        except Exception as exc:                      # pragma: no cover
            print(f"      (deck not read: {exc})")
    for where, body in texts.items():
        found = [(phrase, why) for phrase, why in STALE if phrase in body]
        check(f"the {where} proposes nothing that is already done", not found,
              "; ".join(f"{p!r} - {w}" for p, w in found) if found else f"{len(STALE)} phrases checked")
    check("the note and the deck were both produced", set(texts) == {"note", "deck"},
          ", ".join(sorted(texts)))

    print()
    if failures:
        print(f"{len(failures)} FAILED: {failures}")
        return 1
    print("all checks passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
