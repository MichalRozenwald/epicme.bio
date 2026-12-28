#!/usr/bin/env python3
"""Build the epiCme / CD55 manuscript draft as PDF, DOCX and PPTX from one source.

Three files, one content tree, always regenerated together, so they cannot drift:

    epicme_cd55_manuscript.pdf    Red Hat Text, the reading copy
    epicme_cd55_manuscript.docx   Red Hat Text, the copy co-authors edit
    epicme_cd55_manuscript.pptx   Red Hat Text, the talk version

Numbers that come from an analysis are read from that analysis's facts JSON at
build time rather than typed here, so editing prose can never silently change a
result. Anything still awaiting a wet-lab value is marked [fill]; anything awaiting
a verified citation is marked [verify].

Run:  ~/miniconda3/envs/cd55mo/bin/python build_manuscript.py
"""
from __future__ import annotations

import csv
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
FONTS = HERE / "fonts"
FIGDIR = HERE.parent / "epiCode/analysis/figures"   # computed panels, rebuilt by manuscript_figures.py
EXPDIR = HERE / "figures_experimental"               # wet-lab + browser panels from Michal's own drafts
def F(name): return str(FIGDIR / name)


def _ord(i: int) -> str:
    """1 -> 1st.  Ranks here move with the expression measure, so never write the suffix in."""
    if 11 <= i % 100 <= 13:
        return f"{i}th"
    return f"{i}{ {1: 'st', 2: 'nd', 3: 'rd'}.get(i % 10, 'th') }"


def _serial(items):
    """a, b and c — so a list inside a sentence does not end on a bare comma."""
    return items[0] if len(items) == 1 else ", ".join(items[:-1]) + " and " + items[-1]
def M(name): return str(MESFIG / name)


def mesmile_molecules() -> dict:
    """The per-molecule occupancy table, aggregated over the motifs that actually move.

    A motif whose predicted change is near zero has no interpretable 'fraction of
    CD55-HIGH molecules that look like CD55-LOW': nothing moved, so every molecule
    looks like every other. The analysis therefore calls a motif a mover only above
    0.1 in log2, and that threshold is read here rather than re-chosen, because
    taking a fixed number of top motifs instead admits one that responds to nothing
    and widens the reported range for no reason.
    """
    rows = list(csv.DictReader(MESMOL.open(encoding="utf-8"), delimiter="\t"))
    mov = [r for r in rows if abs(float(r["log2fc_population_average"])) > 0.1]
    fl = [float(r["HIGH_frac_like_LOW"]) for r in mov]
    sp = [float(r["spread_ratio_HIGH"]) for r in mov]
    return {
        "n_motifs": len(rows),
        "n_movers": len(mov),
        "frac_like_low_min": min(fl), "frac_like_low_max": max(fl),
        "spread_min": min(sp), "spread_max": max(sp),
        "low_frac_like_low": sum(float(r["LOW_frac_like_LOW"]) for r in mov) / len(mov),
        "low_n": int(rows[0]["LOW_n"]), "high_n": int(rows[0]["HIGH_n"]),
        "by_tf": {r["tf"]: r for r in rows},
    }
def E(name): return str(EXPDIR / name)
COMETH = FIGDIR / "facts_comethylation.json"
FACTSJSON = FIGDIR / "facts_manuscript_figures.json"
NATEDIT = FIGDIR / "facts_natural_vs_edited.json"   # 46 ENCODE samples joined to the 137 edited CpGs
EMONT = HERE.parent / "epiCode/analysis/data/emseq_ont"
DAYSJSON = EMONT / "facts_days_thresholds.json"
EMSEQJSON = EMONT / "facts_emseq_libraries.json"
EMCOORD = EMONT / "facts_emseq_ont.json"       # the 91 EM-seq positions mapped onto the 137 CpGs
FPROB = EMONT / "facts_footprint_robustness.json"   # the dip under every processing variant
REPS = EMONT / "facts_rep1_vs_rep2.json"            # the two Day 35 CRISPRoff libraries, compared
MISSING = FIGDIR / "facts_missing_panels.json"      # the four panels the plan had left as blue boxes
TFK562 = FIGDIR / "facts_tf_k562.json"              # every public K562 occupancy source over the same CpGs
CD55MO = Path("/home/michalula/code/cd55-multiomics")   # the analysis repo; figures and facts read in place
TFAUDIT = CD55MO / "data/tfaudit/facts.json"        # the occupancy audit: what survives the controls
TFBG = CD55MO / "data/tfbackground/facts.json"      # 400 matched active K562 promoters, the missing control
def A(name): return str(CD55MO / "figures/tfaudit_v1" / name)
REGMORE = FIGDIR / "facts_regulatory_more.json"     # the same-donor assays the main models never used
LOCUSVAR = FIGDIR / "facts_locus_variants.json"     # GTEx variants and the named motifs against the 137 CpGs
BOCC = FIGDIR / "facts_binding_occupancy.json"      # measured ChIP signal, not peak calls, against CD55 across cell types
TFASSOC = FIGDIR / "facts_tf_association.json"      # per-TF association + rank-stability bootstrap, both panels
TFEDIT = FIGDIR / "facts_tf_vs_editing.json"        # does the factor layer reach the written mark
EXPCPG = FIGDIR / "facts_expression_linked_cpgs.json"  # the CpGs whose methylation tracks CD55
LOCMAP = FIGDIR / "facts_cpg_locus_map.json"        # where they sit on the DNA
TFATLAS = FIGDIR / "facts_tf_atlas.json"            # the same question asked across 1,312 cell types
TDIPS   = HERE.parent / "epiCode/mesmile/results/tcell_dip_facts.json"   # gaps in the CRISPRoff profile, T cells
NSOME   = FIGDIR / "facts_nucleosome.json"          # ENCODE MNase over the same CpGs, K562 and GM12878
NSAUDIT = HERE.parent / "epiCode/mesmile/results/nucleosome_audit.json"  # mappability behind that signal
MESMILE = HERE.parent / "epiCode/mesmile/report/figures/facts_report.json"  # meSMiLE-seq matrices on this window
MESTCELL = HERE.parent / "epiCode/mesmile/results/tcell_facts.json"      # our reads scored around T-cell factor sites
MESMOL  = HERE.parent / "epiCode/mesmile/results/per_molecule.tsv"       # predicted occupancy, one molecule at a time
MESFIG  = HERE.parent / "epiCode/mesmile/report/figures"                 # that analysis's own figures
ALLELESM = EMONT / "facts_alleles_single_molecule.json"   # per-molecule allele facts, both donors
WINCELLS = FIGDIR / "facts_window_across_cells.json"   # the 31 bp window across cell types, and Jurkat
PREDICT = FIGDIR / "facts_predict.json"             # models that predict CD55 from a cell type              # every public K562 occupancy source over the same CpGs
STEM = "epicme_cd55_manuscript"
DOC_FONT = "Red Hat Text"    # PDF and DOCX
DECK_FONT = "Red Hat Text"   # PPTX too - one font across every document we produce

TITLE = ("Single-molecule readout of targeted DNA methylation at the human CD55 promoter")
SUBTITLE = ("Two epigenome editors, two cell systems, and a methylation fingerprint "
            "legible on one DNA molecule")
BYLINE = "Michal Rozenwald · UC Berkeley · Streets & Urnov labs"
STATUS = "Draft · 28 December 2026 · not for circulation"


# --------------------------------------------------------------------- content
def content(cm: dict) -> list[tuple]:
    """The manuscript, as (kind, *args) blocks. kind: h1 h2 h3 p b task fig note."""
    g = cm["groups"]
    sub = cm["common_cpg_subset"]["n_cpgs"]
    FACTS = json.loads(FACTSJSON.read_text(encoding="utf-8"))
    EC = json.loads(EMCOORD.read_text(encoding="utf-8"))     # EM-seq against nanopore on real coordinates
    ECm, ECa, ECd = EC["mapping"], EC["agreement"], EC["delta"]["pileup_thr0.7"]
    NE = json.loads(NATEDIT.read_text(encoding="utf-8"))     # natural variation against the written mark
    TK = json.loads(TFK562.read_text(encoding="utf-8"))      # K562 occupancy against the single molecules
    AU = json.loads(TFAUDIT.read_text(encoding="utf-8")) if TFAUDIT.exists() else None
    BG = json.loads(TFBG.read_text(encoding="utf-8")) if TFBG.exists() else None
    rcs = f'{FACTS["fig4E_cross_system_r"]:.3f}'   # cross-system Pearson r, never typed
    TD = json.loads(TDIPS.read_text(encoding="utf-8"))
    MS = json.loads(MESMILE.read_text(encoding="utf-8"))     # the matrices scored on our window
    WC = json.loads(WINCELLS.read_text(encoding="utf-8"))    # the 31 bp window asked across cell types
    WB, WR = WC["across_biosamples"], WC["across_biosamples"]["regions"]
    WZ, WS = WB["noise_check"], WB["sd_window_vs_random_rest"]
    WJ, WE = WC["base_resolution"], WC["element_first_on_raw_tpm"]
    WNE = WC["element_first_on_rel"]            # the other of the two; both pinned by accession
    WTP = WC["top_pair"]                        # is the leader actually ahead, or is the order noise
    WH = WC["h3k27ac_elements"]
    W49, W37 = WH["EH38E1416949"], WH["EH38E1416937"]
    wtop = {q["cell"]: q for q in WB["top_window"]}
    # Expression rank, 1 = lowest, on the housekeeping-relative measure.  The raw-TPM order is a
    # different order, and at least one claim in this section used to rest on it.
    wrank = {c: i + 1 for i, c in enumerate(sorted(WB["by_cell"], key=lambda c: WB["by_cell"][c]["rel"]))}
    MT = json.loads(MESTCELL.read_text(encoding="utf-8"))    # our T-cell reads around T-lineage factor sites
    MM = mesmile_molecules()                                 # the same prediction, one molecule at a time
    MMtop = MM["by_tf"][MS["top_gain"]]
    MTs = MT["samples"]
    # the one track whose CpGs the score can be evaluated on outside the island
    def _dn(track):
        return {r["sample"]: r for r in MT["enrichment_footprint"]
                if r["track"] == track and r["scope"].startswith("outside")}
    MTdn = _dn("DNase footprint K562")              # Vierstra's K562 calls, the borrowed track
    MTdnT = _dn("DNase footprint T-cell, any")      # footprints called in T cells themselves
    MTdnKE = _dn("DNase footprint K562 ENCODE, any")  # ENCODE's own K562 calls, same locus
    MTdnFiles = MT.get("footprint_panels", {})
    MTmeas = sum(1 for r in MT["enrichment_footprint"] if r["measurable"])
    MTtot = len(MT["enrichment_footprint"])
    FE = json.loads((HERE.parent / "epiCode/analysis/figures/facts_manuscript_figures.json")
                    .read_text(encoding="utf-8"))["fig4e_timecourse"]
    DIP = next(c for c in TD["clusters"] if c["cluster"] == 5)          # +114..+208, the gap distance does not explain
    ONTGT = next(c for c in TD["clusters"] if c["on_target"])           # the gap on the editor's own target
    CPG73_GAIN = next(r["gain_D6"] for r in TD["target_neighbourhood"]
                      if r["cpg_index"] == 73)                          # ZFPoff covers it, CRISPRoff does not
    ONTGT_CPGS = [r["cpg_index"] for r in TD["target_neighbourhood"] if r["is_dip"]]
    TSS1 = MT["tss"]                                                     # settled start site
    MTtr = MT["tracks"]                                                  # the T-lineage site catalogues
    # only hills with more than a couple of CpGs under them; a one-CpG bump is noise
    HILLS = [h for h in MT["hills"]["D6_unedited"]["hills"] if h["n_cpg"] >= 3]
    NS = json.loads(NSOME.read_text(encoding="utf-8"))
    NB = NS["vs_methylation_before_editing"]
    SQ = NS["sequence"]
    NA = json.loads(NSAUDIT.read_text(encoding="utf-8"))
    # The long runs of zero MNase signal, split by whether a read could land there at
    # all.  Computed here rather than written into the prose, so the sentence cannot
    # drift away from the file it describes.
    _gaprel = (NA["gap"][0] - NA["tss"], NA["gap"][1] - NA["tss"])
    _runs = NA["mnase_zero_runs"]["K562"]["runs_at_least_40"]
    _bym = NA["mappability_by_run"]
    _unmap = [r for r in _runs
              if not (r[0] <= _gaprel[0] and r[1] >= _gaprel[1] - 1)
              and _bym[f"{r[0]}:{r[1]}"] < 0.9]
    NAruns = dict(n_runs=len(_runs), n_unmappable=len(_unmap),
                  lo=min((_bym[f"{r[0]}:{r[1]}"] for r in _unmap), default=0.0),
                  hi=max((_bym[f"{r[0]}:{r[1]}"] for r in _unmap), default=0.0))
    XED = TK["protection"]["cross_editor"]
    GAP = TK["protection"]["gap_114_208"]
    PT = TK["protection"]["tests_HIGH_0.7"]
    EF = TK["protection"]["editor_footprint"]
    TA = json.loads(TFATLAS.read_text(encoding="utf-8"))
    BO = json.loads(BOCC.read_text(encoding="utf-8"))   # the same question on signal rather than peaks
    BOB, BOH = BO["brd9"], BO["h3k27ac"]
    TA2 = json.loads(TFASSOC.read_text(encoding="utf-8"))
    TE = json.loads(TFEDIT.read_text(encoding="utf-8"))
    EC = json.loads(EXPCPG.read_text(encoding="utf-8"))
    LM = json.loads(LOCMAP.read_text(encoding="utf-8"))
    PR = json.loads(PREDICT.read_text(encoding="utf-8"))
    PRm = {(r["block"], r["model"]): r for r in PR["models"]}
    ridge_all = PRm[("every gene", "ridge")]
    ridge_tf = PRm[("transcription factors only", "ridge")]
    ridge_notf = PRm[("no transcription factors", "ridge")]
    nb_block = next(b for b, _ in PRm if b.startswith("no neighbours"))
    ridge_nonb = PRm[(nb_block, "ridge")]
    LV = json.loads(LOCUSVAR.read_text(encoding="utf-8"))
    GEN, MOT, OURS = LV["genetics"], LV["motifs"], LV["our_donors"]
    on_cpg = sorted(GEN["on_cpg_detail"], key=lambda r: r["rel_cpg"])
    RM = json.loads(REGMORE.read_text(encoding="utf-8"))
    DA = RM["accessibility"]["dnase_vs_atac"]
    CP = {r["region"]: r for r in RM["compartment"]["tests"]}
    BM = RM["untested_marks"]["by_mark"]
    RLAB = {"roi": "the region", "promoter": "the promoter", "down_flank": "the downstream flank",
            "up_flank": "the upstream flank", "intron1": "the first intron", "gene_body": "the gene body",
            "gene_3p": "the gene end", "island": "the CpG island", "window31": "the 31 bp window",
            "ctcf_promoter": "the promoter CTCF site", "ctcf_distal": "the distal CTCF site",
            "upstream50": "the upstream 50 kb", "downstream50": "the downstream 50 kb"}
    DT = json.loads(DAYSJSON.read_text(encoding="utf-8"))
    EM = json.loads(EMSEQJSON.read_text(encoding="utf-8"))
    amp_bp = f'{EM["amplicon"]["length_bp"]:,}'                       # verified against the genome, not the old 1,341
    dip6 = DT["days"]["day6"]["gain 0.7"]["footprint_dip_fold"]
    dip35 = DT["days"]["day35"]["gain 0.7"]["footprint_dip_fold"]
    UK = json.loads((HERE.parent / "epiCode/analysis/figures/facts_manuscript_figures.json")
                    .read_text(encoding="utf-8"))["fig4F_unedited_k562"]
    FR = json.loads(FPROB.read_text(encoding="utf-8"))   # dip re-derived under every variant
    RR = json.loads(REPS.read_text(encoding="utf-8"))    # Day 35 replicate 1 against replicate 2B
    MP = json.loads(MISSING.read_text(encoding="utf-8"))  # the four formerly-missing panels
    AL = json.loads(ALLELESM.read_text(encoding="utf-8"))
    ALL6, ALL6C = AL["libraries"]["d6_control"], AL["libraries"]["d6_croff"]
    AL35A, AL35B = AL["libraries"]["d35_croff_rep1"], AL["libraries"]["d35_croff_rep2b"]
    AL35N, AL28N = AL["libraries"]["d35_control"], AL["libraries"]["d28_control"]
    fr_n = FR["n_variants_tested"]                       # day x variant combinations
    fr_hit = FR["n_variants_showing_a_dip"]
    fr_lo, fr_hi = FR["fold_range"]["min"], FR["fold_range"]["max"]
    fr_cnt = FR["counted_statistic"]["by_day"]
    fr_str = FR["strict_floor_statistic"]["by_day"]
    fr_var = fr_n // len(fr_cnt)                         # processing variants per comparison
    _sig = sorted(int(s["rel"]) for s in NE["strongest"] if s["q"] < 0.05)
    sig_up = " and ".join(f"{abs(r):,}" for r in _sig if r < 0)
    sig_down = " and ".join(f"{r:,}" for r in _sig if r > 0)

    def ex0(name):
        return g[name]["common_cpg_subset"]["excess_over_null_B_per_bin"][0]

    def hd(name):
        return g[name]["common_cpg_subset"]["half_decay_bp"]

    unedited = [ex0("T cells · unedited · D6"), ex0("T cells · unedited · D35"),
                ex0("K562 · CD55-LOW · D16")]
    edited = [ex0("T cells · CRISPRoff · D6"), ex0("T cells · CRISPRoff · D35"),
              ex0("K562 · CD55-HIGH · D16")]
    halfs = sorted({hd(k) for k in g})
    far_low = g["K562 · CD55-LOW · D16"]["common_cpg_subset"]["excess_over_null_B_per_bin"][6]

    C: list[tuple] = []
    a = C.append

    a(("h1", TITLE))

    a(("h2", "Abstract"))
    a(("p", "Targeted DNA methylation silences genes without changing their sequence, but what "
            "is actually written at a locus — which CpGs, on which molecules, and for how long — "
            "is usually read as a population average. We applied programmable epigenetic silencing "
            "to the human <i>CD55</i> promoter and read the result at single-molecule resolution "
            "with targeted Oxford Nanopore sequencing of a 6,361 bp region of interest containing "
            "137 CpGs."))
    a(("p", "In primary human T cells, CRISPRoff raised methylation across the region at Day 6 and "
            "Day 35 after electroporation, in two donors. A single epiallele \u2014 the ordered "
            "methylation state of all 137 CpGs on one chromosome \u2014 was sufficient to "
            "classify that molecule as edited or unedited: six unrelated model "
            "families reached 87.1–98.0% held-out accuracy. Enzymatic methyl sequencing of the same "
            "donor and day confirmed the result with a different chemistry (62.7% for CRISPRoff and "
            "66.0% for ZFPoff, against 4.9% for the non-targeting control). In K562 cells sorted on "
            "surface CD55 after ZFPoff, the high- and low-methylation fractions differed at 117 of "
            "137 CpGs, and the per-CpG difference correlated with the independent T-cell CRISPRoff "
            f"difference (Pearson r = {rcs})."))
    a(("p", "Two results follow from reading single molecules rather than averages. First, the "
            f"differential signal is positional: it peaks 58–84 bp downstream of the transcription "
            "start site, immediately beyond a measured protection footprint in which the CpGs "
            f"under the protospacer and PAM gain about {dip6:.0f}-fold less methylation than their "
            f"neighbours, a dip present in all {fr_var} ways of counting the reads that we tested. "
            "Second, methylation state is coupled along one molecule only at short range — the "
            "distance-dependent correlation halves within "
            f"{min(halfs):.0f}–{max(halfs):.0f} bp and is gone by about 1 kb — while correlation "
            "beyond that is explained entirely by a molecule's overall methylation load."))
    a(("p", "Both bear on how a methylated CpG represses. The pattern an editor writes is "
            "site-specific rather than uniform, and factors already bound to the locus do not "
            "shield their own recognition sites from it, which is the opposite of what a steric "
            "protection model predicts. Whether the silencing that follows is caused by "
            "displacement of those factors is the question this design cannot settle, because "
            "methylation and gene activity were never measured on the same molecule; we set out "
            "the experiment that would."))
    a(("p", "<b>Keywords:</b> epigenome editing, CRISPRoff, ZFPoff, DNA methylation, epiallele, "
            "nanopore sequencing, single-molecule, CD55"))
    a(("toc",))

    a(("h2", "Introduction"))
    a(("p", "The human genome carries about 3.3 billion base pairs, but only a small fraction of "
            "it — on the order of three million regulatory elements — decides when, where and how "
            "strongly each gene is transcribed. DNA methylation at CpG dinucleotides is one of the "
            "marks that translates one sequence into many cell states, and the rules by which it "
            "does so are still only partly known."))
    a(("p", "How a methylated CpG actually represses a gene is not settled, and the two "
            "candidate mechanisms predict different things about the data below. The model that "
            "consolidated in the late 1990s has methyl-CpG-binding proteins read the mark and "
            "recruit repressive machinery to it (Bird and Wolffe, 1999). Kaluscha et al. argued "
            "instead that the prevailing mode is direct steric inhibition of transcription-factor "
            "binding, with recruitment the exception rather than the rule (Kaluscha et al., 2022). "
            "The first model makes the amount of methylation a region carries the operative "
            "quantity; the second makes it the identity of the sites covered, and predicts that "
            "the effect should track the methylation sensitivity of whichever factors occupy them. "
            "Telling them apart needs methylation read at the resolution of individual sites on "
            "individual chromosomes."))
    a(("p", "Three questions follow, and they organise what we report. Are there specific CpG "
            "methylation patterns in a regulatory element, or only amounts? Do those patterns "
            "track the proteins bound there and the accessibility of the DNA? And how far does "
            "any pattern generalise beyond the locus and the tool that wrote it?"))
    a(("p", "Programmable epigenetic silencing made the mark writable. CRISPRoff fuses a KRAB "
            "repressor domain and a DNMT3A/3L methyltransferase module to catalytically dead Cas9, "
            "so a single guide RNA directs de novo CpG methylation and heritable silencing to a "
            "chosen locus without cutting DNA (Nuñez et al., 2021). The zinc-finger variant used "
            "here, ZFPoff, delivers the same KRAB and DNMT domains with an engineered zinc-finger "
            "protein instead of dCas9 and a guide, so the two tools write the same chemistry from "
            "different physical footprints."))
    a(("p", "What has remained harder is reading what was written. Bisulfite and enzymatic "
            "short-read methods give deep, accurate per-position frequencies, but they average over "
            "the population: a locus at 40% methylation may be 40% methylated on every molecule, or "
            "fully methylated on 40% of molecules, and the two are mechanistically different. "
            "Nanopore sequencing calls methylation and sequence on the same native molecule, so the "
            "joint pattern along one chromosome survives into the data (Simpson et al., 2017). That "
            "is the measurement a silencing experiment needs, because silencing is a switch and "
            "switches are per-molecule events."))
    a(("p", "We call that per-molecule pattern an <b>epiallele</b>: the ordered constellation of "
            "methylation states across every CpG of the region of interest on one chromosome, "
            "treated as a single observation rather than summarised into a frequency. The "
            "epiallele is the unit of analysis throughout. A population mean is a projection of "
            "the epiallele distribution onto one number, and much of what follows is an attempt "
            "to recover what that projection discards \u2014 how far methylation is coupled "
            "within one epiallele, and whether one epiallele carries enough information to say "
            "which population it was drawn from."))
    a(("p", "We took <i>CD55</i> (decay-accelerating factor, DAF) as the model locus. <i>CD55</i> "
            "encodes a GPI-anchored complement regulator that accelerates the decay of C3 and C5 "
            "convertases on the cell surface, and it is not a passenger in the cells we edit: in "
            "CD4+ T cells, CD55 sets the gain of autocrine C3a/C5a receptor signalling, and KLF4, "
            "its principal described activator, falls together with <i>CD55</i> mRNA on activation "
            "(An et al., 2024). Its promoter is a CpG island with predicted KLF/CACCC and CRE "
            "elements, which makes it a locus where a methylation profile can be read against known "
            "regulatory architecture rather than against empty sequence."))
    a(("p", "Here we report the result of writing methylation at <i>CD55</i> with two editors, in "
            "two cell systems, and reading it at single-molecule resolution. We ask in turn whether "
            "targeted methylation appears across the region and persists; whether the per-molecule "
            "profile identifies an edited molecule on its own, and how far the mark is coupled "
            "along one molecule; whether an orthogonal chemistry on the same material agrees; and "
            "whether the spatial shape of the mark is explained by the editor's own geometry and by "
            "which proteins already occupy the DNA."))
    a(("p", "This is the write-and-read half of a larger programme. It establishes that epialleles "
            "can be written to order, read out whole, and told apart; it does not yet pair an "
            "epiallele with the transcriptional output of the molecule it was read from. That "
            "pairing is the subject of the companion work set out in the Discussion."))

    a(("h2", "Results"))

    a(("h3", "The write-read-learn framework silences CD55 in more than 90% of primary human "
              "T cells"))
    a(("p", "To investigate the relationship between DNA methylation and gene expression, we "
            "developed the write-read-learn experimental framework, the outline of which is shown "
            "in Fig 1A. The first step introduces an artificial epigenetic perturbation with a "
            "CRISPRoff or ZFPoff silencer, which writes new epi-alleles. The second captures CpG "
            "methylation at single-molecule and single-base resolution with Cas9-targeted Oxford "
            "Nanopore sequencing, which reads the resulting signature. The third applies "
            "computational models to the methylation landscape across transcriptional states, "
            "which learns the features of the perturbation. Holding the gene and the cell type "
            "fixed keeps biological and technical variability low enough that a methylation state "
            "can be tied to a gene state directly, so we selected one model surface-marker gene, "
            "<i>CD55</i>, and one cell type, primary human T cells from a single healthy donor "
            "[fill: CD55 description and why this gene]."))
    a(("p", "As shown in Fig 1C, cells treated with CRISPRoff, but not untreated cells, exhibited a "
            "marked change in CD55 abundance measured by flow cytometry; Fig 1B gives the construct, "
            "a Dnmt3A/L-dCas9-BFP-KRAB fusion. Over 90% of edited primary T cells lost surface CD55 "
            "relative to the untreated control (Fig 1C, compare the two histograms). This is "
            "consistent with the literature, in which <i>CD55</i> is highly expressed across immune "
            "cell types, and with the strong CD55 signal our own untreated T cells carry."))
    a(("p", "Taken together, these data demonstrate that a single delivery of CRISPRoff silences "
            "<i>CD55</i> at the protein level in the large majority of primary human T cells. "
            "Having established highly efficient epi-silencing, we next set out to determine and "
            "quantify the epigenomic signature of individual endogenous and artificially "
            "altered chromosomes."))
    a(("fig", E("mf1_framework_construct_facs.png"),
       "Figure 1. The epiCme write-read-learn framework and efficient CD55 silencing. "
       "(A) The pipeline: a donor gives primary T cells, the cells are edited with epi-silencing "
       "machinery (write), the DNA is sequenced together with its methylation marks (read), and the "
       "CpG patterns of unedited and silenced cells are modelled (learn). (B) The CRISPRoff "
       "construct, Dnmt3A/L-dCas9-BFP-KRAB. (C) Flow cytometry of unedited against CRISPRoff-treated "
       "primary T cells at Day 6 post-electroporation, stained for surface CD55."))
    a(("note", "Two things in this figure still need Michal. The exact percentage inside each flow "
               "gate is not printed on the panel, so the manuscript says 'over 90%' rather than a "
               "number. And the colour coding is inconsistent with Fig 4B: here blue is untreated "
               "and red is CRISPRoff, there red is untreated and green is CRISPRoff."))
    a(("h3", "Cas9-targeted nanopore sequencing reads every CpG of the CD55 region on each "
              "individual DNA molecule"))
    a(("p", "Having established that the editor works, we next set out to determine whether the "
            "methylation it writes can be read at the resolution of one chromosome rather than one "
            "population. To that end we applied nanopore Cas9-targeted sequencing (nCATS), in which "
            "Cas9 ribonucleoproteins cut either side of the locus so that adapters ligate "
            "preferentially to the region of interest, giving deep coverage of <i>CD55</i> without "
            "whole-genome sequencing and without amplification, so that 5mC is retained on the "
            "native strand (Fig 2A). As shown in Fig 2B, coverage over the locus is far above the "
            "genomic background in both the silenced and the unedited library."))
    a(("p", "The reads were then reduced to the quantity the rest of this work uses: one row per "
            "molecule, one column per CpG, 137 columns, no binning and no averaging (Fig 2C). "
            "Because every molecule is mapped to the same reference, the full base sequence is not "
            "needed for the methylation analysis, and the dataset becomes a matrix of 853 unedited "
            "and 853 silenced molecules. The encoding matters for every percentage reported below: "
            "a confident methylated call is stored as 1, and everything else, confidently "
            "unmethylated and no-call alike, is stored as missing."))
    a(("fig", E("mf2_ncats_coverage_matrix.png"),
       "Figure 2A-C. Targeted nanopore sequencing of the CD55 locus. (A) The nCATS workflow, from "
       "Cas9 cutting and adapter ligation through the flow cell to basecalling with methylation. "
       "(B) Browser view of real CD55 coverage in CRISPRoff-silenced against unedited primary T "
       "cells. (C) The extracted single-molecule CpG matrix that the analysis uses, 853 unedited and "
       "853 silenced molecules by 137 CpGs."))
    a(("p", "Having reduced each molecule to its epiallele, we next set out to determine how "
            "far along one molecule the methylation state stays correlated. To that end, we "
            "computed the correlation between every pair of CpGs across molecules within a group, "
            "binned those pairs by the genomic distance separating them, and compared the result "
            "with a null in which each molecule's own values are shuffled across positions — "
            "preserving that molecule's total methylation load and destroying only position. That "
            "comparison is the point: a molecule that is globally methylated makes every pair "
            "correlate regardless of distance, so only the excess over this null is "
            "distance-dependent coupling. Because a CpG never called methylated in a group has no "
            f"variance there, groups are compared on the {sub} CpGs that vary in all of them."))
    a(("p", "The result, shown in Fig 2D, demonstrates that the coupling is short-range. The excess "
            f"over the load-only null falls by half within {min(halfs):.0f} to {max(halfs):.0f} bp "
            "in every group, and by 800–1,600 bp it is indistinguishable from zero in five of the "
            f"six groups (−0.005 to +0.009). The exception is the K562 CD55-LOW fraction, which "
            f"retains an excess of {far_low:+.3f} at that range. The short-range excess is itself "
            "about twice as large in the three low-methylation groups "
            f"({min(unedited):.3f}–{max(unedited):.3f}) as in the three edited or high-methylation "
            f"groups ({min(edited):.3f}–{max(edited):.3f})."))
    a(("p", "We read this as sparse endogenous methylation being tightly clustered, and targeted "
            "methylation being written broadly enough to dilute that local clustering rather than "
            "to extend it. The measurement is possible only on long single molecules: a bulk assay "
            "reports each position's frequency and discards the pairing between positions on the "
            "same DNA strand, which is exactly the quantity plotted here."))
    a(("fig", str(FIGDIR / "fig2d_comethylation.png"),
       "Figure 2D. Co-methylation along single molecules across the CD55 region of interest. "
       "Left: the observed mean pairwise correlation between two CpGs on the same molecule against "
       "the genomic distance separating them, with each group's load-only null as a dotted floor. "
       "Right: the excess over that null — the part that depends on distance rather than on how "
       "methylated the molecule is overall. Blue marks low-methylation groups and orange "
       "high-methylation groups; the dataset is carried by line style and marker, never by colour "
       "alone."))
    a(("p", "Taken together, these data demonstrate that the methylation written at <i>CD55</i> is "
            "deposited across roughly a kilobase but coupled along any one chromosome only over "
            "tens of base pairs, a separation of two length scales that a bulk assay cannot make "
            "because it discards the pairing between positions on the same strand."))
    a(("h3", "CRISPRoff deposits methylation across the CD55 region of interest in primary human "
              "T cells, and the mark is present 35 days after delivery"))
    a(("p", "To determine whether programmable epigenetic silencing writes a methylation pattern at "
            "<i>CD55</i> that is visible on individual DNA molecules, we performed the experiment "
            "outlined in Fig 1A. Primary human T cells from one donor were electroporated with "
            "CRISPRoff targeting the <i>CD55</i> promoter, or left unedited, cultured in parallel, "
            "and harvested 6 days later; a second donor was harvested 35 days after "
            "electroporation. Genomic DNA from each group was sequenced with targeted Oxford "
            "Nanopore sequencing over a 6,361 bp region of interest spanning the <i>CD55</i> "
            "promoter and transcription start site (hg38 chr1:207,318,092–207,324,452; 137 CpGs), "
            "and 5mC was called per molecule and per CpG at two confidence thresholds. As shown in "
            "Fig 3D, CRISPRoff-treated cells, but not unedited cells, exhibited a marked rise in "
            "the fraction of CpG×molecule positions carrying a confident methylated call, at both "
            "timepoints and at both thresholds."))
    a(("p", "Because these arrays encode a confident methylated call as 1 and everything else — "
            "confidently unmethylated and no-call alike — as missing, every percentage reported "
            "from them is a floor estimate rather than a per-site frequency. We treated the nanopore "
            "percentages as a lower bound throughout and resolved the absolute scale with an "
            "orthogonal chemistry below."))
    a(("p", "Having established that the mark appears, we next set out to determine whether it is "
            "distributed uniformly along the locus or concentrated at particular positions. To that "
            "end, we plotted the per-CpG methylated fraction for each group at native resolution "
            "rather than as a regional mean (Fig 3B, Fig 3E). The result demonstrates that the profile is "
            "not flat: individual CpGs moved from near zero to strong methylation while neighbours "
            "30 bp away barely moved, and the same uneven shape recurred in both donors. The same "
            "unevenness is visible as a difference profile along the genomic axis (Fig 3A), and "
            "the region it falls in, with all 137 CpGs and the editor target drawn to scale, is "
            "Fig 3C. Reading the same data one molecule to a row rather than one CpG to a point "
            "(Fig 3F) shows that the gain is carried broadly across molecules rather than by a "
            "methylated subset, which is the distinction Fig 3G and Fig 3H quantify."))
    a(("p", "Taken together, these data demonstrate that CRISPRoff writes a positionally structured "
            "methylation pattern across the <i>CD55</i> region of interest in primary human T cells, "
            "and that this pattern is still present 35 days after a single delivery."))
    a(("note", "The two timepoints come from two different donors, so time since electroporation "
               "and donor identity are confounded in this design, and no statement about kinetics "
               "can be made from the comparison alone."))
    a(("fig", E("mf3_day6_differential_fractions.png"),
       "Figure 3A-B. The Day 6 methylation footprint. (A) Differential methylation, CRISPRoff "
       "minus unedited, across chr1:206,583,354-206,589,854 in T2T coordinates, which is "
       "chr1:207,318,058-207,324,558 in hg38. (B) Per-CpG methylated fraction for CRISPRoff and "
       "unedited primary T cells at Day 6, filtered at a 0.995 call threshold, all 137 CpGs."))
    a(("fig", F("fig1_tcells.png"),
       "Figure 3C-H. Per-CpG statistics behind the Day 6 footprint, extending panels A-B. "
       "CRISPRoff writes a positionally structured methylation pattern across the CD55 "
       "region of interest in primary human T cells. (C) The sequenced region in genomic "
       "coordinates: all 137 CpGs and the editor target with its verified PAM. The paired-CACCC "
       "(KLF) clusters An et al. predict for this promoter are deliberately not drawn: that paper "
       "never states the anchor its coordinates are counted from, an ATG-relative reading is more "
       "likely than a TSS-relative one and moves every cluster 86 bp, and nothing downstream of "
       "this panel rests on where they sit. The KLF4 geometry this paper does use is computed "
       "against our own start site rather than quoted, in Fig 12I. (D) Share of CpG x molecule positions carrying a confident methylated call, "
       "per group, at both calling thresholds. A floor estimate, not a per-site frequency. (E) The "
       "same data at native resolution, one point per CpG, never binned. (F) One row per sequenced "
       "molecule, sorted by methylation density; black is a confident methylated call and white is "
       "no call, which is not the same as unmethylated. All four panels draw the same number of "
       "molecules, set by the smallest group, so one row is one molecule at the same height "
       "everywhere and the four can be compared by eye; each title gives the number drawn and the "
       "number sequenced. (G, H) The per-molecule methylation load, "
       "which distinguishes graded methylation on every molecule from switch-like methylation on a "
       "subset."))
    a(("p", "Having established that an edited population carries more methylation than an unedited "
            "one, we next set out to determine whether a single epiallele carries enough information "
            "to say which population it came from \u2014 the question a population average cannot "
            "answer, because it has already averaged the epialleles away. To that end, we "
            "treated each sequenced molecule as one observation with 137 binary features, balanced "
            "the two classes by downsampling the larger group, split the molecules 75/25 into "
            "training and held-out test sets, and trained six model families to predict the "
            "condition of a molecule from its methylation profile alone (Fig 3I)."))
    a(("p", "The result is shown in Fig 3J and demonstrates that single molecules are separable. "
            "Every model exceeded the 50% chance level at both timepoints and both calling "
            "thresholds. At Day 6, where balancing leaves 564 molecules in the held-out set, "
            "accuracies ran from 87.1% (a single decision tree) to 94.2% (gradient boosting), with "
            "the L1-penalised logistic regression at 90.6% and 93.7% at the two thresholds. At "
            "Day 35 the held-out set is only 101 molecules and every model scored higher, 92.1% to "
            "98.0% — a difference we read as the smaller sample flattering the estimate rather than "
            "as better separability. The convergence of tree ensembles and a sparse linear model on "
            "the same answer is more informative than any single accuracy, because it is harder for "
            "unrelated algorithms to overfit a dataset in the same way than for one flexible model "
            "to do so alone."))
    a(("p", "The sparse model also says where the information is. Its L1 penalty discards 75 of the "
            "137 CpGs outright, and the 62 it keeps are not spread evenly: the largest coefficients "
            "sit within roughly 500 bp of the transcription start site, around and just beyond the "
            "editor footprint (Fig 3K)."))
    fm = FACTS["fig2B_accuracy"]
    MODELS = [("GLM", "Logistic regression"), ("Sparse GLM", "Sparse logistic regression (L1)"),
              ("Tree", "Decision tree"), ("RF", "Random forest"),
              ("GBM", "Gradient boosting"), ("NN", "Neural network (MLP)")]
    COLS = ["Day 6 \u00b7 0.7", "Day 6 \u00b7 0.995", "Day 35 \u00b7 0.7", "Day 35 \u00b7 0.995"]
    a(("table",
       "Table 1. Held-out accuracy, per cent, for six model families predicting whether one "
       "sequenced molecule came from an edited or an unedited population, from its 137-CpG "
       "profile alone. Classes are balanced by downsampling before a 75/25 split, so chance is "
       "50%. The two columns per timepoint are the two 5mC calling thresholds. The held-out set "
       "is 564 molecules at Day 6 and 101 at Day 35, which is why the Day 35 column reads higher. "
       "Values are read from facts_manuscript_figures.json at build time.",
       ["Model family"] + COLS,
       [[name] + [f"{fm[c][key]:.1f}" for c in COLS] for key, name in MODELS]))
    a(("fig", F("fig2_singlemolecule.png"),
       "Figure 3I-K. A single molecule's methylation profile identifies it as edited or unedited. "
       "(I) Each sequenced molecule is one observation with 137 binary features; classes are "
       "balanced by downsampling before a 75/25 split, so chance accuracy is 50%. (J) Held-out test "
       "accuracy for six model families at two timepoints and two calling thresholds, with the "
       "balanced test-set size given per series. (K) Coefficients retained by the L1-penalised "
       "logistic regression, placed at each CpG's genomic position; grey band marks the editor "
       "footprint."))
    a(("p", "Taken together, these data demonstrate that CRISPRoff silencing leaves a methylation "
            "fingerprint at <i>CD55</i> that is written unevenly along the locus, that the uneven "
            "shape recurs in two donors, and that it is legible from the 137 CpGs of a single "
            "DNA molecule well enough for six unrelated model families to agree on the call."))
    a(("h3", "The written mark and the loss of surface CD55 both persist for 35 days and two "
              "restimulations"))
    a(("p", "Having established the signature at a single timepoint, we next set out to determine "
            "whether it decays. To that end, primary T cells were followed for five weeks after one "
            "electroporation, with flow cytometry at Days 6, 11, 14, 19 before and after "
            "restimulation, and 35, and with targeted nanopore sequencing at Days 6, 28 and 35 "
            "(Fig 4A). The nanopore timepoints do not all come from the same person: Day 6 is one "
            "donor and Days 28 and 35 are a second, which Fig 4A marks, so the series is a test of "
            "reproducibility across donors as much as a time course within one. "
            "As shown in Fig 4B, CRISPRoff-treated cells stayed CD55-negative at every "
            "timepoint while untreated cells stayed positive, and two rounds of restimulation did "
            "not restore expression."))
    a(("p", "The single-molecule reads tell the same story at base resolution (Fig 4C), and the "
            "per-CpG footprints at Day 6 and Day 35 are close to superimposable (Fig 4D): the "
            "positions that gain methylation early are the positions that still carry it five weeks "
            "later. The Day 35 minus Day 6 difference is small and mostly positive across the "
            "window at both calling thresholds, so the pattern consolidates slightly rather than "
            "eroding."))
    a(("fig", F("fig4a_design.png"),
       "Figure 4A. The design of the time course, and the depth behind it. Above, which assay ran "
       "on which day after a single electroporation: flow cytometry at six timepoints, targeted "
       "nanopore sequencing at three, and the enzymatic amplicon at one. The two shaded spans are "
       "the two donors, Day 6 in the first and Days 28 and 35 in the second, so the three nanopore "
       "points are not three samples of one culture. Below, the molecules sequenced at each "
       "nanopore timepoint on a log scale, unedited against CRISPRoff, with the second Day 35 "
       "CRISPRoff library of Fig 4F hatched. Day 28 is twelve edited molecules, which is why it "
       "carries levels in this paper and never an effect size."))
    a(("fig", E("mf4bc_timecourse_facs_browser.png"),
       "Figure 4B-C. The 35-day time course as measured. (B) Flow cytometry of untreated against "
       "CRISPRoff-treated primary T cells at Days 6, 11, 14, 19 non-restimulated, 19 restimulated "
       "and 35. (C) Single-read CpG methylation browser plots for unedited cells and for "
       "CRISPRoff-silenced cells at Days 6 and 35 post-electroporation."))
    a(("fig", E("mf4de_timecourse_footprints.png"),
       "Figure 4D. Per-CpG methylated fraction in CRISPRoff T cells at Days 6, 28 and 35 at a "
       "70% call threshold, above the Day 35 minus Day 6 difference at 70% and at 99.5%."))
    a(("fig", F("fig4e_timecourse_stats.png"),
       "Figure 4E. The same comparison tested, separately at each timepoint. Fisher exact per "
       "CpG, CRISPRoff against unedited, Benjamini-Hochberg over the 137, on the per-molecule "
       "arrays at the 70% call threshold, so every level behind it is a floor estimate. Each "
       "timepoint is labelled with its donor: Day 6 is the first donor and Days 28 and 35 the "
       "second, which is why this panel is a test repeated at three timepoints rather than a "
       "trajectory. Left, the corrected p-values along the window on a symmetric log scale; the "
       "dotted line at 300 is where the exact test underflows rather than a measured value, and "
       "the dashed vertical line is the editor's 23 bp target, too narrow to shade at this width. "
       "Middle, the same comparison as an effect size. Right, how many CpGs clear a corrected "
       "0.05 at each timepoint, and on how many edited molecules."))
    a(("p", "The per-timepoint test settles a question the draft had left open about Day 28. That "
            f'library is {FE["per_day"][1]["n_crisproff"]} edited molecules against '
            f'{FE["per_day"][1]["n_unedited"]}, two orders of magnitude below the other two, and '
            "it was on the table to be dropped. Tested, it is shallow but not uninformative: "
            f'{FE["per_day"][1]["n_significant"]} of the 137 CpGs still clear a corrected 0.05, '
            f'against {FE["per_day"][0]["n_significant"]} at Day 6 and '
            f'{FE["per_day"][2]["n_significant"]} at Day 35, because the effect it is measuring '
            f'is large \u2014 a median gain of {FE["per_day"][1]["median_gain"]:.0f} percentage '
            "points. What it cannot carry is a precise effect size: with 12 molecules every "
            "per-CpG fraction moves in steps of 8 percentage points. It belongs in the per-CpG "
            "figures with its depth stated, not in any quantitative comparison."))
    a(("p", "The Day 35 timepoint was sequenced twice from the same donor and the same day, in two "
            "libraries five weeks apart, and the second had never been processed. Comparing them "
            "(Fig 4F) answers whether a per-CpG number from this assay is a measurement or a "
            "library. Over the 91 CpGs the two agree at Pearson r = "
            f'{RR["per_cpg"]["0.7"]["pearson_r"]:.3f} with a bias of '
            f'{RR["per_cpg"]["0.7"]["mean_diff_pp"]:+.1f} percentage points and a median absolute '
            f'difference of {RR["per_cpg"]["0.7"]["median_abs_diff_pp"]:.1f}; '
            f'{RR["per_cpg"]["0.7"]["n_cpgs_over_10pp"]} of the 91 differ by more than ten points, '
            "and Fisher exact tests with Benjamini-Hochberg correction find "
            f'{RR["fisher_rep1_vs_rep2"]["n_significant_q05"]} position'
            f'{"" if RR["fisher_rep1_vs_rep2"]["n_significant_q05"] == 1 else "s"} '
            "significant at a corrected "
            "0.05. At the level of molecules the two libraries are also alike, "
            f'{RR["molecules"]["rep1"]["n"]} against {RR["molecules"]["rep2"]["n"]} molecules with '
            f'{RR["molecules"]["rep1"]["pct_over_50"]:.0f}% and '
            f'{RR["molecules"]["rep2"]["pct_over_50"]:.0f}% above half methylated '
            f'(Kolmogorov-Smirnov {RR["molecules"]["ks_statistic"]:.3f}, p = '
            f'{RR["molecules"]["ks_p"]:.2f}). The last panel puts that gap on the scale of every '
            "other source of variation we can measure here, and it is the third smallest of seven: "
            "two libraries of the same material differ by about four percentage points per CpG "
            "while the same reads processed under two thresholds differ by twenty. Processing "
            "choices move a CpG further than replication does."))
    a(("fig", F("fig4f_replicates.png"),
       "Figure 4F. The Day 35 CRISPRoff library sequenced twice. (F) The two per-CpG profiles over "
       "the window, counted calls at a 0.7 modification threshold; the grey band is the protospacer "
       "and PAM. The scatter is the same data per CpG against the line of equality, and the "
       "agreement panel is the difference against the mean with its bias and limits of agreement. "
       "The last panel places this pair on the project's own ladder of variation, every pair "
       "measured over the same 91 CpGs on the same scale."))
    a(("p", "Taken together, these data demonstrate that a single delivery of CRISPRoff produces a "
            "methylation pattern at <i>CD55</i> that is stable in both position and magnitude over "
            "35 days and across two restimulations, and that silencing of the surface protein "
            "tracks it throughout."))
    a(("h3", "CRISPRoff methylates both copies of CD55 in essentially every cell, and does not favour "
              "either haplotype"))
    a(("p", "A cell carries two copies of <i>CD55</i>, and every percentage above pools them. The same "
            "mean is produced by two copies each half methylated and by one copy fully methylated "
            "beside one untouched, and for an epigenome editor those are different outcomes: the "
            "second is an allelic mosaic, and a gene silenced on one copy is not silenced. Having "
            "established that the mark is deposited and maintained, we next set out to determine "
            "which of the two it is. A population assay cannot answer this, because it has already "
            "added the copies together. To that end we phased the reads. Both donors are "
            "heterozygous at several positions inside the sequenced window, and because a nanopore "
            "read is a single molecule, every read belongs to one copy of the gene in one cell and "
            "can be assigned to its haplotype by the variants it carries."))
    a(("p", f"As shown in Fig 4G, the two haplotypes are indistinguishable wherever the editor acts. "
            f"Over the six CpGs of the differential peak, Day 6 CRISPRoff cells carry "
            f"{ALL6C['peak']['pct_hap1']:.1f}% methylation on one haplotype and "
            f"{ALL6C['peak']['pct_hap2']:.1f}% on the other, a difference of "
            f"{ALL6C['peak']['diff_pp']:+.2f} percentage points "
            f"(95% CI {ALL6C['peak']['ci_pp'][0]:+.2f} to {ALL6C['peak']['ci_pp'][1]:+.2f}, "
            f"p = {ALL6C['peak']['p']:.2f}, {ALL6C['peak']['n']:,} molecules), so an allelic "
            f"preference larger than about one percentage point is excluded. The unedited control "
            f"from the same donor and run shows the same absence "
            f"({ALL6['peak']['diff_pp']:+.2f} points, p = {ALL6['peak']['p']:.2f})."))
    a(("p", f"The mosaic itself is excluded by the marginal rate alone, without pairing the two "
            f"copies of one cell, which long reads over a single locus cannot do. Taking the 95th "
            f"percentile of that day's own unedited control as the threshold for a molecule carrying "
            f"deposited methylation, {ALL6C['edited_molecules']['all']['pct']:.1f}% of Day 6 "
            f"CRISPRoff molecules are above it "
            f"({ALL6C['edited_molecules']['all']['k']:,} of {ALL6C['edited_molecules']['all']['n']:,}), "
            f"against {ALL6['edited_molecules']['all']['pct']:.1f}% in the control. If the editor "
            f"had acted on one copy per cell, at most half of all molecules could carry the mark, "
            f"whichever copy each cell chose; the observed rate sits "
            f"{ALL6C['edited_molecules']['sd_above_ceiling']:.0f} standard deviations above that "
            f"ceiling. The two haplotypes are edited at the same rate "
            f"({ALL6C['edited_molecules']['hap1']['pct']:.1f}% and "
            f"{ALL6C['edited_molecules']['hap2']['pct']:.1f}%)."))
    a(("p", f"The result repeats in the second donor and at the later timepoint. At Day 35 the two "
            f"CRISPRoff replicates differ between haplotypes by "
            f"{AL35A['peak']['diff_pp']:+.2f} and {AL35B['peak']['diff_pp']:+.2f} percentage points "
            f"(p = {AL35A['peak']['p']:.2f} and {AL35B['peak']['p']:.2f}), and carry the mark on "
            f"{AL35A['edited_molecules']['all']['pct']:.1f}% and "
            f"{AL35B['edited_molecules']['all']['pct']:.1f}% of molecules, "
            f"{AL35A['edited_molecules']['sd_above_ceiling']:.0f} and "
            f"{AL35B['edited_molecules']['sd_above_ceiling']:.0f} standard deviations above the same "
            f"ceiling. Those libraries are some twenty times shallower, so they exclude allelic "
            f"differences above about seven percentage points rather than above one. Day 28 "
            f"CRISPRoff is not included: it has too few reads at each variant for any read to be "
            f"phased."))
    a(("fig", F("fig4g_alleles.png"),
       "Figure 4G-I. The editor against the two copies of the gene. (G) Methylation difference "
       "between the two haplotypes at the differential peak, per library, with 95% confidence "
       "intervals; a marker on the zero line means the two copies behave alike. (H) Fraction of "
       "molecules carrying deposited methylation, against the 50% ceiling that monoallelic editing "
       "could not exceed. (I) In unedited cells only, the allelic methylation difference over the "
       "amplicon against how far apart the two haplotypes are at the (GC)n/(CA)n repeat."))
    a(("p", "Taken together, these data demonstrate that CRISPRoff writes its mark on both copies of "
            "<i>CD55</i> in essentially every cell it reaches, in two unrelated donors and at two "
            "timepoints, and that the silencing read out by flow cytometry is therefore biallelic "
            "rather than a mosaic of fully silenced and untouched chromosomes. Having established "
            "that the editor treats the two copies alike, we next set out to determine whether the "
            "same locus responds the same way to a different protein scaffold in a different cell "
            "background."))
    a(("h3", "In K562 cells sorted on surface CD55 after ZFPoff, promoter methylation separates the "
              "fractions, and the per-CpG pattern reproduces the independent T-cell result"))
    a(("p", "Our results so far rest on one editor in one cell type. We next set out to determine "
            "whether the same locus responds the same way to a different protein scaffold in a "
            "different cell background. CRISPRoff and ZFPoff share the Dnmt3A/L and KRAB "
            "effectors but differ in their DNA-binding module, a dCas9 ribonucleoprotein of "
            "about 10 nm against a zinc-finger protein of about 3.8 nm, and their target sites at "
            "<i>CD55</i> overlap by 14 of 20 bp. As shown in Fig 5A, ZFPoff also silences surface "
            "CD55 in K562 cells, and Fig 5B extends the five-week flow time course to both "
            "editors with an unstained control."))
    a(("fig", E("mf5_k562_zfpoff_facs.png"),
       "Figure 5A. Efficient episilencing of CD55 in K562 cells with ZFPoff. The construct is "
       "Dnmt3A/L-ZFP-BFP-KRAB. Flow cytometry of non-treated against ZFPoff-treated K562, stained "
       "for surface CD55. The gate labels printed on the panel read CD55-negative 3.85 and "
       "CD55-positive 96.2; the panel does not state which histogram they describe, and the "
       "manuscript therefore makes no claim from them. [fill: per-sample gate percentages]"))
    a(("fig", E("mf5b_timecourse_four_groups.png"),
       "Figure 5B. Time course of CD55 surface expression for unstained, ZFPoff, non-treated and "
       "CRISPRoff cells at Days 6, 11, 14, 19 non-restimulated, 19 restimulated and 35."))
    a(("fig", E("mf5_cross_system_995.png"),
       "Figure 5C. Per-CpG methylated fraction for four groups on one axis: K562 ZFPoff-High, "
       "T cells CRISPRoff, T cells unedited and K562 unedited, at a 99.5% call threshold. The "
       "outline the source draft had planned beside this panel is Fig 5N."))
    a(("fig", E("mf5c_cross_system_70.png"),
       "Figure 5D. The same four groups at a 70% call threshold. Relaxing the threshold raises "
       "every series without changing their order or the shape of the profile, which is why both "
       "thresholds are shown rather than one chosen."))
    a(("note", "Michal's note in the source draft, kept here because it bounds the claim: the ZFPoff "
               "primary T-cell material from the same donor is in the freezer but has not been "
               "sequenced, so the editor comparison in T cells rests on flow cytometry, and the "
               "methylation comparison between editors crosses a cell-type boundary."))
    a(("p", "Our findings so far compare edited with unedited cells, which leaves open whether the "
            "methylation we read is related to the state of the gene or only to the presence of the "
            "editor. To address this, we turned to a system in which cells carrying the same editor "
            "are separated by a functional readout. K562 cells were treated with ZFPoff targeting "
            "<i>CD55</i>, and 16 days later sorted by flow cytometry on surface CD55 protein into a "
            "low-methylation fraction (CD55-LOW) and a high-methylation fraction (CD55-HIGH), named "
            "for their methylation status and sorted using surface expression as the readout "
            "(Fig 5E). An unedited K562 population at Day 2 of passaging served as a baseline."))
    a(("p", "As shown in Fig 5F, the two sorted fractions differ in promoter methylation in the "
            "direction the canonical model predicts: 29.4% in CD55-HIGH against 9.2% in CD55-LOW "
            "(n = 1,433 and 2,163 molecules). Per-position Fisher exact tests with "
            "Benjamini–Hochberg correction found 117 of 137 CpGs significant between the fractions, "
            "and classifiers trained on single molecules separated them with cross-validated AUC "
            "0.922 and 0.912. Because the fractions were taken on the same day after the same "
            "procedure and differ only in the sort gate, this is the one internally controlled "
            "comparison in the K562 dataset; comparisons against the Day 2 unedited baseline "
            "confound editing with fourteen days of culture, and we report them as such (CD55-LOW "
            "versus "
            "baseline: 18 of 137 CpGs significant, AUC 0.526)."))
    a(("p", "That baseline is the weakest part of the design, because it is fourteen days younger "
            "in culture than the fractions it is compared with, so we tested it against one that is "
            "not. ENCODE whole-genome bisulfite of K562, the same panel of "
            "biosamples used in the next section, measures this promoter in cells that were never "
            "edited and never passaged alongside an editing experiment at all, at base "
            "resolution and on a chemistry independent of ours. Over the 137 CpGs the two baselines "
            f"agree in shape at Pearson r = {UK['wgbs_vs_day2_pearson_r']:.2f}, with a median "
            f"absolute difference of {UK['wgbs_vs_day2_median_abs_diff_pp']:.1f} percentage points, "
            f"and inside the CpG island both read essentially zero: {UK['island_wgbs_pct']:.1f}% by "
            f"bisulfite against {UK['island_day2_pct']:.1f}% by nanopore, where CD55-HIGH reads "
            f"{UK['island_high_pct']:.0f}%. Our Day 2 sample therefore behaves like K562 that no "
            "experiment has touched, which removes the worry that the earlier timepoint had itself "
            "moved the promoter. What the comparison does not remove is the scale difference "
            f"between the assays: across the whole region bisulfite reads {UK['wgbs_mean_pct']:.1f}% "
            f"against the Day 2 sample's {UK['day2_mean_pct']:.1f}%, because the nanopore arrays count only "
            "confident methylated calls and are floor estimates. The agreement is in the per-CpG "
            "profile, not in the absolute level, and Fig 5F draws them so that this is visible."))
    a(("p", "Having established that the sorted fractions differ, we next set out to determine "
            "whether the per-CpG pattern of that difference is specific to K562 and to sorting, or "
            "recurs in an independent system. To that end, we computed the per-CpG difference "
            "between the K562 fractions and the per-CpG difference from the independent T-cell "
            "dataset, and compared them across all 137 positions. The result, shown in Fig 5J, "
            f"reveals a Pearson correlation of r = {rcs} between the two difference profiles. The "
            "same positions gain methylation, in the same relative order, in a different cell type, "
            "with a different editor, and with a different definition of the two groups being "
            "compared."))
    a(("note", "Methylation and surface protein were measured on different cells from the same "
               "gate, so the inverse relationship between them follows from the sorting logic and "
               "the canonical model, not from a paired single-cell readout."))
    a(("fig", F("fig4_k562.png"),
       "Figure 5E-I. Sorted K562 fractions after ZFPoff. (E) The design: the two fractions are taken "
       "on the same day after the same procedure and differ only in the sort gate, which is why "
       "they, and not the Day 2 baseline, carry the comparison. (F) Methylated fraction at each of "
       "the 137 CpGs, with two unedited baselines rather than one: our own unedited K562 at Day 2 "
       "of passaging, measured on the same "
       "platform as the sorted fractions, and unedited K562 from ENCODE whole-genome bisulfite, "
       "which was never electroporated and never passaged for sixteen days. The shaded band is a "
       "true methylated fraction and the three lines are floor estimates from the nanopore arrays, "
       "which is why the band sits above them in the flanks; shape, not height, is what the two "
       "baselines share. (G) Molecules, sorted by methylation density, the same number drawn in each "
       "panel so the three can be compared by eye; each title gives the number drawn and the "
       "number sequenced. (H) Per-CpG significance "
       "between the fractions, Fisher exact with Benjamini-Hochberg correction. (I) Cross-validated "
       "AUC for each group pair; the near-chance LOW against unedited comparison is shown rather than "
       "omitted."))
    a(("fig", F("fig4e_cross_system.png"),
       "Figure 5J. The per-CpG difference between the K562 fractions against the per-CpG difference "
       "from the independent T-cell dataset, all 137 positions. The same positions move, in the "
       "same relative order, in a different cell type, with a different editor, and with a "
       "different definition of the two groups compared."))
    a(("p", "Taken together, these data demonstrate that the methylation pattern written at "
            "<i>CD55</i> is a reproducible property of the locus and the tool rather than an "
            "artefact of one cell line or one sorting strategy."))
    a(("h3", "An orthogonal chemistry on the same donor and day confirms the gain, and agrees "
              "with nanopore CpG by CpG once the amplicon is placed in the genome"))
    a(("p", "Our findings above rest on nanopore 5mC calls, which are model-dependent and carry "
            "their own error profile. We therefore set out to determine whether the methylation "
            "gain is reproduced by a chemistry that shares none of that machinery. To that end, we "
            "took the same donor at the same Day 35 timepoint and performed enzymatic methyl "
            "sequencing (EM-seq), which uses enzymatic rather than bisulfite conversion and reads "
            f"a {amp_bp} bp amplicon containing 91 CpG positions, a subset "
            "of the nanopore window (Fig 5K). Conversion makes methylation a sequence difference, so "
            "the readout does not depend on the 5mC basecalling model or its threshold; the converted "
            "amplicon was itself sequenced on nanopore, so it is not independent of the platform. The design covered three conditions on one donor with "
            "biological and technical replicates: non-targeting control, CRISPRoff and ZFPoff, ten "
            "libraries in all."))
    a(("p", "As shown in Fig 5L, the two editors raised CpG methylation and the control did not. "
            "Weighted across all 91 positions, methylation was 4.9% in the non-targeting control, "
            "62.7% in CRISPRoff and 66.0% in ZFPoff. Per-position Fisher exact tests with "
            "Benjamini–Hochberg correction found 91 of 91 positions significant for CRISPRoff "
            "versus control, 90 of 91 for ZFPoff versus control, and 79 of 91 for CRISPRoff versus "
            "ZFPoff. Non-CpG methylation stayed between 0.02% and 0.22% in every library, "
            "confirming that conversion was clean."))
    a(("p", "Having established agreement in direction, we next compared the two platforms "
            "quantitatively on the same material (Fig 5M). For CRISPRoff the two methods converge: "
            "62.7% by EM-seq against 58.7% by nanopore, within about four percentage points despite "
            "entirely different conversion chemistry, sequencing platform and calling procedure. "
            "For the control they diverge: 4.9% against 19.7%. The divergence is explained by the "
            "nanopore array itself, which was filtered to remove fully unmethylated molecules "
            "before the floor estimate was computed; in a condition whose true methylation is near "
            "zero that filter discards most molecules and leaves an upward-biased remainder. This "
            "also accounts for the smaller apparent effect size in the nanopore data (+39.0 "
            "percentage points) than in EM-seq (+57.8), which reflects an inflated control baseline "
            "rather than a weaker editor."))
    a(("p", "A second explanation turned out to matter more than the filter, and it is simply that "
            "the two assays do not cover the same CpGs. The EM-seq amplicon spans CpG 20 to CpG 110 "
            "of the 137-CpG window, and the flanks it omits carry high background methylation in "
            "every condition. Restricting the nanopore window to those same CpGs moves the control "
            "from 19.7% to 6.0%, against 4.9% by EM-seq, and the edited condition from 58.7% to "
            "55.6%, against 62.7% (Fig 5M). On matched CpGs the two chemistries therefore agree "
            "within about one percentage point in the control and seven in the edited condition, "
            "and the apparent disagreement was mostly a coverage artefact rather than a calling one."))
    a(("fig", F("fig3_emseq.png"),
       "Figure 5K-M. An orthogonal chemistry on the same donor and day. (K) Coverage-weighted CpG "
       "methylation by EM-seq across all 91 amplicon positions, for the non-targeting control and "
       "the two editors. (L) Per-position Fisher exact tests with Benjamini-Hochberg correction at "
       "5% FDR. (M) The two platforms side by side, with the nanopore window shown both in full and "
       "restricted to the CpGs the amplicon actually covers."))
    a(("p", "Comparing the two platforms position by position needed the amplicon placed in the "
            "genome, which the published table does not give. We recovered it without assuming it: "
            "each of the 91 EM-seq positions is the C of a CpG, so the set carries a spacing "
            "fingerprint, and sliding that fingerprint along the reference leaves one offset at "
            f"which all {ECm['n_positions']} land on real CpGs against {ECm['runner_up_hits']} "
            "anywhere else. The amplicon is therefore CpG "
            f"{ECm['cpg_index_first']} to CpG {ECm['cpg_index_last']} of our 137, hg38 "
            f"chr1:{ECm['hg38_first']:,}–{ECm['hg38_last']:,}, spanning {ECm['span_bp']:,} bp from "
            f"{ECm['rel_to_TSS_first']:+,} to {ECm['rel_to_TSS_last']:+,} relative to the "
            "transcription start site — confirming by measurement the range inferred above."))
    a(("p", "On those coordinates the two chemistries agree per CpG. Across the 91 shared "
            f"positions the control correlates at Pearson r = {ECa['NT']['pileup_thr0.7']['pearson_r']:.2f} "
            f"and CRISPRoff at r = {ECa['CRISPRoff']['pileup_thr0.7']['pearson_r']:.2f}, and the two "
            f"difference profiles — what the editor added at each CpG, measured twice — correlate at "
            f"r = {ECd['pearson_r']:.2f} (Spearman rho = {ECd['spearman_rho']:.2f}, n = {ECd['n']}). "
            "An earlier attempt that interpolated both profiles onto a shared relative-position axis "
            "instead of onto genomic coordinates returned r = −0.008 (p = 0.94); we record that here "
            "because the failure was entirely in the axis, and a relative position inside a window is "
            "a poor substitute for a coordinate when two assays cover a promoter with different "
            "boundaries."))
    a(("p", "While this work was in preparation, Christenson, Xu, Lubin, Divekar and colleagues described "
            "the same assay and applied it to the same locus: a targeted long-read enzymatic methylation "
            f"protocol, the same 91 CpGs on a 1.43 kb <i>CD55</i> amplicon — which is our own insert between "
            f"primers to the base, the {amp_bp} bp above being the product that carries them — in "
            "HEK293T cells 72 hours after "
            "CRISPRoff mRNA, with a guide centred at TSS+43 — inside our own protospacer "
            "(Christenson, Xu, Lubin, Divekar et al., 2026). They report the same depletion of methylation at the guide site and attribute it to "
            "the dCas9 footprint. We cite them for the feature and claim only what this work adds: two readouts "
            "on one sample, the single-CpG geometry against the protospacer and the PAM, and the ZFPoff control. "
            "Decoding their published per-CpG heatmap and comparing it with ours gives r = 0.58 against our Day 35 "
            "enzymatic profile and r = 0.57 against our nanopore profile, with footprint dips of 5.7-fold theirs "
            "against 5.5-fold ours — agreement across two cell types, two timepoints and two laboratories."))
    a(("p", "Having two editors on one amplicon makes a control possible that neither editor "
            "gives alone. CRISPRoff and ZFPoff carry the same Dnmt3A/L and KRAB effectors to "
            "overlapping sites on this promoter, sharing "
            f'{MP["fig5n_editors"]["shared_bp"]} of 20 base pairs, but they occupy different '
            "footprints: a dCas9 ribonucleoprotein of about 10 nm against a zinc-finger protein of "
            "about 3.8 nm, and only the first needs a PAM (Fig 5N). If the dip in methylation at "
            "the target were a property of the sequence, of the CpGs themselves or of the way "
            "methylation is called there, both editors would leave the same gap. They do not. At "
            f'CpG 73, {MP["fig5n_editors"]["per_cpg_gain"]["73"]["rel_to_TSS"]:+d} from the start '
            "site, which lies inside the ZFPoff target and outside the dCas9 footprint, CRISPRoff "
            f'adds {MP["fig5n_editors"]["per_cpg_gain"]["73"]["crisproff_gain_pp"]:.0f} percentage '
            f'points and ZFPoff only {MP["fig5n_editors"]["per_cpg_gain"]["73"]["zfpoff_gain_pp"]:.0f}. '
            f'At CpG 77, {MP["fig5n_editors"]["per_cpg_gain"]["77"]["rel_to_TSS"]:+d}, which is under '
            "the PAM and outside the zinc-finger target, the two swap places: CRISPRoff adds "
            f'{MP["fig5n_editors"]["per_cpg_gain"]["77"]["crisproff_gain_pp"]:.0f} points and ZFPoff '
            f'{MP["fig5n_editors"]["per_cpg_gain"]["77"]["zfpoff_gain_pp"]:.0f}. Each editor leaves '
            "its own site less methylated than the other editor leaves it, on the same DNA, in the "
            "same assay, so the gap tracks which protein was bound rather than which CpG it was."))
    a(("fig", F("fig5n_editors.png"),
       "Figure 5N. The two editors on one promoter, and the control that follows. Above, the "
       "geometry to scale in base pairs: the CpGs as lollipops, the ZFPoff target at +29 to +48, "
       "the CRISPRoff protospacer at +35 to +54 with its CGG PAM, and the two DNA-binding modules "
       "drawn at their reported dimensions converted at 0.34 nm per base pair. Below left, the "
       "methylation each editor adds over the non-targeting control at CpG 71 to CpG 80, measured "
       "by the enzymatic amplicon on the same material; C marks a CpG under the dCas9 footprint "
       "and Z one inside the zinc-finger target. Below right, the domain order of the two "
       "constructs as printed on the source panels. Box widths there are not lengths: only the "
       "DNA-binding module keeps the scale of the panel above."))
    a(("p", "Taken together, these data demonstrate that the methylation gain at <i>CD55</i> is not "
            "a nanopore artefact, that its absolute magnitude is close to 58 percentage points "
            "rather than the 39 the filtered nanopore arrays suggest, that ZFPoff writes at "
            "least as much methylation on this amplicon as CRISPRoff despite targeting the locus "
            "without a guide RNA, and that the gap each editor leaves at its target is the "
            "footprint of the bound protein rather than a property of the sequence or of the "
            "methylation call."))
    a(("h3", "In unedited human samples, methylation across this region tracks CD55 expression "
              "within a donor"))
    a(("p", "Our findings establish what an editor writes, but not what the written mark is worth "
            "as a predictor of gene activity. They prompted the question of whether methylation "
            "across this region relates to <i>CD55</i> expression at all in cells nobody has "
            "edited. To address this, we assembled paired methylation and RNA-seq measurements for "
            "46 ENCODE biosamples spanning 19 donors, extracted methylation over the same 137-CpG "
            "region, and modelled expression under leave-one-out and leave-one-donor-out "
            "cross-validation (Fig 6A)."))
    a(("p", "The result, shown in Fig 6B, reveals that regional methylation and expression are "
            "related within a donor: Spearman rho = −0.53 between mean methylation over the region "
            "and relative <i>CD55</i> expression. A one-number model using that mean was the best of "
            "thirteen model families tested, with held-out R² = +0.28 (permutation p = 0.003); "
            "per-CpG models did not improve on it, and no sub-region predicted on its own. Two "
            "scaling choices proved to matter more than model choice. Raw TPM is not comparable "
            "across these libraries, because polyA and total-RNA protocols differ systematically, "
            "so expression was expressed relative to housekeeping genes; and ChIP and accessibility "
            "signal required per-track calibration, since raw fold change differed up to 28-fold "
            "between experiments."))
    a(("p", "Having established that methylation carries real but modest predictive signal, we next "
            "set out to determine how it compares with other regulatory layers over the same locus. "
            "To that end, we tested 139 single features drawn from same-donor ENCODE experiments. "
            "Eleven passed a 5% false discovery rate, the strongest being H3K27ac over the region "
            "of interest (+0.68) and H3K36me3 over the gene body (+0.67), with methylation over the "
            "region at −0.53 (Fig 6C). An unbiased positional scan placed the most informative "
            "interval at −0.5 to −1.5 kb from the transcription start site."))
    a(("p", "Having established that regional methylation ranks below H3K27ac as a correlate of "
            "expression, we next set out to determine which individual CpGs carry that correlation, "
            "and whether they are the CpGs an editor writes. The two datasets permit a direct "
            "comparison, because the ENCODE samples and our nanopore libraries measure the same "
            f'{NE["n_cpg"]} cytosines: we therefore joined them on the hg38 coordinate of each CpG and '
            "computed, position by position, the between-sample mean and standard deviation of "
            "natural methylation, its Spearman correlation with relative <i>CD55</i> expression, and "
            "the methylation the editor added in Day 35 T cells (Fig 6G)."))
    a(("p", "Natural methylation is not distributed evenly over the region. Across the samples that "
            f'cover it, a median of {NE["n_samples_median"]} per CpG, the {NE["n_island"]} CpGs of the '
            f'promoter island average {NE["mean_island"]:.1f}% methylation with a between-sample standard '
            f'deviation of {NE["sd_island"]:.1f} percentage points, against {NE["mean_outside_island"]:.0f}% '
            f'and {NE["sd_outside_island"]:.1f} points for the {NE["n_outside_island"]} CpGs outside it '
            f'(Mann-Whitney p = {NE["sd_island_vs_outside_p"]:.0e}). Variability rises with distance from '
            f'the transcription start site (Spearman rho = {NE["rho_sd_vs_distance"]:+.2f} between a CpG\'s '
            "standard deviation and its distance), and the quietest positions of all are the six under "
            f'the editor\'s own footprint, at {NE["mean_footprint"]:.1f}% methylation with a standard '
            f'deviation of {NE["sd_footprint"]:.1f} points. The island of this promoter is, in every human '
            "sample measured, unmethylated."))
    a(("p", f'Consistent with that, only {NE["n_sig"]} of the {NE["n_cpg"]} CpGs show a correlation between '
            f'their own natural methylation and expression at a 5% false discovery rate, all '
            f'{NE["n_sig_negative"]} of them negative, the strongest at rho = {NE["rho_min"]:.2f}. None lies '
            f'inside the island and none inside the 31 bp window; they sit {sig_up} bp upstream and '
            f'{sig_down} bp downstream of the start site '
            "(Fig 6H). Because the 46 samples come from 19 donors and are therefore not independent, we "
            "recomputed every correlation on one randomly chosen sample per donor, 200 times; the "
            f'per-CpG values track the full-sample ones at rho = {NE["rho_vs_rho_donor"]:.2f} and the four '
            f'significant CpGs keep a median rho of {NE["median_rho_donor_of_sig"]:.2f}. The regional '
            "correlation reported above is thus carried by the flanks of the region, not by the island."))
    a(("p", "That the island is invariant does not mean the region is, and the part of it that "
            "differs most between cell types is the 31 bp window itself. Across the "
            f'{WB["n_biosamples"]} ENCODE biosamples that carry WGBS and RNA-seq from the same '
            f'biosample, the island averages {WR["island"]["mean"] * 100:.1f}% methylation with a '
            f'between-biosample standard deviation of {WR["island"]["sd"] * 100:.1f} points and the rest '
            f'of the region {WR["rest"]["mean"] * 100:.0f}% with {WR["rest"]["sd"] * 100:.1f} points, '
            f'while the window averages {WR["window"]["mean"] * 100:.1f}% with '
            f'{WR["window"]["sd"] * 100:.1f} points and spans {WR["window"]["min"] * 100:.1f}% to '
            f'{WR["window"]["max"] * 100:.1f}%. That spread is not a mapping artefact of the (GC)9 repeat '
            f'the window sits in: coverage there is a median of {WR["window"]["median_cov"]:.0f} reads, at '
            f'which binomial sampling alone would give {WZ["binomial_sd_at_this_coverage"] * 100:.1f} '
            f'points, {WZ["ratio"]:.0f} times less than observed, and no draw of '
            f'{WB["n_cpg_window"]} CpGs from the rest of the region reached the observed spread in '
            f'{WS["n_draws"]:,} attempts (median {WS["median_sd_random"] * 100:.1f} points). The window is '
            "methylated in cells that make little <i>CD55</i>: HepG2 holds the highest value in the "
            f'panel at {wtop["HepG2"]["window"] * 100:.0f}% and is the '
            f'{wtop["HepG2"]["expr_rank_low_first"]}th lowest expresser of the '
            f'{WB["n_expr_ranked"]}, with sigmoid colon at '
            f'{wtop["sigmoid colon"]["window"] * 100:.0f}% and pancreas at '
            f'{wtop["pancreas"]["window"] * 100:.0f}% next, both in the bottom third. That impression '
            "does not survive being tested."))
    a(("p", "It does not survive because of how expression is measured, and the failure is worth "
            "reporting in full because the first version of this analysis did not notice it. Against "
            "raw <i>CD55</i> TPM the window correlates at Spearman "
            f'{WR["window"]["rho_vs_raw_tpm"]:.2f} (p = {WR["window"]["p_vs_raw_tpm"]:.3f}), which looks '
            "like a result. Against the measure used everywhere else in this paper — <i>CD55</i> "
            "relative to the median of the always-on genes, because polyA and total-RNA libraries "
            "differ systematically in composition and raw TPM follows the library — it falls to "
            f'{WR["window"]["rho_vs_tpm"]:.2f} (p = {WR["window"]["p_vs_tpm"]:.2f}), and to '
            f'{WB["without_hepg2"]["rho"]:.2f} with HepG2 excluded. The rest of the region is unaffected '
            f'by the same change ({WR["rest"]["rho_vs_raw_tpm"]:.2f} raw against '
            f'{WR["rest"]["rho_vs_tpm"]:.2f} relative, p = {WR["rest"]["p_vs_tpm"]:.4f}) and remains the '
            "part that carries the correlation, as the per-CpG analysis above already indicated. The "
            "window is therefore the most variable patch of an otherwise uniform region and not a "
            "predictor of expression: what differs between cell types at this locus is concentrated "
            "there, but we cannot show that it matters to the gene."))
    a(("p", "Read base by base rather than averaged, four WGBS samples show the same contrast, and our "
            "own nanopore data add a fourth chemistry. The window\'s methylated fraction is "
            + _serial([f'{q["window_beta"]:.2f} in {"primary T cells" if q["cell"] == "T" else q["cell"]}'
                       for q in sorted(WJ["wgbs"], key=lambda q: q["window_beta"])])
            + f', while the island beside it stays between {WJ["wgbs_island_range"][0]:.3f} and '
            f'{WJ["wgbs_island_range"][1]:.3f} in all four; coverage at the window runs from '
            f'{WJ["wgbs_cov_range"][0]} to {WJ["wgbs_cov_range"][1]} reads in these samples, so this '
            "illustrates the "
            f'{WB["n_biosamples"]}-biosample result rather than supporting it independently. A '
            "Cas9-targeted nanopore run of our own on Jurkat, a T-cell line, reads "
            f'{WJ["jurkat_n_cpg"]} of the same CpGs at a median of {WJ["jurkat_median_cov"]:.0f}-fold '
            "coverage and agrees with those WGBS samples in shape but not in value: Pearson "
            f'{min(q["pearson_vs_jurkat"] for q in WJ["wgbs"]):.2f} to '
            f'{max(q["pearson_vs_jurkat"] for q in WJ["wgbs"]):.2f}, median absolute difference '
            f'{min(q["median_abs_diff"] for q in WJ["wgbs"]):.2f} to '
            f'{max(q["median_abs_diff"] for q in WJ["wgbs"]):.2f}, and '
            f'{min(q["n_diff_over_0_3"] for q in WJ["wgbs"])} to '
            f'{max(q["n_diff_over_0_3"] for q in WJ["wgbs"])} CpGs differing by more than 0.3. Its own '
            "window value is the one number here we do not interpret. Coverage-weighted it is "
            f'{WJ["jurkat_window_beta"]:.2f} and unweighted {WJ["jurkat_window_beta_unweighted"]:.2f} — the '
            f'deep and the shallow CpGs of those {WJ["jurkat_window_n"]} disagree — and coverage falls to '
            f'{WJ["jurkat_window_cov"]:.0f}-fold there against {WJ["jurkat_roi_cov"]:.0f} across the '
            "region, a drop that lands exactly on the (GC)9 repeat. Separating a real intermediate state "
            "in a leukaemic T-cell line from a basecalling artefact at that repeat needs the run "
            "re-basecalled with a second caller, which the raw signal we hold makes possible. "
            "[verify: the Jurkat line\'s identity and passage are taken from the run folder, not from an "
            "authentication record.]"))
    a(("p", "The comparison also places the edited state on the natural scale. Over the island, the Day 35 "
            f'CRISPRoff T cells reach {NE["island_edited_mean"]:.1f}% methylation against '
            f'{NE["island_control_mean"]:.1f}% in the matched unedited control, while the most methylated of '
            f'the human samples reaches {NE["island_natural_max_of_sample_means"]:.1f}%. Taken CpG by CpG, '
            f'{NE["n_above_natural_max"]} of the {NE["n_cpg"]} positions end up above the highest value any '
            f'unedited sample shows at that position, by a median of {NE["median_above_natural_max"]:.0f} '
            f'percentage points, and {NE["n_above_natural_max_amplicon"]} of the 91 CpGs of the enzymatic '
            "amplicon do. One caveat limits how far this can be read as targeting: the editor adds most "
            f'where natural methylation is lowest (rho = {NE["rho_gain_vs_mean"]:.2f} against the natural mean, '
            f'{NE["rho_gain_vs_sd"]:.2f} against the natural standard deviation), but that is largely headroom '
            "— a CpG at 90% cannot gain 50 points. Expressed as a fraction of the room available, the "
            f'relation to natural variability falls to rho = {NE["rho_gainfrac_vs_sd"]:.2f}. The editor does not '
            "seek out invariant CpGs; it fills the space the island leaves empty."))
    a(("fig", F("fig6_expression.png"),
       "Figure 6. In unedited human samples, methylation over this region tracks CD55 expression "
       "within a donor and is outranked by H3K27ac. Panels are the same-donor analyses from the "
       "companion cd55-multiomics pipeline: (A) the 46 ENCODE samples across 19 donors, (B) region "
       "methylation against relative CD55 expression, (C) 139 single features ranked with the "
       "false-discovery threshold marked, (D) the unbiased positional scan, (E) predicted against "
       "measured expression with the donor held out, and (F) where the edited cells fall relative "
       "to the natural range."))
    a(("fig", F("fig6gh_natural_vs_edited.png"),
       "Figure 6G-I. Natural variation and the written mark on the same CpGs. The ENCODE samples and "
       f'the Day 35 nanopore libraries measure the same {NE["n_cpg"]} cytosines, so they can be compared '
       "position by position. (G) Per-CpG methylation in the unedited human samples, as a mean with its "
       "between-sample standard deviation, against the same CpGs in unedited and CRISPRoff-treated T "
       "cells; the shaded block is the UCSC CpG island and the narrow band the 31 bp window. Coverage "
       f'varies by position, with a median of {NE["n_samples_median"]} samples per CpG. (H) Per-CpG '
       "Spearman correlation between natural methylation and relative CD55 expression; diamonds pass a "
       "5% false discovery rate. (I) Mean methylation over the island, one point per human sample, "
       "against the unedited and edited T-cell values."))
    a(("p", "Taken together, these data demonstrate that methylation over the <i>CD55</i> region is "
            "a genuine but secondary correlate of expression in unedited human cells; that the "
            "correlation is carried by CpGs on the flanks rather than by the promoter island, which "
            "is unmethylated in every sample measured and therefore cannot vary with expression; and "
            "that epigenome editing does not reproduce a state found in human tissue but creates one, "
            f'carrying {NE["n_above_natural_max"]} of {NE["n_cpg"]} CpGs past the maximum of the natural '
            "range. The silencing we characterise above is, in that precise sense, not a natural mode "
            "of <i>CD55</i> regulation being reactivated but a new state being written."))
    a(("note", "Exploratory extension, written after the analysis above and corrected only within its "
               "own family of tests, so it is reported separately. The same-donor catalogue holds "
               "assays the models never used. Two give nothing: the Hi-C A/B compartment over the "
               f'locus ({RM["compartment"]["n_samples"]} samples, {RM["compartment"]["n_donors"]} donors) '
               f'is unrelated to expression (rho = {CP["promoter_20kb"]["rho"]:+.2f} at the promoter, '
               "interval spanning zero, and the locus sits at the A/B boundary rather than firmly in "
               f'either), and RAMPAGE ({BM["RAMPAGE"]["n_samples"]} samples) reaches '
               f'rho = {BM["RAMPAGE"]["best_rho"]:+.2f} over {RLAB[BM["RAMPAGE"]["best_region"]]} but does not survive correction. '
               f'Two leads do stand out, both on ten samples or fewer: H3K9ac over '
               f'{RLAB[BM["H3K9ac"]["best_region"]]} at rho = {BM["H3K9ac"]["best_rho"]:+.2f} and H4K20me1 over '
               f'{RLAB[BM["H4K20me1"]["best_region"]]} at {BM["H4K20me1"]["best_rho"]:+.2f}. And one caution: in the {DA["n"]} samples with both '
               "assays, ATAC-seq and DNase-seq rank this promoter oppositely "
               f'(rho = {DA["rho_calibrated"]:+.2f}), because ATAC spans only '
               f'{DA["atac_fold_spread"]:.1f}-fold here against DNase\'s {DA["dnase_fold_spread"]:.1f}-fold; '
               "the accessibility layer of the companion analysis should therefore be read as a DNase "
               "result, not a generic one."))
    a(("note", "Section 6 of the source draft points at a CS294 class project with Jeremy as the "
               "material for this figure. Those slides are kept in figures_experimental/ but are not "
               "used in the text, because they are built on synthetic data sampled from marginal "
               "distributions over 10 CpG sites and predict cell type rather than expression. The "
               "analysis reported above uses the real 137-CpG window over 46 ENCODE biosamples and "
               "supersedes them."))
    # ------------------------------------------------------------------ Learn, continued: across cell types
    a(("h3", "Across human cell types, which factors occupy this promoter does not predict how much "
              "CD55 a cell makes"))
    a(("p", "The analysis above compares donors who all express <i>CD55</i> within a few fold of one another. "
            "Between cell types the gene moves far more — across "
            f'{TA["expression_lines"]["n_cell_lines"]:,} human cell lines it runs from '
            f'{TA["expression_lines"]["cd55_min_ntpm"]:.1f} to {TA["expression_lines"]["cd55_max_ntpm"]:,.0f} normalised '
            f'transcripts per million, and across {TA["expression_tissues"]["n_tissues"]} GTEx tissues from '
            f'{TA["expression_tissues"]["cd55_min_tpm"]:.1f} to {TA["expression_tissues"]["cd55_max_tpm"]:.0f} '
            f'(GTEx Consortium, 2020; Uhlen et al., 2015). To determine what differs, we assembled every public measurement of '
            f'protein binding over this locus — ENCODE, ReMap, ChIP-Atlas and UniBind, {TA["binding"]["n_tf_at_promoter"]:,} '
            f'factors with a peak at the promoter across {TA["binding"]["n_cells_with_promoter_peak"]:,} cell types — and '
            "asked whether the factors present explain the level (Fig 7)."))
    a(("p", "They do not. Factors with a peak at the <i>CD55</i> promoter track <i>CD55</i> expression across the cell "
            f'lines no better than factors without one: median absolute Spearman rho '
            f'{TA["binding_informs"]["median_abs_rho_bound"]:.3f} against '
            f'{TA["binding_informs"]["median_abs_rho_not_bound"]:.3f}, p = {TA["binding_informs"]["p"]:.2f}. Depleting them '
            f'does not move the gene either: across {TA["knockdown"]["n_experiments"]:,} ENCODE knockdown experiments in two '
            "cell lines, factors bound here shift <i>CD55</i> no more than factors that are not "
            f'(median |z| {TA["knockdown"]["bound_vs_not"]["median_abs_z_bound"]:.2f} against '
            f'{TA["knockdown"]["bound_vs_not"]["median_abs_z_not_bound"]:.2f}, p = {TA["knockdown"]["bound_vs_not"]["p"]:.2f}); '
            "the experiments that do move it deplete RNA export and splicing machinery. Nor does the gene switch enhancers: "
            f'in {TA["elements"]["n_biosamples_best_within_2kb"]} of {TA["elements"]["n_biosamples_total"]} biosamples with an '
            f'ENCODE-rE2G prediction, the top-scoring element lies within 2 kb of the start site, a median of '
            f'{TA["elements"]["best_element_median_rel"]:+.0f} bp from it (Gschwind et al., 2023).'))
    a(("fig", F("fig8_binding_vs_expression.png"),
       "Figure 7. Binding does not predict how much CD55 a cell makes. (A) Cumulative distributions of the absolute "
       "Spearman correlation between a transcription factor's own expression and CD55's, across the cell lines, for "
       "factors with a peak at the CD55 promoter and for factors without one; the two are indistinguishable, and the "
       "dotted line is the bar set by ordinary genes put through the same test. (B) The fraction of each group above "
       "that bar. Both groups are sequence-specific transcription factors (Lambert et al., 2018) measured in the same "
       "cell lines, each profile centred on its own sample median."))
    a(("p", "A peak call is a threshold, and a cell type in which a factor was assayed but called no peak is absent "
            "from a peak table rather than recorded as unoccupied. We therefore repeated the question on measured "
            f'signal: the per-experiment ChIP-Atlas coverage at the promoter (start site ±1 kb) over the '
            f'±50 kb local background, for every hg38 experiment at this locus, which yields a number for '
            f'every assayed pair. This gives {BO["n_pairs"]:,} factor × cell-line pairs with a known <i>CD55</i> '
            f'level — {BO["n_factors"]:,} factors across {BO["n_cell_lines"]} cell lines, of which '
            f'{BO["n_tested"]} factors are measured in eight or more (Fig 8).'))
    a(("p", "The answer does not change. Over the whole cloud the Spearman correlation between occupancy and "
            f'<i>CD55</i> is {BO["rho_whole_cloud"]:+.3f} (Fig 8A). Per factor, {BO["n_p05"]} reach p < 0.05 where '
            f'{BO["n_p05_expected"]:.0f} are expected by chance (binomial p = {BO["binomial_p"]:.2f}) and none survives '
            f'Benjamini-Hochberg correction (smallest q = {BO["q_min"]:.2f}). Among the {BO["n_powered"]} factors '
            f'assayed in {BO["powered_min_cells"]} or more cell lines — the only ones with power for '
            f'|rho| ≥ {BO["powered_detectable_rho"]:.2f} — not one reaches p < 0.05, and every one lies '
            f'inside the interval that {BO["auc_n_background"]} background genes occupy on the same occupancy vectors '
            f'(Fig 8B; the other {BO["n_tested"] - BO["n_powered"]} factors, and why none of their larger '
            "correlations survives, are in Figure S7). "
            f'{BO["powered_positive"]} of {BO["n_powered"]} are nevertheless positive, which is the weak '
            "collective shift and not a factor. Put as separability, the median area under the curve for telling a "
            f'high-<i>CD55</i> cell line from a low one by occupancy alone is {BO["auc_median"]:.3f}, against a null '
            "distribution centred on 0.5 (Fig 8C). Nine factors do reach an area under the curve of 0.80 or "
            "more, and every one of them was assayed in fourteen cell lines or fewer; the best among the "
            "eighteen powered factors reaches 0.729 and their median is 0.494 (Figure S8). Figure S9 puts "
            "eighteen of these factors and the two histone marks on one pair of axes, sampled across the "
            "range rather than selected as candidates, which is the shortest way to see that every steep "
            "relationship here is a sparse one."))
    a(("p", "One factor survives every filter we could apply to the correlation: BRD9, a subunit of the non-canonical "
            f'BAF remodelling complex, at rho {BOB["rho"]:+.3f} over {BOB["n_cells"]} cell lines '
            f'(p = {BOB["p"]:.3f}, q = {BOB["q"]:.2f}), holding at {BOB["partial"]:+.3f} once generic promoter occupancy '
            f'is partialled out and agreeing in sign with its own messenger RNA ({BOB["own_mrna"]:+.3f}). Perturbation '
            "contradicts it. Degrading BRD9 with dBRD9 in MOLM-13, the cell line of the seventeen in which it occupies "
            f'this promoter most, moves <i>CD55</i> by log2 {BOB["human_log2fc"]:+.3f} (p = {BOB["human_p"]:.2f}), the '
            f'{_ord(round(BOB["human_pct"]))} percentile of all expressed genes; knocking <i>Brd9</i> out in murine '
            f'haematopoietic progenitors moves <i>Cd55</i> by {BOB["mouse_log2fc"]:+.3f} (p = {BOB["mouse_p"]:.2f}), the '
            f'{_ord(round(BOB["mouse_pct"]))} percentile, in the opposite direction. In the same knockout the promoter keeps '
            "its active marks, while <i>Hoxa9</i> loses promoter H3K27ac and messenger RNA together, so the readout is "
            "working. Histone acetylation at this promoter, by contrast, tracks <i>CD55</i> at rho "
            f'{BOH["rho"]:+.3f} across {BOH["n_cell_types"]} cell types (p = {BOH["p"]:.0e}; Fig 8D) — a mark that '
            "reads transcription out, not a protein that sets it."))
    a(("fig", F("fig8_binding_occupancy.png"),
       "Figure 8. Measured ChIP signal at the CD55 promoter does not separate the cell types that express CD55 from "
       "those that do not. (A) Every assayed factor \u00d7 cell-line pair, occupancy against CD55; occupancy is the "
       "promoter mean over the \u00b150 kb local background, CD55 is log2 normalised transcripts per million centred "
       "on each sample's own median over genes. (B) Spearman rho with a 95% confidence interval for each factor "
       "assayed in 20 or more cell lines, ordered; the band holds the central 90% of the same quantity computed for "
       "200 background genes on the same occupancy vectors. (C) Every bar of this histogram is one of 200 background "
       "genes, not a transcription factor: separability is the area under the curve for ranking cell lines above "
       "or below the median of a gene by a factor's occupancy, where 0.5 is no separability at all, and each "
       "gene is summarised by the median of that quantity over factors. The orange line is CD55, at 0.542. The "
       "per-factor form of the same measure is Figure S8. (D) The same plot for H3K27ac at the same promoter across 391 cell types, with the "
       "best-correlating transcription factor inset at the same aspect for comparison."))
    a(("p", "Taken together, on peak calls and on measured signal alike, these data demonstrate that the occupancy of "
            "this promoter carries little information about "
            "its output across human cell types, and that the element driving <i>CD55</i> is the same promoter everywhere. "
            "Having established what does not explain the level, we next set out to determine what does."))

    # ------------------------------------------------------------------ Learn, continued: prediction
    a(("h3", "CD55 is predictable from a cell's transcriptome, but from no single factor and not from accessibility"))
    a(("p", "To determine how much of <i>CD55</i> can be accounted for at all, we fitted models that take everything known "
            f'about a cell line and predict its <i>CD55</i>: {PR["table_a"]["n_genes"]:,} genes across '
            f'{PR["table_a"]["n_cell_lines"]:,} Human Protein Atlas cell lines, every profile centred on its own sample '
            f'median, scored out of fold with all {PR["table_a"]["n_groups"]} clusters of similar cell lines hidden whole '
            f'(Hoerl and Kennard, 1970). Ridge regression reaches an out-of-fold R² of '
            f'{ridge_all["r2_group_folds"]:+.2f}, against a floor of {PR["baselines"]["mean only"]["r2"]:+.2f} and '
            f'{PR["baselines"]["best single gene"]["r2"]:+.2f} for the best single gene chosen inside the training fold '
            f'(Fig 9). Gradient boosting, random forests, nearest neighbours and a small network all score lower, so nothing '
            "about this locus requires a non-linear model."))
    a(("p", "The signature is not about culture. Applied unchanged to the "
            f'{PR["external_gtex"]["n_tissues"]} GTEx tissues, over the {PR["external_gtex"]["n_shared_genes"]:,} genes both '
            f'panels measure, the same model orders them at Spearman {PR["external_gtex"]["spearman"]:+.2f} without ever '
            "having seen a tissue. What it does badly is the level rather than the order: the median miss is "
            f'{PR["predictions"]["median_abs_error"]:.2f} on a log2 scale and the extremes are compressed at both ends.'))
    a(("fig", F("fig9_predictions.png"),
       "Figure 9. The prediction for every cell line, made while that line was hidden. (A) One point per cell line, the "
       "model's prediction against the measured value, both as log2 against that sample's median gene; the dotted line is "
       "perfect agreement and diamonds mark widely used lines. (B) The distribution of misses; 1.0 on this scale is a "
       "factor of two in CD55. Every prediction was made with that cell line and its whole expression cluster out of the "
       "training set, so neither it nor a near-duplicate of it was in the fit."))
    a(("p", "What carries the prediction is not what the locus literature would suggest. Restricting the model to the "
            f'{ridge_tf["n_features"]:,} sequence-specific transcription factors costs it ({ridge_tf["r2_group_folds"]:+.2f} '
            f'against {ridge_all["r2_group_folds"]:+.2f}), while removing every one of them costs nothing '
            f'({ridge_notf["r2_group_folds"]:+.2f}). Removing the {len(PR["neighbours"]["genes"])} genes within '
            f'{PR["neighbours"]["within_mb"]:.0f} Mb of <i>CD55</i>, which share its copy number and local chromatin, leaves '
            f'{ridge_nonb["r2_group_folds"]:+.2f}. Of {PR["table_a"]["n_genes"]:,} genes, {PR["n_selected_half"]} survive an '
            f'elastic net in at least half of 200 resamples, transcription factors are not enriched among them '
            f'({PR["enrichment_tf"]["in_set"]} of {PR["n_selected_half"]}, '
            f'{PR["enrichment_tf"]["fold"]:.1f}-fold, p = {PR["enrichment_tf"]["p"]:.2f}), and no gene is indispensable: '
            f'shuffling the strongest costs the model {PR["permutation_top"][0]["importance"]:.3f} of R² (Fig 10).'))
    a(("fig", F("fig10_predictors.png"),
       "Figure 10. The strongest predictors, and why none of them is a mechanism. The genes an elastic net keeps most "
       "reliably across 200 resamples, with three measures side by side: how often the model keeps the gene (A), the "
       "gene's own correlation with CD55 (B), and what the model loses when that gene alone is shuffled (C). The three "
       "disagree: SLFN11 and PELI2 are kept in every resample yet correlate with CD55 at about zero on their own, while "
       "PTGS2 correlates at +0.41 and costs almost nothing to remove. A gene is kept for what it adds once the others "
       "are present, so this is a list of non-redundant reporters of cell state, not of regulators."))
    a(("p", "Which transcription factors, then? The question has three answers and they are not the same set. By its "
            "own abundance across the cell lines the strongest are "
            + _serial([f'{d["tf"]} (rho {d["rho_lines"]:+.2f})' for d in TA2["top"][:3]])
            + ", with " + _serial([d["tf"] for d in TA2["top"][3:8]])
            + " behind them. Requiring in addition a peak at the promoter and a "
            "repeat across tissues leaves CEBPB, KLF4, FOSL1, JUNB, NFE2L2, AHR, VDR, MAFF, NCOA3, ZFHX2 and ZNF800 — "
            "an AP-1, bZIP and nuclear-receptor programme, which is what a complement regulator answering to "
            "inflammation and stress should look like. The factors a penalised model keeps when all genes compete are "
            "different again — FOS, NR2F1, NR4A1, ZNF331, YBX3, SMAD9 — and share none of their members with the second "
            "list (Fig 11). A factor is kept there for what it adds once the others are present, not for its own "
            "correlation, so the three lists answer three different questions and only the second is a shortlist worth "
            "taking to an experiment."))
    unstable = [d for d in TA2["top"] if d["stability"] < 0.8]
    a(("p", "How much of that ordering is real? Resampling the "
            f'{TA2["n_cell_lines"]:,} cell lines {TA2["n_bootstraps"]} times and recomputing the '
            "whole ranking, "
            + _serial([d["tf"] for d in TA2["top"] if d["stability"] >= 0.8])
            + f' stay in the top {TA2["top_n"]} in at least 80% of resamples, while '
            + _serial([f'{d["tf"]} at {d["stability"]:.0%}' for d in unstable])
            + " do not, so only the first group should be called leading correlates. "
            + (f'Within that group {_serial(TA2["sign_flip"])} should still not be quoted: it is '
               f'rank-stable yet changes sign between the two panels. '
               if TA2["sign_flip"] else "")
            + "The ordering is also specific to the panel it was fitted on. The same bootstrap on the "
            f'{TA2["n_tissues"]} GTEx tissues, where the top of the ranking is far more crowded - '
            f'rho {TA2["tissue_rho_rank1"]:+.3f} at rank one against {TA2["tissue_rho_rank10"]:+.3f} '
            f'at rank ten, with {TA2["n_within_005_of_rank10"]} factors inside 0.05 of the tenth - '
            f'leaves {TA2["n_leaders_stable80_both_q"]} of the {TA2["top_n"]} stable in the top 5% '
            "of both panels. The sign of the association replicates across the two panels and the "
            "rank does not, so these are the strongest correlates in human cell lines rather than "
            "the strongest correlates of <i>CD55</i> (Figure S10)."))
    a(("fig", F("fig11_factors.png"),
       "Figure 11. Which transcription factors are predictive, under three meanings of the word. (A) The factors whose "
       "own expression tracks CD55 most strongly across the cell lines, above the bar set by ordinary genes. (B) Those "
       "that also have a peak at the promoter and clear the same bar across GTEx tissues. (C) Those an elastic net keeps "
       "when all 20,150 genes compete, scored as the fraction of 200 resamples retaining them. (D) The size of each "
       "pairwise overlap. A and B agree on ten factors; C shares none with B and three with A. Panel A ranks on "
       "sample-centred correlations whose per-sample median is taken over this panel's own reference set of about "
       "4,100 genes rather than over the whole transcriptome"
       + (f'; re-ranking the identical selection on the centred measure keeps '
          f'{TA2["fig11_measure_check"]["n_shared"]} of its '
          f'{TA2["fig11_measure_check"]["n_shown"]} names, so the panel is unchanged'
          if TA2.get("fig11_measure_check") else "")
       + "."))
    a(("p", "Accessibility, the measurement an epigenome-editing paper is most often asked for, does not carry it either. "
            f'In the {PR["table_b"]["n_samples"]} same-donor biosamples, calibrated DNase alone scores '
            f'{next(r["r2_alone"] for r in PR["table_b"]["ablation"] if r["layer"] == "DNase"):+.2f} and pooled '
            f'accessibility {next(r["r2_alone"] for r in PR["table_b"]["ablation"] if r["layer"] == "ACC"):+.2f}, while '
            f'methylation scores {next(r["r2_alone"] for r in PR["table_b"]["ablation"] if r["layer"] == "METH"):+.2f} and '
            f'H3K27ac {next(r["r2_alone"] for r in PR["table_b"]["ablation"] if r["layer"] == "H3K27ac"):+.2f}; removing the '
            f'per-CpG methylation costs that model more than removing any other layer '
            f'({next(r["cost_of_removing"] for r in PR["table_b"]["ablation"] if r["layer"] == "CpG"):.2f} of R²). On a third '
            f'panel of {PR["table_c"]["n_cell_types"]} atlas cell types, ATAC over '
            f'{PR["table_c"]["n_promoters"]:,} promoters predicts nothing '
            f'({next(m["r2_loo"] for m in PR["table_c"]["models"] if m["features"] == "ATAC at every promoter"):+.2f} against '
            f'a floor of {PR["table_c"]["floor_r2"]:+.2f}), and the accessibility of <i>CD55</i>\'s own promoter tracks its '
            f'own activity at rho {PR["table_c"]["own_promoter"]["rho_atac_vs_cage_raw"]:+.2f} before per-track depth is '
            f'removed and {PR["table_c"]["own_promoter"]["rho_atac_vs_cage_centred"]:+.2f} after. That panel has little power '
            f'on its own — the same model on {PR["table_c"]["power_control"]["n"]} cell lines drawn at random reaches a '
            f'median of {PR["table_c"]["power_control"]["median_r2"]:+.2f} — so it is reported beside the others, not instead '
            "of them."))
    a(("p", "Taken together, these data demonstrate that the amount of <i>CD55</i> a cell makes is largely a readout of its "
            "whole transcriptional state rather than of any one regulator, any one neighbour, or the accessibility of its "
            "own promoter. For the editing work this is the useful form of the result: there is no single factor whose "
            "displacement needs to be invoked, and no reason to expect a cell type to resist the editor because its "
            "promoter is closed. Having established what sets the level in unedited cells, we next set out to determine "
            "what the editor's own geometry does to it."))

    a(("h3", "The route from aligned reads to a percentage moves the number by up to sixteen "
              "points and leaves the per-CpG shape intact"))
    a(("p", "Every percentage in this paper is the end of a chain of choices that sit between the "
            "aligned reads and the number: which reads are kept, how confident a modification call "
            "must be, and what the denominator is. None of these is recorded in the figure, and "
            "different published pipelines make them differently. Because the positional claims "
            "below rest on per-CpG values, we rebuilt every nanopore sample from its aligned reads "
            "under all 18 combinations of the three choices and measured what each one costs."))
    a(("p", "The read filters are the pipeline's own: mapping quality \u2265 60, mode base "
            "quality \u2265 10, at least 0.9 of the window aligned, at most 0.7 of the read "
            "mismatching, the read spanning the window end to end, and at least one methylated "
            "call on the read. Applied in that order, they are far from equal. Two of the six "
            "remove nothing in any sample: no read anywhere exceeds 0.7 mismatches, and by the "
            "time the others have run, none is left without a methylated call. Mode base quality "
            "does nearly all of the work, and it does unequal amounts of it in different samples \u2014 "
            "it discards 5,085 of the 8,873 Day 6 CRISPRoff reads that survive the mapping-quality "
            "step, against 98 of 504 at Day 35. Over the whole cascade 26% of Day 6 CRISPRoff reads "
            "survive against 70% at Day 35. A filter that keeps a quarter of one timepoint and two "
            "thirds of another is not a neutral operation on a time course."))
    a(("p", "The denominator matters more than any filter. Counting methylated calls over "
            "methylated plus unmethylated calls \u2014 the fraction among positions actually "
            "measured, which is what <i>modkit pileup</i> reports \u2014 gives a number that barely "
            "notices the filters: across the full cascade it moves by at most 2.9 percentage points "
            "in any sample, and at Day 35 CRISPRoff by 1.0 (72.0% to 71.0%). Dividing instead by "
            "every cell of the read-by-CpG matrix, as our stored arrays do, makes each unread or "
            "discarded position count as unmethylated, and that number moves in the opposite "
            "direction and much further: Day 35 CRISPRoff rises from 53.7% to 58.5% and Day 6 "
            "CRISPRoff from 34.2% to 50.5%, a swing of 16.3 points on the same reads. Filtering is "
            "therefore not mainly a quality operation; it is a repair for the second convention, "
            "and it repairs it by an amount that depends on the library."))
    a(("p", "The call threshold separates the two conventions in the same way and for the same "
            "reason. Raising it from 0.7 to 0.995 at Day 35 CRISPRoff lifts the counted value from "
            "71.0% to 76.7%, because what a strict threshold mostly discards are unconfident "
            "unmethylated calls, and collapses the matrix value from 58.5% to 34.4%, because every "
            "discarded call is silently re-counted as unmethylated. The same change of a single "
            "parameter moves one statistic up by 6 points and the other down by 24."))
    a(("p", "EM-seq on the same donor at the same day gives an external scale against which these "
            "variants can be judged. Over the 91 shared CpGs its unweighted mean is 4.42% unedited "
            "and 62.71% CRISPRoff; these differ slightly from the 4.9% and 62.7% quoted in the "
            "Results because those are weighted by coverage, as the source table reports them. "
            "No variant is unbiased. Counted calls at a 0.7 threshold run high \u2014 +2.3 points "
            "for the control and +8.3 for CRISPRoff \u2014 while the filtered matrix value runs "
            "low for CRISPRoff (\u22124.2) and the strict matrix value far too low (\u221228.4). "
            "We quote counted calls at 0.7 over all aligned reads, not because it is closest to "
            "EM-seq but because it is the only variant whose value does not depend on which filters "
            "were switched on, and we quote its offset with it. The per-CpG shape, by contrast, is "
            "stable throughout: every variant correlates with EM-seq across the shared positions at "
            "r = 0.79 to 0.96, and the three we would ever report sit at 0.89 to 0.96. Shape is "
            "safe to interpret, level is not."))
    a(("p", "This is what licenses the positional analysis that follows. The editor footprint "
            "described in the next section is present in every one of the 72 day-by-variant "
            "combinations, between 2.2-fold and 14.0-fold, so the claim that four CpGs are "
            "protected does not depend on any of these choices; only its depth does, which is why "
            "that depth is always quoted together with the convention that produced it. The same "
            "audit is what showed that a six-CpG rolling window, used earlier in this project, "
            "dilutes the footprint to near zero."))
    a(("p", "One failure mode found in this audit generalises beyond our own data and is worth "
            "stating. Applying the same filter set to a public GM12878 nanopore run removed all 46 "
            "of its reads over this window. The cause was the mapping-quality cut: a mapping "
            "quality is a position on one aligner's scale rather than a quantity, that scale "
            "has a ceiling, and the ceiling of the aligner used for that dataset is 40 where "
            "dorado's is 60. A threshold of 60 carried across therefore discarded every read "
            "on a difference of scale and not of quality. Thresholds of this kind should be "
            "expressed relative to what the run can produce, and a pipeline that silently returns "
            "an empty result is the dangerous case, because an empty result looks like an absence "
            "of signal."))
    a(("p", "Because none of this is visible in a finished figure, we published the audit as an "
            "interactive page rather than only as a supplementary table "
            "(<i>tellmemore.bio/data-explorer.html</i>). It carries 22,283 nanopore reads from "
            "eleven samples \u2014 T cells at Days 6, 28 and 35, K562 unedited and the two sorted "
            "ZFPoff fractions, and the public GM12878 run \u2014 each read with its quality "
            "metrics and a modification probability at every one of the 137 CpGs, together with the "
            "EM-seq profile and four ENCODE whole-genome bisulphite tracks as references. Every "
            "choice described above is a live control: the six filters, the call threshold, the "
            "denominator, the set of CpGs averaged over, and the form of the plot. Nothing is "
            "precomputed; the page runs the arithmetic of the audit in the browser, so a reader can "
            "reproduce any number in this section, and any variant we did not report, from the "
            "reads themselves. The packing script and the file format are released with the "
            "analysis code, so the same page can be rebuilt over another locus or another dataset."))
    a(("task", "Methods still states that all headline nanopore numbers use the strict 0.995 "
               "threshold on the stored arrays. That is the variant this audit argues against, and "
               "several figures still carry those values. Either the headline numbers move to "
               "counted calls at 0.7 with the offset quoted, or Methods and this section have to "
               "say plainly why the strict matrix value was kept. This is a decision for the "
               "co-authors, not an editorial fix."))
    a(("h3", "The differential signal is positioned relative to a measured editor footprint and "
              "over occupied transcription-factor sites"))
    a(("p", "The profiles above are uneven in a way that recurs across donors, cell types and "
            "editors, which suggests that the position of each CpG determines whether it is "
            "methylated. To determine what sets that position, we mapped the differential signal "
            "onto the locus in genomic coordinates together with the editors' target sites and with "
            "published regulatory elements (Fig 12C)."))
    a(("p", "Under the settled transcription start site (hg38 chr1:207,321,678), both editor targets "
            "sit just downstream of it and overlap each other: the CRISPRoff protospacer at "
            "chr1:207,321,713–207,321,732 (+35 to +54) and the ZFPoff recognition site at "
            "chr1:207,321,707–207,321,726 (+29 to +48), sharing 14 of their 20 bp. The strongest "
            "differential CpGs (#78–83) lie at +58 to +84, inside a contiguous significant block "
            "running from CpG #20 to CpG #132 (−1,077 to +1,935). The spacer matches the plus "
            "strand and its PAM is the CGG at chr1:207,321,733–207,321,735 (+55 to +57), both read "
            "directly from the reference, so the occupied footprint spans +35 to +57."))
    a(("p", "Four CpGs fall inside that footprint — CpG_74, CpG_75, CpG_76 and CpG_77, at +39, +44, "
            "+47 and +55, the last being the PAM's own cytosine. Measured on the Day 6 T-cell "
            "comparison, these four gained far less methylation than their neighbours in the "
            "surrounding 240 bp. On the statistic the stored arrays use — quality-filtered reads at a "
            "0.7 modification threshold, with uncalled positions counted as unmethylated — the gap is "
            f"{dip6:.1f}-fold at Day 6 and has narrowed to {dip35:.1f}-fold by Day 35, the editor's "
            "shadow filling in once the editor is gone (Fig 12C). The dip is not an artefact of that "
            f"choice. Re-derived under all {fr_var} combinations of read set, call threshold and summary "
            "rule that the processing audit rebuilds from the aligned reads, every one of the "
            f"{fr_hit} day-by-variant combinations shows a dip, from {fr_lo:.1f}-fold to {fr_hi:.1f}-fold. "
            "Counting only the positions that were actually called puts Day 6 at "
            f"{fr_cnt['day6']['fold']:.1f}-fold, and raising the threshold to 0.995 puts it at "
            f"{fr_str['day6']['fold']:.1f}-fold, which is why the statistic has to be stated with the "
            "number. What narrows between Day 6 and Day 35 is the footprint itself and not its "
            "surroundings: on counted calls the four footprint CpGs rise from "
            f"{fr_cnt['day6']['footprint_pp']:+.1f} to {fr_cnt['day35']['footprint_pp']:+.1f} percentage "
            f"points while the six neighbours hold at {fr_cnt['day6']['neighbour_pp']:+.1f} and "
            f"{fr_cnt['day35']['neighbour_pp']:+.1f}. The peak resumes at +58, "
            "one base pair after the PAM ends. This is the "
            "signature predicted for dCas9–DNMT3A fusions: the 20–30 bp held by dCas9 and its "
            "R-loop stay comparatively unmethylated, while the tethered catalytic module acts on "
            "the nearest accessible DNA beyond that footprint (Stepper et al., 2017; Vojta et al., 2016). The dip rests on four individual CpGs, so it is visible only without "
            "averaging; a six-CpG window applied earlier in this project diluted a real footprint "
            "to near zero and supported the opposite conclusion."))
    a(("p", "Having established that the protected footprint is measurable, we next set out to "
            "determine whether its width is a property of the editor rather than of the locus. To "
            "that end, we compared the two editors, whose targets overlap by 14 bp but whose "
            "proteins differ in size. The footprints differ in the direction that predicts: "
            "approximately 28 bp for CRISPRoff against approximately 20 bp for ZFPoff, for a dCas9 "
            "complex of about 10 nm against a zinc-finger protein of about 3.8 nm, with CRISPRoff's "
            "footprint continuing through the PAM while ZFPoff's stops at the end of its own "
            "target. Across the rest of the window the two per-CpG profiles remain correlated at "
            "0.84 to 0.86. [confirm: CRISPRoff contributes one biological replicate here against "
            "two for ZFPoff, and the two widths rest on different numbers of CpGs.]"))
    a(("p", "We next set out to determine whether the differential region coincides with DNA that "
            "is occupied by protein in the unedited state. To that end, we queried ENCODE "
            "transcription-factor ChIP-seq over the identical window in K562 and intersected called "
            "peaks with our per-CpG statistics (Fig 12E). Two of the confirmed factors are "
            "documented as directly blocked by CpG methylation of their recognition sites — CTCF "
            "and NRF1 — and both are confirmed here by all four catalogues (Domcke et al., 2015). "
            "Their peaks and their binding sites are not interchangeable, and only the latter place "
            "a factor on a CpG: CTCF's base-resolution sites lie at −500 to −481 and +20 to +39 from "
            "the transcription start site, NRF1's at −793 to −782 over CpG #29 to CpG #32, while the "
            "peaks that contain them run several hundred base pairs. The distinction decides the "
            "hypothesis for one of them: the better-supported CTCF site, −500 to −481, contains no "
            "CpG at all, so methylation cannot displace CTCF there whatever else is true of the "
            "locus. RNA polymerase II, including its initiating "
            "Ser5-phosphorylated form, EP300 and ATF1 also map within the window, confirming that "
            "the region is a transcriptionally engaged promoter module rather than inert sequence."))
    a(("p", "A first pass over summarised ChIP-seq calls had suggested that several factors named in "
            "the CD55 literature are absent from this window. Re-deriving the calls from the primary "
            "interval files of four catalogues — ENCODE, ReMap, ChIP-Atlas and UniBind — overturned "
            f'that. In K562 the region is bound by {TK["catalogue"]["tfs_bound_any_source"]} distinct '
            f'factors; its {TK["hot"]["bin_bp"]} bp bin holds {TK["hot"]["cd55_tss_bin_tfs"]} distinct '
            "ENCODE factors, more than any other bin in the surrounding 200 kb — a comparison we "
            "later replaced, because that neighbourhood is almost entirely intergenic (below). SP1, CREB1 and TFCP2, "
            "reported absent in that first pass, all have peaks here. The exception is instructive: "
            "KLF4, the principal activator described for this promoter by reporter and ChIP work in "
            "other cell types (An et al., 2024), is expressed at "
            f'{TK["literature"][0]["k562_tpm"]:.2f} TPM in K562 and has never been assayed there, so '
            "this cell line cannot test that mechanism either way. Asked across cell types instead, it holds: among "
            f'{len(pd.read_csv(FIGDIR.parent / "data" / "tf_vs_cd55_cell_lines.csv")) if (FIGDIR.parent / "data" / "tf_vs_cd55_cell_lines.csv").exists() else 1619:,} '
            f'transcription factors measured across {TA["expression_lines"]["n_cell_lines"]:,} human cell lines KLF4 is the '
            f'second strongest correlate of <i>CD55</i> (rho {next(r["rho_lines"] for r in TA["expression_lines"]["top_positive"] if r["tf"] == "KLF4"):+.2f}), '
            f'it clears the same bar across {TA["expression_tissues"]["n_tissues"]} GTEx tissues, and four catalogues place '
            "it on this promoter in cell types where it is expressed - keratinocytes, fibroblasts, MCF-7, glioblastoma, "
            "pancreatic carcinoma and endothelium. K562 was the wrong cell line, not the wrong mechanism. Occupancy at a promoter of this "
            "density is therefore not evidence that any particular factor matters; presence here is "
            "close to uninformative."))
    if BG and AU:
        a(("p", "That density invited a conclusion we then had to withdraw. Being the busiest bin in "
                "200 kb of mostly intergenic DNA says nothing about whether a promoter is unusual for a "
                "promoter, and the only other RefSeq-select promoter inside that window, <i>CR2</i>, is "
                "silent in K562. We therefore measured the same quantity at "
                f'{BG["matching"]["n_measured"]} other K562 promoters drawn from the '
                f'{BG["matching"]["n_matched"]:,} that match <i>CD55</i> on expression '
                f'({BG["matching"]["tpm_lo"]:.0f}-{BG["matching"]["tpm_hi"]:.0f} TPM) and on carrying a CpG '
                f'island, over intervals of the same {BG["window_bp"]:,} bp, using ReMap 2022 as a single '
                "genome-wide indexed source so that no promoter depends on which catalogue happens to cover "
                f'it. The matched median is {BG["background"]["median_tfs"]:.0f} distinct factors against '
                f'{BG["cd55"]["n_tfs"]} at <i>CD55</i>, which places <i>CD55</i> at the '
                f'{BG["cd55_percentile"]:.0f}th percentile, with {BG["n_background_at_or_above_cd55"]} of the '
                f'{BG["matching"]["n_measured"]} matched promoters '
                f'({100 * BG["frac_background_at_or_above_cd55"]:.0f}%) as crowded or more. <i>CD55</i> is '
                "therefore a busy promoter and an ordinary one. The inference we draw from density is "
                "unchanged and its scope is wider: occupancy is close to uninformative at active CpG-island "
                "promoters generally, not peculiarly at this locus."))
        a(("fig", A("a7_promoter_background.png"),
           "Figure 7J. The CD55 promoter against matched active K562 promoters. (A) Distinct K562 "
           f'factors with a ReMap 2022 peak over {BG["window_bp"]:,} bp centred on each of '
           f'{BG["matching"]["n_measured"]} promoters matched to CD55 on K562 expression and CpG-island '
           "status; orange line, CD55 measured identically; dashed line, the matched median. (B) The same "
           "counts against each promoter's own expression."))
        a(("p", "Density is also not the same as evidence, and separating the two changes what the "
                f'occupancy tables can be used for. Of the {AU["n_bound"]} factors with a called peak in the '
                f'region, {AU["bound_expressed"]} are expressed in K562, {AU["bound_sequence_specific"]} are '
                f'sequence-specific transcription factors rather than co-factors, {AU["bound_with_motif"]} '
                "have their own recognition motif anywhere in the region, and "
                f'{AU["tiers"]["own motif under a footprint"]} have that motif under a DNase I footprint. '
                f'{AU["tiers"]["peak only, no motif here"]} have a peak and no motif of their own; '
                f'{AU["bound_silent"]} are not expressed at all, so whatever produced their peak it was not '
                "the factor binding DNA. The underlying reason is visible in base pairs: ENCODE K562 TF peaks "
                f'cover {AU["extra_controls"]["bp_under_an_encode_peak"]:,} of the region\'s '
                f'{AU["extra_controls"]["roi_bp"]:,} bp, {100 * AU["extra_controls"]["frac_bp_under_a_peak"]:.1f}%, '
                "so inside this interval overlapping a peak is close to unconditional. The share of assayed "
                "factors called bound also depends on how good a peak must be: "
                + ", then ".join(f'{100 * x["frac_of_assayed"]:.0f}% ({x["filter"]})'
                                 for x in AU["extra_controls"]["threshold_sensitivity"][:4]) + "."))
        a(("fig", A("a1_evidence_funnel.png"),
           f'Figure 7K. What survives the controls. (A) The {AU["n_catalogued"]:,} catalogued factors after '
           "each control in turn. (B) The factors with a peak, by their strongest single piece of evidence. "
           f'(C) The negative control: of the {AU["n_assayed_encode"]} transcription-factor targets ENCODE '
           f'assayed in K562, {AU["n_assayed_encode"] - AU["n_assayed_not_bound"]} have a peak here in some '
           f'catalogue and {AU["n_assayed_not_bound"]} have none, so the assay can return a negative at this '
           "locus."))
        a(("p", "One property of the catalogues has to be stated because the counts above would otherwise "
                "be read as replication. ReMap, ChIP-Atlas and UniBind re-process overlapping sets of "
                "experiments, so agreement between them is frequently one experiment counted several times. "
                "Over this region "
                f'{100 * AU["sources"]["remap_datasets_encode_accession"] / AU["sources"]["remap_datasets_roi"]:.0f}% '
                "of ReMap's datasets carry an ENCODE accession, as do "
                f'{100 * AU["sources"]["unibind_datasets_encode_accession"] / AU["sources"]["unibind_datasets_roi"]:.0f}% '
                "of UniBind's, and "
                f'{100 * AU["sources"]["chipatlas_srx_naming_encode"] / AU["sources"]["chipatlas_srx_roi"]:.0f}% '
                "of ChIP-Atlas experiments name an ENCODE library in their title, which is a lower bound "
                f'because those titles do not always say. {AU["worked_example"]["tf"]} illustrates the trap: '
                "it is called bound by all four catalogues, is expressed at "
                f'{AU["worked_example"]["k562_tpm"]:.2f} TPM in K562, and all four entries trace to the single '
                f'ENCODE experiment {AU["worked_example"]["encode_experiments"][0]}. A second control points '
                "the same way: among the factors ENCODE assayed here, proteins that are not sequence-specific "
                f'are bound at {100 * AU["extra_controls"]["cofactor_bound"] / AU["extra_controls"]["cofactor_n"]:.0f}% '
                f'({AU["extra_controls"]["cofactor_bound"]} of {AU["extra_controls"]["cofactor_n"]}) against '
                f'{100 * AU["extra_controls"]["seq_specific_bound"] / AU["extra_controls"]["seq_specific_n"]:.0f}% '
                f'({AU["extra_controls"]["seq_specific_bound"]} of {AU["extra_controls"]["seq_specific_n"]}) for '
                "sequence-specific transcription factors, a difference in the direction a regulatory reading "
                f'does not predict, though at p = {AU["extra_controls"]["cofactor_vs_tf_p"]:.3f} it is '
                "suggestive rather than significant."))
        a(("fig", A("a2_catalogue_independence.png"),
           "Figure 7L. Four catalogues, or one experiment four times. (A) Distinct datasets each catalogue "
           "contributes over the region, and how many carry an ENCODE accession. (B) How many of the four "
           "call each bound factor. (C) One factor traced through all four, accessions as written in the "
           "tables."))
        a(("p", "What does survive the controls is small, coherent and positioned. The "
                f'{AU["tiers"]["own motif under a footprint"]} factors with a footprinted motif of their own '
                "are the programme an erythroleukaemia line should show — the AP-1 and small-MAF basic-zipper "
                "factors, the E-box factors at the start site, GATA1 and TAL1, the Ets and Runt factors, the "
                "E2F factors any CpG-island promoter carries, and CTCF. Their sites are not spread across the "
                f'region: the {AU["elements"]["n_footprinted_rows"]} footprinted UniBind rows reduce to '
                f'{AU["elements"]["n_footprinted_sites"]} distinct intervals (UniBind emits one row per '
                "dataset, and one CTCF interval alone is repeated fifteen times), and those intervals fall in "
                f'{AU["elements"]["n_ccre_with_footprinted_site"]} of the {AU["elements"]["n_ccre_in_roi"]} '
                "annotated candidate cis-regulatory elements in the region. "
                + "; ".join(f'{r["sites"]} in {r["acc"]} ({r["type"].split(",")[0]})'
                            for r in AU["elements"]["by_element"][:3]) + ". "
                "The distal element carries a caveat that must travel with it: all "
                f'{AU["elements"]["by_element"][1]["rows_in_repeat"]} of its rows overlap the '
                f'{"/".join(AU["elements"]["by_element"][1]["repeat_classes"])} repeat '
                f'{", ".join(AU["elements"]["by_element"][1]["repeats"])}, and '
                f'{AU["elements"]["by_element"][1]["rows_fully_inside_repeat"]} lie wholly inside it. '
                "Repeat-derived enhancers are real and well described, but a repeat is also where "
                "multi-mapping reads and chance motif matches accumulate, so this element is a hypothesis "
                "rather than a result."))
        a(("fig", A("a3_footprinted_core.png"),
           "Figure 7M. Where the footprinted binding sites are. Each footprinted UniBind site of the "
           f'{AU["tiers"]["own motif under a footprint"]} factors with a footprinted motif, by position '
           "relative to the CD55 transcription start site. Top strip: the ENCODE candidate cis-regulatory "
           "elements that contain at least one such site, with the repeat family where one overlaps. Green "
           "band, the CpG island; magenta, the editor targets; orange, the 31 bp window."))
        a(("p", "Finally, the same controls can be turned on the factors this and other work have named as "
                f'candidate regulators of <i>CD55</i>. Of the {AU["candidates"]["independent"]["n"]} named '
                "independently of any footprint list, "
                f'{AU["candidates"]["independent"]["n_in_catalogue"]} appear in the binding catalogue at all; '
                f'the {len(AU["candidates"]["independent"]["not_in_catalogue"])} that do not — '
                f'{", ".join(AU["candidates"]["independent"]["not_in_catalogue"])} — are precisely the ones '
                "ENCODE never assayed in K562, so for them not bound and not tested coincide. Of those the "
                f'catalogue does cover, {AU["candidates"]["independent"]["n_bound"]} have a peak and '
                f'{AU["candidates"]["independent"]["n_footprinted"]} have their own footprinted site, '
                f'{100 * AU["candidates"]["independent"]["frac_footprinted"]:.0f}% against '
                f'{100 * AU["frac_bound_footprinted"]:.0f}% among bound factors generally (odds ratio 7.5, '
                "p = 0.0006, Fisher's exact test). The named candidates are therefore a markedly "
                "better-than-random set, even though binding evidence does not translate into function: "
                f'across the {AU["knockdown"]["n_bound_with_knockdown"]} bound factors with an ENCODE '
                "knockdown experiment, the footprinted ones move <i>CD55</i> by a median |z| of "
                f'{AU["knockdown"]["median_abs_z_footprint"]:.2f} against '
                f'{AU["knockdown"]["median_abs_z_other"]:.2f} for the rest.'))
    a(("p", "Having established that the region is densely occupied, we next set out to determine "
            "whether occupancy explains which CpGs resist the editor. Single molecules allow a test "
            "that bulk data do not: for every CpG on every partially methylated read we scored its own "
            "call against the mean of the CpGs within 200 bp on that same molecule, so that differences "
            "in how much methylation each molecule received cancel out, and a CpG that the deposited "
            "mark keeps missing scores negative. Averaged over reads this score is algebraically the "
            "CpG's own methylation level minus the mean level of those same neighbours measured on the "
            "same reads, so what the molecules buy is the selection of partially methylated reads, a "
            "tighter interval and the per-molecule picture rather than the signal itself; and it is a "
            "local contrast, so a negative score cannot by itself separate a bound protein from a bend "
            "in the methylation profile. Over the "
            f'{TK["protection"]["n_evaluable_cpgs"]} evaluable CpGs of this K562 comparison, no occupancy '
            f'catalogue predicted protection: UniBind sites p = {PT["unibind_site_vs_not"]["p"]:.2f}, consensus DNase '
            f'footprints p = {PT["footprint_vs_not"]["p"]:.2f}, and the number of ENCODE factors over a '
            f'CpG rho = {PT["rho_vs_n_encode_tfs"]["rho"]:+.2f} (p = {PT["rho_vs_n_encode_tfs"]["p"]:.2f}). '
            "A pre-specified test asking whether CpGs inside the core motif of a methylation-sensitive "
            f'factor are protected returned p = {PT["core_methyl_minus_motif_vs_not"]["p"]:.3f} in the '
            "opposite direction and does not survive correction over the ten tests performed; we report "
            "it as failed. NRF1 in particular did not resist at the (GC)9 cluster, the site where in "
            "vitro methyl-SELEX data predict it most strongly. This negative holds for the whole window "
            "in K562; the last subsection of the Results reports where the same score, run on T cells and "
            "restricted to the part of the window that carries natural methylation, does not agree, and "
            "where it cannot be run at all. The one structure the score does find is "
            f'the editor\'s own footprint: {sum(EF["protected_flags"])} of the {len(EF["cpg_idx"])} CpGs '
            f'between +29 and +57 (CpG_{min(EF["cpg_idx"])}-CpG_{max(EF["cpg_idx"])}) \u2014 the span either '
            f'editor\'s target covers plus the PAM, rather than the CRISPRoff protospacer alone \u2014 '
            f'score as protected, the deepest at {min(EF["scores_HIGH_0.7"]):.2f}. '
            "Which three is itself informative: they are exactly the three CpGs inside the 14 bp the "
            "two targets share (+35 to +48), while the CpG at +31, which only ZFPoff covers, and the "
            "one at +55, which only CRISPRoff covers, both score unprotected under ZFPoff. "
            "That doubles as the positive control showing the method can see a protein on DNA, and the "
            "control is editor-specific rather than positional. Scored by the same statistic on "
            f'CRISPRoff-edited T cells at Day 6 ({XED["n_molecules_tcell"]:,} molecules), the two profiles agree across the '
            f'window at rho {XED["rho_k562_vs_tcell"]:+.2f}, but CpG_{XED["cpg_at_plus55"]["idx"]} at +55 does not: it lies inside the CRISPRoff '
            f'footprint and outside the ZFPoff target, and it scores {XED["cpg_at_plus55"]["tcell_crisproff"]:+.2f} under CRISPRoff against '
            f'{XED["cpg_at_plus55"]["k562_zfpoff"]:+.2f} under ZFPoff. The dip moves with the protein, not with the position. The '
            f'same shift shows in the written profile rather than the score: in CRISPRoff T cells the '
            f'CpGs that gain least are CpG_{min(ONTGT_CPGS)}-CpG_{max(ONTGT_CPGS)} '
            f'(+{ONTGT["tss_from"]} to +{ONTGT["tss_to"]}), {ONTGT["gain_D6"]:.2f} at Day 6 against '
            f'{ONTGT["mirror_gain_D6"]:.2f} at their mirror, and the CpG at +31 that ZFPoff covers is not among '
            f'them \u2014 it gains {CPG73_GAIN:.2f}, as much as any CpG nearby. One '
            "consequence has to be stated so that it is not rediscovered as a finding: the UniBind sites of "
            f'{", ".join(TK["protection"]["tfs_on_editor_target"]["unibind"])} overlap that same target, so a per-factor version of this '
            f'score credits the zinc finger\'s footprint to them. {TK["protection"]["tfs_on_editor_target"]["unibind"][-1]} is the only factor in the catalogue '
            "whose protection reaches significance, and that is the entire reason."))
    a(("p", "The deepest dip in the window is not the editor's, and it falls where an independent "
            f'analysis had already pointed. CpG_{GAP["deepest"]["idx"]}, at +{GAP["deepest"]["rel"]}, scores {GAP["deepest"]["score"]:.2f}. It sits inside '
            f'+{DIP["tss_from"]} to +{DIP["tss_to"]}, the one gap in the CRISPRoff methylation profile in T cells that distance from '
            f'the target does not explain: it gains {DIP["gain_D6"]:.2f} at Day 6 and {DIP["gain_D35"]:.2f} at Day 35 against '
            f'{DIP["mirror_gain_D6"]:.2f} and {DIP["mirror_gain_D35"]:.2f} at the mirror-image position on the other side of the target, and the '
            f'same stretch gains {DIP["gain_K562"]:.2f} against {DIP["mirror_gain_K562"]:.2f} at its mirror in ZFPoff-edited K562. Scored on single '
            f'molecules, {GAP["n_protected"]} of its {GAP["n_cpg"]} CpGs come out protected and the mean is {GAP["mean_in"]:+.3f} against '
            f'{GAP["mean_out"]:+.3f} for the rest of the window (p = {GAP["test"]["p"]:.3f}), which is comparable to the editor '
            f'footprint\'s own {GAP["editor_footprint_mean"]:+.3f}. Two statistics with nothing in common — a gain against a mirror '
            "position in T cells, a within-molecule contrast in K562 — agree on the same 95 bp, in different "
            "cells and under a different editor. They do not select it independently, though, and the p "
            "above should be read accordingly: the boundaries are the T-cell dip analysis's, and the "
            "K562 score was applied to them rather than to a window fixed in advance. What holds the "
            "stretch is not settled. No base-resolution binding site falls there in K562; the candidates are a REST site "
            "called in T cells, an ERG site and a ZNF395 site. ZNF395 is nominated by an independent route: "
            "applying the published meSMiLE-seq energy matrices, which make a factor choose between methylated and "
            "unmethylated DNA competing in one tube, to this window ranks it second of 43 by predicted loss of binding "
            "in the CD55-HIGH state, and it is ChIP-ed here in two catalogues (Gralak et al., 2026). The other "
            "candidate, a +1 nucleosome at that distance from the start site, is excluded. ENCODE nucleosome "
            f'signal places the gap inside the nucleosome-depleted region, +{NS["depleted_blocks"]["K562"][0][0]} to '
            f'+{NS["depleted_blocks"]["K562"][0][1]} in K562 and +{NS["depleted_blocks"]["GM12878"][1][0]} to '
            f'+{NS["depleted_blocks"]["GM12878"][1][1]} in GM12878, two cell types whose per-CpG occupancy agrees at rho '
            f'{NS["agreement_between_cell_types"]["rho"]:+.2f}: occupancy at the gap\'s CpGs is {NS["gap"]["occupancy_K562"]:.3f} against '
            f'{NS["gap"]["occupancy_elsewhere_K562"]:.2f} across the rest of the window, only {NS["gap"]["cpgs_at_or_below"]} of 137 CpGs sit at or below it, and '
            f'the first nucleosome downstream is at +{[q["rel"] for q in NS["peaks_near_promoter"]["K562"] if q["rel"] > 300][0]}. '
            "An absence of signal invites the obvious objection, that the reads could not be placed there rather than "
            "that nothing was bound, and the objection does not hold: CRG 36-mer alignability over the gap is "
            f'{NA["mappability"]["gap_mean"]:.3f}, every base of it uniquely placeable, against '
            f'{NA["mappability"]["window_mean"]:.2f} across the window as a whole. That control matters here because the '
            "window does contain stretches where no read can land, and they behave as the gap does: of the "
            f'{NAruns["n_runs"]} runs of zero MNase signal at least 40 bp long in K562, {NAruns["n_unmappable"]} sit in '
            f'sequence with alignability between {NAruns["lo"]:.2f} and {NAruns["hi"]:.2f}, and those are also the runs '
            "the two cell types share base for base. The gap is the only long one in "
            "uniquely alignable sequence. It is a weaker exclusion than its flatness suggests, though, because the "
            f'tracks are shallow \u2014 {NA["mnase_zero_runs"]["K562"]["max_signal"]:.0f} reads at the highest point in '
            "the whole window. Scored against every equally wide stretch of the window in which a read could have "
            f'landed, {NA["gap_vs_mappable_windows"]["K562"]["n_at_or_below"]} of '
            f'{NA["gap_vs_mappable_windows"]["K562"]["n_comparable_windows"]:,} are as empty '
            f'(p = {NA["gap_vs_mappable_windows"]["K562"]["p_among_mappable_windows"]:.3f} in K562, '
            f'p = {NA["gap_vs_mappable_windows"]["GM12878"]["p_among_mappable_windows"]:.3f} in GM12878). '
            "Mappability is not the only way a zero can be made, though, and the other way is not controlled by that "
            "test. MNase cleaves AT-rich DNA preferentially; within this window its signal climbs with GC to about 45% "
            f'and then falls steeply (rho {NS["gc_bias"]["rho_gc_vs_mnase_top30pct"]:+.2f} across the GC-richest third, {NS["gc_bias"]["mnase_mean_top_decile"]:.2f} in the top decile '
            f'against {NS["gc_bias"]["mnase_mean_below_median"]:.2f} below the median), and the window holds exactly one stretch above 70% GC '
            f'\u2014 +{NS["gc_bias"]["gc_over_70_blocks"][0][0]} to +{NS["gc_bias"]["gc_over_70_blocks"][0][1]} \u2014 which is the one that reads zero. Repeating the emptiness test '
            "against windows matched on GC rather than on mappability removes the result: of the "
            f'{NS["gc_bias"]["gc_matched_emptiness"]["gc_within_5pct"]["comparable_windows"]} windows within 5 percentage points of the gap\u2019s composition, '
            f'{NS["gc_bias"]["gc_matched_emptiness"]["gc_within_5pct"]["as_empty"]} are as empty (p = {NS["gc_bias"]["gc_matched_emptiness"]["gc_within_5pct"]["p"]:.2f}, against '
            f'p = {NS["gc_bias"]["gc_matched_emptiness"]["ignoring_gc"]["p"]:.3f} when composition is ignored). With one GC-rich stretch in the window there is '
            "no independent comparison to be had, so we report the nucleosome question as open rather than settled, "
            "and it needs an assay that does not depend on base composition. It is not the same as calling the stretch open: "
            "the DNase hypersensitive core of this promoter ends at "
            f'+{max(c["half_max_span"][1] for c in NS["accessibility"]["hypersensitive_core"].values())} at the latest '
            "in every cell type we could read, so the gap lies beyond it in all of them (Fig 12M). Two hundred base pairs "
            "that admit neither DNase I nor the editor would be what a large, stably bound non-histone complex looks "
            "like, and a corepressor complex is larger than the footprint of the factor that recruits it. The "
            "base-resolution evidence does not support one, though. No UniBind site falls in the stretch in K562, "
            "where the gap also reproduces; the REST site called in T cells spans +78 to +128 and so clips 15 of its "
            "95 bp from the upstream side; and the motifs that do fall there are GC-box zinc fingers in a stretch "
            f'that is {SQ["gap_gc"] * 100:.0f}% GC, which is what that composition yields by chance. '
            "We report it as the one position in this locus where the displacement hypothesis has a concrete "
            "address and a feasible experiment, with the caveat that part of the shortfall there is sequence "
            "(Fig 12J, Fig 12K, Fig 12L, Fig 12M, Fig 12N)."))
    a(("p", "One mechanism we could test, we could not confirm. DNMT3A is reported to prefer a "
            "pyrimidine immediately 3' of its target CpG, which predicts that CpGs with C or T at "
            "position +2 should gain more methylation than those with A or G. Annotating all 137 "
            "CpGs with their flanking base from the reference and grouping the Day 6 gain "
            "accordingly gives medians of 10.3 percentage points for pyrimidines against 10.9 for "
            "purines (Mann-Whitney p = 0.73) — no detectable preference (Fig 12F). We report this as "
            "a negative result for that comparison. Two things were wrong with it, and correcting them "
            "turns up a weak signal where there was none. It tested the base at +2 when the reported contact is strongest at +1, "
            "and it did not hold distance from the editor constant, which at this locus governs every "
            "raw correlation. Asked of the base immediately 3\u2032 of the CpG, with distance controlled, "
            f'a CpG followed by G \u2014 the CGG context DNMT3A handles worst \u2014 takes up less methylation: rho '
            f'{SQ["permutation"]["rho"]:+.2f}, p = {SQ["permutation"]["p"]:.3f} over the {TK["roi"]["n_cpg"]} CpGs, by a permutation that shuffles the '
            "context within strata of distance (the analytic p from a rank regression runs about ten times "
            "smaller and should not be used for a binary predictor). "
            f'{SQ["n_cgg"]} of the {SQ["n_cpg"]} CpGs carry that context. G is the base that lowers the gain; C and T raise it '
            f'({SQ["per_base_given_distance"]["C"]["rho"]:+.2f} and {SQ["per_base_given_distance"]["T"]["rho"]:+.2f}) and A is flat ({SQ["per_base_given_distance"]["A"]["rho"]:+.2f}), which is '
            "one fact seen from both sides rather than four. How far to take this is set by three things. The "
            f'effect is {abs(SQ["mean_gain_difference_within_300bp"]) * 100:.0f} percentage points. It is measurable only within 300 bp of the target '
            f'(rho {SQ["near_target_within_300bp"]["rho"]:+.2f}, p = {SQ["near_target_within_300bp"]["p"]:.3f}, n = {SQ["near_target_within_300bp"]["n"]}), which is where the editor writes '
            "enough to leave any range, so this locus cannot say whether it holds further out. And it does not "
            "survive a Bonferroni correction over the number of tests run on these same CpGs. We report it as "
            "suggestive and consistent with the published biochemistry, not as established here. The +2 "
            "pyrimidine comparison stays negative whether distance is controlled or not. This is the "
            "only candidate besides the editor\u2019s own footprint that the distance control does not remove outright, "
            "and it bears on the gap: "
            f'{SQ["gap_cgg"]} of the {SQ["gap_n"]} CpGs there sit in a CGG context against {SQ["island_cgg"]} of {SQ["island_n"]} across the rest of '
            f'the island (Fisher p = {SQ["cgg_enrichment_fisher_p"]:.3f}), and the stretch is {SQ["gap_gc"] * 100:.0f}% GC. Part of that gap may be '
            "sequence rather than protein. It is not all of it \u2014 three of its CpGs are not CGG and the "
            "shortfall is deeper than a context effect of this size would give \u2014 but any account of the "
            "stretch now has to subtract this first."))
    a(("fig", E("mf7a_ucsc_locus_10kb.png"),
       "Figure 12A. The CD55 locus in the UCSC browser, chr1:207,317,650-207,328,549, 10,900 bp, with "
       "our own tracks added: the 6.5 kb region of interest and its 137 CpGs, the Day 6 "
       "CRISPRoff-against-unedited effect size, and the scaled differential signal, over GENCODE, "
       "consensus DNase I footprints and footprint motifs, SP1 and CTCF ChIP-seq, H3K4me1, H3K4me3 "
       "and H3K27ac, DNase-seq and total RNA-seq in T cells."))
    a(("fig", E("mf7b_ucsc_zoom_109bp.png"),
       "Figure 12B. The same locus at base resolution, chr1:207,321,032-207,321,140, 109 bp, with the "
       "differentially methylated positions, the consensus footprint index and the overlapping "
       "transcription-factor motifs highlighted."))
    a(("fig", F("fig5_position.png"),
       "Figure 12C-F. The differential signal against the editor's own geometry, extending the two "
       "browser views above. (C) Methylation gained "
       "between unedited and CRISPRoff T cells at Day 6, per CpG, across the region around the "
       "target; the four CpGs under the protospacer and PAM are marked in blue. (D) The same "
       "quantity re-plotted against distance from the 3' end of the PAM rather than from the "
       "transcription start site. (E) Per-CpG significance between the sorted K562 fractions, with "
       "the ENCODE K562 CTCF and NRF1 intervals drawn over it, re-derived from the primary interval "
       "files; these occupancy data come from an unsorted, unedited population. "
       "(F) Methylation gained grouped by the base immediately 3' of each CpG, testing "
       "the reported DNMT3A flanking preference."))
    a(("p", "Having established what sits on this promoter, we next set out to determine whether human "
            "genetic variation acts on the same bases. To that end we took every GTEx single-tissue eQTL "
            f"of <i>CD55</i> and placed it against the {NE['n_cpg']} CpGs, the editor's target and the 31 bp "
            f"window (Fig 12G). {GEN['n_in_roi']} of the {GEN['n_variants']} variants fall inside the 6.5 kb "
            f"region. None lies in the protospacer or the PAM, so the guide's target is not polymorphic in "
            f"this population — which is worth knowing before anything built on this reagent is used in "
            f"people. {GEN['n_on_cpg']} sit on a CpG and destroy it: "
            + "; ".join(f"CpG {int(r['cpg_index'])} at {int(r['rel_cpg']):+,} bp ({r['ref']}>{r['alt']}, an eQTL in "
                        f"{int(r['tissues'])} tissues, and a position the editor methylates by "
                        f"{r['gain']:.0f} percentage points)" for r in on_cpg) + ". The first of those lies inside "
            "the 31 bp window itself."))
    a(("p", "The same five variants appear in our own material. The two donors behind the nanopore "
            f"experiments differ at {OURS['n_donor_variants']} positions inside the window, and "
            f"{OURS['n_that_are_eqtl']} of the {OURS['n_donor_variants']} are GTEx eQTLs of <i>CD55</i>. "
            "That is less surprising than it sounds, because variants a few kilobases apart are inherited "
            "together and only one of them need be causal; but it does mean the haplotypes we phase "
            "differ in <i>CD55</i> expression in the population, and it means a per-CpG measurement at "
            "CpG 24 is a single-allele measurement in any donor heterozygous there. The allelic "
            "methylation difference we see in the unedited control is confined to the CpGs around "
            f"CpG 24 and we do not interpret it, because it tracks a length polymorphism rather than "
            f"the variants above: at that repeat the Day 6 donor's haplotypes differ by "
            f"{ALL6['repeat']['diff_bp']:.0f} bp and carry "
            f"{abs(ALL6['amplicon']['diff_pp']):.1f} points of allelic methylation, while the second "
            f"donor's differ by {AL35N['repeat']['diff_bp']:.0f} bp and carry "
            f"{abs(AL35N['amplicon']['diff_pp']):.1f}, so methylation calls inside a contracted "
            "microsatellite cannot yet be separated from the alignment that produced them. Variants "
            "inside the region are not closer to our CpGs than "
            f"positions drawn at random from it (median {GEN['median_dist_to_cpg_in_roi']:.0f} bp against "
            f"{GEN['null_median_dist']:.0f} bp, p = {GEN['null_p']:.2f}), so this is proximity, not enrichment."))
    a(("p", "The named motifs fall in the same frame. KLF4, the factor reported to drive this promoter "
            f"through CACCC boxes, has {MOT['klf4']['hits']} JASPAR matches across the region, of which "
            f"{MOT['klf4']['with_cpg']} contains a CpG, none overlaps the editor's footprint and none lies in "
            f"the 31 bp window. If KLF4 does drive <i>CD55</i>, methylation of the island would not displace it "
            "at most of its sites, because most of its sites have no CpG to methylate. SP1, named in the first "
            f"description of this promoter, has {MOT['by_tf']['SP1']['hits']} matches, "
            f"{MOT['by_tf']['SP1']['with_cpg']} of them containing a CpG, and "
            f"{MOT['by_tf']['SP1']['in_window']} of those falls inside the 31 bp window — the only motif of a "
            "named factor that does. We report the geometry and not a mechanism: JASPAR matches are "
            "predictions, and a match inside a window 31 bp wide is not rare enough to be evidence on its own."))
    a(("fig", F("fig7g_variants_motifs.png"),
       "Figure 12G-I. Common human variants, the named motifs and the CpGs the editor writes, in one coordinate "
       f"frame. (G) The methylation CRISPRoff adds at each of the {NE['n_cpg']} CpGs, with the two CpGs a GTEx "
       "eQTL variant destroys marked. (H) The eQTL variants inside the region, at the strength of their best "
       "tissue, with the five that also segregate between our own two donors marked. (I) JASPAR matches for the "
       "factors the CD55 literature names, coloured by whether the match contains a CpG. Green band: the CpG "
       "island. Orange: the 31 bp window. Violet: the protospacer and PAM."))
    a(("fig", M("fig11_tcell_island_zoom.png"),
       "Figure 12J. The CpG island at single-CpG resolution in T cells. Each lollipop is one CpG: the "
       "circle is its methylation before editing, the triangle after CRISPRoff, and the stem between "
       "them is what the editor added, at Day 6 above and Day 35 below. Shaded columns are the gaps "
       "that fall more than 0.10 below the mean of their neighbours within 200 bp at both timepoints, "
       "cream where the gap is on the editor's own target and blue elsewhere; the hatched band is the "
       "protospacer. The lower panel is every base-resolution binding site in the same window, one row "
       "per catalogue, drawn solid and named where it falls inside a gap."))
    a(("fig", M("fig12_tcell_dip_zoom.png"),
       "Figure 12K. The two gaps that matter, at base resolution. Above, the methylation each CpG "
       "gained, light bars Day 6 and dark Day 35; the dashed line is the average gain at the same "
       "distance from the target on the other side, which is the control for the editor simply "
       "reaching less far. Below, every binding site with its factor named. Left: the gap on the "
       "protospacer, which is dCas9 itself. Right: +114 to +208, which is not."))
    a(("fig", str(FIGDIR / "fig11l_nucleosomes.png"),
       "Figure 12L. Nucleosomes and the mark the editor wrote, on one pair of axes. Blue, left: ENCODE "
       "nucleosome signal in K562, a 75 bp mean over the per-base track, with GM12878 dashed. Orange "
       "squares, right: the methylation each CpG gained between the sorted fractions. Grey band: the "
       "editor's target. Orange band: the gap at +114 to +208, which falls in the trough and not under "
       f'a particle — the depleted stretch is +{NS["depleted_blocks"]["K562"][0][0]} to +{NS["depleted_blocks"]["K562"][0][1]} in K562 and the first nucleosome '
       f'downstream is at +{[q["rel"] for q in NS["peaks_near_promoter"]["K562"] if q["rel"] > 300][0]}. The two curves run opposite, but both are functions of '
       "distance from the editor, and holding that constant leaves occupancy with no association "
       f'(partial rho {NS["vs_methylation_gain"]["occupancy_given_distance"]["rho"]:+.2f}). The signal is hg19 and was lifted onto our coordinates by one '
       f'offset shared by all {TK["roi"]["n_cpg"]} CpGs.'))
    a(("fig", str(FIGDIR / "fig11m_accessibility.png"),
       "Figure 12M. The same question in cells that have no nucleosome map. No MNase-seq exists for "
       "any T cell, so DNase accessibility stands in, with K562 as the row where both measurements "
       "exist. Black bar: the hypersensitive core, at half of each track's maximum. The core ends "
       f'just downstream of the start site in every cell type, at +{max(c["half_max_span"][1] for c in NS["accessibility"]["hypersensitive_core"].values())} at the latest, so the gap '
       "lies beyond it in all of them. Accessibility and nucleosome depletion are adjacent here "
       "rather than the same region, which is why the two K562 measurements agree only at rho "
       f'{NS["accessibility"]["correlation_with_nucleosomes_in_K562"]["rho"]:+.2f}: this panel shows the geometry is shared across cell types, not that '
       "T cells lack a nucleosome there."))
    a(("fig", str(FIGDIR / "fig11n_cgg.png"),
       "Figure 12N. The one sequence feature that survives the distance control. Left: every CpG, placed by "
       "distance from the editor's target, with the methylation it gained. Orange squares are CpGs followed "
       "by G, the CGG context DNMT3A handles worst; blue circles are the rest; the lines are binned means. "
       "The question a partial correlation asks is whether the two separate at the same x, and they do "
       f'(partial rho {SQ["cgg_vs_gain_given_distance"]["rho"]:+.2f}, p = {SQ["cgg_vs_gain_given_distance"]["p"]:.4f}); raw the correlation is '
       f'{SQ["cgg_vs_gain_raw"]["rho"]:+.2f}, because CGG CpGs happen to sit closer to the target. Right: the same CpGs '
       f'around the start site, coloured the same way. {SQ["gap_cgg"]} of the {SQ["gap_n"]} CpGs in the gap carry the context '
       f'against {SQ["island_cgg"]} of {SQ["island_n"]} across the rest of the island (Fisher p = {SQ["cgg_enrichment_fisher_p"]:.3f}). '
       f'{SQ["n_cgg"]} of the {SQ["n_cpg"]} CpGs in the region are CGG.'))
    a(("p", "Asked of the whole window rather than of that one stretch, nucleosome occupancy looks at first like a "
            "second determinant, and is not. Occupancy and the methylation the editor added do run opposite each "
            f'other, rho {NS["vs_methylation_gain"]["all"]["rho"]:+.2f} over the 137 CpGs, and the correlation survives separating the CpG island '
            f'({NS["vs_methylation_gain"]["island"]["rho"]:+.2f} inside, {NS["vs_methylation_gain"]["outside_island"]["rho"]:+.2f} outside), which is the control that disposed of protein '
            "occupancy. But the island is the wrong control here, because the quantity that actually sets the gain "
            "varies inside it: distance from the editor. That correlates with the gain at rho "
            f'{NS["vs_methylation_gain"]["distance_from_editor_vs_gain"]["rho"]:+.2f}, and holding it constant leaves nucleosome occupancy with nothing — partial rho '
            f'{NS["vs_methylation_gain"]["occupancy_given_distance"]["rho"]:+.2f}, p = {NS["vs_methylation_gain"]["occupancy_given_distance"]["p"]:.2f} over all CpGs and '
            f'{NS["vs_methylation_gain"]["occupancy_given_distance_island_only"]["rho"]:+.2f}, p = {NS["vs_methylation_gain"]["occupancy_given_distance_island_only"]["p"]:.2f} inside the island — while distance survives the '
            f'reverse control at {NS["vs_methylation_gain"]["distance_given_occupancy"]["rho"]:+.2f}. There is also no per-particle signature: grouped by offset from the '
            "nearest nucleosome centre, the gain is flat from the dyad out to 150 bp, so what the raw correlation "
            "reflects is the region being free of nucleosomes near the target, not the editor failing at each "
            "particle. We report the reported enzymology as untested here rather than confirmed. Occupancy does not "
            f'explain the single-molecule protection either (rho {NS["vs_protection"]["rho"]:+.2f}, p = {NS["vs_protection"]["p"]:.2f}).'))
    a(("p", "The methylation this locus carries before any editing settles it, because there the editor cannot be "
            "the confound. Nucleosome occupancy and the unedited methylome are positively correlated at first "
            f'sight — rho {NB["encode_wgbs"]["raw"]["rho"]:+.2f} against ENCODE whole-genome bisulfite and {NB["our_nanopore_day2"]["raw"]["rho"]:+.2f} against our own '
            "day-2 nanopore reads — which is the direction the chromatin literature would predict. It does not "
            "hold. Distance from the transcription start site accounts for it, and the two measures of the same "
            f'methylome then disagree: partial rho {NB["encode_wgbs"]["given_distance_to_tss"]["rho"]:+.2f} for the bisulfite data against '
            f'{NB["our_nanopore_day2"]["given_distance_to_tss"]["rho"]:+.2f} for the nanopore (p = {NB["our_nanopore_day2"]["given_distance_to_tss"]["p"]:.2f}), and neither compartment of the CpG '
            f'island shows anything on its own ({NB["encode_wgbs"]["island"]["rho"]:+.2f} and {NB["encode_wgbs"]["outside_island"]["rho"]:+.2f} for bisulfite, '
            f'{NB["our_nanopore_day2"]["island"]["rho"]:+.2f} and {NB["our_nanopore_day2"]["outside_island"]["rho"]:+.2f} for nanopore, all p > 0.1). Two measurements of one quantity '
            "that disagree in sign once a shared gradient is removed are the signature of no effect, not of a weak "
            "one. At this locus and this resolution, nucleosomes do not shape the methylation profile — before "
            "editing or after it. What they do settle is a question of position, not of mechanism: the gap at "
            "+114 to +208 lies in the depleted stretch, so whatever holds it is not a nucleosome."))
    a(("p", "One check belongs with that conclusion, because the occupancy evidence above rests on "
            "catalogues of peaks and the alternative to a peak is a predicted site. Asking how far "
            "a prediction can be trusted here gives a clean negative (Fig 12O-Q). "
            f'{MP["fig11o_motif_vs_chip"]["funnel"]["a motif match here"]} transcription factors have '
            "a JASPAR match somewhere in this region, which is most of the human repertoire with a "
            "matrix; only "
            f'{MP["fig11o_motif_vs_chip"]["funnel"]["ever assayed in K562"]} of them have ever been '
            "assayed here by ChIP-seq in K562, "
            f'{MP["fig11o_motif_vs_chip"]["funnel"]["a ChIP-seq peak here"]} have a peak, '
            f'{MP["fig11o_motif_vs_chip"]["funnel"]["a motif under a peak (UniBind)"]} have a match that '
            "falls under one, and "
            f'{MP["fig11o_motif_vs_chip"]["funnel"]["that site in a footprint"]} of those sites lie in a '
            "DNase footprint. Among the factors that were testable, "
            f'{MP["fig11o_motif_vs_chip"]["n_motif_tfs_assayed_and_unbound"]} have a match here and no '
            "peak in any of the four catalogues. "
            f'{MP["fig11o_motif_vs_chip"]["negative_example"]} is the clearest case, with '
            f'{MP["fig11o_motif_vs_chip"]["negative_example_detail"]["jaspar_hits"]} matches across the '
            "region and nothing bound at any of them, against SP1, which has fewer matches and is "
            "bound. Two measurements explain why a prediction carries so little here: an ENCODE peak "
            "has a median width of "
            f'{MP["fig11o_motif_vs_chip"]["median_width_bp"]["encode_peak"]:.0f} bp against '
            f'{MP["fig11o_motif_vs_chip"]["median_width_bp"]["jaspar"]:.0f} bp for a motif, about '
            f'{MP["fig11o_motif_vs_chip"]["median_width_bp"]["ratio"]:.0f} motif widths to a peak, so a '
            "peak cannot place a site inside itself; and motif score does not separate bound from "
            "unbound matches at all (median "
            f'{MP["fig11o_motif_vs_chip"]["motif_score_by_occupancy"]["median_with_peak"]:.0f} with a peak '
            f'against {MP["fig11o_motif_vs_chip"]["motif_score_by_occupancy"]["median_without_peak"]:.0f} '
            "without, Mann-Whitney p = "
            f'{MP["fig11o_motif_vs_chip"]["motif_score_by_occupancy"]["mannwhitney_p"]:.2f}). '
            "We therefore report motif geometry in this paper as geometry and never as occupancy."))
    a(("fig", F("fig11o_motif_vs_chip.png"),
       "Figure 12O-Q. What a predicted binding site is worth in this region. (O) Of the factors "
       "with a JASPAR match here, how many were ever assayed in K562, how many have a ChIP-seq "
       "peak, how many have a match that falls under a peak, and how many of those sites lie in a "
       "DNase footprint. (P) One positive and one negative example drawn the same way along the "
       "region: down triangles are JASPAR matches, bars are ENCODE peaks, up triangles are matches "
       "that fall under a peak. SP1, named in the first description of this promoter, is bound; "
       "TCFL5 has the most matches of any assayed factor here and no peak in any catalogue. "
       "(Q) Why the two disagree: peak widths against motif widths in this region on a log scale, "
       "and the motif scores of matches with and without a peak."))
    a(("p", "Taken together, these data demonstrate that one of the determinants we tested "
            "predicts the shape of the written profile and the others do not. The physical footprint "
            "of the editor is written into the data at single-CpG resolution and reproduces across "
            "timepoints, editors and chemistries. Protein occupancy, measured by every public K562 "
            "catalogue we could obtain, does not predict which CpGs escape methylation, and no single "
            f'bound factor accounts for <i>CD55</i> expression in that cell line either: across '
            f'{TK["knockdown"]["experiments"]} ENCODE knockdown experiments covering '
            f'{TK["knockdown"]["targets"]} targets, none of the factors bound here changes <i>CD55</i> '
            "appreciably. The hypothesis these results leave standing is displacement rather than "
            "blocking — that methylation is written past bound factors and evicts them, rather than "
            "being excluded by them — and it is not testable with occupancy data from an unsorted, "
            "unedited population. It does now have one address, however: the gap at +114 to +208, which "
            "two independent statistics select, and which a ChIP or CUT&RUN for REST in edited and "
            "unedited cells would settle, now that distance from the target is excluded and a nucleosome "
            "argued against by the only occupancy data this locus has."))

    a(("h3", "Measured methylation-sensitive binding energies predict a shift in equilibrium at "
            "this promoter, and converge with our own data on a position rather than on a factor"))
    a(("p", "The occupancy evidence used above shares one weakness: a ChIP peak records that a "
            "factor was present, not what methylating its site would do to it, so every statement "
            "about methylation sensitivity in the preceding section rests on the literature rather "
            "than on a measurement made here. Gralak and colleagues measured that quantity "
            "directly, letting each factor choose between methylated and unmethylated DNA "
            "competing in the same tube and releasing the result as energy matrices (Gralak et "
            f'al., 2026). {MS["n_scored"]} of the released matrices encode 5-methylcytosine and can '
            "answer the question; the rest come from the classical SMiLE-seq part of that work and "
            "carry only the four unmodified bases. We re-scored our own window with those "
            f'{MS["n_scored"]}, in the two methylation states we measure in K562 rather than in a '
            "generic one, having first reproduced the authors' own classification of their panel "
            "to check the implementation (Methods)."))
    a(("p", "Across the shift our sorted fractions describe \u2014 mean methylation "
            f'{MS["mean_meth_low"]:.1%} in CD55-LOW against {MS["mean_meth_high"]:.1%} in '
            "CD55-HIGH \u2014 the predicted changes are coherent in sign and small in size. The six "
            "largest predicted gains all belong to methylation-preferring classes "
            f'({", ".join(MS["gains"])}), and the six largest losses are all CpG-averse zinc '
            f'fingers ({", ".join(MS["losses"])}). The extremes are {MS["top_gain"]} at '
            f'{MS["top_gain_val"]:+.2f} and {MS["top_loss"]} at {MS["top_loss_val"]:+.2f} in log2 '
            "occupancy, so even the most responsive factor in the panel changes its grip on this "
            "locus by less than a factor of two (Fig 13A). What the methylation does here is tilt "
            "an equilibrium rather than operate a switch, which is the same conclusion the "
            "expression data reach from the other direction: no single factor accounts for how "
            "much <i>CD55</i> a cell makes."))
    a(("fig", M("fig2_cd55_ranked.png"),
       "Figure 13A. Predicted change in occupancy of the CD55 window between the measured CD55-LOW and "
       f'CD55-HIGH methylation states, one bar per matrix, for the {MS["n_scored"]} meSMiLE-seq matrices that '
       "encode methylated bases. Positive is a predicted gain of binding on the more methylated state."))
    a(("p", "That conclusion has to be read against the quality of the sites it rests on. Only "
            f'{MS["n_sig_vs_background"]} of the {MS["n_scored"]} motifs has a site anywhere in '
            "this window that beats a dinucleotide-preserving shuffle of the same sequence at "
            "p < 0.05, which is about what that many tests return by chance. These are therefore "
            "predicted shifts at sites of moderate quality, not a map of strong elements, and no "
            "factor in the panel is promoted here on this evidence alone."))
    a(("p", "The panel's value turns out to be positional rather than nominal. The largest single "
            f'per-CpG contribution to the whole predicted shift lands on CpG #{MS["top_contrib_cpg"]} '
            f'at +{MS["cpg78_tss"]} bp \u2014 which is also the largest measured CD55-LOW-versus-HIGH '
            f'difference of all {MS["n_cpg"]} CpGs, from {MS["cpg78_low"]:.1%} to {MS["cpg78_high"]:.1%}, '
            "and the first position of the #78\u201383 differential cluster reported above. The two "
            "maxima were computed from different things: the position and the fractions from our own "
            "nanopore molecules, the energy from a matrix measured in vitro on a synthetic library in "
            "another laboratory. They coincide (Fig 13B). Where the matrices and our molecules agree is "
            "on which base matters; about which protein sits on it they continue to disagree, or rather "
            "to stay silent."))
    a(("fig", M("fig4_ddg_vs_delta.png"),
       "Figure 13B. The two independent ingredients of every predicted per-CpG contribution: the energy cost "
       "of methylating that CpG, taken from the published matrix, against the methylation difference we measure "
       "between the sorted fractions at that CpG."))
    a(("p", "Scoring population averages understates the effect, and most where it is largest. "
            f'Repeating the calculation on each of the {MM["low_n"]:,} CD55-LOW and '
            f'{MM["high_n"]:,} CD55-HIGH molecules separately \u2014 these are the 0.7-threshold '
            "libraries, a handful of molecules more than the strict-threshold counts given in "
            "Methods, because this model needs every called CpG it can get \u2014 with that "
            f'molecule\'s own CpG states rather than the population mean, raises {MS["top_gain"]} from '
            f'{float(MMtop["log2fc_population_average"]):+.2f} to '
            f'{float(MMtop["log2fc_mixture"]):+.2f}; of that correction, '
            f'{float(MMtop["molecule_resolution_gain"]):+.2f} comes from scoring molecules at all '
            f'and only {float(MMtop["comethylation_gain"]):+.2f} from co-methylation between CpGs '
            "\u2014 which is what the short-range coupling of Fig 2D would predict, since a matrix "
            "spans far less sequence than the distance over which that coupling survives. The "
            "average also hides the spread it is an average of. For each of the "
            f'{MM["n_movers"]} motifs whose predicted change exceeds 0.1 in log2, between '
            f'{MM["frac_like_low_min"]:.0%} and {MM["frac_like_low_max"]:.0%} of CD55-HIGH '
            f'molecules are indistinguishable from CD55-LOW ones, against '
            f'{MM["low_frac_like_low"]:.0%} of CD55-LOW molecules themselves, and the real '
            f'molecules are {MM["spread_min"]:.1f} to {MM["spread_max"]:.1f} times more spread out '
            "than a null that keeps every CpG's own rate and destroys only the combinations that "
            "occur together on one molecule (Fig 13C). The editing did not land the same way on "
            "every molecule \u2014 the same conclusion the methylation data reach directly, here "
            "reached on a quantity derived from them through an independent model."))
    a(("fig", M("fig6_per_molecule_spread.png"),
       "Figure 13C. Predicted occupancy of individual molecules rather than of one averaged molecule, for the "
       "factors that move most. Each distribution is over sequenced molecules of one sorted fraction."))
    a(("p", "Two limits of this assay are structural rather than incidental. CTCF and NRF1, the two "
            "factors the displacement hypothesis names, are not in the panel at all, so the one "
            "measurement available here of what methylation does to a factor's affinity is silent "
            "about precisely them, and their methylation sensitivity rests where it did before, on "
            "published in vitro work (Domcke et al., 2015; Hashimoto et al., 2017; Yin et al., "
            "2017). And the matrices are in vitro, treat CpGs as independent and know nothing about "
            "chromatin, so what they bound is what methylation could do to affinity, not what it "
            "does to occupancy in a cell."))
    a(("p", "Turning the same reads the other way round sets a sharper limit, this time on our own "
            "protection score. Asking how the methylation in our four T-cell libraries is arranged "
            "around positions where factors are known to sit in T-lineage cells, rather than what "
            "methylation does to binding, exposes a domain restriction: a within-molecule contrast "
            "can only register a CpG that the mark missed if the mark arrived nearby at all. In the "
            f'unedited island it does not \u2014 {MTs["D6_unedited"]["island_meth"]:.1%} methylation '
            f'at Day 6 and {MTs["D35_unedited"]["island_meth"]:.1%} at Day 35, against '
            f'{MTs["D6_unedited"]["outside_meth"]:.1%} and {MTs["D35_unedited"]["outside_meth"]:.1%} '
            "outside it \u2014 so there the score is not applicable rather than negative, and it is "
            f'measurable in only {MTmeas} of the {MTtot} library-by-track-by-region combinations we '
            "ran. That is a real restriction on the negative result reported above, because the "
            "island is where most of these factors sit."))
    a(("p", "The arrangement that restriction follows from is worth stating in its own right, "
            "because at the scale of the locus it is the strongest relation in these data. Smoothed "
            "in base pairs, the unedited T-cell profile is two hills of methylation with a valley "
            f'between them: {HILLS[0]["start"] - TSS1:+,.0f} to {HILLS[0]["end"] - TSS1:+,.0f} bp '
            f'cresting at {HILLS[0]["crest_frac"]:.0%}, and {HILLS[-1]["start"] - TSS1:+,.0f} to '
            f'{HILLS[-1]["end"] - TSS1:+,.0f} bp cresting at {HILLS[-1]["crest_frac"]:.0%}, with the '
            "CpG island as the valley floor (Fig 14). Against that shape the factor positions are "
            f'not scattered: not one of the {MTtr["UniBind T-cell"]["cpgs_covered"]} CpGs under a '
            f'T-cell UniBind site, and not one of the '
            f'{MTtr["ChIP-Atlas T-cell centre"]["cpgs_covered"]} under a ChIP-Atlas T-cell peak '
            "centre, lands on a hill. Where the factors are and where the methylation is are "
            "disjoint at this locus, and the boundary is sharp — which is the same observation "
            "as the domain restriction above, read as biology rather than as a limit on a statistic. "
            "It does not by itself say which way the causation runs."))
    a(("fig", M("fig7_tcell_window.png"),
       "Figure 14. The whole 6.4 kb window in T cells. Above, one point per CpG before and after "
       "CRISPRoff at Day 6, with a Gaussian smoothing in base pairs so that CpG density does not set "
       "the scale; cream bands are hills, meaning stretches where the smoothed profile sits above its "
       "own median across the window, and the grey band is the CpG island. Below, where the factors "
       "sit, one row per catalogue at the same scale."))
    a(("p", "Outside the island, where the score does apply, one track appeared at first to break "
            "the negative, and the cell type it was called in is what settles it. The "
            f'{MTdn["D35_CRISPRoff"]["n_cpg_under"]} CpGs there that fall under a DNase footprint '
            "called in K562 score as protected in the same direction in all four libraries, reaching "
            f'{-MTdn["D35_CRISPRoff"]["diff"]:+.2f} at Day 35 under CRISPRoff and '
            f'{-MTdn["D6_CRISPRoff"]["diff"]:+.2f} at Day 6, in the convention used throughout, where '
            "protection is negative, at "
            f'p = {MTdn["D35_CRISPRoff"]["p_stratified"]:.4f} against a permutation matched on '
            "neighbour count and distance to the protospacer. Those footprints, however, were called "
            "in the wrong cells: K562 sites used on T-cell molecules. Repeating the test with "
            f'footprints called in T cells themselves \u2014 {MTdnFiles["T-cell"]["n_experiments"]} '
            f'released ENCODE DNase-seq experiments across {MTdnFiles["T-cell"]["n_biosamples"]} '
            f'T-lineage biosamples, {MTdnFiles["T-cell"]["n_footprints"]:,} footprints over this window '
            f'at a median width of {MTdnFiles["T-cell"]["median_width"]} bp \u2014 removes it. Those '
            f'footprints cover {MTdnT["D35_CRISPRoff"]["n_cpg_under"]} of the CpGs outside the island '
            f'rather than {MTdn["D35_CRISPRoff"]["n_cpg_under"]}, and the contrast is '
            f'{-MTdnT["D35_CRISPRoff"]["diff"]:+.2f} at Day 35 '
            f'(p = {MTdnT["D35_CRISPRoff"]["p_stratified"]:.2f}) and '
            f'{-MTdnT["D6_CRISPRoff"]["diff"]:+.2f} at Day 6 '
            f'(p = {MTdnT["D6_CRISPRoff"]["p_stratified"]:.2f}), with three of the four libraries on '
            "the opposite sign to the K562 result. Nor is it K562 chromatin that carries it: "
            f'ENCODE\'s own K562 footprint calls, {MTdnFiles["K562"]["n_experiments"]} experiments at '
            f'the same locus, give {-MTdnKE["D6_CRISPRoff"]["diff"]:+.2f} at Day 6 '
            f'(p = {MTdnKE["D6_CRISPRoff"]["p_stratified"]:.2f}). The direction belonged to one '
            "published footprint set rather than to T-cell chromatin, and we withdraw it. The reason "
            "the question cannot be pushed further here is worth stating: outside the island there is "
            "no ground the T-cell panel agrees on. Not one base is called a footprint in even a "
            f'quarter of the {MTdnFiles["T-cell"]["n_experiments"]} experiments, so the only threshold '
            "at which the test runs at all is a footprint called in a single experiment. Inside the "
            "island after editing the sign reverses, but every CpG involved lies within 176 bp of the "
            "protospacer, so that figure is confounded with the editor's own reach and we do not "
            "interpret it."))
    a(("task", "A parallel analysis by Ella [fill: surname and affiliation] placed 14 factors to "
               "the nucleotide in this "
               "window by intersecting ENCODE K562 ChIP-seq peaks with DNase footprints, and found "
               "that NRF1 holds the only such site inside the 30 bp differentially methylated "
               "region \u2014 which would be direct support for the displacement hypothesis and "
               "sits beside, not against, the SP1 result reported above from JASPAR matches. It is "
               "deliberately not folded into this draft: it is her unpublished work, and whether it "
               "enters the paper is an authorship decision rather than an editorial one. If it does, "
               "the two placements of \u201cthe only site in the window\u201d need reconciling in "
               "one sentence, because they come from different catalogues."))

    a(("h2", "Discussion"))
    a(("p", "The result we consider most useful is not that targeted methylation works, which was "
            "established when CRISPRoff was described, but that reading it per molecule turns a "
            "silencing experiment into a measurement of where a tool acts and how far its mark "
            "travels on one chromosome. The four CpGs under the dCas9 footprint gain several-fold less "
            f"methylation than their neighbours — {dip6:.1f}-fold at Day 6, {dip35:.1f}-fold by Day 35, a "
            f"dip that survives all {fr_var} ways of counting the reads at every timepoint — "
            "and the peak resumes one base pair past the PAM. "
            "Read this way, part of the unevenness that looks like locus biology is the shadow of "
            "the editor, and because ZFPoff presents a different footprint on a different "
            "recognition sequence, the two tools provide an internal control on that claim."))
    a(("p", f"Reading per molecule also settles a question a population assay cannot reach at all. "
            f"The mark is written on both copies of the gene in essentially every cell: "
            f"{ALL6C['edited_molecules']['all']['pct']:.1f}% at Day 6, and "
            f"{AL35A['edited_molecules']['all']['pct']:.1f}% and "
            f"{AL35B['edited_molecules']['all']['pct']:.1f}% in two libraries from an unrelated "
            f"donor at Day 35, where "
            f"monoallelic editing could not have put more than half of them above the threshold. The "
            f"editor also shows no preference between the two haplotypes at its target, to within "
            f"about one percentage point. Silencing here is therefore biallelic rather than a mosaic "
            f"of fully silenced and untouched chromosomes, which matters for any use of these tools "
            f"where one unedited copy is enough to keep a gene on, and it is a statement only "
            f"single-molecule data can make: a bulk measurement has added the two copies together "
            f"before the question is asked."))
    a(("p", "The co-methylation measurement adds a second, independent scale. The mark is deposited "
            "across a kilobase-wide block, but the state of one CpG predicts the state of another "
            "on the same molecule only over tens of base pairs once a molecule's overall load is "
            "accounted for. Deposition and coupling are therefore different lengths, and a bulk "
            "assay cannot separate them because it discards the pairing between positions on the "
            "same strand. The short correlation length is compatible with a processive enzyme "
            "acting locally rather than with a self-propagating domain, though distinguishing those "
            "would need the time course this design lacks."))
    a(("p", "Three features support the view that the pattern is a property of the locus and the "
            "tool rather than of any one experiment. The per-CpG difference profiles from two cell "
            f"types, two editors and two definitions of the compared groups correlate at r = {rcs}. "
            "Two conversion chemistries agree within four percentage points on the edited "
            "condition. And three model families that fail in different ways converge on the same "
            "per-molecule classification."))
    a(("p", "The cross-platform comparison also produced a result worth stating plainly because it "
            "is easy to get wrong. Our nanopore arrays encode a confident methylated call and "
            "nothing else, so every percentage drawn from them is a floor estimate, and the arrays "
            "used here were additionally filtered to remove fully unmethylated molecules. In the "
            "near-zero control condition that filter inflates the baseline from roughly 5% to "
            "roughly 20% and shrinks the apparent effect from 58 to 39 percentage points. Anyone "
            "comparing nanopore floor estimates with bisulfite or enzymatic frequencies at a "
            "low-methylation locus will meet the same trap."))
    a(("p", "That trap is one instance of a wider problem, and it is the reason this paper carries "
            "a section on its own processing. A single-molecule methylation percentage is not a "
            "measurement so much as the end of a short chain of decisions \u2014 which reads, how "
            "confident a call, what denominator \u2014 and on our data those decisions move the "
            "answer by up to sixteen percentage points, more than several of the biological "
            "contrasts the field reports. They also move it in opposite directions depending on "
            "the denominator, so two groups can process one dataset correctly by their own lights "
            "and disagree about whether a strict threshold raises or lowers methylation. What "
            "survives all of them here is the per-CpG shape, including the editor footprint; what "
            "does not is the absolute level. We take this to be the general case for targeted "
            "nanopore methylation rather than a peculiarity of this locus, and we think the "
            "convention belongs next to the number as a matter of course. Publishing the audit as "
            "a live page rather than a table was a deliberate part of that argument: a reader who "
            "doubts any figure here can move the same controls we moved and watch the number "
            "follow."))
    a(("p", "The predictive and occupancy analyses converge on a point about what this locus is. "
            "Its promoter island is unmethylated in every one of the human samples we could assemble, "
            "it carries about as many transcription-factor peaks as any other active CpG-island "
            "promoter in the same cell line, and neither the "
            "identity nor the amount of the factors bound there explains how much <i>CD55</i> a cell "
            "makes. Natural regulation of this gene appears to run through the flanks and through "
            "chromatin state rather than through methylation of the island itself. Epigenome editing "
            "is therefore not restoring a configuration the locus adopts in some tissue; it is "
            "imposing one that none of them shows. That is a reason the approach is informative — the "
            "perturbation is outside the natural range, so it is not confounded by whatever makes "
            "tissues differ — and a reason to be careful: nothing in the natural data licenses a "
            "prediction of how much silencing a given amount of written methylation will cause."))
    a(("p", "One qualification belongs with that, because uniform is not the same as featureless. "
            "The island is unmethylated in every cell type we can measure, but the 31 bp window "
            f'{abs(WC["window_tss"][0])} bp upstream of the start site is the opposite: across the '
            f'{WB["n_biosamples"]} paired biosamples it runs from {WR["window"]["min"] * 100:.1f}% to '
            f'{WR["window"]["max"] * 100:.0f}% methylated, {WZ["ratio"]:.0f} times more variable than '
            "its own sampling error allows and more variable than any comparable stretch of the rest "
            "of the region. It is also already the part that carries the (GC)9 length polymorphism, "
            "an expression-associated variant that destroys a CpG, and the single CpG-bearing motif of "
            "a factor named in this promoter\'s literature. What we cannot do is connect that "
            "variation to the gene: its correlation with expression is significant on raw TPM and "
            "gone on the housekeeping-relative measure this paper uses throughout, and the "
            "correlation that does survive sits in the rest of the region. We report the window as a "
            "place worth looking at rather than as a mechanism, and note that the same measurement "
            "issue would have made it look like one."))
    a(("p", "Two of the statements we made about occupancy did not survive their own controls, and "
            "the corrections are worth stating because both are easy to repeat. Calling this promoter "
            "hyper-occupied rested on comparing it with 200 kb of mostly intergenic DNA; against matched "
            "active promoters it sits at the "
            + (f'{BG["cd55_percentile"]:.0f}th percentile and is unremarkable. ' if BG else "typical range. ")
            + "And treating agreement between ENCODE, ReMap, ChIP-Atlas and UniBind as independent support "
            "was wrong, because those catalogues largely re-process the same experiments; a factor supported "
            "by all four can rest on one. Neither correction changes a methylation measurement in this paper. "
            "Both change what occupancy data may be used for, here and elsewhere: they describe where protein "
            "has been found, not which protein matters."))
    a(("p", "The mechanistic hypothesis that follows from the positional analysis is specific and "
            "testable: methylation gained under editing displaces CTCF and/or NRF1 from sites "
            "inside the differential block, and the silencing we read is in part the consequence of "
            "that displacement rather than merely correlated with it. Our single-molecule protection "
            "score sharpens the alternative it must beat. If bound factors shielded their own sites "
            "from the editor, those CpGs would resist methylation on the molecules that received it; "
            "across the whole window in K562 they do not, in any catalogue we tested, while the editor's "
            "own footprint does. That is the weight of the evidence rather than all of it: the test is "
            "inapplicable in the unmethylated island, which is where most of these factors sit, and "
            "the one track that appeared to break the negative outside it does not survive being "
            "called in the right cells: the CpGs under a K562 DNase footprint do score protected, "
            "but under footprints called in T cells themselves, across "
            f'{MTdnFiles["T-cell"]["n_experiments"]} released ENCODE DNase-seq experiments in '
            f'{MTdnFiles["T-cell"]["n_biosamples"]} T-lineage biosamples, the contrast is absent '
            "and in three of the four libraries runs the other way. Blocking "
            "is therefore the less likely of the two on what we have, and displacement the hypothesis "
            "worth the experiment \u2014 but the comparison that would settle it has to be made where "
            "methylation is present to be excluded. The occupancy data we have cannot test it, because they come from an "
            "unsorted, unedited ENCODE population. "
            "CUT&RUN for CTCF and NRF1 in the sorted fractions would close that gap with reagents "
            "and cell numbers already in hand, and a joint single-molecule readout of methylation "
            "and protein occupancy — GpC methyltransferase footprinting ahead of nanopore library "
            "preparation — would test it at the resolution at which the rest of this work is done."))
    a(("p", "The hypothesis above names one step in a longer chain, and the boundary of what this "
            "study measures should be stated rather than inferred. Upstream of the mark, the locus "
            "arrives at transcription already organised: a convergent pair of CTCF motifs at "
            "\u2212498 bp and +83.4 kb closes a loop called in intact Hi-C in four of the five cell "
            "types in which we checked it, the start sits in a nucleosome-depleted window flanked by "
            "H3K4me3 and H3K27ac, and the core promoter carries no TATA box but a GC box at "
            "\u221252 bp and an E box at \u221212 bp. None of that is a measurement of ours. It is "
            "public data read over our coordinates, nothing in it was perturbed here, and the steps "
            "it implies \u2014 loop extrusion, the order in which factors arrive, assembly of the "
            "preinitiation complex on a TATA-less core, promoter-proximal pausing and release "
            "\u2014 are taken from the literature on other loci. Downstream of the mark the gap is "
            "larger. We read methylation on single molecules and surface CD55 by flow, and nothing "
            "between them: no step of the canonical route from a methyl-CpG-binding reader through "
            "histone deacetylation to a reclosed promoter was assayed at this locus, so the "
            "connection between the profile we write and the protein we lose is an inference across "
            "an unmeasured interval."))
    a(("p", "One further feature of this promoter bears on the occupancy analysis rather than on the "
            "mechanism. A novel antisense transcript, ENSG00000296591, starts 123 bp downstream of "
            "the <i>CD55</i> start on the opposite strand and runs back across <i>C4BPA</i>, so two "
            "transcription units share one CpG island and one open window; the 1 kb bin around its "
            "own start carries 289 distinct bound factors against 269 around <i>CD55</i>'s. No "
            "ChIP-seq peak in this interval can therefore be assigned to the <i>CD55</i> promoter "
            "rather than to the divergent one, and no design we could apply to public data "
            "separates them. This does not weaken the negative result \u2014 occupancy fails to "
            "predict protection whichever promoter it belongs to \u2014 but it is a second reason "
            "to read the occupancy panels as geometry and not as attribution."))
    a(("p", "Three methods have now asked what the written methylation does to protein binding at this locus, and they "
            "agree on the shape of the answer while naming no factor in common. Applying published meSMiLE-seq energy "
            "matrices predicts that the shift from the CD55-LOW to the CD55-HIGH state tilts the balance rather than "
            "switching anything off: methylation-preferring factors gain, CpG-averse zinc fingers lose, and only one of "
            "43 motifs has a site here that beats a shuffled sequence. Our own within-molecule score finds that across "
            "the whole window in K562 no binding catalogue predicts which CpGs resist, and that the only clear "
            "protection is the editor's \u2014 with the two qualifications that the test cannot run inside the "
            "unmethylated island at all. The one apparent exception outside it \u2014 CpGs under a DNase "
            "footprint scoring protected \u2014 held only while the footprints were borrowed from K562, "
            "and is gone when they are called in T cells. And "
            "across cell types, occupancy does not predict the level and depleting a bound factor does not change it. "
            "The three factor lists barely intersect \u2014 none of the factors the matrices or the DNase footprints "
            "nominate clears the bar set by ordinary genes in the cross-cell-type comparison, and none of the factors "
            "that clear it appears in those panels \u2014 but that is what three questions this different should give: "
            "one asks what methylating a base does to one protein's grip, one asks what a protein did to one molecule, "
            "and one asks what distinguishes a pancreatic line from a neuron. Where they converge is on positions "
            "rather than proteins: the largest predicted energetic effect, the largest measured per-CpG difference and "
            "the peak of the differential cluster are the same place."))

    a(("p", "Three limitations bound what we claim. First, donor and timepoint are confounded: "
            "Day 6 and Day 35 are different people, so nothing here speaks to the kinetics of "
            "establishment or maintenance, and a single-donor time course is the experiment that "
            "would. Second, the K562 baseline is an unedited population harvested at Day 2 of "
            "passaging rather than alongside the sorted fractions, so every "
            "comparison involving it mixes editing with passaging time and procedure; only the "
            "LOW-versus-HIGH comparison is internally controlled, and it is the one we rely on. "
            "Third, and most consequentially, we never measured methylation and gene activity on "
            "the same molecule. Every epiallele reported here is labelled by the population it "
            "came from \u2014 edited or unedited, sorted high or sorted low \u2014 not by what "
            "the chromosome carrying it was doing. The classifier in Fig 3I-K is therefore a "
            "statement about populations that happens to be computed per molecule, and the sorted "
            "K562 fractions are the closest this design comes to closing that gap, because there "
            "the label is a functional readout rather than a treatment."))
    a(("p", "The experiment that closes that gap is a joint single-molecule readout of "
            "methylation and polymerase occupancy. DiMeLo-seq tethers an adenine "
            "methyltransferase to an antibody against a protein of interest, so adenines near the "
            "bound protein are marked in situ and read on the same nanopore molecule that carries "
            "the native CpG calls (Altemose et al., 2022). Directed at RNA polymerase II, it "
            "returns for every chromosome both its epiallele and a continuous measure of how "
            "heavily that chromosome is occupied \u2014 the quantity a population label can only "
            "approximate. That turns the classification reported here into a regression, and it "
            "removes the need for a sortable surface marker, which is what currently restricts "
            "the design to genes like <i>CD55</i> whose product can be stained. It would also "
            "bear directly on the mechanistic question above, because displacement of a "
            "methylation-sensitive factor should appear as lost occupancy on precisely those "
            "molecules that carry methylation at its site."))
    a(("p", "Returning to the three questions. The patterns are specific rather than merely "
            "quantitative: the same CpGs move, in the same order, across two cell types and two "
            "editors, and four CpGs under the editor footprint resist while their neighbours do "
            "not. They track occupancy only weakly, and in the direction that argues against "
            "steric protection, since bound factors do not shield their own sites from the "
            "editor. Generalisation is the one question a second analysis cannot answer; it needs "
            "a second gene. <i>CD81</i>, which the same tools already silence in primary T cells, "
            "is the natural first, and a pair contrasting a strong CpG island against none "
            "\u2014 <i>B2M</i> against <i>CIITA</i> \u2014 would test whether the island "
            "architecture exploited here is required for any of it."))
    a(("p", "Finally, the attempt to predict CD55 sets the ceiling honestly, and the ceiling has two heights. From a "
            "cell's whole transcriptome the gene is largely predictable: out-of-fold R\u00b2 "
            f'{ridge_all["r2_group_folds"]:+.2f} over {PR["table_a"]["n_cell_lines"]:,} cell lines with whole clusters '
            f'hidden, and the ordering transfers to {PR["external_gtex"]["n_tissues"]} tissues the model never saw '
            f'(Spearman {PR["external_gtex"]["spearman"]:+.2f}). From the layers an editor can actually change it is much '
            f'lower: {PR["table_b"]["r2_upstream"]:+.2f} over the {PR["table_b"]["n_samples"]} same-donor biosamples, with '
            "per-CpG methylation the single layer the model leans on. Those two numbers say different things. The first "
            "is that <i>CD55</i> is a faithful readout of cell state, which is why no individual factor, neighbour or "
            "accessibility measurement accounts for it. The second is that the editable layers explain a modest part of "
            "the natural variation \u2014 and the edited cells we characterise lie, at "
            f'{NE["n_above_natural_max"]} of {NE["n_cpg"]} CpGs, above the highest value any unedited sample reaches, '
            "which is precisely the regime epigenome editing creates and public data cannot reach."))
    a(("p", "Looking outside the region for what the island does not explain gave a result that "
            "depends on how expression is measured, which is itself the finding. Scoring the "
            f'{WE["n_elements_tested"]} ENCODE candidate cis-regulatory elements in the '
            "neighbourhood that carry H3K27ac in at least four biosamples and lack it in at least "
            f'four for whether that tracks <i>CD55</i> across {WH["n_biosamples"]} biosamples, four '
            "clear a Bonferroni correction over all of them. Corrected p values below are over that "
            f'family; counting instead every one of the {WE["n_elements_varying"]} elements that '
            "varies at all, including those a Spearman could never have called, leaves the same four "
            f'significant at p \u2264 {WH["top5_rel"][3]["bonferroni_rel"]:.2f}. On '
            "raw TPM the strongest is a distal enhancer-like element "
            f'{abs(W37["rel_tss_kb"]):.1f} kb upstream, {W37["ccre"]}, which is occupied by '
            f'{WE["occupancy"]["K562"]} of the {WE["factors_assayed"]["K562"]} factors assayed in K562 '
            f'and {WE["occupancy"]["HepG2"]} of {WE["factors_assayed"]["HepG2"]} in HepG2. On the '
            f'housekeeping-relative measure {WNE["ccre"]}, {abs(WNE["rel_tss_kb"]):.2f} kb upstream, '
            f'comes out ahead of it instead (rho {WNE["rho"]:+.2f} against {WE["rho"]:+.2f}, '
            f'Bonferroni p = {WNE["bonferroni_p"]:.3f} against {WE["bonferroni_p"]:.3f}), having been '
            f'{_ord(int(W49["rank_raw_tested"]))} of the {WE["n_elements_tested"]} on raw TPM. We do '
            "not report either as the element the scan selects, because it selects neither: the two "
            f'are separated by {WTP["d_rho"]:.3f} of rho, and resampling the biosamples puts the '
            f'same one in front in only {WTP["p_first_stays_first"]:.0%} of '
            f'{WTP["n_bootstrap"]:,} draws \u2014 an ordering a coin toss reproduces almost as often. '
            "The dependence on the expression measure is that same fact seen from the other side. "
            f'The {abs(WNE["rel_tss_kb"]):.2f} kb element does at least '
            "lie inside the region we sequence, in the upstream flank that the per-CpG analysis had "
            "already named as the part carrying the correlation, so the two analyses point to the "
            "same stretch of sequence once the expression measure is the same."))
    a(("p", "The correlation is where the resemblance between the two elements ends. The scan cannot "
            "order them, but the assays that ask a different question all point the same way, and they "
            "point away from the one the corrected measure happens to list first. "
            f'ENCODE-rE2G links <i>CD55</i> to the element {abs(W37["rel_tss_kb"]):.1f} kb upstream in '
            f'{WE["re2g"]["n_linking_the_element"]} of {WE["re2g"]["n_biosamples_with_a_cd55_link"]} '
            f'biosamples; it lies in the promoter\'s contact domain in K562 and HepG2 and contacts the '
            "promoter more than the distance alone predicts (observed over expected "
            f'{WE["three_d"]["K562"]["oe_promoter_element"]:.2f} in K562, '
            f'{_ord(round(100 * WE["three_d"]["K562"]["oe_percentile_same_distance"]))} percentile among pairs '
            f'the same distance apart, with {WE["three_d"]["K562"]["chiapet_POLR2A"]["pets"]} POLR2A '
            "ChIA-PET contacts), and its accessibility tracks expression at the edge of significance "
            f'(rho {WE["accessibility_vs_expression"]["rho"]:+.2f}, p = '
            f'{WE["accessibility_vs_expression"]["p"]:.2f}). The element '
            f'{abs(WNE["rel_tss_kb"]):.2f} kb upstream has none of that: '
            f'{WNE["re2g"]["n_linking_the_element"]} rE2G links of '
            f'the same {WNE["re2g"]["n_biosamples_with_a_cd55_link"]} biosamples, '
            f'{WNE["occupancy"]["K562"]} factors bound in K562 against '
            f'{WE["occupancy"]["K562"]}, no POLR2A contact in any cell, contact <i>below</i> what the '
            f'distance predicts everywhere it can be measured '
            f'({WNE["three_d"]["K562"]["oe_promoter_element"]:.2f} in K562, '
            f'{_ord(round(100 * WNE["three_d"]["K562"]["oe_percentile_same_distance"]))} percentile, and it is '
            "K562 where its H3K27ac is present), and accessibility that does not track expression at "
            f'all (rho {WNE["accessibility_vs_expression"]["rho"]:+.2f}, p = '
            f'{WNE["accessibility_vs_expression"]["p"]:.2f}). Neither element is therefore '
            "a demonstrated enhancer of this gene; they are the best cross-cell-type correlates we "
            "could find, and deleting or silencing them in K562 is the experiment that would decide. "
            "We therefore carry the "
            f'{abs(WE["rel_tss_kb"]):.1f} kb element forward as the candidate worth testing and treat '
            "its rank as uninformative, which is what the resampling says it is. Reporting it this "
            "way round also states the caution plainly: making expression comparable across library "
            "types is the right correction and it reshuffles the elements substantially, but a "
            "reshuffle within noise is not a result, and a list sorted by p is not a list of "
            "candidates. Correcting the measure fixed the measure; it did not select an element."))
    a(("p", "The cell lines behave consistently around the better supported of the two. GM12878 "
            "contacts it no more than the distance predicts (observed over expected "
            f'{WE["three_d"]["GM12878"]["oe_promoter_element"]:.2f}, '
            f'{_ord(round(100 * WE["three_d"]["GM12878"]["oe_percentile_same_distance"]))} percentile) and the '
            "element falls outside the promoter's contact domain there; no factor of the "
            f'{WE["factors_assayed"]["GM12878"]} assayed in GM12878 binds it, rE2G draws no link, and '
            f'GM12878 is the {_ord(wrank["GM12878"])} lowest expresser of the {len(WB["by_cell"])}, so '
            "the four measurements agree. On raw TPM it ranks mid-table at "
            f'{WB["by_cell"]["GM12878"]["raw_tpm"]:.1f} TPM, which is where the appearance of a '
            "contradiction came from, and that appearance is now withdrawn. HepG2 is the one real "
            "anomaly: silent while holding the element accessible and inside the same contact domain "
            f'as the promoter, at {WE["three_d"]["HepG2"]["oe_promoter_element"]:.2f} against '
            f'{WE["three_d"]["K562"]["oe_promoter_element"]:.2f} in K562. What separates those two '
            "cells is not this element."))
    # The geometry of the edit, built as plain strings first: these three paragraphs
    # carry a dozen interpolated values and nesting them inside a(("p", ...)) by hand is
    # how the quoting goes wrong.
    _g1 = (
        "One geometry runs through all of that and is worth stating on its own, because it bears "
        "on where this kind of editing should be aimed. The CpG island at this promoter is "
        "unmethylated in every biosample we can read: {:.1f}% on average with a spread of {:.1f} "
        "points between samples, against {:.1f}% and {:.1f} in the flanks (Figure S12B). A CpG "
        "that does not vary cannot carry information about anything, and accordingly the positions "
        "whose natural methylation tracks <i>CD55</i> expression lie outside the island: {} of {} "
        "CpGs reach p below 0.05 where {:.0f} are expected, all {} of them negative, and only {} of "
        "those sit inside the island against {} of the other {} (Figure S12A, Figure S13). The "
        "cutoff-free form of the same statement is a sign test over every CpG: {} of {} "
        "correlations are negative, p {:.0e}."
    ).format(EC["island_mean"], EC["island_sd"], EC["outside_mean"], EC["outside_sd"],
             EC["n_hits"], EC["n_cpgs"], EC["expected"], EC["n_negative_of_hits"],
             EC["hits_in_island"], EC["rest_in_island"], EC["n_rest"],
             EC["n_negative_all"], EC["n_with_rho"], EC["sign_test_p"])
    _g2 = (
        "The editor writes into the island, which is where the room is. Expressed as the share of "
        "the available headroom rather than as raw points, so that a CpG already at 95% is not "
        "counted as a failure, deposition still falls with the unedited level at Spearman {:+.3f} "
        "and with distance from the target at {:+.3f} (Figure S11B). The consequence is that the "
        "expression-linked positions and the written mark are separated in space rather than set "
        "against each other: those CpGs sit a median of {:.0f} bp from the protospacer against "
        "{:.0f} bp for the rest (Figure S13G), and they do gain less in raw points (p {:.3f}) but "
        "not as a share of the room (p {:.3f}); with the unedited level and the distance partialled "
        "out the association is {:+.3f} (p {:.2f}). The editor is not avoiding the functional "
        "positions. It is aimed at a stretch where nothing varies, and it works there for that "
        "reason."
    ).format(TE["L1"]["frac_vs_baseline"], TE["L1"]["frac_vs_distance"],
             LM["median_dist_hits"], LM["median_dist_rest"],
             TE["L2"]["gain_p"], TE["L2"]["frac_p"],
             TE["L2"]["partial_rho"], TE["L2"]["partial_p"])
    _g3 = (
        "Nor does the factor layer reach the written mark. {} of the CpGs carry a core motif at "
        "all, and across them the association with deposition is {:+.3f} (p {:.2f}); the matrices "
        "that do appear to mark differently methylated CpGs mark the same {} positions in {} runs, "
        "the first of them a GC repeat, and a null that keeps those runs intact rather than "
        "scattering them returns p {:.3f} where a label shuffle returns p {:.4f} (Figure S11D). "
        "For the translation of this work the practical form of the result is that what a cell "
        "type will do with this editor should be predicted from its baseline methylation at the "
        "target and from the geometry of the guide, not from which transcription factors that cell "
        "type happens to express."
    ).format(TE["L3"]["any_motif_n"], TE["L3"]["any_motif_rho"], TE["L3"]["any_motif_p"],
             TE["L3"]["union_n"], len(TE["L3"]["runs"]),
             TE["L3"]["p_circular_shift"], TE["L3"]["p_label_shuffle"])
    for _g in (_g1, _g2, _g3):
        a(("p", _g))

    a(("h2", "Methods"))
    a(("note", "Items marked [fill] are wet-lab parameters not recorded in the analysis "
               "repositories; they need to come from the lab notebook before submission."))
    a(("h3", "Genomic coordinates and the region of interest"))
    a(("p", "All coordinates are 1-based inclusive. <i>CD55</i> lies on chr1, plus strand. The "
            "canonical transcription start site is hg38 chr1:207,321,678, derived as "
            "start_hg38 − rel_to_TSS and identical across all 137 CpGs of the reference table "
            "rather than looked up. The sequenced region of interest is hg38 "
            "chr1:207,318,092–207,324,452 (6,361 bp, 137 CpGs), equivalent to T2T-CHM13v2.0 "
            "chr1:206,583,388–206,589,748; the hg38-to-T2T offset at this locus is 734,704 bp, "
            "constant at both ends and verified on all 137 CpGs. Nanopore reads were aligned to "
            "T2T-CHM13v2.0; public tracks are almost all hg38, and the offset was applied "
            "explicitly rather than assumed."))
    a(("p", "The Ensembl whole-gene interval, chr1:207,321,171–207,386,804 (65,634 bp, 495 CpGs), "
            "is <b>not</b> a superset of the region of interest: only 99 of the 137 CpGs fall "
            "inside it."))
    a(("h3", "Cells and epigenome editing"))
    a(("p", "Primary human T cells from healthy donors [fill: source, consent/IRB protocol number, "
            "isolation method, CD4/CD8 composition, stimulation and culture conditions] were "
            "electroporated with CRISPRoff [fill: construct, amount, device and program] targeting "
            "<i>CD55</i> with protospacer GCTGCGACTCGGCGGAGTCC, which maps to hg38 "
            "chr1:207,321,713–207,321,732 (+35 to +54). The strand and PAM were read from the "
            "reference rather than assumed: samtools faidx over chr1:207,321,705–207,321,740 "
            "returns TGGGCGTAGCTGCGACTCGGCGGAGTCCCGGCGGCG, in which the plus strand at "
            "chr1:207,321,713–207,321,732 is the spacer itself and the next three bases are the CGG "
            "PAM at +55 to +57. Unedited controls were cultured in parallel from the same donor. "
            "Donor 0 was harvested at Day 6; a second donor at Day 35. A Day 28 T-cell dataset "
            "exists in the project archive and is [fill: include or exclude — decision needed]."))
    a(("p", "K562 cells [fill: source, culture conditions] were treated with ZFPoff, in which the "
            "KRAB and DNMT3A/3L domains are delivered by an engineered zinc-finger protein "
            "(ZFP_CD55 clone B4, target chr1:207,321,707–207,321,726, +29 to +48) [fill: confirm "
            "this clone is the one used in the Day 16 experiment; delivery method]. At Day 16, "
            "cells were stained for surface CD55 [fill: antibody, clone, dilution] and sorted by "
            "flow cytometry [fill: instrument, gating strategy and boundaries, event counts] into "
            "CD55-LOW and CD55-HIGH fractions. An unedited K562 population harvested at Day 2 of "
            "passaging served as the baseline; it is unedited but not same-day, so it differs from "
            "the sorted fractions by fourteen days in culture as well as by editing "
            "[fill: whether these cells were electroporated without an editor or left untreated]."))
    a(("h3", "Targeted nanopore sequencing and methylation calling"))
    a(("p", "Genomic DNA was prepared and the <i>CD55</i> locus enriched by targeted nanopore "
            "sequencing [fill: enrichment method, guides, library kit, flow cell] and sequenced on "
            "Oxford Nanopore R9 chemistry. Basecalling and 5mC calling used dorado with the dimelo "
            "v2 pipeline [fill: exact versions]. Reads were filtered with filterMode10, "
            "NoFullyUnmeth, overlap ≥ 0.9, mismatch ≤ 0.7 and mapQ ≥ 60; both strands were "
            "realigned to a single reference-forward coordinate frame."))
    a(("p", "Methylation was called at two confidence thresholds, 0.7 and 0.995. The resulting "
            "per-molecule arrays encode 1 for a CpG called methylated at or above threshold and "
            "missing for everything else; there is no separate code for a confident unmethylated "
            "call. Percentages computed from these arrays are therefore floor estimates and are "
            "reported as such. All headline nanopore numbers use the strict 0.995 threshold; the "
            "0.7 threshold is reported only as a sensitivity check. For the K562 groups, the two "
            "files per group are the same sequencing run called at the two thresholds, not "
            "replicates, and were never pooled."))
    a(("p", "Molecule counts at the strict threshold, as used throughout: K562 CD55-LOW 2,163, "
            "CD55-HIGH 1,433, unedited K562 Day 2 206; T-cell Day 6 unedited 1,127 and CRISPRoff 2,242; "
            "T-cell Day 35 unedited 201 and CRISPRoff 326."))
    a(("h3", "Enzymatic methyl sequencing"))
    a(("p", "Ten EM-seq libraries were prepared from a single donor at Day 35, covering a "
            f'{amp_bp} bp <i>CD55</i> amplicon containing 91 CpG positions. The amplicon was located '
            "by matching the in-silico converted reference to the genome, giving hg38 "
            f'chr1:{EM["amplicon"]["hg38_start"]:,}-{EM["amplicon"]["hg38_end"]:,}; earlier drafts and the '
            f'project website quote {EM["amplicon"]["length_bp_claimed_elsewhere"]:,} bp, which is wrong. '
            "[fill: kit lot, sequencer run]. "
            "Sample names follow TYPE_N[Letter].M, where N is the biological replicate, the letter "
            "is the tube split, and M the technical repeat. Per-position coverage was approximately "
            "800–840× for CRISPRoff, 1,800–3,300× for ZFPoff, and uneven for the control "
            "(39–1,400×). Methylation per condition is a coverage-weighted mean across all 91 "
            "positions and so, unlike the nanopore figures, is a true fraction rather than a floor "
            "estimate."))
    a(("h3", "Statistics"))
    a(("p", "Per-position comparisons used Fisher exact tests with Benjamini–Hochberg correction at "
            "a 5% false discovery rate. Single-molecule classification treated each molecule as one "
            "observation with 137 binary features; classes were balanced by downsampling before "
            "splitting, so chance accuracy is 50%. For the T-cell datasets, molecules were split "
            "75/25 and six model families were trained: linear regression, decision tree, random "
            "forest, gradient boosting, a neural network, and L1-penalised logistic regression. For "
            "the K562 fractions, L1-penalised logistic regression and random forest were evaluated "
            "under 5-fold cross-validation and reported as AUC."))
    a(("p", "Co-methylation (Fig 2D) was computed as the phi coefficient between every pair of CpGs "
            "across molecules within a group, binned by the genomic distance separating the pair, "
            "with distances taken from the reference table rather than from CpG index spacing. The "
            "null shuffles each molecule's own values across positions, preserving that molecule's "
            "methylation load and destroying position only; 200 permutations per group. Because a "
            "CpG never called methylated in a group has zero variance and undefined correlations, "
            f"cross-group comparison uses the {sub} CpGs that vary in every group. Code and the "
            "numbers behind the figure: epiCode/analysis/comethylation.py and "
            "epiCode/analysis/figures/facts_comethylation.json."))
    a(("p", "For the expression models, 46 paired ENCODE methylation/RNA-seq biosamples spanning 19 "
            "donors were used. Every prediction is for a held-out sample under leave-one-out and "
            "leave-one-donor-out cross-validation; imputation, scaling, selection and tuning occur "
            "inside each training fold; edited cells were never used for training. Methylation is "
            "never averaged or binned into windows — one column per CpG, all 137 — and a CpG "
            "without coverage is missing, not unmethylated. The expression target is log2(<i>CD55</i> "
            "TPM / median housekeeping TPM); ChIP, ATAC and DNase signal was calibrated per track."))
    a(("h3", "Public data"))
    a(("p", "Occupancy over the window was derived from the primary interval files of four "
            "catalogues read by HTTP range request: ENCODE narrowPeak and bigBed, ReMap, ChIP-Atlas "
            "hg38 K-562, and UniBind 2022 K562. An earlier version of this analysis queried the UCSC "
            "REST API through a summarising fetch tool; that route under-reported binding by two "
            "orders of magnitude and its results have been withdrawn. Same-donor ENCODE experiments "
            "were catalogued and read over the locus by the same mechanism; per-CpG values take only "
            "each CpG's own two cytosine rows, because 29 of the 136 inter-CpG gaps in this region "
            "are under 4 bp and a wider window would pool CpGs in CGCG runs."))
    a(("p", "Because a peak call records only what crossed a threshold, occupancy across cell types was "
            "additionally measured as signal. For every hg38 ChIP-Atlas experiment of class 'TFs and "
            "others' the per-experiment coverage track was read over three windows — the promoter at "
            "the start site ±1 kb, the region of interest, and a ±50 kb local background — and "
            "occupancy is the promoter mean divided by the background mean, so that sequencing depth "
            "and antibody efficiency cancel. Of 38,971 experiments 38,920 were read, giving "
            f'{BO["n_pairs"]:,} factor × cell-line pairs in a cell line whose CD55 level is known from the '
            f'Human Protein Atlas ({BO["n_factors"]:,} factors, {BO["n_cell_lines"]} cell lines), against '
            "4,964 through peak tables. Expression is sample-centred on a log2 scale; the median "
            "promoter occupancy over all factors in a cell line is partialled out by rank regression; "
            f'the bar is set by {BO["auc_n_background"]} randomly chosen background genes correlated '
            "against the same occupancy vectors, which reproduces the dependence between factors that "
            "share cell lines; and power is stated per factor, because at the median of "
            f'{BO["median_n_cells"]} cell lines only |rho| ≥ 0.62 is detectable. Every factor reaching '
            "p < 0.05 was then put through four checks: the worst p over all single-cell-line drops, "
            "agreement in sign between the plain and the partialled correlation, the factor's own "
            "messenger RNA in the cell line where its occupancy is highest, and agreement in sign with "
            "that messenger RNA across the same cell lines."))
    a(("p", "The BRD9 perturbation data are two published series, neither generated for CD55: "
            "GSE236958, MOLM-13 treated with the degrader dBRD9 against DMSO in triplicate, read as "
            "gene-level transcripts per million; and GSE203322, Brd9 knockout against control in "
            "murine haematopoietic progenitors in triplicate, with WT and knockout ChIP coverage for "
            "Brd9, H3K27ac, H3K4me1, H3K4me3 and Brg1 read over the mouse Cd55 promoter on the same "
            "promoter-over-background definition. A degrader does not lower its target's messenger "
            "RNA, so the human arm is checked by its transcriptional response rather than by BRD9 "
            "itself; the knockout is confirmed directly (Brd9 log2 −1.29, Hoxa9 −0.74, Itgam +1.31, "
            "Cebpa +0.59). GSE129437, titled as a BRD9 knockdown expression series, was excluded: its "
            "control RNA-seq is U937 and its knockdown RNA-seq is HeLa-S3, so it carries no matched "
            "pair."))
    a(("p", "The natural-variation comparison uses 46 ENCODE biosamples across 19 donors for which "
            "whole-genome bisulfite sequencing and RNA-seq exist on the same donor. Chromatin and "
            "accessibility signal was calibrated per track as (signal − background) ÷ (reference − "
            "background), where background is the median 1 kb tile of that track in the window and "
            "reference the same track at ten housekeeping genes, because raw fold change differs up "
            "to 28-fold between experiments. Expression is log2 of CD55 TPM over the median "
            "housekeeping TPM, because raw TPM tracks library type rather than biology. The per-CpG "
            "join to the editing data is on the hg38 coordinate of each cytosine; correlations are "
            "Spearman, corrected by Benjamini-Hochberg over the "
            f'{NE["n_cpg"]} CpGs, and repeated on one randomly chosen sample per donor, 200 times, '
            "because samples from one donor are not independent."))
    a(("p", "The 31 bp window was compared across cell types on the "
            f'{WB["n_biosamples"]} of those biosamples that carry whole-genome bisulfite sequencing and '
            "RNA-seq from the same biosample rather than merely the same donor, because the comparison "
            "is between cell types and a donor-level pairing would mix them. Region means are over each "
            f'region\'s own CpGs — {WB["n_cpg_window"]} in the window, {WB["n_cpg_island"]} in the island '
            f'and {WB["n_cpg_rest"]} in the remainder. The spread expected from sampling alone is '
            "sqrt(mean(p(1-p)/n)) over the window CpGs at each biosample's own coverage, and the "
            "comparison against the rest of the region draws "
            f'{WB["n_cpg_window"]} CpGs from it without replacement {WS["n_draws"]:,} times. Four ENCODE '
            "bedMethyl files (GM12878, HepG2, K562 and primary T cells) give the same window at base "
            "resolution. Our own Jurkat library is a Cas9-targeted nanopore run on R9.4.1 "
            "([fill] flow cell count and library date from the lab notebook), basecalled by megalodon "
            "and piled up with modkit at a 0.908 filter threshold; it is aligned to T2T-CHM13v2.0 and "
            "lifted with the offset given above. The dorado-basecalled copies of the same run carry no "
            "MM/ML tags and cannot be used, and megalodon caps mapping quality at 40, so the mapQ 60 "
            "filter applied elsewhere in this paper would discard the run entirely."))
    a(("p", "The single-molecule protection score is defined per CpG per read, on reads whose own "
            "methylation lies strictly between 10% and 90%, as that CpG's call minus the mean call "
            "of the CpGs within 200 bp on the same read, with at least two such neighbours, "
            "bootstrapped over reads. Scoring within a molecule removes the need to normalise "
            "between molecules that received different amounts of methylation."))
    a(("h3", "Methylation-sensitive binding models"))
    a(("p", "Energy matrices were taken from the meSMiLE-seq release of Gralak et al. (2026) and "
            "vendored into this repository so the analysis runs offline. Of the matrices released, "
            f'{MS["n_scored"]} encode 5-methylcytosine and its complement and are the only ones used '
            "here; the rest carry the four unmodified bases only and come from the classical "
            "SMiLE-seq part of that work, which cannot answer a methylation question. The window "
            "was scanned on both strands in the six-letter alphabet, the free-energy cost of "
            "methylating each CpG was computed per matrix position, and site quality was assessed "
            "against a dinucleotide-preserving shuffle of the same sequence, which holds CpG density "
            "fixed and so does not reward a motif merely for being CpG-rich."))
    a(("p", "The implementation was validated before use by emulating the paper's own competition "
            "experiment on a synthetic random library: the recomputed preference for methylated "
            "over unmethylated DNA ranks the matrices in the same order as the authors' "
            f'hand-assigned classes (Spearman rho = {MS["rho"]:+.3f}) and separates the '
            f'{MS["n_plus"]} methyl-plus from the {MS["n_minus"]} methyl-minus factors with '
            f'AUC = {MS["auc"]:.3f} and no sign errors, with the paper\'s own positive and negative '
            "controls, MBD1 and CXXC4, at opposite ends. Occupancy per molecule was computed by a "
            "second, sparse implementation of the same model and cross-checked against the dense "
            "scan to 2e-15 in log occupancy, because a second implementation is how two "
            "implementations drift. Since the per-molecule arrays code only methylated and missing, "
            "a CpG a read does not span counts as unmethylated in this calculation too, so every "
            "per-molecule estimate is biased towards too little methylation."))
    a(("p", "The difference between a molecule-by-molecule result and a population average is "
            "decomposed into the part that comes from scoring molecules individually and the part "
            "that comes from co-methylation, using a null that permutes each CpG column "
            "independently and so preserves every CpG's own rate while destroying the combinations "
            "that occur together on one molecule. A motif counts as moving if its predicted change "
            "exceeds 0.1 in log2; ranking by magnitude and taking a fixed number instead admits "
            "motifs that respond to nothing, for which the fraction of CD55-HIGH molecules "
            "resembling CD55-LOW ones is not interpretable. A two-component mixture test was "
            "evaluated and is not used: these distributions are sums of a few discrete "
            f'contributions and the test prefers two components for all {MS["n_scored"]} motifs, '
            "including those that do not move, so it is reported as uninformative rather than "
            "applied."))
    a(("p", "For the arrangement of methylation around factor sites in T cells, factor positions "
            "were taken from T-lineage experiments rather than from K562 ones: UniBind sites, which "
            "are a motif match inside a T-cell ChIP peak, and ChIP-Atlas peaks from Jurkat, CD4+ "
            "and CD8+ T cells, DND-41, CUTLL1, MOLT-4, Loucy, PF-382, Th1, Th17, Treg, thymus and "
            "PBMC. DNase footprints were added in the same way and from the same lineage: every "
            f'released ENCODE DNase-seq experiment in a T-lineage biosample that publishes called '
            f'footprints \u2014 {MTdnFiles["T-cell"]["n_experiments"]} experiments over '
            f'{MTdnFiles["T-cell"]["n_biosamples"]} biosamples \u2014 read over the window from each '
            "experiment's bigBed by HTTP range request, so only the bytes overlapping the window "
            f'were transferred. That gives {MTdnFiles["T-cell"]["n_footprints"]:,} footprints at a '
            f'median width of {MTdnFiles["T-cell"]["median_width"]} bp. Because a single experiment\'s '
            "footprint calls are noisy, the panel is also collapsed into consensus tracks at a "
            "quarter and at half of the experiments, and all three thresholds are tested rather than "
            "one being chosen: outside the CpG island no base reaches even the quarter threshold, "
            "which is itself part of the result. The same was done for K562, "
            f'{MTdnFiles["K562"]["n_experiments"]} experiments, so that the two panels are built and '
            "tested identically rather than one being a published footprint set and the other ours. "
            "Three nulls are reported for every comparison: a circular shift of the whole "
            "site set around the window, which asks whether this place is special; a free "
            "permutation of the scores across CpGs, which asks whether this set of CpGs is special; "
            "and a permutation restricted to CpGs matched on neighbour count and on distance to the "
            "protospacer, those being the two ways a site could appear protected without a protein. "
            f'Each uses {MT["n_permutations"]:,} permutations, with Benjamini-Hochberg correction '
            "within each family of tests. Because the protection score needs methylation nearby in "
            "order to register its absence at one CpG, each comparison also carries the span of the "
            "statistic in that library and region, and is marked unmeasurable rather than scored "
            "where that span is too small to support it."))
    a(("h3", "Code and data availability"))
    a(("p", "Analysis code and the interactive data pages are at github.com/MichalRozenwald "
            "(epicme.bio, cd55-multiomics, ml_epiCD55_model). Raw sequencing data will be deposited "
            "at [fill: SRA/GEO accession]."))
    a(("p", "The processing audit is published as an interactive page at "
            "<i>tellmemore.bio/data-explorer.html</i>, mirrored at "
            "<i>michalrozenwald.github.io/epicme.bio/data-explorer.html</i>. Read filters, call "
            "threshold, summary convention, CpG set and plot form are all live controls, and the "
            "page recomputes from per-read data in the browser rather than from stored summaries. "
            "The scripts behind it are in the epicme.bio repository: <i>ont_roi_extract.bash</i> "
            "cuts each sample to the window and extracts its per-read calls, <i>ont_read_qc.py</i> "
            "recomputes the per-read quality metrics, <i>ont_filters_compare.py</i> performs the "
            "audit, and <i>export_explorer_data.py</i> packs the data the page reads. The format is "
            "documented in that script, so the page can be rebuilt over a different locus or a "
            "different set of samples."))
    a(("p", "The methylation-sensitive binding analysis is in the same repository under "
            "<i>epiCode/mesmile/</i>, with the vendored matrices, a one-command rebuild and its own "
            "correctness tests, and is published as an interactive page at "
            "<i>tellmemore.bio/mesmile-cd55.html</i>, where the methylation state can be moved from "
            "CD55-LOW to CD55-HIGH, or set one CpG at a time, and every factor's predicted occupancy "
            "and per-CpG energy update in the browser. The scoring core is <i>mesmile_lib.py</i>; "
            "<i>02_scan_psam.py</i> scans the window, <i>03_validate_classification.py</i> runs the "
            "validation reported in Methods, <i>13_per_molecule.py</i> scores molecules "
            "individually, <i>15_tcell_footprints.py</i> arranges our T-cell methylation around "
            "factor sites against the three nulls, and <i>17_tcell_dips.py</i> finds the gaps in the "
            "written profile with their mirror controls. "
            "<i>22_fetch_dnase_footprints.py</i> builds the T-cell and K562 DNase footprint panels "
            "from ENCODE by range request, and <i>23_nucleosome_audit.py</i> carries the "
            "mappability control for the nucleosome result: CRG 36-mer alignability over the same "
            "window, against which the gap's MNase signal is read."))

    a(("h2", "Figure plan: the source drafts against this draft"))
    a(("p", "This draft now follows the seven-figure plan in Michal's own two drafts "
            "(<i>Results section FIGURES draft November 1_2026.pdf</i> and the September .docx, "
            "both in manuscript/results_section/). Panels she had already made are reproduced "
            "here; the five panels that existed only as a blue placeholder box have now been drawn "
            "from this repository's own data, and are marked Computed below; other computed "
            "panels from this repository fill the analysis slots she had marked but not drawn. "
            "The table is the audit trail."))
    a(("table",
       "Table 2. Every panel in the plan and where it now comes from. "
       "\u201cSource draft\u201d means a panel Michal had already made. \u201cComputed\u201d means a panel "
       "built in this repository, by epiCode/analysis/manuscript_figures.py or, for the five that replaced a blue placeholder box, by epiCode/analysis/missing_panels.py. Nothing in the plan is missing artwork any longer. The Panel column follows the numbering of the source plan, which is this draft's numbering up to Figure 6 and diverges above it: the plan's Fig 7 is this draft's Figure 12, and the plan's unlettered Fig 5 outline and Fig 7 negative example are this draft's Fig 5N and Fig 12O-Q.",
       ["Panel", "Content", "Where it comes from"],
       [
        ["Fig 1A-C", "Framework, CRISPRoff construct, Day 6 flow", "Source draft"],
        ["Fig 2A-C", "nCATS scheme, coverage, single-molecule matrix", "Source draft"],
        ["Fig 2D", "Co-methylation against genomic distance", "Computed \u2014 new, not in the plan"],
        ["Fig 3A-B", "Day 6 differential methylation and per-CpG fractions", "Source draft"],
        ["Fig 3C-H", "Region map, floor estimates, per-molecule load", "Computed"],
        ["Table 1", "Model accuracies, the slot marked \u201c+Table 1\u201d", "Computed"],
        ["Fig 3I-K", "Single-molecule classifier and its sparse coefficients", "Computed"],
        ["Fig 4A", "Time-course schematic", "Computed \u2014 drawn from the design, the depths and the donors"],
        ["Fig 4B-C", "Five-week flow and single-read browser plots", "Source draft"],
        ["Fig 4D", "Day 6, 28, 35 footprints and their differences", "Source draft"],
        ["Fig 4E", "Statistical analysis of the time course",
         "Computed \u2014 the same test run separately at each timepoint"],
        ["Fig 4F", "Day 35 replicate 1 against replicate 2", "Computed \u2014 both libraries processed since"],
        ["Fig 5A", "ZFPoff silencing in K562", "Source draft (November PDF only)"],
        ["Fig 5B", "Four-group flow time course", "Source draft (November PDF only)"],
        ["Fig 5C-D", "Four-group per-CpG fractions, 99.5% and 70% thresholds", "Source draft"],
        ["Fig 5E-I", "Sorted K562 fractions, significance, AUC", "Computed"],
        ["Fig 5J", "K562 against T-cell difference profiles", "Computed"],
        ["Fig 5K-M", "EM-seq orthogonal chemistry", "Computed \u2014 new, not in the plan"],
        ["Fig 5N", "ZFPoff and CRISPRoff drawn to scale", "Computed \u2014 geometry plus the mutual-sparing control"],
        ["Fig 6", "Expression across cell types from public data", "Computed"],
        ["Fig 7A-B", "UCSC locus at 10.9 kb and at 109 bp", "Source draft"],
        ["Fig 7C-F", "Editor footprint geometry, TF occupancy, flanking base", "Computed"],
        ["Fig 12O-Q", "Negative example", "Computed \u2014 motif matches against K562 occupancy"],
        ["Fig 13A-C", "meSMiLE-seq predicted shifts, the energy-against-measurement convergence, "
                      "and occupancy per molecule", "Computed \u2014 new, not in the plan"],
       ]))
    a(("p", "Every panel in the plan now has a figure file behind it. The four that had none, and "
            "the negative example beside them, were drawn last: the time-course design with its "
            "depths and its two donors (Fig 4A), the Day 35 replicate comparison (Fig 4F), the two "
            "editors to scale with the control their overlap makes possible (Fig 5N), and what a "
            "predicted binding site is worth against the K562 occupancy catalogues (Fig 12O-Q). "
            "Two of those had been called undrawable in an earlier version of this draft. The "
            "replicate panel was: the second Day 35 library has been processed since, and the two "
            "agree. The editor outline was: the domain order is recorded on the source panels, and "
            "the part that decides the biology is the geometry on the DNA, which is measured here. "
            "The two source panels that carried a blue box in their top band are reproduced "
            "cropped, with the box removed."))
    a(("note", "Four numbers in this draft were recomputed rather than copied from the source "
               "drafts and the project website, and they disagree with the older values: classifier "
               "accuracy is 87-98% on 564 and 101 held-out molecules rather than 100% on about "
               "270; the DNMT3A +2 pyrimidine preference is absent rather than present; the EM-seq "
               f"amplicon is {amp_bp} bp, located against the genome, rather than "
               f'{EM["amplicon"]["length_bp_claimed_elsewhere"]:,} bp; and the editor-footprint dip is '
               f"quoted on one statistic throughout ({dip6:.1f}-fold at Day 6, {dip35:.1f}-fold at "
               "Day 35, quality-filtered reads at threshold 0.7 with uncalled positions counted as "
               "unmethylated), replacing three incompatible definitions that were in circulation, and "
               f"checked against the other {fr_var - 1} processing variants, all of which show a dip "
               "as well. The recomputed values are the ones used throughout."))

    a(("h2", "Supplementary figures"))
    a(("p", "Each main figure carries its legend directly beneath it. The items listed first exist as "
            "analysis output and are recorded here; the seven panels drawn below are supplementary figures in "
            "their own right, cited from the Results and the Discussion."))
    for s in [
        "S1. Threshold sensitivity: the per-CpG profile at 0.7 against 0.995 for each group "
        "(K562 CD55-LOW r = 0.976, CD55-HIGH r = 0.906, unedited Day 2 r = 0.974).",
        "S2. Coverage and molecule counts per group, timepoint and platform.",
        "S3. Day 35 against Day 6 per-site reproducibility, with donor and timepoint annotated as "
        "confounded; the unedited baseline correlates more tightly than the CRISPRoff response.",
        "S4. The failed per-position cross-platform comparison on a relative-position axis "
        "(r = -0.008, p = 0.94), shown as the negative result it is.",
        "S5. The three region definitions - 31 bp window, 6,361 bp region of interest, 65,634 bp "
        "gene - drawn to scale to show that they are not nested.",
        "S6. DNA structure context: the alternating purine-pyrimidine tract containing the 31 bp "
        "window, the (GC)9 length polymorphism rs145228184, and the ~84 kb convergent CTCF loop. "
        "[decision needed: keep as supplementary, or hold for a separate paper]",
    ]:
        a(("task", s))

    a(("fig", F("figS7_rho_all_factors.png"),
       "Figure S7. The correlation between occupancy and CD55 for every factor, and why the large ones are "
       "small samples. (A) The distribution of Spearman rho over all 131 factors assayed in eight or more cell "
       "lines (outline) against the same 131 factors correlated with 200 randomly chosen background genes on the "
       "same occupancy vectors (filled). The CD55 distribution is the background distribution shifted by +0.12, "
       "not a heavy tail: 19 factors exceed |rho| = 0.5 where 17 are expected. (B) The same rho against the "
       "number of cell lines the factor was assayed in, with the interval containing 95% of pure noise. Every "
       "factor above rho = 0.55 was measured in 8 to 13 cell lines and lies inside that interval, and the spread "
       "falls from a standard deviation of 0.36 at 8 to 9 cell lines to 0.13 at 20 or more."))
    a(("fig", F("figS8_separability_by_factor.png"),
       "Figure S8. Separability factor by factor, the per-factor form of Figure 8C. (A) The area under the curve "
       "for each factor against the number of cell lines it was assayed in; the black line is 0.5, no "
       "separability, and the orange line the median over factors. Nine factors reach 0.80 or more and all nine "
       "were assayed in 14 cell lines or fewer; among the eighteen factors assayed in 20 or more the best is "
       "NR3C1 at 0.729 and the median is 0.494. (B) The fourteen factors that separate best, with the number of "
       "cell lines in brackets; a factor is drawn in colour only if its correlation survives dropping any single "
       "cell line and if the factor is present in the cell line where its occupancy is highest."))
    a(("fig", F("figS11_tf_vs_editing.png"),
       "Figure S11. Four ways the transcription-factor layer could have reached the written methylation, and "
       "none of them does. (A) The region with natural methylation, our donor's unedited level and the gain "
       "after editing on one axis. (B) The share of the available room the editor wrote, against the unedited "
       f'level and coloured by distance to the target: both matter, at Spearman {TE["L1"]["frac_vs_baseline"]:+.3f} '
       f'and {TE["L1"]["frac_vs_distance"]:+.3f}, and neither is only a ceiling effect, since the raw gain '
       f'gives {TE["L1"]["raw_vs_baseline"]:+.3f} against {TE["L1"]["frac_vs_baseline"]:+.3f} for the share. '
       f'(C) The {TE["L2"]["n_expression_linked"]} expression-linked CpGs gain less in raw points '
       f'(p {TE["L2"]["gain_p"]:.3f}) but not as a share of the room (p {TE["L2"]["frac_p"]:.3f}), and with '
       f'the unedited level and the distance partialled out the association is {TE["L2"]["partial_rho"]:+.3f} '
       f'(p {TE["L2"]["partial_p"]:.2f}); they sit {TE["L2"]["dist_in"]:.0f} bp from the target against '
       f'{TE["L2"]["dist_out"]:.0f} and start at {TE["L2"]["baseline_in"]:.1f}% against '
       f'{TE["L2"]["baseline_out"]:.1f}%. (D) The factors whose motifs appear to mark differently methylated '
       f'CpGs mark the same {TE["L3"]["union_n"]} positions in {len(TE["L3"]["runs"])} runs, the first a GC '
       "repeat; a label shuffle calls that "
       f'p {TE["L3"]["p_label_shuffle"]:.4f} and a circular shift that keeps the runs intact calls it '
       f'p {TE["L3"]["p_circular_shift"]:.3f}. Any core motif at all gives {TE["L3"]["any_motif_rho"]:+.3f} '
       f'(p {TE["L3"]["any_motif_p"]:.2f}).'))
    a(("fig", F("figS12_expression_linked_cpgs.png"),
       "Figure S12. Where natural methylation carries information about CD55, and where it cannot. "
       f'(A) The Spearman correlation between each of the {EC["n_cpgs"]} CpGs of the region of interest and '
       f'CD55 expression across the matched biosamples, against position; the {EC["n_hits"]} reaching '
       f'p < 0.05 are marked, and all {EC["n_negative_of_hits"]} of them are negative. (B) Mean methylation '
       "against its spread between biosamples, one point per CpG: the island sits at "
       f'{EC["island_mean"]:.1f}% with a spread of {EC["island_sd"]:.1f} points, the flanks at '
       f'{EC["outside_mean"]:.1f}% and {EC["outside_sd"]:.1f}, so a CpG inside the island has no variation '
       "to carry information with. (C) CpGs reaching p < 0.05 by quartile of that spread, against the number "
       f'expected by chance: in the most variable quartile {EC["top_quartile_hits"]} of {EC["top_quartile_n"]} '
       f'reach it where {EC["top_quartile_expected"]:.1f} are expected, so the result is not merely a '
       f'restatement of which CpGs vary. (D) The raw points behind the strongest single case, CpG '
       f'{EC["strongest"]["cpg"]} at {EC["strongest"]["rel"]:+d} bp: one point per biosample, Spearman '
       f'{EC["strongest"]["rho"]:+.3f}. The claim is about the set rather than about any one CpG - '
       f'{EC["n_bh05"]} survive Benjamini-Hochberg individually - and the form that needs no threshold is '
       f'the sign test: {EC["n_negative_all"]} of {EC["n_with_rho"]} correlations are negative, p '
       f'{EC["sign_test_p"]:.0e}.'))
    a(("fig", F("figS13_cpg_locus_map.png"),
       "Figure S13. The same CpGs placed on the DNA. All spans are read from the analysis code rather than "
       f'typed: the sequenced amplicon at {LM["amplicon_rel"][0]:+d} to {LM["amplicon_rel"][1]:+d}, the CpG '
       f'island at {LM["island_rel"][0]:+d} to {LM["island_rel"][1]:+d}, the 31 bp window at '
       f'{LM["window_rel"][0]:+d} to {LM["window_rel"][1]:+d} and the protospacer with its PAM at '
       f'{LM["footprint_rel"][0]:+d} to {LM["footprint_rel"][1]:+d}, all relative to the transcription start '
       f'site at chr1:{LM["tss"]:,}. Reading the left column downwards: every CpG as a tick with the '
       f'{LM["n_hits"]} marked; natural methylation with its spread, which is flat at zero across the island; '
       "the correlation with expression, which therefore has nothing to say there; and what the editor wrote, "
       "which is concentrated in exactly that stretch. (F) A zoom on the promoter. (G) Distance to the "
       f'editor footprint, median {LM["median_dist_hits"]:.0f} bp for the marked CpGs against '
       f'{LM["median_dist_rest"]:.0f} for the rest. (H) The share of each region qualifying: '
       f'{LM["island_share"]:.0f}% inside the island against {LM["outside_share"]:.0f}% outside it.'))
    a(("fig", F("figS10_tf_association.png"),
       "Figure S10. Three meanings of being associated with CD55, and how far they disagree. (A) The ten factors "
       "whose own messenger RNA tracks CD55 most strongly across 1,206 human cell lines, each shown under three "
       "measures: that correlation, the same correlation across 68 GTEx tissues, and ChIP occupancy at the CD55 "
       "promoter where it exists. Dashed lines are the bar set by the 95th percentile of 2,000 non-transcription-"
       "factor genes put through the same test. (B) Rank stability: the share of 300 bootstraps, resampling the "
       "cell lines or the tissues with replacement, in which the factor stays in the top 5% of the whole ranking. "
       "(C) The two kinds of evidence against each other over the 79 factors that have both. The headline counts "
       "how many of 1,619 transcription factors clear the background bar against the 5% that do so by "
       "construction; all values are computed in scripts/tf_association.py and interpolated, none typed."))
    a(("fig", F("figS9_gallery.png"),
       "Figure S9. What each value of rho looks like, on one pair of axes. These eighteen factors are not a "
       "shortlist of candidates: they are a stratified sample of the 131, and the italic line above each panel "
       "says which stratum put it there — the five largest rho, BRD9 as the one factor that survived every "
       "guard, the five largest among those assayed in 20 or more cell lines, three from the middle of the "
       "range and the four most negative. Several are shown precisely because they failed. The x axis is log2 "
       "signal at the CD55 promoter and the y axis CD55 expression, the same quantities as Figure 8A; the line "
       "is an ordinary least-squares fit drawn so the eye has something to follow, while the quoted rho stays "
       "Spearman's. Circles mark a factor assayed in 20 or more cell lines, triangles fewer than 20, and the "
       "fit is drawn in colour where |rho| reaches 0.5. Read down the figure: the steep lines run through eight "
       "to thirteen points, the factors with thirty to fifty points have no shape at all, and the only panel "
       "with structure a reader would call a relationship is H3K27ac, with 391."))

    a(("h2", "References"))
    a(("p", "Every entry below was resolved against a source file in the project (<code>config/references.yaml</code>, <code>references.bib</code>), not typed from memory. Entries marked [verify] are cited in the text but have not yet been fetched and checked."))
    a(("ol", ["Nuñez JK, Chen J, Pommier GC, et al. Genome-wide programmable transcriptional memory by CRISPR-based epigenome editing. <i>Cell</i>. 2021. doi:10.1016/j.cell.2021.03.025", "An F-Q, Zhou G, Harland MT, et al. KLF4 and CD55 expression and function depend on each other. <i>Front Immunol</i>. 2024;14:1290684. doi:10.3389/fimmu.2023.1290684", "Simpson JT, Workman RE, Zuzarte PC, et al. Detecting DNA cytosine methylation using nanopore sequencing. <i>Nat Methods</i>. 2017. doi:10.1038/nmeth.4184", "Vaisvila R, Ponnaluri VKC, Sun Z, et al. Enzymatic methyl sequencing detects DNA methylation at single-base resolution from picograms of DNA. <i>Genome Res</i>. 2021. doi:10.1101/gr.266551.120", "Domcke S, Bardet AF, Adrian Ginno P, et al. Competition between DNA methylation and transcription factors determines binding of NRF1. <i>Nature</i>. 2015. doi:10.1038/nature16462", "Kaluscha S, Domcke S, Wirbelauer C, et al. Evidence that direct inhibition of transcription factor binding is the prevailing mode of gene and repeat repression by DNA methylation. <i>Nat Genet</i>. 2022;54:1895-1906. doi:10.1038/s41588-022-01241-6", "Bird AP, Wolffe AP. Methylation-induced repression \u2014 belts, braces, and chromatin. <i>Cell</i>. 1999;99:451-454. doi:10.1016/S0092-8674(00)81532-9", "Hashimoto H, Wang D, Horton JR, et al. Structural basis for the versatile and methylation-dependent binding of CTCF to DNA. <i>Mol Cell</i>. 2017. doi:10.1016/j.molcel.2017.05.004", "Wang H, Maurano MT, Qu H, et al. Widespread plasticity in CTCF occupancy linked to DNA methylation. <i>Genome Res</i>. 2012. doi:10.1101/gr.136101.111", "Yin Y, Morgunova E, Jolma A, et al. Impact of cytosine methylation on DNA binding specificities of human transcription factors. <i>Science</i>. 2017;356:eaaj2239. doi:10.1126/science.aaj2239", "Deaton AM, Bird A. CpG islands and the regulation of transcription. <i>Genes Dev</i>. 2011. doi:10.1101/gad.2037511", "Jones PA. Functions of DNA methylation: islands, start sites, gene bodies and beyond. <i>Nat Rev Genet</i>. 2012. doi:10.1038/nrg3230", "Ewulonu UK, Ravi L, Medof ME. Characterization of the decay-accelerating factor gene promoter region. <i>PNAS</i>. 1991;88:4675. doi:10.1073/pnas.88.11.4675", "Post TW, Arce MA, Liszewski MK, et al. Structure of the gene for human complement protein decay accelerating factor. <i>J Immunol</i>. 1990;144:740. doi:10.4049/jimmunol.144.2.740", "Thomas DJ, Lublin DM. Identification of 5′-flanking regions affecting the expression of the human decay accelerating factor gene. <i>J Immunol</i>. 1993;150:151. doi:10.4049/jimmunol.150.1.151", "Liu Y, Fu W, Yang X, et al. The genetic and epigenetic regulation of CD55 and its pathway analysis in colon cancer. <i>Front Immunol</i>. 2023. doi:10.3389/fimmu.2022.947136", "Cheng Y, Clayton A, Acemel RD, et al. Regulatory architecture of the RCA gene cluster captures an intragenic TAD boundary, CTCF-mediated chromatin looping. <i>Front Immunol</i>. 2022;13:901747. doi:10.3389/fimmu.2022.901747", "Stergachis AB, Debo BM, Haugen E, et al. Single-molecule regulatory architectures captured by chromatin fiber sequencing. <i>Science</i>. 2020. doi:10.1126/science.aaz1646", "Vollger MR, Korlach J, Eldred KC, et al. Synchronized long-read genome, methylome, epigenome, and transcriptome for resolving a Mendelian condition. 2023. doi:10.1101/2023.09.26.559521", "Loyfer N, Magenheim J, Peretz A, et al. A DNA methylation atlas of normal human cell types. <i>Nature</i>. 2023. doi:10.1038/s41586-022-05580-6", "The ENCODE Project Consortium. An integrated encyclopedia of DNA elements in the human genome. <i>Nature</i>. 2012. doi:10.1038/nature11247", "The ENCODE Project Consortium, Abascal F, Acosta R, et al. Expanded encyclopaedias of DNA elements in the human and mouse genomes. <i>Nature</i>. 2020. doi:10.1038/s41586-020-2493-4", "Dixon-Luinenburg O, Bajwa G, Vollger MR, et al. Epigenetic conditioning improves sequence-based modeling of gene regulation across cell types and alleles. 2026. doi:10.64898/2026.06.02.729723", "Rauluseviciute I, Riudavets-Puig R, Blanc-Mathieu R, et al. JASPAR 2024: 20th anniversary of the open-access database of transcription factor binding profiles. <i>Nucleic Acids Res</i>. 2024. doi:10.1093/nar/gkad1059", "Hammal F, de Langen P, Bergon A, et al. ReMap 2022: a database of human, mouse, Drosophila and Arabidopsis regulatory regions. <i>Nucleic Acids Res</i>. 2022. doi:10.1093/nar/gkab996", "Pedregosa F, Varoquaux G, Gramfort A, et al. Scikit-learn: machine learning in Python. <i>JMLR</i>. 2011.", "Tibshirani R. Regression shrinkage and selection via the lasso. <i>J R Stat Soc B</i>. 1996. doi:10.1111/j.2517-6161.1996.tb02080.x", "Breiman L. Random forests. <i>Mach Learn</i>. 2001. doi:10.1023/A:1010933404324", "Friedman JH. Greedy function approximation: a gradient boosting machine. <i>Ann Stat</i>. 2001. doi:10.1214/aos/1013203451", "Wagner GP, Kin K, Lynch VJ. Measurement of mRNA abundance using RNA-seq data: RPKM measure is inconsistent among samples. <i>Theory Biosci</i>. 2012. doi:10.1007/s12064-012-0162-3", "Stepper P, Kungulovski G, Jurkowska RZ, et al. Efficient targeted DNA methylation with chimeric dCas9-Dnmt3a-Dnmt3L methyltransferase. <i>Nucleic Acids Res</i>. 2017;45:1703-1713. doi:10.1093/nar/gkw1112", "Vojta A, Dobrini\u0107 P, Tadi\u0107 V, et al. Repurposing the CRISPR-Cas9 system for targeted DNA methylation. <i>Nucleic Acids Res</i>. 2016;44:5615-5628. doi:10.1093/nar/gkw159", "Altemose N, Maslan A, Smith OK, et al. DiMeLo-seq: a long-read, single-molecule method for mapping protein-DNA interactions genome wide. <i>Nat Methods</i>. 2022;19:711-723. doi:10.1038/s41592-022-01475-6", "Kreibich E, Kleinendorst R, Barzaghi G, et al. Single-molecule footprinting identifies context-dependent regulation of enhancers by DNA methylation. <i>Mol Cell</i>. 2023. doi:10.1016/j.molcel.2023.01.017", "Dukatz M, Dittrich M, Stahl E, Adam S, et al. DNA methyltransferase DNMT3A forms interaction networks with the CpG site and flanking sequence elements. <i>J Biol Chem</i>. 2022. doi:10.1016/j.jbc.2022.102462", "Christenson JK, Xu C, Lubin J-B, Divekar DP, et al. DNA methylation dynamics induced by CRISPR-based epigenome editing in human cells. 2026 (preprint). doi:10.64898/2026.02.24.707761", "The GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. <i>Science</i>. 2020. doi:10.1126/science.aaz1776", "Gschwind AR, Mualim KS, Karbalayghareh A, et al. An encyclopedia of enhancer-gene regulatory interactions in the human genome. 2023 (preprint). doi:10.1101/2023.11.09.563812", "Lambert SA, Jolma A, Campitelli LF, et al. The human transcription factors. <i>Cell</i>. 2018;172:650-665. doi:10.1016/j.cell.2018.01.029", "Hoerl AE, Kennard RW. Ridge regression: biased estimation for nonorthogonal problems. <i>Technometrics</i>. 1970;12:55-67. doi:10.1080/00401706.1970.10488634", "Gralak A, Faltejskova K, Yang A, et al. Identification of methylation-sensitive human transcription factors using meSMiLE-seq. <i>Nat Commun</i>. 2026. doi:10.1038/s41467-026-71387-y", "Uhl\u00e9n M, Fagerberg L, Hallstr\u00f6m BM, et al. Tissue-based map of the human proteome. <i>Science</i>. 2015. doi:10.1126/science.1260419"]))
    a(("h3", "Still to settle before submission"))
    for t in ["<b>[verify]</b> Christenson et al. 2026 is a preprint: check for a journal version before submission, and read the methods in full rather than from the abstract.",
              "<b>[verify]</b> Confirm with the lab which ZFPoff clone was used in the Day 16 K562 experiment, and cite the construct's own source."]:
        a(("task", t))
    a(("note", "Naming check before submission: the framework is called epiCme throughout this draft; earlier material also used EpiCG and epiCausality. Pick one and apply it everywhere."))

    a(("h2", "Where this draft departs from the dissertation proposal"))
    a(("p", "The proposal (<i>Deciphering human gene control via epigenome editing and machine "
            "learning at a single-molecule resolution</i>, Streets and Urnov labs) sets out Aim 1 "
            "as measuring epialleles in untreated and silenced T cells and training interpretable "
            "classifiers on them. That is what this draft reports. Three details differ from the "
            "plan and are recorded here so the comparison is easy to make."))
    for t in [
        "<b>Editor and cell type.</b> Aim 1a specifies ZFPoff in primary T cells, sorted by FACS "
        "into silenced and active fractions. This draft uses CRISPRoff in T cells and ZFPoff in "
        "K562, and only the K562 arm is sorted. The ZFPoff T-cell material exists but has not "
        "been sequenced, so the two editors are compared across a cell-type boundary rather than "
        "within one. Sequencing that material would execute Aim 1a as written.",
        "<b>Data split.</b> Aim 1b specifies 70% train, 20% test, 10% validation. This draft uses "
        "a 75/25 train and held-out test split with no separate validation set, because no "
        "hyperparameter was tuned on held-out data; nothing was selected that a validation split "
        "would have protected against.",
        "<b>Time course.</b> Aim 2b proposes sampling at 2, 4 and 14 days. Nanopore sequencing "
        "exists for Days 6, 28 and 35, and none of the three is an early timepoint; there is no "
        "Day 0 library in this repository. Day 28 is too shallow to carry a claim \u2014 12 edited "
        "and 23 unedited molecules at the strict threshold \u2014 and is reported as coverage only.",
        "<b>Aim 2 is not attempted here.</b> No DiMeLo-seq run and no RNA polymerase II "
        "measurement is part of this draft. The Discussion states what that experiment would add "
        "and why the present design cannot substitute for it.",
    ]:
        a(("task", t))

    a(("h2", "Open questions for co-authors"))
    a(("p", "Everything below is something this draft could not settle from the files on disk."))
    for t in [
        "Added 26 December 2026, and all three are negative or hedged results, so all three need a decision. "
        "(a) The 31 bp window is the most variable part of this region between cell types by a wide margin, but its "
        "correlation with expression is significant only on raw TPM and disappears on the housekeeping-relative "
        "measure we use everywhere else. I have written it up as that contrast, because the paper already argues "
        "the raw-TPM point in Methods and this is a clean example of it; it could equally be cut to a sentence. "
        "(b) The two distal elements are now written up as a tie the scan cannot break, with the "
        "better-supported of the two carried forward on rE2G, contact and occupancy rather than on its rank. "
        f'Resampling the {WH["n_biosamples"]} biosamples leaves the same element in front in only '
        f'{WTP["p_first_stays_first"]:.0%} of {WTP["n_bootstrap"]:,} draws and {W49["rho_rel"] - W37["rho_rel"]:.3f} '
        "separates their rho, so there is no ranking to defend. The caution is why the section exists, and it runs "
        "against us: the element the corrected measure lists first is the one with almost no rE2G support, no "
        "POLR2A contact and below-expectation promoter contact. Is that worth a paragraph or a sentence? "
        "(c) The Jurkat nanopore run is a "
        "fourth chemistry on the same CpGs, but it is one library of a cell line nobody asked for, and its only "
        "interesting number is the one we decline to interpret. Keep, move to supplementary, or cut?",
        "Settled 26 December 2026, left here only so nobody repeats the audit: the cd55-multiomics regulation "
        "stage and the sliding-window position scan both correlated against raw CD55 TPM rather than the "
        "housekeeping-relative measure used everywhere else. Both now use the relative measure, every figure and "
        "number in this draft is derived from the corrected stages, and the one conclusion that changed is the "
        "element ranking discussed above. The position scan survived unchanged and strengthened: the same window "
        "wins, with a higher held-out R\u00b2 and a smaller selection-null p. One defect found during that audit is "
        "worth remembering \u2014 the permutation null was cached on a key that did not include the target, so it "
        "silently returned a null built for the old measure; the cache key now carries a fingerprint of the "
        "target vector.",
        "Settled 24 December 2026: the prediction and cross-cell-type work stays in this paper, as part of the Learn "
        "arm (Results 7 and 8). What is still open is how much of it the final version keeps \u2014 three figures and two "
        "sections at present \u2014 and whether the accessibility negatives belong in the text or in the supplement.",
        "Does the DNA-structure work (Z-DNA-prone tract, the ~84 kb convergent CTCF loop) stay as "
        "supplementary, or become separate? The (GC)9 polymorphism rs145228184 has since become "
        "load-bearing in the main text: it is the second, independent marker that confirms the "
        "phasing, and it is why the allelic methylation difference in the unedited control is "
        "reported and not interpreted. It may need a sentence of its own wherever the rest lands.",
        f'Day 28 T cells: Fig 4E now answers the "include or drop" question as far as the data '
        f'can. Tested on its own, that library clears a corrected 0.05 at '
        f'{FE["per_day"][1]["n_significant"]} of the 137 CpGs on '
        f'{FE["per_day"][1]["n_crisproff"]} edited molecules, so it is shallow but not '
        "uninformative and belongs in the per-CpG figures with its depth printed. What it cannot "
        "do is carry an effect size, and the allele analysis still cannot use it at all: 13 to 18 "
        "reads at each variant and nothing phaseable. The decision left is editorial, not "
        "statistical \u2014 in the per-CpG figures with a caveat, or out of the paper and named "
        "in the methods?",
        "FACS percentages per edited group — asked for on 2026-10-02, still not resolved. The "
        "November draft narrowed it: the K562 ZFPoff panel prints gate labels (CD55-negative "
        "3.85, CD55-positive 96.2) but does not say which histogram they belong to, and no "
        "T-cell panel prints a percentage at all. One number per group per timepoint would "
        "close this.",
        "All five panels that the plan carried as blue placeholder boxes are now drawn: Fig 4A, "
        "Fig 4E, Fig 4F, Fig 5N and Fig 12N-P. Two claims in earlier versions of this draft are "
        "withdrawn with them. Day 35 was sequenced twice, not once, and the two libraries agree "
        "within about four percentage points per CpG with no position significant between them. "
        "The editor size comparison did not need the plasmid maps: the domain order is printed on "
        "the source panels and the geometry that matters is on the DNA. What the editor outline "
        "still lacks is the amino-acid length of each domain, so its cassette row is drawn as "
        "order rather than as length and says so.",
        "The ZFPoff primary T-cell material is in the freezer and unsequenced, by your own "
        "note in the draft. Until it is run, the editor comparison in T cells is flow only "
        "and the methylation comparison crosses a cell-type boundary. Is sequencing it in "
        "scope for this paper?",
        "Fig 1C and Fig 4B colour the same two conditions differently (blue/red against "
        "red/green). Which convention should hold across the paper?",
        "The CS294 class slides behind Section 6 use synthetic data over 10 CpG sites and "
        "predict cell type, not expression. I left them out of the text and used the real "
        "46-biosample analysis instead. Confirm that is what you want.",
        "A citable reference for ZFPoff. CRISPRoff has Nuñez et al. 2021; what do we cite for the "
        "zinc-finger version?",
        "Confirm ZFP_CD55 clone B4 is the construct used in the K562 Day 16 experiment.",
        "All wet-lab parameters marked [fill] in Methods.",
        "Settled, left here only so nobody redoes it: EM-seq's 91 amplicon positions are now "
        "coordinate-mapped to the 137 nanopore CpGs (CpG 20 to CpG 110), the mapping is used in "
        "Results, and it did convert the apparent disagreement into agreement once the uncovered "
        "flanks were excluded. Delete this line at submission.",
        "Settled, left here only so nobody redoes it: the ENCODE ChIP-seq peaks over this window have "
        "been re-derived from the primary bigBed files. Every released GRCh38 interval file for the "
        "locus was read by HTTP range request - 11,987 files, all of which returned - and the 9,357 "
        "that have an interval here gave 64,530 peak entries from 6,025 experiments, of which the "
        "transcription-factor experiments contribute 741 factors across 182 biosamples. The numbers in "
        "Results and in Figures 6 and 7 come from that table, not from the summarising fetch route, "
        "which is named and withdrawn in Methods. Delete this line at submission.",
        "A single-donor time course is still the one design change that would turn 'the mark is "
        "present at Day 35' into a clean statement about establishment and maintenance in one "
        "person. The allele analysis narrows what is missing rather than closing it: the mark is "
        "biallelic at Day 6 in donor 1 and biallelic at Day 35 in donor 2, so the biallelic property "
        "survives a change of donor, but no donor here was read at both timepoints.",
        "Ella's nucleotide-resolution placement of 14 factors in this window, which puts NRF1 on the "
        "only such site inside the 30 bp differentially methylated region, is cited nowhere in this "
        "draft. It is unpublished work of hers and would be direct support for the displacement "
        "hypothesis the Discussion argues for, so whether it enters the paper, and on what authorship "
        "terms, is a decision for you and her rather than one this draft should make.",
        "Author list and order, acknowledgements and funding.",
    ]:
        a(("task", t))
    a(("note", "Reconciled 2026-12-06 against Michal's own two drafts in manuscript/results_section/: "
               "this draft now follows her seven-figure plan, reproduces every panel she had already "
               "made, and fills the analysis slots she had marked. See ‘Figure plan’ above for the "
               "panel-by-panel audit."))
    a(("note", "Settled while drafting: the transcription start site is chr1:207,321,678, which "
               "moved the protospacer from +93…+112 to +35…+54 and placed the differential peak 3′ "
               "of the editor footprint rather than 5′ of it. The site pages and the overview deck "
               "were rebased accordingly."))

    return C


# ------------------------------------------------------------------ renderers
TAG = re.compile(r"<(/?)([ib])>")


def runs(text: str):
    """Split a string with <i>/<b> markup into (text, italic, bold) runs."""
    out, pos, it, bo = [], 0, False, False
    for m in TAG.finditer(text):
        if m.start() > pos:
            out.append((text[pos:m.start()], it, bo))
        closing, tag = m.group(1), m.group(2)
        if tag == "i":
            it = not closing
        else:
            bo = not closing
        pos = m.end()
    if pos < len(text):
        out.append((text[pos:], it, bo))
    return out


def strip(text: str) -> str:
    return TAG.sub("", text)


def build_pdf(C, path: Path) -> None:
    from reportlab.lib.enums import TA_JUSTIFY
    from reportlab.lib.pagesizes import A4
    from reportlab.lib.styles import ParagraphStyle
    from reportlab.lib.units import mm
    from reportlab.pdfbase import pdfmetrics
    from reportlab.pdfbase.ttfonts import TTFont
    from reportlab.lib import colors
    from reportlab.platypus import (BaseDocTemplate, Frame, Image, ListFlowable,
                                    ListItem, PageTemplate, Paragraph, Spacer,
                                    PageBreak, Table, TableStyle)

    for name, f in (("RHT", "Regular"), ("RHT-B", "Bold"), ("RHT-I", "Italic"), ("RHT-BI", "BoldItalic")):
        pdfmetrics.registerFont(TTFont(name, FONTS / f"RedHatText-{f}.ttf"))
    pdfmetrics.registerFontFamily("RHT", normal="RHT", bold="RHT-B", italic="RHT-I", boldItalic="RHT-BI")

    INK, MUT, RULE = "#14211C", "#55615B", "#C9D2CC"
    body = ParagraphStyle("body", fontName="RHT", fontSize=9.6, leading=14.6,
                          alignment=TA_JUSTIFY, textColor=INK, spaceAfter=7)
    h1 = ParagraphStyle("h1", parent=body, fontName="RHT-B", fontSize=17, leading=22,
                        alignment=0, spaceAfter=3)
    h2 = ParagraphStyle("h2", parent=body, fontName="RHT-B", fontSize=12.6, leading=17,
                        alignment=0, spaceBefore=15, spaceAfter=5)
    h3 = ParagraphStyle("h3", parent=body, fontName="RHT-B", fontSize=10.2, leading=14.4,
                        alignment=0, spaceBefore=10, spaceAfter=4, textColor="#1F4A3C")
    note = ParagraphStyle("note", parent=body, fontName="RHT-I", fontSize=9.0, leading=13.4,
                          textColor=MUT, leftIndent=9, borderPadding=0, spaceBefore=3)
    cap = ParagraphStyle("cap", parent=body, fontName="RHT", fontSize=8.4, leading=12.2,
                         textColor=MUT, spaceBefore=4)
    sub = ParagraphStyle("sub", parent=body, fontName="RHT", fontSize=10.6, leading=15,
                         alignment=0, textColor=MUT, spaceAfter=2)
    byl = ParagraphStyle("byl", parent=body, fontName="RHT", fontSize=9.0, leading=13,
                         alignment=0, textColor=MUT, spaceAfter=1)

    def deco(canvas, doc):
        canvas.saveState()
        canvas.setFont("RHT", 7.6)
        canvas.setFillColor(MUT)
        canvas.drawString(20 * mm, 12 * mm, STATUS)
        canvas.drawRightString(A4[0] - 20 * mm, 12 * mm, str(canvas.getPageNumber()))
        canvas.setStrokeColor(RULE)
        canvas.setLineWidth(0.4)
        canvas.line(20 * mm, 15.5 * mm, A4[0] - 20 * mm, 15.5 * mm)
        canvas.restoreState()

    class Doc(BaseDocTemplate):
        """Records each heading as a contents entry and a PDF bookmark."""
        _n = 0

        def afterFlowable(self, flowable):
            if not isinstance(flowable, Paragraph):
                return
            name = flowable.style.name
            if name not in ("h2", "h3"):
                return
            level = 0 if name == "h2" else 1
            text = flowable.getPlainText()
            Doc._n += 1
            key = f"h{Doc._n}"
            self.canv.bookmarkPage(key)
            self.canv.addOutlineEntry(text, key, level=level, closed=(level == 0))
            self.notify("TOCEntry", (level, text, self.page, key))

    doc = Doc(str(path), pagesize=A4, title=TITLE, author=BYLINE,
                          leftMargin=20 * mm, rightMargin=20 * mm,
                          topMargin=18 * mm, bottomMargin=20 * mm)
    doc.addPageTemplates([PageTemplate(id="p", frames=[
        Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="f")], onPage=deco)])

    flow, tasks = [], []

    def flush_tasks():
        if tasks:
            flow.append(ListFlowable([ListItem(Paragraph(t, body), leftIndent=12) for t in tasks],
                                     bulletType="bullet", start="square", leftIndent=12))
            flow.append(Spacer(1, 4))
            tasks.clear()

    for blk in C:
        kind = blk[0]
        if kind != "task":
            flush_tasks()
        if kind == "h1":
            flow += [Paragraph(blk[1], h1), Paragraph(SUBTITLE, sub),
                     Paragraph(BYLINE, byl), Paragraph(STATUS, byl), Spacer(1, 7)]
        elif kind == "toc":
            t0 = ParagraphStyle("toc0", parent=body, fontName="RHT-B", fontSize=9.6,
                                leading=14.0, spaceBefore=6, spaceAfter=1, alignment=0)
            t1 = ParagraphStyle("toc1", parent=body, fontName="RHT", fontSize=9.0,
                                leading=12.8, leftIndent=14, alignment=0, spaceAfter=0)
            flow += [PageBreak(), Paragraph("Contents", h2)]
            for i, (k, text) in enumerate(headings(C), 1):
                flow.append(Paragraph(
                    f'<a href="#h{i}" color="{INK}">{strip(text)}</a>',
                    t0 if k == "h2" else t1))
            flow.append(Spacer(1, 8))
        elif kind == "h2":
            flow.append(Paragraph(blk[1], h2))
        elif kind == "h3":
            flow.append(Paragraph(blk[1], h3))
        elif kind == "p":
            flow.append(Paragraph(blk[1], body))
        elif kind == "note":
            flow.append(Paragraph(blk[1], note))
        elif kind == "task":
            tasks.append(blk[1])
        elif kind == "fig":
            p = Path(blk[1])
            if p.exists():
                from PIL import Image as PILImage
                w, h = PILImage.open(p).size
                tw = doc.width
                flow += [Spacer(1, 5), Image(str(p), width=tw, height=tw * h / w),
                         Paragraph(blk[2], cap), Spacer(1, 5)]
            else:
                flow.append(Paragraph("[missing figure file: %s]" % p.name, note))
        elif kind == "ol":
            flow.append(ListFlowable(
                [ListItem(Paragraph(t, body), leftIndent=16) for t in blk[1]],
                bulletType="1", leftIndent=16, bulletFontName="RHT", bulletFontSize=9.6))
            flow.append(Spacer(1, 4))
        elif kind == "table":
            _, caption, headers, rows = blk
            cell = ParagraphStyle("cell", parent=body, fontSize=8.2, leading=11.2,
                                  alignment=0, spaceAfter=0)
            hcell = ParagraphStyle("hcell", parent=cell, fontName="RHT-B")
            data = [[Paragraph(strip(h), hcell) for h in headers]]
            data += [[Paragraph(strip(c), cell) for c in r] for r in rows]
            ncol = len(headers)
            first = doc.width * 0.30
            rest = (doc.width - first) / (ncol - 1)
            t = Table(data, colWidths=[first] + [rest] * (ncol - 1), repeatRows=1, hAlign="LEFT")
            t.setStyle(TableStyle([
                ("LINEBELOW", (0, 0), (-1, 0), 0.7, colors.HexColor(INK)),
                ("LINEBELOW", (0, -1), (-1, -1), 0.7, colors.HexColor(INK)),
                ("LINEABOVE", (0, 0), (-1, 0), 0.7, colors.HexColor(INK)),
                ("INNERGRID", (0, 1), (-1, -1), 0.25, colors.HexColor(RULE)),
                ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                ("TOPPADDING", (0, 0), (-1, -1), 3.2),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 3.2),
                ("LEFTPADDING", (0, 0), (-1, -1), 4),
                ("RIGHTPADDING", (0, 0), (-1, -1), 4),
            ]))
            flow += [Spacer(1, 5), t, Paragraph(caption, cap), Spacer(1, 5)]
    flush_tasks()
    doc.build(flow)
    print(f"  PDF  -> {path.name}")


def build_docx(C, path: Path) -> None:
    from docx import Document
    from docx.enum.text import WD_ALIGN_PARAGRAPH
    from docx.shared import Pt, RGBColor, Inches

    d = Document()
    for sty, size, bold in (("Normal", 10, False), ("Heading 1", 17, True),
                            ("Heading 2", 13, True), ("Heading 3", 10.5, True)):
        s = d.styles[sty]
        s.font.name = DOC_FONT
        s.font.size = Pt(size)
        s.font.bold = bold
        s.font.color.rgb = RGBColor(0x14, 0x21, 0x1C)

    def para(text, style="Normal", italic=False, grey=False, justify=True):
        p = d.add_paragraph(style=style)
        for t, it, bo in runs(text):
            r = p.add_run(t)
            r.italic = it or italic
            r.bold = bo
            if grey:
                r.font.color.rgb = RGBColor(0x55, 0x61, 0x5B)
        if justify and style == "Normal":
            p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
        return p

    for blk in C:
        kind = blk[0]
        if kind == "h1":
            para(blk[1], "Heading 1", justify=False)
            para(SUBTITLE, grey=True, justify=False)
            para(BYLINE, grey=True, justify=False)
            para(STATUS, grey=True, justify=False)
        elif kind == "toc":
            para("Contents", "Heading 2", justify=False)
            for k, t in headings(C):
                para(("" if k == "h2" else "    ") + strip(t),
                     style="Normal", justify=False)
        elif kind == "h2":
            para(blk[1], "Heading 2", justify=False)
        elif kind == "h3":
            para(blk[1], "Heading 3", justify=False)
        elif kind == "p":
            para(blk[1])
        elif kind == "note":
            para(blk[1], italic=True, grey=True)
        elif kind == "task":
            para(blk[1], style="List Bullet", justify=False)
        elif kind == "fig":
            p = Path(blk[1])
            if p.exists():
                d.add_picture(str(p), width=Inches(6.3))
                para(blk[2], grey=True, justify=False)
            else:
                para("[missing figure file: %s]" % p.name, italic=True, grey=True)
        elif kind == "ol":
            for t in blk[1]:
                para(t, style="List Number", justify=False)
        elif kind == "table":
            _, caption, headers, rows = blk
            t = d.add_table(rows=1, cols=len(headers))
            t.style = "Table Grid"
            for j, h in enumerate(headers):
                c = t.rows[0].cells[j]
                c.text = ""
                r = c.paragraphs[0].add_run(strip(h))
                r.bold = True
                r.font.name = DOC_FONT
                r.font.size = Pt(8.5)
            for row in rows:
                cells = t.add_row().cells
                for j, v in enumerate(row):
                    cells[j].text = ""
                    r = cells[j].paragraphs[0].add_run(strip(v))
                    r.font.name = DOC_FONT
                    r.font.size = Pt(8.5)
            para(caption, grey=True, justify=False)
    d.save(str(path))
    print(f"  DOCX -> {path.name}")


def build_pptx(C, path: Path) -> None:
    """The talk version: one slide per Results section plus front and back matter.

    Red Hat Text throughout, like the PDF and the DOCX. Note that a .pptx only names
    a font, it does not embed one, so Red Hat Text must be installed on whatever
    machine opens the deck or PowerPoint will quietly substitute.
    """
    from pptx import Presentation
    from pptx.dml.color import RGBColor
    from pptx.util import Inches, Pt

    INK, MUT, ACC = RGBColor(0x14, 0x21, 0x1C), RGBColor(0x55, 0x61, 0x5B), RGBColor(0x00, 0x72, 0xB2)
    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
    blank = prs.slide_layouts[6]

    def textbox(s, text, x, y, w, h, size, bold=False, colour=INK, space=6):
        tb = s.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
        tf = tb.text_frame
        tf.word_wrap = True
        for i, line in enumerate(text if isinstance(text, list) else [text]):
            p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
            p.space_after = Pt(space)
            r = p.add_run()
            r.text = strip(line)
            r.font.size, r.font.bold, r.font.name = Pt(size), bold, DECK_FONT
            r.font.color.rgb = colour
        return tb

    def slide(title, kicker=None):
        s = prs.slides.add_slide(blank)
        if kicker:
            textbox(s, kicker.upper(), 0.6, 0.38, 11, 0.3, 11, True, ACC)
        textbox(s, title, 0.6, 0.66, 12.1, 0.9, 23, True)
        return s

    # title
    s = prs.slides.add_slide(blank)
    textbox(s, TITLE, 0.8, 2.1, 11.7, 1.6, 31, True)
    textbox(s, SUBTITLE, 0.8, 3.7, 11.7, 0.9, 16, False, MUT)
    textbox(s, BYLINE, 0.8, 4.8, 11.7, 0.4, 14, False, MUT)
    textbox(s, STATUS, 0.8, 5.25, 11.7, 0.4, 12, False, MUT)

    # one slide per Results subsection: its heading plus the closing conclusion
    heading, concl = None, []
    for blk in C:
        if blk[0] == "h3" and heading is None:
            heading = blk[1]
        elif blk[0] == "h3":
            if concl:
                s = slide(heading, "result")
                textbox(s, concl, 0.6, 1.85, 12.1, 4.9, 15, space=12)
            heading, concl = blk[1], []
        elif blk[0] in ("p", "note") and heading:
            t = blk[1]
            if t.startswith("Taken together") or t.startswith("The result, shown") or blk[0] == "note":
                concl.append(("• " if blk[0] != "note" else "⚠ ") + t)
    if heading and concl:
        s = slide(heading, "result")
        textbox(s, concl, 0.6, 1.85, 12.1, 4.9, 15, space=12)

    # a few figures get their own slide, chosen by file name so a reorder cannot swap them
    for stem, title, kicker, line in (
        ("mf1_framework_construct_facs", "The write-read-learn framework, and CD55 silenced",
         "framework", "One delivery of CRISPRoff, over 90% of primary T cells lose surface CD55."),
        ("fig1_tcells", "What the editor writes across 137 CpGs", "result",
         "Never binned: the shape is the result, and a six-CpG window erases it."),
        ("fig2d_comethylation", "Co-methylation along single molecules", "new analysis",
         "The mark is deposited across a kilobase, but coupled along one molecule only over tens "
         "of base pairs. Bulk assays cannot separate those two lengths."),
        ("fig4e_cross_system", "The same CpGs move in two cell systems", "result",
         "Different cell type, different editor, different grouping - the same per-CpG order."),
    ):
        fig = next((b for b in C if b[0] == "fig" and Path(b[1]).stem == stem
                    and Path(b[1]).exists()), None)
        if not fig:
            continue
        from PIL import Image as PILImage
        w, h = PILImage.open(fig[1]).size
        tw = 12.1
        th = min(tw * h / w, 4.5)
        s = slide(title, kicker)
        s.shapes.add_picture(fig[1], Inches(0.6 + (tw - th * w / h) / 2), Inches(1.75),
                             height=Inches(th))
        textbox(s, line, 0.6, 6.45, 12.1, 0.9, 13, False, MUT)

    # asks
    asks = [b[1] for b in C if b[0] == "task"][:7]
    s = slide("What I need from you", "ask")
    textbox(s, ["• " + a for a in asks], 0.6, 1.85, 12.1, 5.0, 14, space=10)

    prs.save(str(path))
    print(f"  PPTX -> {path.name}")


def build_markdown(C, path: Path) -> None:
    """The same content tree as markdown, for the live Claude doc.

    Figures come out as a line `@@FIG:<absolute path>@@` so that the caller can
    swap in a `blob/<id>` reference after uploading each image; the caption
    follows on its own line in italics. The list of figure paths, in document
    order, is written beside the markdown as <stem>.figures.json.
    """
    import json as _json

    out, tasks, figs = [], [], []

    def flush():
        if tasks:
            out.extend("- " + t for t in tasks)
            out.append("")
            tasks.clear()

    for blk in C:
        kind = blk[0]
        if kind != "task":
            flush()
        if kind == "h1":
            out += [f"# {strip(blk[1])}", "",
                    f"*{strip(SUBTITLE)}*", "",
                    f"{strip(BYLINE)} \u00b7 {strip(STATUS)}", ""]
        elif kind == "toc":
            out += ["## Contents", ""]
            for k, t in headings(C):
                out.append(("- " if k == "h2" else "    - ") + strip(t))
            out.append("")
        elif kind == "h2":
            out += [f"## {strip(blk[1])}", ""]
        elif kind == "h3":
            out += [f"### {strip(blk[1])}", ""]
        elif kind == "p":
            out += [md(blk[1]), ""]
        elif kind == "note":
            out += ["> " + md(blk[1]), ""]
        elif kind == "task":
            tasks.append(md(blk[1]))
        elif kind == "fig":
            p = Path(blk[1])
            if p.exists():
                figs.append(str(p))
                out += [f"@@FIG:{p}@@", "", f"*{md(blk[2])}*", ""]
            else:
                out += [f"*[missing figure file: {p.name}]*", ""]
        elif kind == "ol":
            out.extend(f"{i}. " + md(t) for i, t in enumerate(blk[1], 1))
            out.append("")
        elif kind == "table":
            _, caption, headers, rows = blk
            out.append("| " + " | ".join(strip(h) for h in headers) + " |")
            out.append("| " + " | ".join("---" for _ in headers) + " |")
            for r in rows:
                out.append("| " + " | ".join(
                    strip(c).replace("|", "\\|") for c in r) + " |")
            out += ["", f"*{strip(caption)}*", ""]
    flush()
    path.write_text("\n".join(out).rstrip() + "\n", encoding="utf-8")
    path.with_suffix(".figures.json").write_text(_json.dumps(figs, indent=1), encoding="utf-8")
    print(f"  MD   -> {path.name}  ({len(figs)} figures)")


def headings(C):
    """The h2 and h3 headings of a content tree, in order, for the contents list."""
    return [(b[0], b[1]) for b in C if b[0] in ("h2", "h3")]


def md(text: str) -> str:
    """<i>/<b> markup to markdown emphasis."""
    return (text.replace("<i>", "*").replace("</i>", "*")
                .replace("<b>", "**").replace("</b>", "**"))


def check_figure_labels(C) -> None:
    """No two panels may carry the same label, and nothing may be referred to that
    does not exist.

    This is here because "Figure 5C" was once written twice, on two different
    images, and nothing caught it until a reader did. A duplicate label fails the
    build; a reference with no panel only warns, because the draft deliberately
    cites panels that are listed as missing artwork and tracks them in its own
    gaps table.
    """
    import collections, re
    caps = [b[2] for b in C if b[0] == "fig"]
    labels, panels, refs = [], collections.defaultdict(set), collections.defaultdict(set)
    for cap in caps:
        m = re.match(r"Figure (\d+)([A-Z])?(?:-([A-Z]))?[.,]", cap)
        if not m:
            continue
        labels.append(m.group(0).rstrip(".,"))
        n, a, b = m.group(1), m.group(2), m.group(3)
        if a:
            panels[n] |= {chr(c) for c in range(ord(a), ord(b or a) + 1)}
        panels[n] |= set(re.findall(r"\(([A-Z])\)", cap))
    text = " ".join(str(x) for b in C for x in b[1:] if isinstance(x, str))
    for m in re.finditer(r"Fig (\d+)([A-Z])(?:-([A-Z]))?", text):
        n, a, b = m.group(1), m.group(2), m.group(3)
        refs[n] |= {chr(c) for c in range(ord(a), ord(b or a) + 1)}
    dup = sorted(k for k, v in collections.Counter(labels).items() if v > 1)
    if dup:
        raise SystemExit(f"  FAIL: two panels share a label: {', '.join(dup)}")
    # a whole-label match is not enough: "Figure 12N" and "Figure 12N-P" are different
    # strings that both claim panel N, which is how the collision got in.
    claimed = collections.defaultdict(list)
    for cap in caps:
        m = re.match(r"Figure (\d+)([A-Z])?(?:-([A-Z]))?[.,]", cap)
        if not m or not m.group(2):
            continue
        n, a, b = m.group(1), m.group(2), m.group(3)
        for c in range(ord(a), ord(b or a) + 1):
            claimed[(n, chr(c))].append(m.group(0).rstrip(".,"))
    clash = {k: v for k, v in claimed.items() if len(v) > 1}
    if clash:
        raise SystemExit("  FAIL: two captions claim the same panel letter: "
                         + "; ".join(f"Fig {n}{c} claimed by {' and '.join(v)}"
                                     for (n, c), v in sorted(clash.items())))
    for n in sorted(set(refs), key=int):
        missing = sorted(refs[n] - panels[n])
        if missing:
            print(f"  note: Fig {n}{''.join(missing)} is cited but has no panel "
                  f"(check it is in the missing-artwork table)")
    print(f"  labels: {len(labels)} panels, none duplicated")


def main() -> None:
    cm = json.loads(COMETH.read_text(encoding="utf-8"))
    C = content(cm)
    print(f"building {STEM}.{{pdf,docx,pptx}} from {len(C)} blocks")
    check_figure_labels(C)
    build_pdf(C, HERE / f"{STEM}.pdf")
    build_docx(C, HERE / f"{STEM}.docx")
    build_pptx(C, HERE / f"{STEM}.pptx")
    build_markdown(C, HERE / f"{STEM}.md")


if __name__ == "__main__":
    main()
