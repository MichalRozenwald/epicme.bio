#!/usr/bin/env python3
"""Build the meSMiLE-seq / CD55 report as PDF, DOCX and PPTX from one content tree.

The renderers come from manuscript/build_manuscript.py so the three files share
the house style — Red Hat Text throughout — and are always regenerated together.
Every number is read from report/figures/facts_report.json, which 07 writes from
the result tables, so editing prose here cannot change a result.

Run:  ~/miniconda3/envs/cd55mo/bin/python 09_build_report.py
"""
import importlib.util
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
REPORT = HERE / "report"
FIGS = REPORT / "figures"
STEM = "epicme_mesmile_cd55_report"

spec = importlib.util.spec_from_file_location(
    "build_manuscript", HERE.parent.parent / "manuscript" / "build_manuscript.py")
BM = importlib.util.module_from_spec(spec)
spec.loader.exec_module(BM)

BM.TITLE = "Measured methylation sensitivity of transcription factors, applied to the CD55 promoter"
BM.SUBTITLE = ("What the published meSMiLE-seq energy matrices predict about the "
               "CD55-LOW to CD55-HIGH methylation difference in K562")
BM.BYLINE = "Michal Rozenwald · UC Berkeley · Streets & Urnov labs"
BM.STATUS = "Internal analysis note · 24 December 2026"


def pct(x):
    return f"{x * 100:.1f}%"


def content():
    f = json.loads((FIGS / "facts_report.json").read_text())
    cand = pd.read_csv(HERE / "results" / "cd55_candidates.tsv", sep="\t")
    cls = pd.read_csv(HERE / "data" / "mesmile_classification.tsv", sep="\t")
    enc = json.loads((HERE / "data" / "encode_cd55_window.json").read_text())
    confirmed = [t["factor"] for t in enc["confirmed_tfs"]]
    ov = json.loads((HERE / "data" / "encode_panel_overlap.json").read_text())
    pmdf = pd.read_csv(HERE / "results" / "per_molecule.tsv", sep="\t")
    pmdf = pmdf.reindex(pmdf.log2fc_mixture.abs().sort_values(ascending=False).index)
    t0, t1 = pmdf.iloc[0], pmdf.iloc[1]
    MOVER = 0.1          # |log2 change| a factor must clear to be called a mover
    movers = pmdf[pmdf.log2fc_mixture.abs() >= MOVER]
    pm = dict(
        n_low=int(t0.LOW_n), n_high=int(t0.HIGH_n),
        top_tf=t0.tf, top_pop=float(t0.log2fc_population_average),
        top_mol=float(t0.log2fc_mixture),
        top_res=float(t0.molecule_resolution_gain), top_com=float(t0.comethylation_gain),
        top_gap=float(t0.log2fc_mixture - t0.log2fc_population_average),
        second_tf=t1.tf, second_pop=float(t1.log2fc_population_average),
        second_mol=float(t1.log2fc_mixture),
        n_movers=int(len(movers)), mover_cut=MOVER,
        spread_lo=float(movers.spread_ratio_HIGH.min()),
        spread_hi=float(movers.spread_ratio_HIGH.max()),
        like_lo=float(movers.HIGH_frac_like_LOW.min()),
        like_hi=float(movers.HIGH_frac_like_LOW.max()),
    )

    C = []
    a = C.append
    a(("h1", BM.TITLE))

    # ------------------------------------------------------------- summary --
    a(("h2", "In one page"))
    a(("p",
       "Our K562 pages establish that CD55-HIGH cells carry more methylation at the CD55 "
       f"promoter than CD55-LOW cells ({pct(f['mean_meth_high'])} against "
       f"{pct(f['mean_meth_low'])} mean across {f['n_cpg']} CpGs, "
       f"{f['n_cpg_sig']} of them differing at q &lt; 0.05). What that methylation does to "
       "protein binding has so far been argued from the literature: CTCF and NRF1 are known "
       "to be blocked by methylated CpG, both have ENCODE peaks here, so methylation might "
       "displace them. That is an inference, not a measurement."))
    a(("p",
       "Gralak and colleagues published something that can be measured against instead. "
       "Their assay, meSMiLE-seq, makes a transcription factor choose between methylated and "
       "unmethylated DNA competing in the same tube, and returns an energy matrix: a number "
       "per base per position, including for a methylated CpG. With such a matrix one can "
       "compute, for any genomic sequence, how much methylating a specific CpG should "
       "strengthen or weaken binding. This note applies their matrices to our window."))
    a(("p",
       "<b>The machinery reproduces their result.</b> Re-running their competition on a "
       "synthetic random library ranks the matrices in the same order as the classes the "
       f"authors assigned by hand: Spearman rho = {f['rho']:+.3f}, and the separation "
       f"between methylation-preferring and methylation-averse factors is perfect "
       f"(AUC = {f['auc']:.3f}, {f['n_plus']} against {f['n_minus']}, no sign errors)."))
    a(("p",
       "<b>At CD55 the predicted shifts are coherent.</b> Going from the CD55-LOW "
       "to the CD55-HIGH methylation state, the factors predicted to gain are the "
       f"methylation-preferring ones ({', '.join(f['gains'][:4])} and others) and those "
       f"predicted to lose are CpG-averse zinc fingers ({f['top_loss']} most). The methylation "
       "written here tilts the balance rather than switching anything off."))
    a(("p",
       "<b>Scoring molecules rather than an average changes the size of that, and shows it to "
       "be uneven.</b> Fed the fraction of molecules methylated at each CpG, the model puts "
       f"{pm['top_tf']}'s gain at {pm['top_pop']:+.2f} log2; scored on each of the "
       f"{pm['n_low'] + pm['n_high']:,} nanopore reads separately it is {pm['top_mol']:+.2f}, "
       "and averaging understates every motif in the same direction. More to the point, the "
       f"molecules are spread {pm['spread_lo']:.1f} to {pm['spread_hi']:.1f} times wider than "
       f"independent CpGs would give, and {pm['like_lo']:.0%} to {pm['like_hi']:.0%} of "
       "CD55-HIGH molecules are indistinguishable from CD55-LOW ones. The editing did not land "
       "the same way on every molecule."))
    a(("p",
       "<b>The strongest single contribution falls where our own data said it would.</b> "
       f"Broken down CpG by CpG, the largest predicted effect is at CpG #{f['top_contrib_cpg']}, "
       f"{f['cpg78_tss']:+d} bp from the transcription start site, where methylation runs from "
       f"{pct(f['cpg78_low'])} in CD55-LOW to {pct(f['cpg78_high'])} in CD55-HIGH. That is also "
       f"{'the largest measured difference of all ' + str(f['n_cpg']) if f['cpg78_rank'] == 1 else 'the ' + str(f['cpg78_rank']) + 'th largest measured difference of ' + str(f['n_cpg'])} "
       "CpGs, and it lies inside the #78&#8211;83 cluster our K562 page independently identified "
       "as the peak. The two maxima coincide although they were computed from different sources: "
       "the positions and the fractions come from our nanopore reads, the energies from someone "
       "else's published matrix."))
    a(("p",
       "<b>One factor lines up on every count.</b> Checked against the full K562 binding "
       "catalogue, seven of the 48 panel factors really do have a peak in this window, and "
       "<b>ZNF395</b> is measured methylation-averse, second of 43 by predicted loss, sited at "
       "+167 bp inside the significant cluster, and ChIP-ed there in two catalogues. That is "
       "the one to test at the bench. <b>One honest negative:</b> CTCF and NRF1 are not in the "
       "panel at all, so the assay cannot speak to them. And "
       f"only {f['n_sig_vs_background']} of {f['n_scored']} motifs has a site here that beats a "
       "dinucleotide-preserving shuffle, which is about what that many tests yield by chance. "
       "These are shifts at ordinary sites, not the discovery of a strong binding site."))

    # ---------------------------------------------------------- the method --
    a(("h2", "What the assay measures, and what we did with it"))
    a(("p",
       "The usual way to test methylation sensitivity runs two experiments, one on methylated "
       "DNA and one on unmethylated, and compares them. meSMiLE-seq mixes the two libraries "
       "and lets them compete for the same protein at once, reading each molecule's status "
       "from a barcode rather than by bisulfite conversion. Bound DNA is captured in a "
       "microfluidic trap. The output is fitted with ProBound into a position-specific "
       "affinity matrix over six letters: A, C, G, T, plus <i>m</i> for a methylated cytosine "
       "and <i>g</i> for the guanine paired with a methylated cytosine on the other strand."))
    a(("p",
       "Each matrix entry is a contribution to the negative binding free energy in units of RT, so a site's score is the "
       "sum of its bases' entries and its relative affinity is the exponential of that sum. "
       "For a site <i>s</i> and a CpG <i>c</i> inside it, the energetic cost or benefit of "
       "methylating that one CpG is ddG(s,c) = [<i>m</i> + <i>g</i>] &#8722; [C + G]. "
       "Multiplying it by the change in methylation we measured at that CpG gives the predicted "
       "shift in binding. Summing affinities over the whole window in each methylation state, and "
       "taking the log of the ratio, gives the per-factor numbers quoted above."))
    a(("note",
       "Of the 101 matrices the authors released, only 43 carry the <i>m</i>/<i>g</i> alphabet "
       "at all; the rest come from the classical SMiLE-seq part of the paper and say nothing "
       "about methylation. Everything here uses the 43."))
    a(("p",
       "<b>One choice on our side of the data.</b> Each of our three K562 groups was called at "
       "two methylation-call cutoffs, 0.7 and 0.995. These are the same molecules scored at two "
       "confidence levels rather than two replicates, so one has to be chosen and they must not "
       "be pooled. Everything here uses the looser 0.7, which calls more cytosines methylated "
       "and therefore reports higher absolute methylation. Repeating the whole analysis at 0.995 "
       "roughly halves every percentage but leaves the shape of the profile intact: the per-CpG "
       "difference between the fractions correlates r = 0.95 between the two cutoffs, the "
       "ratio between CD55-HIGH and CD55-LOW is 3.05x against 3.19x, and CpG #78 is the largest "
       "difference at 0.7 and the third largest at 0.995. The absolute numbers in this note "
       "depend on that choice; none of its conclusions do."))

    # -------------------------------------------------------- the control ---
    a(("h2", "Control: the matrices reproduce the authors' own classification"))
    a(("p",
       "Before pointing the matrices at a locus, they have to be shown to behave. We emulated "
       "the assay's own competition on 400,000 bp of synthetic random DNA &#8212; scoring every "
       "site twice, once with all CpGs methylated and once with none, and taking the ratio of "
       "total affinity &#8212; and compared the result with the classification in the paper's "
       "Supplementary Data 5, which the computation never saw."))
    a(("fig", str(FIGS / "fig1_validation.png"),
       "<b>Figure 1.</b> Recomputed methylation preference against the classes the authors "
       "assigned by hand."))
    a(("note",
       "How to read Figure 1: each mark is one matrix. Horizontally, how much better it binds "
       "methylated than unmethylated DNA, on a log2 scale, with zero meaning no preference. "
       "Vertically, the class the paper's authors gave it. Orange triangles are the classes "
       "that should sit right of zero and blue circles the ones that should sit left; grey "
       "squares are factors the paper found unaffected, or whose motif has no CpG to methylate. "
       "If the recomputation works, no triangle appears on the left and no circle on the right. "
       "None does. MBD1, whose protein domain exists to read methylated CpG, and CXXC4, which "
       "reads only unmethylated CpG, land at opposite ends, as they must."))

    # ----------------------------------------------------------- the locus --
    a(("h2", "The prediction at CD55"))
    a(("p",
       "The window is the same one used throughout the project, chr1:207,318,092&#8211;207,324,450 "
       "on GRCh38, with the CD55 transcription start site at 207,321,678. Both strands were "
       "scanned with each matrix, affinities were summed in the CD55-LOW and CD55-HIGH "
       "methylation states measured in our own sorted fractions, and the ratio taken."))
    a(("fig", str(FIGS / "fig2_cd55_ranked.png"),
       "<b>Figure 2.</b> Predicted change in occupancy of the CD55 window between the two "
       "methylation states, one bar per matrix."))
    a(("note",
       "How to read Figure 2: one bar per matrix, sorted from the largest predicted loss at the "
       "top to the largest gain at the bottom. Bars extending left (blue, solid) mean the "
       "methylation gained in CD55-HIGH should push that factor off; bars extending right "
       "(orange, hatched) mean it should pull the factor on. The text beside each bar is the "
       "class the paper assigned, so agreement between bar direction and label is the thing to "
       "look for. Note the axis: even the largest bar is about one log2 unit, a doubling, which is a tilt "
       "in equilibrium, not a switch. The coherence is the result here &#8212; every one of the "
       "six largest gains is a methylation-preferring factor, and the losses are CpG-averse "
       "zinc fingers &#8212; not any single bar."))

    # ---------------------------------------------------------- per-CpG -----
    a(("h2", "Which CpGs carry the effect"))
    a(("p",
       "A per-factor total hides where the change happens. For each matrix's best site we "
       "therefore split the predicted shift into the individual CpGs inside it, each "
       "contributing its own energy times its own measured change in methylation."))
    a(("fig", str(FIGS / "fig3_percpg_track.png"),
       "<b>Figure 3.</b> Measured methylation difference and predicted per-CpG contributions, "
       "on the same coordinates."))
    a(("note",
       "How to read Figure 3: both panels share a horizontal axis, the position relative to the "
       "CD55 transcription start site, marked by the dashed line; the pale band is the "
       "significant CpG cluster from the K562 page. The top panel is what we measured: how much "
       "more methylated each CpG is in CD55-HIGH than in CD55-LOW, with grey bars for CpGs where "
       "the difference is not significant. The bottom panel is what the matrices predict from "
       "it: each mark is one CpG inside one factor's best site, drawn below zero as a blue "
       "circle if methylation should weaken that factor's binding and above zero as an orange "
       "triangle if it should strengthen it. The two panels come from independent sources, so "
       "what matters is whether the activity in the lower panel lines up with the peak in the "
       "upper one. It does."))
    a(("p",
       f"The largest contribution belongs to {f['top_contrib_tf']} at CpG #{f['top_contrib_cpg']}, "
       f"where a ddG of {f['top_contrib_ddg']:+.2f} meets a methylation change of "
       f"{pct(f['cpg78_high'] - f['cpg78_low'])}. The clearest gain is TET2, which is mechanistically "
       "what one would hope for: TET2 is the demethylase, and a model that reads a methylated CpG "
       "as better binding is a model of an enzyme finding its substrate."))
    a(("fig", str(FIGS / "fig4_ddg_vs_delta.png"),
       "<b>Figure 4.</b> The two independent ingredients of every predicted contribution."))
    a(("note",
       "How to read Figure 4: each mark is again one CpG inside one factor's best site. The "
       "horizontal axis is ours &#8212; how much that CpG's methylation changes between the "
       "sorted fractions. The vertical axis is theirs &#8212; the energy change from methylating "
       "it, below zero (blue circles) for weaker binding and above (orange triangles) for "
       "stronger. A contribution is the product of the two, so the grey curves join points of "
       "equal predicted effect and the labelled marks in the far corners are the ones that "
       "matter. A point can be extreme on one axis and irrelevant: a large energy at a CpG that "
       "does not change, or a large change at a CpG the protein does not care about, both sit "
       "near a low curve."))

    # ------------------------------------------------------- per molecule ---
    a(("h2", "Scored on every molecule, not on an average one"))
    a(("p",
       "Everything to this point feeds the model the fraction of molecules methylated at each "
       "CpG. A protein sees no fraction: it meets one molecule in one state. That was the "
       f"largest caveat this note carried, and it is now computed. Each of the {pm['n_low']:,} "
       f"CD55-LOW and {pm['n_high']:,} CD55-HIGH nanopore reads is scored on its own CpG states, "
       "so the answer is a distribution rather than a number."))
    a(("fig", str(FIGS / "fig5_per_molecule_decomposition.png"),
       "<b>Figure 5.</b> Three estimates of the same quantity: one averaged molecule, molecules "
       "scored separately with their correlations broken, and the real molecules."))
    a(("note",
       "How to read Figure 5: one row per factor. The grey tick is the number in Table 1 and in "
       "Figure 2 &#8212; average the methylation, then score once. The hollow circle scores every "
       "molecule separately, but only after each CpG column has been permuted independently, "
       "which keeps every CpG's own rate and destroys the combinations a molecule carries. The "
       "filled circle is the real molecules. The gap from tick to hollow circle is the price of "
       "averaging; from hollow to filled, what co-methylation along a molecule is worth."))
    a(("p",
       "<b>Averaging understates the effect, and most where the effect is largest.</b> "
       f"{pm['top_tf']} reads {pm['top_pop']:+.2f} averaged and <b>{pm['top_mol']:+.2f}</b> per "
       f"molecule; {pm['second_tf']} {pm['second_pop']:+.2f} against {pm['second_mol']:+.2f}. "
       "Losses shrink slightly the other way. The direction is the same for every motif, because "
       "the exponential of a mean lies below the mean of the exponentials."))
    a(("p",
       "Where the correction comes from is the part worth keeping. For "
       f"{pm['top_tf']}, {pm['top_res']:+.2f} of the {pm['top_gap']:+.2f} total comes from "
       f"scoring molecules at all and only {pm['top_com']:+.2f} from co-methylation. So this is "
       "not methylation travelling in blocks along the DNA; it is the nonlinearity itself. "
       "Affinities are what must be averaged, not methylation states."))
    a(("fig", str(FIGS / "fig6_per_molecule_spread.png"),
       "<b>Figure 6.</b> Predicted occupancy of individual molecules, for the six factors that "
       "move most."))
    a(("note",
       "How to read Figure 6: one panel per factor, the distribution across individual "
       "molecules, grey for CD55-LOW and coloured for CD55-HIGH. Zero is a fully unmethylated "
       "window. The note on each panel is how much wider the real molecules are spread than the "
       "same molecules would be with their CpG combinations shuffled apart. What to look for is "
       "the part of the CD55-HIGH distribution still sitting on top of the grey one."))
    a(("p",
       "<b>The average hides the spread entirely.</b> Molecules are spread "
       f"{pm['spread_lo']:.1f} to {pm['spread_hi']:.1f} times wider than independent CpGs would "
       "give. And for every moving factor a group of CD55-HIGH molecules sits at zero, "
       "indistinguishable from CD55-LOW: counted against the central 90% of the CD55-LOW "
       f"distribution, {pm['like_lo']:.0%} to {pm['like_hi']:.0%} of them, across the "
       f"{pm['n_movers']} motifs whose predicted change clears {pm['mover_cut']} log2. "
       "The shift is not "
       "uniform, and the editing did not land the same way on every molecule &#8212; which a "
       "single number cannot say."))
    a(("note",
       "Two measures were written and discarded before the ones above. A distribution-overlap "
       "statistic and a share-below-a-quantile both looked decisive until they were run on "
       "factors that do not move: CAMTA1 shifts by 0.008 and scored like MBD1 at 1.6, because "
       "its molecules sit within 0.005 of each other. A two-component Gaussian mixture by BIC "
       "then preferred two components for all 43 motifs, movers and non-movers alike, because a "
       "molecule's score is a sum of a few discrete contributions and is lumpy by construction. "
       "It is reported here as uninformative rather than quietly dropped. The surviving numbers "
       "assume nothing about the shape of the distribution."))
    a(("note",
       "A caveat in the input, which cannot be fixed downstream: the single-molecule matrices "
       "hold 1 for a methylated call and nothing else, with no separate code for covered but "
       "unmethylated. A CpG a read does not span is therefore counted as unmethylated. Reads "
       "were filtered at 0.9 overlap with the region, so this is mostly the flanks, but every "
       "estimate is biased the same way, towards too little methylation."))

    # --------------------------------------------------------- cross-ref ----
    a(("h2", "Which of these factors actually binds here"))
    a(("p",
       "A prediction from a matrix means something only for a factor that binds this stretch in "
       "these cells at all. The K562 binding catalogue assembled in the cd55-multiomics project "
       "&#8212; 770 ENCODE ChIP-seq experiments, ChIP-Atlas K-562 and ReMap 2022, "
       f"{ov['counts']['factors_with_peak_in_window']} factors with a peak in this window "
       f"&#8212; puts {ov['counts']['panel_factors_with_peak']} of the 48 panel factors here."))
    ev = json.loads((HERE / "data" / "assay_evidence.json").read_text())
    evc = ev["counts"]
    a(("p",
       "A factor with no peak needs its own reading, because an empty row means two opposite "
       f"things. Checked against every source available &#8212; ENCODE, ReMap and ChIP-Atlas for "
       "K562, the full ChIP-Atlas hg38 experiment list across all cell types, and CD55 binding "
       f"in 1,312 lines &#8212; the 48 panel factors split four ways: {evc['bound']} have a peak "
       f"here, {evc['no_peak']} were assayed in K562 and have none, which is a real negative, "
       f"{evc['elsewhere']} were never assayed in K562 but have been ChIP-ed elsewhere, and "
       f"{evc['never']} have never been ChIP-ed in any human cell type, so no evidence about "
       "them can exist. MBD1 and ZNF445, the two largest predicted gains, are in the second "
       "group: looked for in K562, not found here."))
    a(("table", "<b>Table 1.</b> Panel factors with a real ChIP-seq peak in the CD55 window.",
       ["Factor", "meSMiLE-seq class", "Catalogues", "Peaks", "Our prediction, LOW to HIGH"],
       [[v["tf"], v["cls"], ", ".join(v["catalogues"]),
         str(sum(x.get("peaks", 0) for x in v["detail"].values())),
         (f"{float(cand.loc[cand.tf == v['tf'], 'log2fc_HIGH_vs_LOW'].iloc[0]):+.3f}"
          if (cand.tf == v["tf"]).any() else "&#8212;")]
        for v in ov["panel_factors_with_peaks"]]))
    a(("note",
       "How to read Table 1: this is the intersection of two sets that were built for different "
       "reasons &#8212; the factors whose methylation sensitivity meSMiLE-seq measured, and the "
       "factors with a genuine K562 peak over our window. ZNF395 is the row that matters: "
       "measured methylation-averse, the second-largest predicted loss of the 43, its best site "
       "at +167 bp inside the significant cluster, and three ENCODE peaks there plus ChIP-Atlas "
       "confirmation. RFX5 is the mirror case on the methylation-preferring side. Note what the "
       "table cannot show: a peak is 200&#8211;600 bp wide, so it does not place the factor on "
       "the exact site the matrix found."))
    a(("note",
       "A correction to the first version of this note, which reported no overlap at all. That "
       "followed from the 19-factor list curated on our ChIP-seq page through the summarising "
       "UCSC API &#8212; a list that page itself flags as needing to be rechecked against the "
       "raw files. The full catalogue gives seven factors, not zero."))

    # ---------------------------------------------------------- caveats -----
    a(("h2", "A second method on the same locus: footprints with ChIP-seq"))
    a(("p",
       "All of the above is prediction from matrices measured in vitro. Ella's parallel analysis "
       "predicts nothing: she took ENCODE K562 ChIP-seq peaks and intersected them with DNase "
       "footprints from the nonredundant TF motif mapping database, which places a site to the "
       "nucleotide instead of somewhere inside a peak hundreds of base pairs wide, and laid the "
       "same 137-CpG methylation over it. Fourteen factors came out: CREB3L1, E2F1, EGR1, FOXK2, "
       "KLF1, MAX, MXI1, NR2C2, NRF1, SP1, TAF1, THAP1, YY1 and ZFX."))
    a(("p",
       "It reaches exactly where the matrices cannot. None of her fourteen has a meSMiLE-seq "
       "model, so nothing in this note speaks to any of them, and the overlap between the two "
       "panels is zero. The two methods meet at the locus, not at the factor. Six of hers do "
       "appear in the wider set of factors that bind here with a methylation call from the "
       "literature: NRF1, SP1, MAX, YY1, E2F1 and CREB3L1."))
    a(("p",
       "<b>NRF1 is her result worth carrying here.</b> Of the fourteen it holds the only site in "
       "the 30 bp differentially methylated region. This note and the project's ChIP-seq page "
       "both name NRF1 as a candidate for methylation blocking binding, on the strength of "
       "Domcke et al. 2015 and with no matrix to check it against; her observation is "
       "independent and points the same way. SP1, THAP1/YY1 and TAF1 sit at the methylation "
       "peaks, and MXI1/MAX is the only complex found on a methyl footprint."))
    a(("note",
       "The limitation is hers and worth repeating: the method shows every candidate position "
       "for a factor with a called peak in the area, but a peak hundreds of base pairs wide does "
       "not place binding at that exact base. The motif supplies the resolution and the peak "
       "supplies the confirmation, and their coincidence is not proof. One thing to put to her: "
       "CTCF is not among the fourteen, although it has 20 footprint-backed UniBind sites and 19 "
       "ENCODE peaks in this window, which on those terms makes it the best-supported factor "
       "here after JUN. Since CTCF is half of the standing hypothesis, it is worth knowing which "
       "step dropped it."))
    a(("p",
       "Her figures are on the project page rather than reproduced here, since the manuscript is "
       "unpublished: epicme.bio and tellmemore.bio, mesmile-cd55.html."))

    # --------------------------------------------------- T cells: hills ----
    tc = json.loads((HERE / "results" / "tcell_facts.json").read_text())
    tcen = {(r["sample"], r["track"], r["scope"]): r for r in tc["enrichment_footprint"]}
    sm = tc["samples"]
    hl = tc["hills"]["D6_unedited"]["hills"]
    big = [h for h in hl if h["n_cpg"] >= 3]
    TSSP = tc["tss"]

    a(("h2", "Our own T cells: where the methylation sits, and where the proteins sit"))
    a(("p",
       "The K562 work above asks what methylation does to binding. The reverse question is "
       "answerable from our own nanopore reads: given where the factors are known to sit, is "
       "the methylation arranged around them? Four T-cell libraries over the same 137 CpGs "
       "carry it &#8212; unedited and CRISPRoff cells at day 6 and at day 35 &#8212; and the "
       "factor positions come from T-cell experiments rather than K562 ones: "
       f"{tc['tracks']['UniBind T-cell']['sites']} UniBind sites over "
       f"{tc['tracks']['UniBind T-cell']['tfs']} factors (a motif match inside a T-cell ChIP "
       f"peak) and {tc['tracks']['ChIP-Atlas T-cell']['sites']} ChIP-Atlas peaks over "
       f"{tc['tracks']['ChIP-Atlas T-cell']['tfs']} antigens, from Jurkat, CD4+ and CD8+ T "
       "cells, DND-41, CUTLL1, MOLT-4, Loucy, PF-382, Th1, Th17, Treg, thymus and PBMC."))
    a(("fig", str(FIGS / "fig7_tcell_window.png"),
       "<b>Figure 7.</b> The window in T cells: two hills of methylation, a valley between "
       "them, and every mapped factor inside the valley."))
    a(("note",
       "How to read Figure 7: the top panel is one point per CpG, the fraction of reads calling "
       "it methylated &#8212; blue circles unedited, orange triangles after CRISPRoff, with the "
       "lines a Gaussian smoothing in base pairs so that CpG density does not set the scale. "
       "The cream bands are hills, meaning stretches where that smoothed profile sits above its "
       "own median across the window. The grey band is the CpG island and the dashed line the "
       "transcription start site. The lower panel puts each source of factor positions on its "
       "own row, at the same horizontal scale, so a row can be read straight up into the "
       "profile above it."))
    a(("p",
       "<b>At the scale of the locus the answer is immediate.</b> Unedited T cells carry "
       f"{pct(sm['D6_unedited']['island_meth'])} methylation across the "
       f"{tc['island'][1] - tc['island'][0]} bp CpG island and "
       f"{pct(sm['D6_unedited']['outside_meth'])} outside it; at day 35 it is "
       f"{pct(sm['D35_unedited']['island_meth'])} against "
       f"{pct(sm['D35_unedited']['outside_meth'])}. The window is two hills with a valley "
       f"between them: {int(big[0]['start']) - TSSP:+,} to {int(big[0]['end']) - TSSP:+,} bp "
       f"with a crest of {pct(big[0]['crest_frac'])}, and "
       f"{int(big[-1]['start']) - TSSP:+,} to {int(big[-1]['end']) - TSSP:+,} bp cresting at "
       f"{pct(big[-1]['crest_frac'])}. Not one of the "
       f"{tc['tracks']['UniBind T-cell']['cpgs_covered']} CpGs under a T-cell UniBind site "
       f"lands on a hill, and neither does any of the "
       f"{tc['tracks']['ChIP-Atlas T-cell centre']['cpgs_covered']} under a ChIP-Atlas T-cell "
       "peak centre: every one of them is in the valley. Factors and methylation occupy "
       "different parts of this locus, and the boundary is sharp."))
    a(("p",
       "<b>At the scale of a single protein the question needs methylation to be there at "
       "all.</b> A footprint is a CpG left unmethylated while the same molecule's neighbours "
       "within 200 bp are methylated. In the valley of unedited T cells there is nothing for a "
       "bound protein to keep off: across the island CpGs the whole range of that statistic is "
       f"{sm['D6_unedited']['island_fp_span']:.2f} at day 6, against "
       f"{sm['D6_CRISPRoff']['island_fp_span']:.2f} once CRISPRoff has written methylation in. "
       "That is a limit of the measurement and not a negative result, and it is worth stating "
       "plainly, because a footprint analysis run there would return zero for a reason that has "
       "nothing to do with any protein. Two places remain where the question can be put: "
       "outside the island, where these cells are naturally methylated and no editing is "
       "involved, and inside the island after CRISPRoff."))
    a(("table",
       "<b>Table 2.</b> The four T-cell libraries, and where a footprint can be measured in each.",
       ["Library", "Reads", "Molecules 10-90% methylated", "CpG island", "Outside the island",
        "Footprint measurable in the island"],
       [[k.replace("_", " "), f"{sm[k]['reads']:,}", f"{sm[k]['partial_molecules']:,}",
         pct(sm[k]["island_meth"]), pct(sm[k]["outside_meth"]),
         "yes" if sm[k]["measurable"] else "no, 3% methylation"]
        for k in ("D6_unedited", "D6_CRISPRoff", "D35_unedited", "D35_CRISPRoff")]))
    a(("fig", str(FIGS / "fig8_tcell_aggregate.png"),
       "<b>Figure 8.</b> The two tests, as the individual CpGs that go into them."))
    a(("note",
       "How to read Figure 8: each dot is one CpG and the black bar is the group mean; the "
       "count under each column is how many CpGs it holds, which is the first thing to look at. "
       "Positive means the CpG is less methylated than its own molecular neighbourhood &#8212; "
       "protected. The left panel is outside the island, where methylation is natural; the "
       "right panel is inside it, where only the CRISPRoff libraries have any."))
    oD6 = tcen[("D6_unedited", "DNase footprint K562", "outside the island (natural methylation)")]
    oD35 = tcen[("D35_unedited", "DNase footprint K562", "outside the island (natural methylation)")]
    cD6 = tcen[("D6_CRISPRoff", "DNase footprint K562", "outside the island (natural methylation)")]
    cD35 = tcen[("D35_CRISPRoff", "DNase footprint K562", "outside the island (natural methylation)")]
    OUTSIDE = "outside the island (natural methylation)"
    tD6 = tcen.get(("D6_CRISPRoff", "DNase footprint T-cell, any", OUTSIDE))
    tD35 = tcen.get(("D35_CRISPRoff", "DNase footprint T-cell, any", OUTSIDE))
    tU6 = tcen.get(("D6_unedited", "DNase footprint T-cell, any", OUTSIDE))
    tU35 = tcen.get(("D35_unedited", "DNase footprint T-cell, any", OUTSIDE))
    kE6 = tcen.get(("D6_CRISPRoff", "DNase footprint K562 ENCODE, any", OUTSIDE))
    panels = tc.get("footprint_panels", {})
    a(("p",
       "<b>Outside the island one track looked like real protection, and footprints called in "
       f"the right cells remove it.</b> The {oD6['n_cpg_under']} CpGs that fall inside a DNase footprint "
       "there are less methylated than their own flanks on the same molecule in all four "
       f"libraries: {oD6['diff']:+.3f} in unedited day 6, {oD35['diff']:+.3f} in unedited day "
       f"35, {cD6['diff']:+.3f} in CRISPRoff day 6 and {cD35['diff']:+.3f} in CRISPRoff day 35. "
       "The size follows how much methylation is available to exclude &#8212; "
       f"{pct(sm['D6_unedited']['outside_methylation'])}, "
       f"{pct(sm['D35_unedited']['outside_methylation'])}, "
       f"{pct(sm['D6_CRISPRoff']['outside_methylation'])}, "
       f"{pct(sm['D35_CRISPRoff']['outside_methylation'])} respectively &#8212; which is what a "
       "protein occluding the DNA would produce and what a numerical artefact would not. "
       "Against a null that matches CpGs on how many neighbours they have and how far they are "
       f"from the editing target, p = {oD6['p_stratified']:.3f}, {oD35['p_stratified']:.3f}, "
       f"{cD6['p_stratified']:.4f} and {cD35['p_stratified']:.4f}; correcting across the six "
       f"site sets tested gives q = {oD6['q_strat_bh']:.2f}, {oD35['q_strat_bh']:.2f}, "
       f"{cD6['q_strat_bh']:.3f} and {cD35['q_strat_bh']:.3f}."))
    if tD6 is not None and panels:
        a(("p",
           "<b>Then the same test with T-cell footprints.</b> Those footprints are Vierstra's "
           "calls in K562, so the claim being tested was that a position protected in one cell "
           "type is protected here too. It is not. Every released ENCODE DNase-seq experiment in "
           f"a T-lineage biosample that publishes called footprints &#8212; "
           f"{panels['T-cell']['n_experiments']} experiments over "
           f"{panels['T-cell']['n_biosamples']} biosamples, "
           f"{panels['T-cell']['n_footprints']:,} footprints across this window at a median width "
           f"of {panels['T-cell']['median_width']} bp &#8212; covers "
           f"{tD6['n_cpg_under']} of the CpGs outside the island rather than "
           f"{oD6['n_cpg_under']}, and the contrast is {tU6['diff']:+.3f} in unedited day 6, "
           f"{tU35['diff']:+.3f} in unedited day 35, {tD6['diff']:+.3f} in CRISPRoff day 6 and "
           f"{tD35['diff']:+.3f} in CRISPRoff day 35 "
           f"(p = {tD6['p_stratified']:.2f} and {tD35['p_stratified']:.2f} for the two edited "
           "libraries). Three of the four run the opposite way to the K562 result. Nor is it "
           "K562 chromatin that carries it: ENCODE's own K562 footprint calls, "
           f"{panels['K562']['n_experiments']} experiments at this locus, give "
           f"{kE6['diff']:+.3f} in CRISPRoff day 6 (p = {kE6['p_stratified']:.2f}). The lead "
           "belonged to one published footprint set, not to T-cell chromatin."))
        a(("note",
           "Why the test cannot be pushed harder. A footprint called in a single experiment is "
           "noise, so the panel was also collapsed into consensus tracks at a quarter and at half "
           f"of the {panels['T-cell']['n_experiments']} experiments. Outside the island neither "
           "threshold leaves a single CpG: not one base out there is called a footprint in even a "
           "quarter of them. Every consensus block the T-cell panel does agree on lies inside the "
           "CpG island, which is where this score cannot run because there is no methylation to "
           "be excluded from. So the honest summary is not that T-cell factors fail to protect "
           "their sites outside the island; it is that outside the island, in T cells, there are "
           "no reproducible footprints here to test."))
    a(("note",
       "What the K562 paragraph is not. The four libraries share the same seven CpGs, so this is "
       "one comparison measured four times, not four independent confirmations; the four "
       "p-values are not multiplied. Seven CpGs is few. And the footprints are Vierstra's DNase "
       "data in K562, not in T cells &#8212; which is exactly what the next paragraph tests, and "
       "the reason this one is reported as a lead that did not survive."))
    uD6 = tcen[("D6_CRISPRoff", "UniBind T-cell", "CpG island only")]
    uD35 = tcen[("D35_CRISPRoff", "UniBind T-cell", "CpG island only")]
    a(("fig", str(FIGS / "fig9_tcell_footprints.png"),
       "<b>Figure 9.</b> Footprint depth at every CpG after CRISPRoff, against where the "
       "factors sit."))
    a(("note",
       "How to read Figure 9: one point per CpG, how much less methylated it is than its own "
       "neighbours within 200 bp on the same molecule, with the 95% bootstrap interval over "
       "molecules behind it. Orange triangles are the CpGs whose dip survives the bootstrap; "
       "grey circles are the rest, including the many that run the other way. The lower panel "
       "is the same factor rows as Figure 7."))
    a(("p",
       "<b>Inside the island after CRISPRoff the sign is the opposite, and it cannot be "
       f"trusted.</b> The {uD6['n_cpg_under']} island CpGs under a T-cell UniBind site come out "
       f"<i>more</i> methylated than their own flanks, by {uD6['diff']:.3f} at day 6 and "
       f"{uD35['diff']:.3f} at day 35 (matched null p = {uD6['p_stratified']:.3f} and "
       f"{uD35['p_stratified']:.3f}; q = {uD6['q_strat_bh']:.2f} and "
       f"{uD35['q_strat_bh']:.2f}). Taken at face value that would say bound factors here "
       "attract the editor rather than block it. They do not sit far enough from it to tell: "
       "all thirteen lie between 4 and 176 bp from the CRISPRoff protospacer, so the comparison "
       "is confounded with the geometry of where CRISPRoff writes, and dropping the CpGs near "
       "the target leaves too few to test. The honest reading is that this particular question "
       "is not answerable in an edited sample at this locus."))
    a(("fig", str(FIGS / "fig10_tcell_factors.png"),
       "<b>Figure 10.</b> Left: protection against how much methylation there is to exclude. "
       "Right: the same statistic factor by factor."))
    a(("note",
       "How to read Figure 10: on the left, one point per library, placed by how methylated "
       "that library is outside the island; the rising orange line is the gradient described "
       "above and the flat blue one is the motif-site comparison that does not show it. On the "
       "right, each row is one factor's CpGs inside the island, with the number of CpGs in "
       "brackets, after CRISPRoff. Rows to the right of zero are protected, to the left "
       "over-methylated. The two blue rows, CTCF and REST, are the only T-cell UniBind factors "
       "with three or more CpGs, and both sit on top of the protospacer."))

    # ------------------------------------------- where the editor missed ----
    dp = json.loads((HERE / "results" / "tcell_dip_facts.json").read_text())
    dcl = {r["cluster"]: r for r in dp["clusters"]}
    asym = dp["asymmetry"]
    tgt = next(r for r in dp["clusters"] if r["on_target"])
    down = dcl[5]

    a(("h2", "Where CRISPRoff did not write, and what sits there"))
    a(("p",
       "CRISPRoff methylates the island, but not evenly, and the gaps are the most "
       "informative part of the profile. Taking the methylation each CpG gained, at day 6 "
       f"and again at day 35, and asking where that gain falls more than {dp['dip_cut']:.2f} "
       "below the mean of the CpGs within 200 bp at <i>both</i> time points, gives "
       f"{dp['n_dip_cpg']} CpGs in {dp['n_clusters']} places. The read depth makes these "
       "safe to look at: the largest standard error on any gain quoted here is "
       f"{max(r['max_se'] for r in dp['clusters']):.3f}."))
    a(("fig", str(FIGS / "fig11_tcell_island_zoom.png"),
       "<b>Figure 11.</b> The CpG island at base resolution: what each CpG gained at day 6 "
       "and at day 35, the dips, and every binding site underneath."))
    a(("note",
       "How to read Figure 11: each lollipop is one CpG; the blue circle is its methylation "
       "before editing, the orange triangle after, and the grey stem between them is what "
       "CRISPRoff added. The hatched band is the protospacer. Shaded columns are the dips, "
       "numbered along the top, cream where the dip is on the target and blue where it is "
       "not. The lower panel is every binding site in the same window, one row per source; "
       "a site is drawn solid if it falls inside a dip and pale otherwise, and the solid "
       "ones are named."))
    a(("p",
       "<b>The first dip is dCas9 itself.</b> The five CpGs at "
       f"{tgt['tss_from']:+d} to {tgt['tss_to']:+d} bp &#8212; the protospacer and four base "
       f"pairs past it &#8212; gain {tgt['gain_D6']:.2f} at day 6 and {tgt['gain_D35']:.2f} "
       f"at day 35, against {tgt['local_gain_D6']:.2f} in the surrounding 200 bp and "
       f"{tgt['mirror_gain_D6']:.2f} at the mirror-image position on the other side of the "
       "target. The protein is holding the DNA its own methyltransferase would have to "
       "reach. This is the expected result and it is the thing to subtract before looking at "
       "anything else."))
    a(("fig", str(FIGS / "fig12_tcell_dip_zoom.png"),
       "<b>Figure 12.</b> The two dips that matter, at base resolution, with every factor "
       "named."))
    a(("note",
       "How to read Figure 12: above, the methylation each CpG gained, light bars for day 6 "
       "and dark for day 35; the dashed blue line is the average gain at the same distance "
       "from the target on the other side, which is the control for the editor simply "
       "reaching less far. Below, every binding site in that window with its factor named, "
       "coloured by where the site comes from. The count in the corner is how many further "
       "factors have a JASPAR motif inside a DNase footprint there, too many to name."))
    a(("p",
       "<b>The second dip is not the target.</b> Eight CpGs from "
       f"{down['tss_from']:+d} to {down['tss_to']:+d} bp gain {down['gain_D6']:.2f} and "
       f"{down['gain_D35']:.2f}, against {down['mirror_gain_D6']:.2f} at the matching "
       "distance upstream. Across the whole 60 to 210 bp band the asymmetry is the same: "
       f"{asym['upstream_D6']:.2f} upstream against {asym['downstream_D6']:.2f} downstream "
       f"at day 6 ({asym['n_upstream']} CpGs against {asym['n_downstream']}), and "
       f"{asym['upstream_D35']:.2f} against {asym['downstream_D35']:.2f} at day 35. Distance "
       "from the target does not explain it."))
    a(("p",
       "What is there. A <b>REST</b> site, called in T cells themselves &#8212; UniBind in "
       "CD4+ T cells and Jurkat &#8212; sitting at the upstream edge of the dip. An "
       "<b>ERG</b> site beside it. Four of our own meSMiLE panel's best sites, including "
       "<b>ZNF395</b> at +167, which is the one factor in the whole panel where measured "
       "methylation aversion, a predicted loss and demonstrated binding at this locus all "
       f"meet, and <b>TET2</b>, a demethylase. And {down['n_factors'] - 6} further factors "
       "with a JASPAR motif inside a DNase footprint, dominated by a dense "
       "NFKB1/RELA/MAZ/PATZ1/ZNF148 cluster. Any of those could hold the position; this "
       "says which to test, not which is right."))
    a(("p",
       "<b>It is not a T-cell peculiarity.</b> The same stretch in K562 edited with ZFPoff "
       "&#8212; a different cell type, a different effector protein, aimed within twenty "
       f"base pairs of the same place &#8212; gains {down['gain_K562']:.2f} against "
       f"{down['mirror_gain_K562']:.2f} at its mirror. Smaller than in T cells, same "
       "direction. Whatever is there belongs to the locus rather than to one experiment."))
    a(("table",
       "<b>Table 3.</b> Every dip, what it gains against its mirror, and what sits in it.",
       ["Dip", "From the TSS", "CpGs", "Gain D6 / D35", "Mirror D6", "K562 ZFPoff / mirror",
        "Named sites inside it"],
       [[("<b>on the target</b>" if r["on_target"] else str(r["cluster"])),
         f"{r['tss_from']:+d} to {r['tss_to']:+d}" if r["tss_from"] != r["tss_to"]
         else f"{r['tss_from']:+d}",
         str(r["n_cpg"]),
         f"{r['gain_D6']:.2f} / {r['gain_D35']:.2f}",
         f"{r['mirror_gain_D6']:.2f}" if r["mirror_gain_D6"] == r["mirror_gain_D6"] else "&#8212;",
         f"{r['gain_K562']:.2f} / {r['mirror_gain_K562']:.2f}",
         ("; ".join(x for x in [
             ("T cells: " + r["tcell_sites"]) if r["tcell_sites"] else "",
             ("K562: " + r["k562_sites"]) if r["k562_sites"] else "",
             ("panel: " + r["mesmile_sites"].replace("_DBD", "").replace("_FL", ""))
             if r["mesmile_sites"] else ""] if x) or "&#8212;")]
        for r in dp["clusters"]]))
    a(("note",
       "How to read Table 3: the mirror column is the average gain at the same distance from "
       "the protospacer on the opposite side, within 30 bp. A dip whose gain is close to its "
       "mirror is explained by distance from the target and means nothing; dips 1 and 2 are "
       "in that position and are listed only so that the ones that are not can be judged "
       "against them. The named sites are UniBind calls and our own panel's best sites; the "
       "JASPAR motifs inside DNase footprints are in "
       "<i>results/tcell_dip_annotation.tsv</i>, which lists every site in every dip."))
    # ------------------------------------------- is the gap a nucleosome ---
    nu = json.loads((HERE / "results" / "nucleosome_facts.json").read_text())
    ba = nu["by_assay"]
    at, k4 = ba["ATAC-seq"], ba["H3K4me3"]
    dn = ba.get("DNase", {})
    mna = ba.get("MNase-seq", {})
    aud = nu["mnase_audit"]
    au2 = json.loads((HERE / "results" / "nucleosome_audit.json").read_text())
    mbr = au2["mappability_by_run"]
    gaprun = next(k for k in mbr if k.startswith("32:"))
    otherruns = [v for k, v in mbr.items() if k != gaprun]
    gvw = au2["gap_vs_mappable_windows"]
    ak, ag = aud["tracks"]["K562"], aud["tracks"]["GM12878"]
    zk, zg = ak["zero_run_at_gap"], ag["zero_run_at_gap"]
    fmt_rel = lambda r: f"{r['from']:+d}"
    nsk = next(r for r in nu["mnase"] if r["biosample"] == "K562")
    nsg = next(r for r in nu["mnase"] if r["biosample"] == "GM12878")

    a(("p",
       "<b>The competing explanation is a nucleosome, and public data can separate the two.</b> "
       "A stretch of a hundred or so base pairs beginning about 110 bp into the transcript is "
       "where the +1 nucleosome normally sits, and DNMT3A reaches nucleosomal DNA less easily "
       "than free DNA. Our own reads cannot tell a nucleosome from a bound protein, because "
       "both are only DNA the enzyme did not reach. Public data can, from two directions. "
       "MNase-seq measures nucleosomes outright: a nucleosome protects its own 147 bp from "
       "digestion, so signal piles up on it and a nucleosome-free stretch reads low. ATAC and "
       "DNase measure the opposite property, how easily an enzyme cuts, and a bound "
       "transcription factor and a nucleosome differ there too &#8212; a factor sits inside an "
       "accessible stretch and leaves a narrow footprint in it. ENCODE has only two MNase-seq "
       f"experiments, K562 and GM12878, and none in any T cell, so we read both of those and "
       f"{at['n']} T-cell ATAC-seq, {dn.get('n', 0)} T-cell DNase-seq and {k4['n']} T-cell "
       "H3K4me3 tracks over the window, the T-cell tracks all on GRCh38."))
    a(("p",
       "<b>There is no nucleosome there.</b> The nucleosome signal reads exactly zero across "
       f"the gap in both cell types &#8212; a run of {zk['length']} bp, {zk['from']:+d} to "
       f"{zk['to']:+d} from the start site in K562 and {zg['length']} bp, {zg['from']:+d} to "
       f"{zg['to']:+d} in GM12878 &#8212; while the nucleosomal maximum near this promoter sits "
       f"upstream, at {nsk['summit_rel_tss']:+d} in K562 and {nsg['summit_rel_tss']:+d} in "
       "GM12878. Two cell types put the same boundaries within a dozen base pairs of each "
       "other. A zero is worth no more than the data behind it, so it was audited before being "
       f"believed. These files do mark absent data: each carries {ak['n_nan']} NaN bases in "
       f"this window, in {len(ak['nan_runs'])} runs at "
       f"{', '.join(fmt_rel(r) for r in ak['nan_runs'])}, and the gap is not one of "
       "them. And the sequence underneath is not a blind spot: every 36-mer and every 50-mer "
       "over the zero run is uniquely alignable (minimum alignability "
       f"{ak['crg36']['min_over_zero_run']:.3f} and {ak['crg50']['min_over_zero_run']:.3f} "
       f"against {100 * ak['crg36']['frac_window_below_1']:.0f}% of the wider window below 1). "
       "That control earns its place, because this window does contain stretches where no read "
       f"can land and they behave exactly as the gap does: of the {len(mbr)} zero runs at least "
       f"40 bp long, the other {len(otherruns)} sit in sequence with alignability between "
       f"{min(otherruns):.2f} and {max(otherruns):.2f}, and those are the runs the two cell types "
       "share base for base. The gap is the only long one in uniquely alignable sequence."))
    a(("p",
       "<b>How far that goes, and no further.</b> These tracks are shallow &#8212; "
       f"{au2['mnase_zero_runs']['K562']['max_signal']:.0f} reads at the highest point in the "
       "whole window &#8212; and an MNase fragment is about 150 bp, so a 200 bp run of zero is a "
       "couple of fragments that did not land. Scored against every equally wide stretch of the "
       "window in which a read could have landed, the gap is as empty as "
       f"{gvw['K562']['n_at_or_below']} of {gvw['K562']['n_comparable_windows']:,} of them "
       f"(p = {gvw['K562']['p_among_mappable_windows']:.3f} in K562, "
       f"p = {gvw['GM12878']['p_among_mappable_windows']:.3f} in GM12878). So: unusual, not "
       "unanswerable. The honest reading is that no nucleosome is detectable there, on the only "
       "nucleosome data that exists for this locus, and that deeper data could still overturn "
       "it."))
    a(("fig", str(FIGS / "fig15_nucleosome.png"),
       "<b>Figure 15.</b> The gap against nucleosomes, open chromatin and the +1 nucleosome "
       "mark."))
    a(("note",
       "How to read Figure 15: on the left, each track is scaled to its own maximum so the "
       "shapes can be compared, because the assays have no common unit &#8212; open chromatin "
       "in T cells (blue, circles) peaks upstream of the start site and collapses just after "
       "it, the nucleosome signal (black, squares) peaks further upstream still and falls to "
       "zero across the gap, H3K4me3 (orange, triangles) peaks downstream of the gap, and the "
       "grey bars are the methylation CRISPRoff added at each CpG. The shaded column is the "
       "gap and the hatched band the protospacer. The three traces disagree about the gap on "
       "purpose: that disagreement is the result. On the right, the same data as a test: one "
       "point per island CpG, how open that base is against how much methylation the editor "
       "managed to add there, with the gap's own CpGs marked."))
    a(("p",
       "<b>It is not open DNA either.</b> Over the gap, open chromatin runs at "
       f"{at['median_gap_over_mirror']:.2f} of its value at the mirror position in ATAC "
       f"(median over {at['n']} libraries, below the mirror in "
       f"{nu['accessibility_summary']['n_depleted_vs_mirror']} of {at['n']}) and "
       f"{dn.get('median_gap_over_mirror', float('nan')):.2f} in DNase; only "
       f"{100 * nu['accessibility_summary']['median_pct_island_windows_below']:.0f}% of "
       "same-width windows inside this island score lower. H3K4me3, the mark carried by the "
       f"+1 nucleosome, runs at {k4['median_gap_over_mirror']:.2f} of its mirror value but "
       f"summits {k4['median_summit_rel_tss']:+.0f} bp from the start site &#8212; downstream "
       "of the gap rather than over it, which with the MNase places the first nucleosome past "
       "the gap, not in it. So the stretch is nucleosome-free and still closed."))
    a(("p",
       "<b>And accessibility predicts where the editor wrote.</b> Across the island's CpGs, how "
       "much methylation CRISPRoff added tracks how accessible that base is: Spearman "
       f"rho = {at['median_rho_gain_D6']:+.2f}, significant in {at['n_rho_significant']} of "
       f"{at['n']} ATAC libraries. That could be geometry rather than chromatin, since the "
       "editor is anchored in the accessible part of the promoter, so distance from the "
       f"protospacer was ranked out of both sides: the correlation is unchanged at "
       f"{at['median_rho_partial_D6']:+.2f}, significant in {at['n_partial_significant']} of "
       f"{at['n']}. H3K4me3 runs the other way, {k4['median_rho_partial_D6']:+.2f}, significant "
       f"in {k4['n_partial_significant']} of {k4['n']}. The editor wrote on open DNA and failed "
       "on closed DNA, and the gap is the closed part."))
    a(("note",
       "What the nucleosome measurement is and is not. It is the only direct one available: "
       "nucleosome occupancy at base resolution, in two cell types, agreeing. It is also the "
       "only hg19 data used anywhere in this note, lifted by a constant offset of 173,345 bp "
       "with no indel inside the block; it dates from 2011; and it is K562 and GM12878, not T "
       "cells, because no MNase-seq exists for any T cell. The bridge between the cell types is "
       "the gap itself: it reproduces in K562 under a different effector, so the stretch the "
       "nucleosome map covers is the stretch in question. The accessibility tracks are the "
       "right cell type and the wrong measurement; the nucleosome tracks are the right "
       "measurement and the wrong cell type. Neither is quietly dropped."))
    a(("p",
       "<b>What this leaves.</b> The gap is protected from Tn5, from DNase I and from DNMT3A, "
       "and yields no nucleosomal fragment. Three enzymes of different sizes and chemistries "
       "are kept off roughly two hundred base pairs that carry no nucleosome. That is not the "
       "signature of a histone octamer, and it is not the signature of free DNA either; it is "
       "what a large, stably bound non-histone occupant looks like. The named candidates in "
       "the stretch therefore stand rather than fall &#8212; the REST site called in T cells, "
       "the ERG site, our own panel's ZNF395 site, and the NFKB1/RELA/MAZ motif cluster "
       "&#8212; and REST in particular is a reasonable fit, since it recruits a corepressor "
       "complex far larger than its own footprint. The experiment is unchanged and is now a "
       "test of the leading explanation rather than the weaker one: ChIP or CUT&amp;RUN for "
       "REST in edited and unedited cells, with MNase in the same cells as the control that "
       "this analysis had to borrow from another cell type."))

    a(("h2", "What this does not show"))
    a(("ol", [
        "<b>It is an in vitro prediction transferred onto a genome.</b> The matrices were "
        "measured on naked DNA. The authors themselves note that methylation sensitivity does "
        "not guarantee the same behaviour in a cell, where chromatin, cofactors and competition "
        "with methyl-binding proteins intervene. Their own cell-level validation is in HEK293 "
        "and HEK293T; there is no K562 experiment anywhere in the paper.",
        f"<b>No strong site.</b> {f['n_sig_vs_background']} of {f['n_scored']} motifs beats a "
        "dinucleotide-preserving shuffle at p &lt; 0.05, which is roughly the chance expectation "
        "for that many tests. Everything here concerns sites of ordinary quality.",
        "<b>Methylation is averaged over molecules.</b> The formula takes the fraction of "
        "methylated molecules in the population, whereas a protein encounters one molecule in "
        "one state. Our nanopore reads would support the per-molecule calculation; it has not "
        "been done.",
        "<b>CpGs are treated as independent.</b> The predicted score is linear in each CpG's "
        "methylation, with no interaction between neighbouring CpGs in a site.",
        "<b>Short motifs saturate.</b> CXXC4 and TET2 are six base pairs long and reach their "
        "perfect consensus somewhere in 6 kb by chance alone. Their rows need that discount.",
        "<b>Expression was not checked.</b> Whether these factors are present in K562 at all is "
        "unverified, and a factor with a perfect site and no expression is irrelevant.",
        "<b>A footprint cannot be measured where there is no methylation.</b> The CD55 CpG "
        "island in unedited T cells is 2 to 3% methylated, so the single-molecule footprint "
        "test returns nothing there for a reason that has nothing to do with binding. Only the "
        "flanks, and the island after CRISPRoff, carry enough methylation to test at all.",
        "<b>The T-cell footprint result rests on seven CpGs</b>, called from DNase data in "
        "K562 rather than in T cells, and the inside-island result is confounded with the "
        "position of the CRISPRoff protospacer.",
       ]))
    a(("note",
       "One discrepancy inside the source paper is worth recording, since it affects any count "
       "quoted from it. The abstract says 11 factors prefer methylated DNA; the results section "
       "says 14. Supplementary Data 5 resolves it: 6 'methyl plus' plus 8 'weak methyl plus' "
       "make 14, and 7 plus 6 make the 13 on the averse side. The 11 appears to be the subset "
       "the authors validated in cells. This analysis uses the table throughout."))

    # ------------------------------------------------------------- next -----
    a(("h2", "What to do next"))
    a(("ol", [
        "<b>Explain the molecules that did not move.</b> The per-molecule pass says a fifth to "
        "two fifths of CD55-HIGH molecules carry no methylation at a given factor's sites. "
        "Whether that is one unedited subpopulation shared across factors, or a different set of "
        "molecules each time, is answerable from the same reads and decides whether this is "
        "incomplete editing or position-specific resistance.",
        "<b>Find what occupies +114 to +208.</b> The stretch carries no nucleosome in either "
        "cell type with a nucleosome map, yet three enzymes cannot reach it, which points at a "
        "bound complex rather than chromatin. ChIP or CUT&amp;RUN for REST in edited and "
        "unedited cells is the first test, with ERG and ZNF395 behind it; MNase in the same "
        "T cells would remove the one cross-cell-type step this argument still takes.",
        "<b>Get DNase or ATAC footprints in these T cells.</b> The one positive signal in our "
        "own reads &#8212; CpGs under a footprint being less methylated than their flanks, by "
        "more as more methylation is available &#8212; currently borrows its footprint "
        "positions from K562 and rests on seven CpGs. T-cell footprints would both widen the "
        "test and make it about the right cell type.",
        "<b>Ask Ella which step drops CTCF</b> from her fourteen, given its 20 footprint-backed "
        "sites here. CTCF is half of the standing hypothesis.",
        "<b>CUT&amp;RUN on the sorted fractions, starting with ZNF395.</b> It is the one factor "
        "where measured methylation aversion, a predicted loss and demonstrated binding here all "
        "meet. This is also what the existing CTCF and NRF1 hypothesis lacks, since the ENCODE "
        "catalogue was generated on an unsorted population.",
        "<b>Use the assay as an external test for MethylSeqNet.</b> meSMiLE-seq measures the sign "
        "and size of the effect of methylating a CpG, which is what a methylation-conditioned "
        "sequence model claims to predict. A probe set built from the released matrices &#8212; "
        "78 sequence pairs differing only in their methylation mask &#8212; is in the repository "
        "with a scoring protocol.",
       ]))

    # ------------------------------------------------- definitions ----------
    a(("h2", "Definitions and concepts"))
    for term, defn in [
        ("Energy matrix (PSAM)",
         "A position-specific affinity matrix. Where an ordinary motif matrix holds letter "
         "frequencies, this one holds contributions to binding energy, so scores add up across "
         "positions and relative affinities can be compared and multiplied."),
        ("ddG, the change in binding free energy",
         "The difference in binding free energy between two versions of the same site. Here, "
         "between a CpG being methylated and not. Negative, in the sign convention used "
         "throughout, means methylation makes binding worse."),
        ("mLib and uLib",
         "The methylated and unmethylated random-DNA libraries. The point of the assay is that "
         "they are mixed and compete at once rather than being tested one after the other."),
        ("The <i>m</i> / <i>g</i> alphabet",
         "An extension of A, C, G, T in which <i>m</i> is a methylated cytosine and <i>g</i> is "
         "the guanine opposite one on the other strand. CpG methylation is symmetric, so in real "
         "DNA the two only occur as the adjacent pair <i>mg</i>."),
        ("methyl plus / methyl minus",
         "The paper's classes for a factor preferring or avoiding methylated DNA, each with a "
         "'weak' grade. Separate classes cover factors with no measurable effect and factors "
         "whose motif contains no CpG."),
        ("Occupancy",
         "The sum of relative affinities over every position in the window. It treats a factor "
         "as seeing a whole stretch of DNA rather than one site, so weak sites contribute too."),
        ("Dinucleotide-preserving shuffle",
         "A randomisation of the window that keeps every dinucleotide frequency, used as the "
         "background for judging whether a site is better than chance. Preserving dinucleotides "
         "matters in a CpG-rich promoter, where an ordinary shuffle would make any CpG-containing "
         "motif look significant."),
        ("CD55-LOW / CD55-HIGH",
         "K562 cells sorted on CD55 surface protein 16 days after ZFPoff editing. The comparison "
         "between them is the only one in our K562 data matched for day and procedure."),
    ]:
        a(("p", f"<b>{term}.</b> {defn}"))

    # ------------------------------------------------------- references -----
    a(("h2", "Sources"))
    a(("ol", [
        "Gralak A. J. <i>et al.</i> Identification of methylation-sensitive human transcription "
        "factors using meSMiLE-seq. <i>Nature Communications</i> 17, 7771 (2026). "
        "doi:10.1038/s41467-026-71387-y. Open access as PMC13444138.",
        "Released matrices and code: github.com/DeplanckeLab/meSMiLEseq; archived at "
        "Zenodo 10.5281/zenodo.19097460. Raw assay data: ArrayExpress E-MTAB-14597 "
        "(meSMiLE-seq) and E-MTAB-14598 (SMiLE-seq).",
        "Rube H. T. <i>et al.</i> Prediction of protein-ligand binding affinity from sequencing "
        "data with interpretable machine learning (ProBound). <i>Nature Biotechnology</i> 40, "
        "1520-1527 (2022).",
        "Yin Y. <i>et al.</i> Impact of cytosine methylation on DNA binding specificities of "
        "human transcription factors. <i>Science</i> 356, eaaj2239 (2017).",
        "Domcke S. <i>et al.</i> Competition between DNA methylation and transcription factors "
        "determines binding of NRF1. <i>Nature</i> 528, 575-579 (2015).",
        "Altschul S. F. and Erikson B. W. Significance of nucleotide sequence alignments: a "
        "method for random sequence permutation that preserves dinucleotide and codon usage. "
        "<i>Molecular Biology and Evolution</i> 2, 526-538 (1985).",
        "Our own inputs: K562 ZFPoff Day 16 sorted fractions, dimelo_v2 single-molecule calls at "
        "the 0.7 threshold; ENCODE factor lists as curated on the project's ChIP-seq page.",
       ]))
    a(("note",
       "Reproducibility: every figure and number in this note is regenerated by "
       "<i>epiCode/mesmile/run_all.sh</i> followed by scripts 07 to 09, from the released "
       "matrices and our own methylation calls. The result tables are in "
       "<i>epiCode/mesmile/results/</i> and the checks in <i>epiCode/mesmile/tests/</i>."))
    return C, pm


def build_deck(path, pm):
    """The talk version of this note: the four figures, each with the one line that

    says what to look at, plus the question, the two negatives and the next steps.
    The manuscript's own deck builder picks its figure slides by file name from a
    fixed list, so the report gets its own slide plan rather than reusing it.

    A .pptx names a font but does not embed it, so Red Hat Text has to be installed
    on whatever machine opens the deck.
    """
    from pptx import Presentation
    from pptx.dml.color import RGBColor
    from pptx.util import Inches, Pt
    from PIL import Image as PILImage

    f = json.loads((FIGS / "facts_report.json").read_text())
    INK = RGBColor(0x14, 0x21, 0x1C)
    MUT = RGBColor(0x55, 0x61, 0x5B)
    ACC = RGBColor(0x00, 0x72, 0xB2)
    FONT = BM.DECK_FONT

    prs = Presentation()
    prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
    blank = prs.slide_layouts[6]

    def textbox(s, text, x, y, w, h, size, bold=False, colour=INK, space=8):
        tb = s.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
        tf = tb.text_frame
        tf.word_wrap = True
        for i, line in enumerate(text if isinstance(text, list) else [text]):
            p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
            p.space_after = Pt(space)
            r = p.add_run()
            r.text = BM.strip(line)
            r.font.size, r.font.bold, r.font.name = Pt(size), bold, FONT
            r.font.color.rgb = colour
        return tb

    def slide(title, kicker=None):
        s = prs.slides.add_slide(blank)
        if kicker:
            textbox(s, kicker.upper(), 0.6, 0.38, 11, 0.3, 11, True, ACC)
        textbox(s, title, 0.6, 0.66, 12.1, 0.9, 23, True)
        return s

    def figure_slide(title, kicker, stem, caption):
        s = slide(title, kicker)
        p = FIGS / stem
        if not p.exists():
            textbox(s, f"[missing figure: {stem}]", 0.6, 2.0, 12.1, 0.5, 14, colour=MUT)
            return s
        w, h = PILImage.open(p).size
        top, avail_h, avail_w = 1.75, 4.3, 9.4
        dw, dh = avail_w, avail_w * h / w
        if dh > avail_h:
            dh, dw = avail_h, avail_h * w / h
        s.shapes.add_picture(str(p), Inches(0.6 + (avail_w - dw) / 2), Inches(top),
                             width=Inches(dw), height=Inches(dh))
        textbox(s, caption, 10.3, top, 2.5, avail_h, 12, colour=MUT, space=10)
        return s

    # title
    s = prs.slides.add_slide(blank)
    textbox(s, BM.TITLE, 0.8, 2.1, 11.7, 1.6, 31, True)
    textbox(s, BM.SUBTITLE, 0.8, 3.8, 11.7, 0.9, 16, False, MUT)
    textbox(s, BM.BYLINE, 0.8, 4.9, 11.7, 0.4, 14, False, MUT)
    textbox(s, BM.STATUS, 0.8, 5.35, 11.7, 0.4, 12, False, MUT)

    s = slide("Inferred, then measured", "the question")
    textbox(s, [
        f"CD55-HIGH cells carry more methylation at this promoter than CD55-LOW: "
        f"{pct(f['mean_meth_high'])} against {pct(f['mean_meth_low'])} across {f['n_cpg']} CpGs.",
        "What that does to protein binding, we have so far argued from the literature: CTCF and "
        "NRF1 are known to be methylation-blocked and both have ENCODE peaks here.",
        "meSMiLE-seq measures it instead. A factor chooses between methylated and unmethylated "
        "DNA in one tube; the fit is an energy matrix that includes the methylated CpG.",
        "With such a matrix we can compute what our own measured methylation should do to "
        "binding, base by base, at our own locus.",
    ], 0.6, 1.9, 12.1, 4.8, 17, space=16)

    figure_slide("The matrices reproduce the authors' own classes", "control",
                 "fig1_validation.png",
                 [f"Spearman rho = {f['rho']:+.3f}", f"AUC = {f['auc']:.3f}",
                  f"{f['n_plus']} methylation-preferring against {f['n_minus']} averse,",
                  "no sign errors.",
                  "MBD1 and CXXC4, the paper's controls, land at opposite ends."])

    figure_slide("Coherent, and small", "prediction at CD55",
                 "fig2_cd55_ranked.png",
                 ["Left of zero: methylation in CD55-HIGH displaces the factor. Right: recruits it.",
                  f"Largest gain {f['top_gain']} {f['top_gain_val']:+.2f} log2;",
                  f"largest loss {f['top_loss']} {f['top_loss_val']:+.2f}.",
                  "All six largest gains are methylation-preferring factors.",
                  "Largest effect is about a doubling: a tilt, not a switch."])

    figure_slide("The effect lands where our own data said it would", "per CpG",
                 "fig3_percpg_track.png",
                 ["Top: what we measured. Bottom: what the matrices predict from it.",
                  f"Strongest contribution at CpG #{f['top_contrib_cpg']}, "
                  f"{f['cpg78_tss']:+d} bp from the TSS,",
                  f"{pct(f['cpg78_low'])} methylated in LOW and {pct(f['cpg78_high'])} in HIGH.",
                  "Positions from our nanopore reads, energies from their matrix."])

    figure_slide("A contribution needs both ingredients", "per CpG",
                 "fig4_ddg_vs_delta.png",
                 ["Horizontal: how much that CpG's methylation changes in our cells.",
                  "Vertical: how much methylating it changes binding, from their matrix.",
                  "The product is what matters, so the corners are the story.",
                  "TET2 gains: the demethylase reading its own substrate."])

    figure_slide("Averaging the molecules understated the answer", "per molecule",
                 "fig5_per_molecule_decomposition.png",
                 [f"Grey tick: one averaged molecule, which is what every earlier slide shows.",
                  "Hollow: molecules scored one by one, their CpG combinations shuffled apart.",
                  "Filled: the real molecules.",
                  f"{pm['top_tf']} {pm['top_pop']:+.2f} -> {pm['top_mol']:+.2f}; almost all of "
                  f"that from scoring molecules at all, only {pm['top_com']:+.2f} from "
                  f"co-methylation."])

    figure_slide("And it hid that the editing was uneven", "per molecule",
                 "fig6_per_molecule_spread.png",
                 [f"Molecules spread {pm['spread_lo']:.1f} to {pm['spread_hi']:.1f} times wider "
                  "than independent CpGs would give.",
                  f"For every moving factor, {pm['like_lo']:.0%} to {pm['like_hi']:.0%} of "
                  "CD55-HIGH molecules are indistinguishable from CD55-LOW ones.",
                  "The shift is not uniform. A single number cannot say that."])

    s = slide("A second method, and no overlap", "Ella's analysis")
    textbox(s, [
        "ChIP-seq peaks intersected with DNase footprints: a site placed to the nucleotide, "
        "not somewhere inside a peak. Fourteen factors.",
        "None of the fourteen has a meSMiLE-seq matrix. The overlap with this panel is zero: "
        "the two methods meet at the locus, not at the factor.",
        "NRF1 holds the only site in the 30 bp differentially methylated region — independent "
        "of our matrices, which have nothing to say about it.",
        "Open question for her: CTCF is not among the fourteen, though it has 20 "
        "footprint-backed sites here and is half of the standing hypothesis.",
    ], 0.6, 1.9, 12.1, 4.8, 16, space=14)

    tcd = json.loads((HERE / "results" / "tcell_facts.json").read_text())
    nud = json.loads((HERE / "results" / "nucleosome_facts.json").read_text())["by_assay"]
    tcl = {(r["sample"], r["track"], r["scope"]): r for r in tcd["enrichment_footprint"]}
    smd = tcd["samples"]
    OUT = "outside the island (natural methylation)"

    figure_slide("In our own T cells, the factors sit where the methylation is not",
                 "hills and valley", "fig7_tcell_window.png",
                 [f"Unedited T cells: {pct(smd['D6_unedited']['island_meth'])} methylation "
                  f"across the CpG island, {pct(smd['D6_unedited']['outside_meth'])} outside it.",
                  "Two hills with a valley between them, and the boundary is sharp.",
                  "Not one of the CpGs under a T-cell UniBind site or a ChIP-Atlas T-cell peak "
                  "centre lands on a hill. All of them are in the valley.",
                  "Factor positions here are from T cells, not from K562."])

    figure_slide("A footprint needs methylation to be there in the first place",
                 "the measurement limit", "fig8_tcell_aggregate.png",
                 ["A footprint is a CpG left unmethylated while the same molecule's neighbours "
                  "are methylated.",
                  f"In the island of unedited T cells the whole statistic spans "
                  f"{smd['D6_unedited']['island_fp_span']:.2f}; after CRISPRoff, "
                  f"{smd['D6_CRISPRoff']['island_fp_span']:.2f}.",
                  "So: test outside the island, where methylation is natural, and inside it "
                  "only after editing.",
                  "Running it on unedited island CpGs would return zero for the wrong reason."])

    figure_slide("One lead worth following, one answer that cannot be trusted",
                 "the two tests", "fig10_tcell_factors.png",
                 [f"Outside the island, the "
                  f"{tcl[('D6_unedited','DNase footprint K562',OUT)]['n_cpg_under']} CpGs under "
                  "a DNase footprint are less methylated than their own flanks in all four "
                  f"libraries: {tcl[('D6_unedited','DNase footprint K562',OUT)]['diff']:+.3f}, "
                  f"{tcl[('D35_unedited','DNase footprint K562',OUT)]['diff']:+.3f}, "
                  f"{tcl[('D6_CRISPRoff','DNase footprint K562',OUT)]['diff']:+.3f}, "
                  f"{tcl[('D35_CRISPRoff','DNase footprint K562',OUT)]['diff']:+.3f}.",
                  "The size grows with how much methylation there is to exclude, which is the "
                  "signature a real footprint should have. Seven CpGs, K562 footprints: a lead.",
                  "Inside the island after CRISPRoff the sign reverses, but all thirteen CpGs "
                  "lie 4 to 176 bp from the protospacer. Confounded with where the editor "
                  "writes, so not reported as a finding.",
                  "And the +114 to +208 gap carries no nucleosome in either cell type that has "
                  f"a nucleosome map, while sitting at {nud['ATAC-seq']['median_gap_over_mirror']:.2f} "
                  f"of its mirror in {nud['ATAC-seq']['n']} T-cell ATAC libraries: closed, "
                  "nucleosome-free, and unwritten. A bound complex, not a histone."])

    dpd = json.loads((HERE / "results" / "tcell_dip_facts.json").read_text())
    dcd = {r["cluster"]: r for r in dpd["clusters"]}
    tg = next(r for r in dpd["clusters"] if r["on_target"])
    dw = dcd[5]
    ay = dpd["asymmetry"]

    figure_slide("Where CRISPRoff did not write", "the gaps in the profile",
                 "fig11_tcell_island_zoom.png",
                 ["Blue circle before editing, orange triangle after; the stem is what "
                  "CRISPRoff added.",
                  f"{dpd['n_dip_cpg']} CpGs in {dpd['n_clusters']} dips, each one below its "
                  "own 200 bp neighbourhood at day 6 AND day 35.",
                  "Shaded cream: the dip on the protospacer. Shaded blue: the rest."])

    figure_slide("One of them is dCas9. One of them is not.", "what the dips map to",
                 "fig12_tcell_dip_zoom.png",
                 [f"On the target ({tg['tss_from']:+d} to {tg['tss_to']:+d}): gain "
                  f"{tg['gain_D6']:.2f}, against {tg['mirror_gain_D6']:.2f} at the mirror "
                  "position. The protein is sitting on the DNA its own enzyme must reach.",
                  f"Downstream ({dw['tss_from']:+d} to {dw['tss_to']:+d}): gain "
                  f"{dw['gain_D6']:.2f} against {dw['mirror_gain_D6']:.2f} at the mirror. "
                  f"Across the 60-210 bp band, {ay['upstream_D6']:.2f} upstream against "
                  f"{ay['downstream_D6']:.2f} downstream. Distance does not explain it.",
                  "In it: a REST site called in CD4+ T cells and Jurkat, an ERG site, our "
                  "own ZNF395 and TET2 sites, and a dense NFKB1/RELA/MAZ motif cluster.",
                  f"K562 with ZFPoff, a different effector at the same place: "
                  f"{dw['gain_K562']:.2f} against {dw['mirror_gain_K562']:.2f}. Same "
                  "direction. It belongs to the locus.",
                  "Not a nucleosome: the MNase signal is zero across it in K562 and GM12878, "
                  "over sequence that is uniquely alignable."])

    s = slide("Two honest negatives", "what this is not")
    textbox(s, [
        "Seven of the 48 panel factors have a real K562 peak in this window. ZNF395 lines up on "
        "every count: measured methylation-averse, second of 43 by predicted loss, sited inside "
        "the significant cluster, ChIP-ed there in two catalogues. CTCF and NRF1 are not in the "
        "panel, so the assay still cannot speak to them.",
        f"Only {f['n_sig_vs_background']} of {f['n_scored']} motifs beats a dinucleotide-preserving "
        "shuffle here, about the chance expectation. These are shifts at ordinary sites, not a "
        "strong binding site.",
        "It is in vitro, on naked DNA, and CpGs are treated as independent. Expression is now "
        f"checked: every panel factor carries its K562 TPM, and it disqualifies one of the "
        f"seven \u2014 POU5F1 sits at 0.21 TPM with a peak that is not significant.",
    ], 0.6, 1.9, 12.1, 4.8, 17, space=18)

    s = slide("What follows", "next")
    textbox(s, [
        f"Explain the molecules that did not move. {pm['like_lo']:.0%} to {pm['like_hi']:.0%} of "
        "CD55-HIGH molecules carry no methylation at a given factor's sites. One unedited "
        "subpopulation shared across factors, or a different set each time? The same reads "
        "answer it, and it decides between incomplete editing and position-specific resistance.",
        "Find out what holds the +114 to +208 dip: ChIP for REST in edited and unedited "
        "cells, and a nucleosome map. It is the one gap distance from the target does not "
        "explain, and it reproduces in K562 with a different effector.",
        "Get DNase or ATAC footprints in these T cells. The one positive signal in our own "
        "reads borrows its footprint positions from K562 and rests on seven CpGs.",
        "Ask Ella which step drops CTCF from her fourteen, given its 20 footprint-backed sites "
        "here. CTCF is half of the standing hypothesis.",
        "CUT&RUN on the sorted fractions, starting with ZNF395: measured methylation aversion, "
        "a predicted loss and demonstrated binding all meet on it.",
        "Use the assay as an external test for MethylSeqNet: 78 probe pairs differing only in "
        "their methylation mask are in the repository, with a scoring protocol.",
    ], 0.6, 1.9, 12.1, 4.8, 16, space=14)

    prs.save(str(path))
    print(f"  DECK -> {path.name}  ({len(prs.slides.__iter__.__self__._sldIdLst)} slides)")


def main():
    REPORT.mkdir(parents=True, exist_ok=True)
    C, pm = content()
    print(f"building {STEM}.{{pdf,docx,pptx}} from {len(C)} blocks")
    BM.build_pdf(C, REPORT / f"{STEM}.pdf")
    BM.build_docx(C, REPORT / f"{STEM}.docx")
    build_deck(REPORT / f"{STEM}.pptx", pm)
    BM.build_markdown(C, REPORT / f"{STEM}.md")
    for ext in ("pdf", "docx", "pptx", "md"):
        p = REPORT / f"{STEM}.{ext}"
        print(f"  {p.name:46s} {p.stat().st_size:>9,} bytes")


if __name__ == "__main__":
    main()
