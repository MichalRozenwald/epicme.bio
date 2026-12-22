#!/usr/bin/env python3
"""The nanopore processing audit, as PDF, DOCX and PPTX.

Prose here, numbers from the facts files, figures from epiCode/analysis/figures.
One source, three files, Red Hat Text, as everything else in the project.

Run:  ~/miniconda3/envs/cd55mo/bin/python epiCode/analysis/ont_processing_report.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
DATA = HERE / "data" / "emseq_ont"
FIGS = HERE / "figures"
OUTDIR = HERE / "reports"
STEM = "ONT_PROCESSING_AND_REPLICATES"

sys.path.insert(0, str(REPO / "manuscript"))
import build_manuscript as bm  # noqa: E402

P = json.loads((DATA / "facts_ont_processing.json").read_text(encoding="utf-8"))
RR = json.loads((DATA / "facts_rep1_vs_rep2.json").read_text(encoding="utf-8"))
DT = json.loads((DATA / "facts_days_thresholds.json").read_text(encoding="utf-8"))
EL = json.loads((DATA / "facts_emseq_libraries.json").read_text(encoding="utf-8"))
RD = json.loads((DATA / "facts_replicates_deep.json").read_text(encoding="utf-8"))


def fig(name):
    return str(FIGS / name)


def content():
    B = []
    a = B.append
    st = P["steps_day35"]
    cro = st.get("d35_croff_rep1", {})
    ctl = st.get("d35_control", {})
    days = P["days_consistent"]
    tc = DT["threshold_choice"]

    a(("h1", "Reading the nanopore CD55 data"))

    a(("h2", "The rule, first"))
    a(("p", "One statistic, used everywhere, named in every figure caption and every sentence "
           "that carries a percentage:"))
    a(("task", "<b>Every aligned read over the window, a call threshold of 0.7, strands combined, "
               "and methylation counted as methylated calls divided by methylated plus canonical "
               "calls.</b> In practice that is a modkit pileup with an explicit threshold, not an "
               "estimated one, and not the stored single-molecule arrays."))
    a(("task", "The stored arrays stay, for the questions they are right for: what a single "
               "molecule looks like, how CpGs on one molecule co-vary, what fraction of molecules "
               "are silenced. Numbers taken from them are floor estimates and must be called that, "
               "and they must not be compared with another assay's percentages."))
    a(("task", "The 0.995 threshold is not an option for levels. Against EM-seq it moves the array "
               f"{tc['CRISPRoff']['filtered array 0.995']['bias_pp']:.0f} points down and the "
               f"pileup {tc['CRISPRoff']['pileup 0.995']['bias_pp']:.0f} points up, and the pileup "
               f"gets there by discarding {tc['CRISPRoff']['pileup 0.995']['calls_discarded_pct']:.0f}% "
               "of its calls. Keep it only for per-molecule work that needs conservative calls."))
    a(("task", "Report the threshold, the read set, the statistic and the depth beside every "
               "percentage. Three of those four are currently left implicit, and they move a "
               "number further than the biology does."))
    a(("p", "The rest of this document is the evidence for that rule: the pipeline rebuilt from "
           "the reads, each processing step priced, the two Day 35 libraries compared, the three "
           "timepoints put on one footing, and all of it measured against EM-seq."))

    a(("h2", "1. What the project does today"))
    a(("p", "Two pipelines are in use. The first, the one that produced every published figure, "
           "runs the aligned reads through a dimelo-based script that applies read filters "
           "(overlap with the window at least 0.9, mismatch rate at most 0.7, mapping quality at "
           "least 60, mode base quality at least 10), then drops molecules with no methylated "
           "call at all, and finally writes a matrix with one row per molecule and one column per "
           "CpG, in which 1 means a confident methylated call and everything else is missing. A "
           "percentage from that matrix counts the ones and divides by every slot, so uncovered "
           "and uncertain positions are counted as unmethylated."))
    a(("p", "The second is the pileup used in the EM-seq comparison: the same aligned reads, no "
           "read filtering, a stated call threshold, and a count of methylated against canonical "
           "calls at each CpG. The two are not two versions of one number. On the same reads at "
           f"Day 35 they read {cro.get('5 filtered + NoFullyUnmeth, 0.7, counted', float('nan')):.1f}% "
           f"and {cro.get('6 filtered + NoFullyUnmeth, 0.7, floor', float('nan')):.1f}% for "
           "CRISPRoff."))

    a(("h2", "2. The pipeline, rebuilt from the reads"))
    a(("p", "To price each step rather than argue about it, every base modification call was "
           "extracted from the aligned BAMs with its probability, and the pipeline was rebuilt "
           "from those calls: read filters applied from the project's own quality table, the "
           "unmethylated-molecule filter applied at the chosen threshold, and the two summary "
           "conventions computed side by side."))
    rebuilds = [(s, v["rebuild_check"]) for s, v in P["samples"].items() if "rebuild_check" in v]
    if rebuilds:
        a(("table", "<b>Table 1.</b> The stored arrays against the same quantity rebuilt from the "
                    "reads. Both are floor estimates over the 91 CpGs, at a 0.7 threshold.",
           ["sample", "stored array, %", "molecules", "rebuilt, %", "reads"],
           [[s, f"{rc['stored_floor_pct']:.1f}", str(rc["stored_molecules"]),
             f"{rc['rebuilt_floor_pct']:.1f}", str(rc["rebuilt_reads"])] for s, rc in rebuilds]))
        a(("p", "The rebuild lands within a couple of points of the stored arrays, which is close "
               "enough to say the steps below are the right ones. It keeps rather more reads than "
               "the stored arrays do, so one selection rule in the original pipeline is not "
               "recorded in the file names and is not reproduced here. That gap should be pinned "
               "down before the methods section is written, but it does not affect any comparison "
               "in this document, all of which use one pipeline throughout."))
        a(("fig", fig("op4_rebuild.png"),
           "<b>Figure 1.</b> Stored arrays and the rebuilt equivalents, same CpGs, same threshold, "
           "same convention."))
        a(("note", "How to read it. The two markers for each sample should sit at the same height. "
                   "Where they do not, the rebuild kept reads the original pipeline dropped."))

    a(("h2", "3. What each step costs"))
    a(("p", "Starting from every aligned read and adding one choice at a time, over the same 91 "
           "CpGs. The control and the edited sample behave differently, which is the point: no "
           "single correction fixes both."))
    order = ["1 all reads, no threshold, counted", "2 all reads, 0.7, counted",
             "3 all reads, 0.995, counted", "4 quality filtered, 0.7, counted",
             "5 filtered + NoFullyUnmeth, 0.7, counted",
             "6 filtered + NoFullyUnmeth, 0.7, floor",
             "7 filtered + NoFullyUnmeth, 0.995, floor"]
    nice = {k: k.split(" ", 1)[1] for k in order}
    a(("table", "<b>Table 2.</b> Methylation over the 91 CpGs at Day 35 after each step.",
       ["processing", "control, %", "CRISPRoff, %"],
       [[nice[k], f"{ctl[k]:.1f}" if ctl.get(k) is not None else "-",
         f"{cro[k]:.1f}" if cro.get(k) is not None else "-"] for k in order if k in cro or k in ctl]))
    a(("fig", fig("op1_steps.png"),
       "<b>Figure 2.</b> The same table as bars, with the EM-seq value for that condition drawn "
       "as a dotted line."))
    a(("note", "How to read it. Follow the bars left to right: each one adds a decision. The read "
               "filters barely move anything. The threshold and the convention move everything. In "
               "the control the floor convention and the dropped molecules push the number up, "
               "because discarding unmethylated molecules in a sample that is mostly unmethylated "
               "removes the evidence of being unmethylated. In CRISPRoff the same convention "
               "pushes the number down, because uncovered slots are counted as unmethylated in a "
               "sample that is mostly methylated. One convention, two opposite errors."))

    a(("h2", "4. The two Day 35 libraries"))
    rr = RR["per_cpg"]["0.7"]
    rd = RR["reads"]
    a(("p", f"One donor, Day 35, CRISPRoff, sequenced twice. The libraries deliver "
           f"{rd['rep1']['n_reads']} and {rd['rep2']['n_reads']} reads of near-identical length "
           f"and quality: both median about {rd['rep1']['median_length_bp']:.0f} bases, both "
           "covering a median of almost the whole window, both with a mismatch rate near "
           f"{100*rd['rep1']['median_mismatch_rate']:.1f}% and mapping quality 60. The one "
           f"difference is completeness: {rd['rep1']['pct_reads_covering_over_90pct_of_roi']:.0f}% "
           f"of the first library's reads span over 90% of the window against "
           f"{rd['rep2']['pct_reads_covering_over_90pct_of_roi']:.0f}% of the second's."))
    a(("p", f"On the recommended statistic they read {rr['rep1_mean_pct']:.1f}% and "
           f"{rr['rep2_mean_pct']:.1f}%, correlate at r = {rr['pearson_r']:.3f}, and not one of "
           f"the 91 CpGs is more than 10 points apart. A Fisher exact test at each CpG with "
           "Benjamini-Hochberg correction finds "
           f"{RR['fisher_rep1_vs_rep2']['n_significant_q05']} CpGs differing at a 5% false "
           "discovery rate. The gap does not track position, methylation level or depth. The two "
           "libraries are one measurement."))
    a(("p", "Read as stored arrays instead, the same two libraries differ by "
           f"{abs(RR['per_cpg']['array 0.7']['mean_diff_pp']):.1f} points rather than "
           f"{abs(rr['mean_diff_pp']):.1f}. The floor convention counts an uncalled slot as "
           "unmethylated, so the library whose reads cover the window less completely loses more: "
           f"the array keeps {100*RR['floor_loss']['rep1_array_over_pileup']:.0f}% of the pileup "
           f"value in the first library and {100*RR['floor_loss']['rep2_array_over_pileup']:.0f}% "
           "in the second. The apparent difference between the replicates is mostly that "
           "convention meeting slightly shorter coverage."))
    a(("fig", fig("eo12_rep1_vs_rep2.png"),
       "<b>Figure 3.</b> The two libraries at four levels: profiles, per-CpG agreement, "
       "Bland-Altman with the test marked, molecules, five statistics side by side, and depth."))
    a(("note", "How to read it. Panels A, B, C and F all show the recommended statistic; D shows "
               "the molecules, which only the arrays can give; E shows what the choice of "
               "statistic does to both libraries at once. The pair of bars in E moves together, "
               "which is the real message: the libraries agree under every convention, but the "
               "conventions disagree with each other."))

    a(("h2", "5. Day 6, Day 28 and Day 35 on one footing"))
    rows = []
    for d in ("day6", "day28", "day35"):
        v = days.get(d, {})
        if not v:
            continue
        rows.append([d.replace("day", "Day "),
                     f"{v['control']['counted_pct']:.1f}" if "control" in v else "-",
                     f"{v['CRISPRoff']['counted_pct']:.1f}" if "CRISPRoff" in v else "-",
                     f"{v['gain_pp']:+.1f}" if "gain_pp" in v else "-",
                     f"{v.get('control', {}).get('n_reads', 0)} / "
                     f"{v.get('CRISPRoff', {}).get('n_reads', 0)}",
                     f"{v.get('control', {}).get('median_depth', 0)} / "
                     f"{v.get('CRISPRoff', {}).get('median_depth', 0)}"])
    a(("table", "<b>Table 3.</b> The three timepoints, every read at a 0.7 threshold, counted. "
                "Reads and depth are control / CRISPRoff. Day 6 is one donor; Day 28 and Day 35 "
                "are a second, confirmed from the lab record.",
       ["timepoint", "donor", "control, %", "CRISPRoff, %", "gain, pp", "reads", "median depth"],
       [[r[0], days[k].get("donor", "-")] + r[1:] for r, k in zip(rows, [d for d in
        ("day6", "day28", "day35") if days.get(d)])]))
    a(("p", "<b>The timepoints are not one time course.</b> Day 6 comes from one donor and Day 28 "
           "and Day 35 from another. The genotypes in the window say so on their own, two "
           "positions homozygous at Day 6 on thousands of reads and heterozygous afterwards, and "
           "the lab record confirms it. Day 28 to Day 35 is a course within one person; Day 6 is "
           "a second person seen once, early."))
    a(("p", "<b>Even so, the processing still changes what the numbers say.</b> Read through the "
           "stored arrays the gain over "
           "control grows from about 32 points at Day 6 to about 50 at Day 35, which reads as "
           "methylation accumulating steadily for five weeks. Counted from every read the gain is "
           f"{days['day6']['gain_pp']:+.0f} at Day 6, {days['day28']['gain_pp']:+.0f} at Day 28 "
           f"and {days['day35']['gain_pp']:+.0f} at Day 35: already near its final value six days "
           "in, then rising slowly. The reason is coverage. The Day 6 libraries are full of "
           "partial reads, which the floor convention charges as unmethylated, so Day 6 is "
           "penalised more heavily than Day 35 and the difference between them is inflated. A "
           "convention that depends on read length cannot be used to compare runs."))
    a(("p", "Putting the days on one statistic changes what Day 28 is worth. Read through the "
           "stored arrays it has a dozen edited molecules and is barely quotable; counted from "
           "every read it still rests on few molecules, and the table shows exactly how few, but "
           "the number is at least computed the same way as the others."))
    a(("fig", fig("op3_days.png"),
       "<b>Figure 4.</b> (A) Control and CRISPRoff at each timepoint on the recommended statistic. "
       "(B) How many reads each timepoint has, on a logarithmic scale."))
    a(("note", "How to read it. Panel A is the biology: the control does not move, the edited "
               "sample climbs. Panel B is the caveat that has to travel with it: Day 28 is two "
               "orders of magnitude thinner than Day 6, so its height in A carries much wider "
               "uncertainty than the bar suggests."))
    bd = DT["between_days"]
    a(("p", "The shape of the effect is set early. The gain profiles at Day 6 and Day 35 correlate "
           f"at r = {bd['gain profile, Day 6 vs Day 35']['pearson_r']:.3f} and differ by a "
           f"near-constant {bd['gain profile, Day 6 vs Day 35']['bias_pp']:+.0f} points, so "
           "methylation does not move to new CpGs between six days and five weeks; the same CpGs "
           "take more of it. The exception is the editor footprint, whose dip fades from "
           f"{DT['days']['day6']['gain 0.7']['footprint_dip_fold']:.1f}-fold at Day 6 to "
           f"{DT['days']['day35']['gain 0.7']['footprint_dip_fold']:.1f}-fold at Day 35."))

    a(("h2", "6. Against EM-seq"))
    a(("p", "EM-seq on the same donor and day is the only outside standard available, so it "
           "decides between the variants rather than taste. Each nanopore variant was compared to "
           "it at the 91 CpGs they share."))
    a(("table", "<b>Table 4.</b> Each variant against EM-seq, Day 35. Bias is nanopore minus "
                "EM-seq.",
       ["condition", "variant", "bias, pp", "r", "median difference, pp"],
       [[cond, label, f"{v['bias_pp']:+.1f}", f"{v['pearson_r']:.3f}",
         f"{v['median_abs_diff_pp']:.1f}"]
        for cond in ("control", "CRISPRoff") for label, v in tc[cond].items()]))
    a(("fig", fig("op2_vs_emseq.png"),
       "<b>Figure 5.</b> Distance from EM-seq for the main processing variants, both Day 35 "
       "CRISPRoff libraries included."))
    a(("note", "How to read it. Bars near zero agree with EM-seq. The recommended statistic is not "
               "the single closest bar in every row, but it is the only one that is close in both "
               "conditions, uses every read, and discards almost nothing. Variants that win in one "
               "condition lose badly in the other. Note that the table above uses the stored "
               "arrays as they are, while the figure uses the rebuild, whose pipeline-read rows "
               "keep about a tenth more reads; the two therefore differ by a point or two on the "
               "same row and agree on every ordering."))

    a(("h2", "7. The recommendation in full"))
    a(("task", "<b>Levels, differences, figures, anything compared with another assay:</b> modkit "
               "pileup, every aligned read, <b>--filter-threshold 0.7</b> stated explicitly, "
               "<b>--cpg --combine-strands</b>, methylation = methylated / (methylated + "
               "canonical). Never let modkit estimate the threshold per sample: two samples "
               "filtered by different rules cannot be subtracted."))
    a(("task", "<b>Per-molecule questions:</b> the stored arrays, at 0.7 for anything quantitative "
               "and at 0.995 only where a conservative call is needed. Label every number from "
               "them as a floor estimate and never place it beside an EM-seq percentage."))
    a(("task", "<b>Strands:</b> combine them. The two strands of the same CpG agree to a median of "
               f"{EL['strands']['control']['median_abs_strand_difference_pp']:.1f} points in the "
               f"control and {EL['strands']['CRISPRoff']['median_abs_strand_difference_pp']:.1f} "
               "under CRISPRoff. Split them only when hemimethylation is the question."))
    a(("task", "<b>Read filters:</b> optional for levels, since they move the counted number by "
               "under half a point, and worth keeping for per-molecule work, where a badly aligned "
               "read is a badly described molecule."))
    a(("task", "<b>Always state:</b> threshold, read set, statistic, and the depth or molecule "
               "count behind the number. A percentage without those four is not reproducible, and "
               "this project has several in circulation."))
    a(("task", "<b>Replicates:</b> pool them or quote either, but say which. On the recommended "
               "statistic the two Day 35 libraries are indistinguishable."))

    a(("h2", "8. What changes if this is adopted"))
    a(("task", "The time course changes shape. The rise from Day 6 to Day 35 is a few points of "
               "gain, not twenty, so the claim to make is that CRISPRoff methylation is "
               "established by Day 6 and then held, which is also what the protocol paper's hourly "
               "time course shows."))
    a(("task", "The headline Day 35 numbers change. The control moves from 19.7% to about "
               f"{days['day35']['control']['counted_pct']:.0f}% and CRISPRoff from 58.7% to about "
               f"{days['day35']['CRISPRoff']['counted_pct']:.0f}%, so the gain over control moves "
               f"from about 39 points to about {days['day35']['gain_pp']:.0f}."))
    a(("task", "The project page's explanation of the control, that the filter inflated a near-zero "
               "baseline, stays correct and becomes unnecessary: with the recommended statistic "
               "there is no inflated baseline to explain."))
    a(("task", "Figures built from the arrays need rebuilding where they show levels, and can stay "
               "where they show molecules."))
    a(("task", "The per-molecule results, the co-methylation work and the classifier are "
               "unaffected: they ask about patterns within a read, which is what the arrays are "
               "for."))

    a(("h2", "9. What this does not settle"))
    a(("task", "One read-selection rule in the original pipeline is not recorded in the file names "
               "and was not reproduced, which is why the rebuild keeps about a tenth more reads "
               "than the stored arrays."))
    a(("task", "Day 28 rests on very few reads whichever way it is processed. The recommended "
               "statistic makes it comparable, not reliable."))
    a(("task", "Day 6 is a different donor from Day 28 and Day 35, so the day comparison crosses "
               "people as well as experiments. Within-donor change can only be read from Day 28 "
               "to Day 35, and Day 28 has a few dozen reads."))
    a(("task", "EM-seq itself is one assay on one donor, and its own biological replicates differ "
               f"by {RD['ladder']['two cultures, one donor']['median_pp']:.1f} points per CpG. It "
               "is a standard, not the truth."))

    a(("h2", "10. How it was done"))
    a(("p", "Reads were basecalled with dorado for 5mCG and aligned to CHM13v2.0, which is where "
           "this audit starts; nothing was rebasecalled. For each sample the window "
           "chr1:206,583,000-206,590,000 was sliced out of the alignment, and every base "
           "modification call in it was extracted with its probability. The pipeline variants were "
           "then computed from that one table, so the only difference between them is the choice "
           "being tested. Pileups quoted elsewhere in the project were made with modkit directly "
           "and agree with the rebuild to within half a point."))
    a(("p", "The code is <b>epiCode/analysis/ont_processing.py</b> for the rebuild and the grid, "
           "<b>rep1_vs_rep2.py</b> for the two libraries, <b>days_and_thresholds.py</b> for the "
           "timepoints and the threshold test, and <b>ont_processing_figures.py</b> and this "
           "document for the output. Every number here is a key in one of the facts files beside "
           "them."))

    a(("h2", "11. Terms used here"))
    a(("p", "<b>Call threshold.</b> The basecaller reports a probability for each modification "
           "call. A threshold keeps the calls whose winning option passes it and discards the "
           "rest. It is a filter on confidence, not on methylation, but because confident "
           "methylated and confident unmethylated calls are not equally common, moving it moves "
           "the answer."))
    a(("p", "<b>Counted statistic.</b> Methylated calls divided by methylated plus canonical "
           "calls, at one CpG, over the reads that produced a call there. Uncovered and discarded "
           "positions are not in the denominator."))
    a(("p", "<b>Floor estimate.</b> Methylated calls divided by every slot in the matrix, so "
           "uncovered and discarded positions count as unmethylated. It can only understate "
           "methylation, and it understates it most where coverage is patchy."))
    a(("p", "<b>NoFullyUnmeth.</b> A filter that removes molecules carrying no methylated call at "
           "all. Reasonable when the question is what an edited molecule looks like; destructive "
           "when the question is how much methylation a sample carries, because in a near-zero "
           "sample those are the molecules that make it near zero."))
    a(("p", "<b>Percentage point, pp.</b> The unit of a difference between two percentages. A move "
           "from 20% to 60% is 40 percentage points, not 40 percent."))

    a(("h2", "References"))
    a(("p", "Oxford Nanopore Technologies. modkit, version 0.5.1. "
           "https://github.com/nanoporetech/modkit"))
    a(("p", "Simpson JT, Workman RE, Zuzarte PC, et al. Detecting DNA cytosine methylation using "
           "nanopore sequencing. <i>Nature Methods</i> 2017; 14(4): 407-410. doi:10.1038/nmeth.4184"))
    a(("p", "Christenson AE, Divekar NS, Lubin JP, et al. LEMONmethyl-seq: targeted long-read DNA "
           "methylation profiling reveals dynamics of CRISPR epigenome editing and endogenous DNA "
           "methylation patterns. <i>bioRxiv</i>, 25 February 2026. doi:10.64898/2026.02.24.707761"))
    a(("p", "Nurk S, Koren S, Rhie A, et al. The complete sequence of a human genome. <i>Science</i> "
           "2022; 376(6588): 44-53. doi:10.1126/science.abj6987"))
    return B


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    bm.TITLE = "Reading the nanopore CD55 data"
    bm.SUBTITLE = ("Which processing choice to use everywhere, with the Day 35 replicates, "
                   "Day 6 and Day 28, and EM-seq as the standard")
    bm.BYLINE = "Michal Rozenwald · UC Berkeley · Streets & Urnov labs"
    bm.STATUS = "T cells, CD55 promoter, CHM13v2.0 chr1:206,583,000-206,590,000"
    C = content()
    print(f"building {STEM}.{{pdf,docx,pptx,md}} from {len(C)} blocks")
    bm.build_pdf(C, OUTDIR / f"{STEM}.pdf")
    bm.build_docx(C, OUTDIR / f"{STEM}.docx")
    bm.build_pptx(C, OUTDIR / f"{STEM}.pptx")
    bm.build_markdown(C, OUTDIR / f"{STEM}.md")


if __name__ == "__main__":
    main()
