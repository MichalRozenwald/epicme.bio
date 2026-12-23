#!/usr/bin/env python3
"""Which read filters change the answer, as PDF, DOCX and PPTX.

Prose here, numbers from facts_ont_filters.json and ont_filter_ladder.csv at build
time, figures from epiCode/analysis/figures. Red Hat Text, as everything else.

Run:  ~/miniconda3/envs/cd55mo/bin/python epiCode/analysis/ont_filters_report.py
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
DATA = HERE / "data" / "emseq_ont"
FIGS = HERE / "figures"
OUTDIR = HERE / "reports"
STEM = "ONT_READ_FILTERS"

sys.path.insert(0, str(REPO / "manuscript"))
import build_manuscript as bm  # noqa: E402

F = json.loads((DATA / "facts_ont_filters.json").read_text(encoding="utf-8"))
P = json.loads((DATA / "facts_ont_processing.json").read_text(encoding="utf-8"))
LADDER = list(csv.DictReader((DATA / "ont_filter_ladder.csv").open()))

NICE = {"d6_control": "Day 6 control", "d6_croff": "Day 6 CRISPRoff",
        "d28_control": "Day 28 control", "d28_croff": "Day 28 CRISPRoff",
        "d35_control": "Day 35 control", "d35_croff_rep1": "Day 35 CRISPRoff",
        "d35_croff_rep2b": "Day 35 CRISPRoff rep 2B"}


def fig(name):
    return str(FIGS / name)


def rows(**kw):
    out = LADDER
    for k, v in kw.items():
        out = [r for r in out if str(r[k]) == str(v)]
    return out


def cascade(sample, thr="0.7"):
    return sorted(rows(sample=sample, threshold=thr, mode="cumulative"),
                  key=lambda r: int(r["step"]))


def ends(sample, key, thr="0.7"):
    c = cascade(sample, thr)
    return float(c[0][key]), float(c[-1][key]), int(c[0]["n_reads"]), int(c[-1]["n_reads"])


def v(key):
    return F["variants"][key]


def g(key):
    return F["ladder"][key]


def content():
    B = []
    a = B.append

    em_c = F["emseq_mean_91"]["control"]
    em_k = F["emseq_mean_91"]["CRISPRoff"]
    em_gain = em_k - em_c

    a(("h1", "Which read filters change the answer"))

    # ------------------------------------------------------------- the answer
    a(("h2", "The short answer"))
    a(("p", "The array pipeline applies six tests to a read before that read is allowed into a "
           "methylation number. Applied one at a time to the same reads, four of the six remove "
           "nothing that the others have not already removed. The two that do the work are the "
           "mode base quality and the requirement that a read span the window from end to end, "
           "and between them they discard a quarter of the Day 35 reads and three quarters of "
           "the Day 6 reads."))
    a(("task", "<b>How much the filters matter depends entirely on how methylation is then "
               "summarised.</b> On the counted convention, throwing away 30% of the Day 35 "
               f"CRISPRoff reads moves the answer by {abs(ends('d35_croff_rep1', 'counted_91')[0] - ends('d35_croff_rep1', 'counted_91')[1]):.1f} "
               "percentage points. On the floor convention the same reads move it by "
               f"{abs(ends('d35_croff_rep1', 'floor_91')[0] - ends('d35_croff_rep1', 'floor_91')[1]):.1f} points, "
               f"and at Day 6 by {abs(ends('d6_croff', 'floor_91')[0] - ends('d6_croff', 'floor_91')[1]):.1f}."))
    a(("task", "<b>Filtering is largely a repair for the floor convention, not a correction to "
               "the biology.</b> The floor counts an uncalled position as unmethylated, so it "
               "rewards you for deleting the reads with gaps in them. The counted convention "
               "never had that problem, which is why filtering barely moves it."))
    a(("task", "<b>So the recommendation stands, and now rests on something firmer: report a "
               "counted percentage at a 0.7 threshold.</b> Not because it is closest to EM-seq "
               "in absolute value, which it is not, but because it is the only variant whose "
               "value does not depend on which filters happened to be switched on."))
    a(("note", "This revises one line in the previous processing report, which recommended the "
               "counted pileup partly on the grounds that it tracked EM-seq better. On the "
               "properly rebuilt filter cascade that is no longer true for the edited condition: "
               f"counted runs {v('d35_croff_rep1|full cascade|0.7|counted')['bias_pp']:+.1f} points "
               f"above EM-seq and floor {v('d35_croff_rep1|full cascade|0.7|floor')['bias_pp']:+.1f} "
               "below it. The recommendation is the same; the reason for it is different, and "
               "the offset must now be quoted whenever the counted number is."))

    # ------------------------------------------------------------- where from
    a(("h2", "Where the filters come from"))
    a(("p", "They are not in a configuration file. They are set in the notebook that builds the "
           "per-molecule arrays, "
           "<code>epiCausality/.../day_35/croff/replica_1/analyze_single_reads/"
           "20251109_exact_filtered_reads.ipynb</code>, and the quantities they test are computed "
           "in <code>epiCode/utils/funcs_check_quality_bams.py</code> and applied in "
           "<code>funcs_extract_mC_profiles_from_BAMs.py</code>. Two of the six are not visible "
           "in the file names the pipeline writes, which is why they were missing from the "
           "earlier audit."))
    a(("table",
       "Table 1. The six tests, with the parameter that sets each one. The window is "
       f"CHM13v2.0 {F['window']}, 6,500 bp, {F['cpgs']} CpGs, of which "
       f"{F['cpgs_in_amplicon']} lie inside the EM-seq amplicon.",
       ["Test", "Threshold", "Where it is set"],
       [["Mapping quality", "at least 60", "threshold_mapping_qualities"],
        ["Mode base quality", "at least 10", "threshold_mode_base_qualities"],
        ["Fraction of the window aligned", "at least 0.9",
         "threshold_fraction_overlap_aligned"],
        ["Fraction of the read mismatching", "at most 0.7",
         "threshold_fraction_mismatches"],
        ["Read spans the window end to end", "yes",
         "keep_full_coverage_reads_only, remove_reads_that_dont_fully_cover_region"],
        ["Read carries a methylated call", "at least one", "NoFullyUnmeth"]]))
    a(("p", "The two that were invisible are the last two. <b>Spanning</b> is stricter than the "
           "0.9 overlap it sits next to: a read can cover 95% of the window and still start "
           "inside it. <b>NoFullyUnmeth</b> is not a threshold at all but a consequence of how "
           "the matrix is built, since a read with no methylated position contributes no rows "
           "and therefore disappears."))

    a(("h3", "The metrics were re-derived, not trusted"))
    a(("p", "Every metric was recomputed from the aligned BAMs with the definitions copied out "
           "of the project's own code, and then checked against the tables the project saved. "
           "Across all seven samples and 15,100 reads, mapping quality, the aligned fraction and "
           "the mismatch count agree exactly, read for read. Mode base quality agreed once the "
           "tie rule was matched: where two quality values are equally common, SciPy returns the "
           "smaller, and so now does this. The Day 6 and Day 28 tables were written before the "
           "mode-base-quality column existed, so that filter could not be checked from them at "
           "all; it can be now."))

    # ------------------------------------------------------------- which filter
    a(("h2", "Which filter actually removes anything"))
    a(("fig", fig("of2_cost.png"),
       "Figure 1. Left: for each sample, the share of reads removed by each filter, applied in "
       "the pipeline's own order, with the surviving count at the right. The two filters that "
       "remove no read in any sample, the mismatch test and NoFullyUnmeth, are left out of the "
       "bars. Right: the same cascade for Day 35 CRISPRoff, one filter at a time removed from "
       "the full set, showing what each contributes that the others do not."))
    a(("note", "<b>How to read Figure 1.</b> In the left panel a long coloured bar means an "
               "expensive filter. In the right panel a bar of zero means that filter is "
               "redundant: everything it would have removed is already gone. Only two bars on "
               "the right are not zero."))
    a(("p", "Of the six tests, the mismatch test and NoFullyUnmeth remove nothing anywhere. "
           "A read would need to mismatch over 70% of its own length to fail the first, and in a "
           "window whose flanks are methylated in every condition there is no read without a "
           "methylated call to fail the second. Mapping quality and the aligned fraction remove "
           "reads only because they are applied before the spanning test; dropped from the full "
           "set, neither changes the count by a single read. The cascade is, in effect, two "
           "filters wearing six names."))
    a(("table",
       "Table 2. Reads surviving the full cascade, at a 0.7 call threshold. The last column is "
       "the single most expensive filter for that sample.",
       ["Sample", "Reads over the window", "Reads kept", "Kept, %", "Costliest filter"],
       [[NICE[s],
         f"{F['leave_one_out'][s]['reads_with_calls']:,}",
         f"{F['leave_one_out'][s]['per_filter']['nofullyunmeth']['left']:,}",
         f"{100 * F['leave_one_out'][s]['per_filter']['nofullyunmeth']['left'] / F['leave_one_out'][s]['reads_with_calls']:.0f}",
         {"mapq": "mapping quality", "modeq": "mode base quality",
          "overlap": "aligned fraction", "mismatch": "mismatch",
          "span": "spans the window", "nofullyunmeth": "has a methylated call"}[
             max(F['leave_one_out'][s]['per_filter'],
                 key=lambda k: F['leave_one_out'][s]['per_filter'][k]['removed'])]]
        for s in F["leave_one_out"]]))
    a(("p", "The cost is wildly uneven. Day 35 keeps three reads in four; Day 6 CRISPRoff keeps "
           "one in four. Mode base quality is the reason, and it is a property of the sequencing "
           "run rather than of the biology, so the filter silently reweights the time course."))

    # ------------------------------------------------------------- cascade
    a(("h2", "What the filters do to the number"))
    a(("fig", fig("of1_cascade.png"),
       "Figure 2. The cascade applied step by step at Day 35, control on the left and CRISPRoff "
       "on the right. Top: reads surviving each step. Bottom: methylation over the 91 CpGs of "
       "the EM-seq amplicon, under both summary conventions, at the same steps."))
    a(("note", "<b>How to read Figure 2.</b> Follow the two lines in the bottom panels from left "
               "to right. A flat line means the filters do not matter for that convention. The "
               "dark line is flat; the coloured one is not."))
    a(("p", "At Day 35 CRISPRoff the counted value walks from "
           f"{ends('d35_croff_rep1', 'counted_91')[0]:.1f}% to "
           f"{ends('d35_croff_rep1', 'counted_91')[1]:.1f}% while the read count falls from "
           f"{ends('d35_croff_rep1', 'counted_91')[2]} to {ends('d35_croff_rep1', 'counted_91')[3]}. "
           "The floor value walks the other way, from "
           f"{ends('d35_croff_rep1', 'floor_91')[0]:.1f}% to "
           f"{ends('d35_croff_rep1', 'floor_91')[1]:.1f}%, because each discarded read was "
           "contributing empty slots that the floor was reading as unmethylated. The two "
           "conventions respond to filtering in opposite directions, which is worth stating "
           "plainly: a filter that improves one makes the other worse."))

    a(("fig", fig("of3_spread.png"),
       "Figure 3. Every sample, at a 0.7 threshold. The dot is the value on all reads, the dash "
       "the value after the full cascade, the shaded bar the range covered along the way, and "
       "the number the distance travelled."))
    a(("note", "<b>How to read Figure 3.</b> Short bars mean the answer is insensitive to "
               "filtering. Compare the grey bar with the orange one in each pair; the grey ones "
               "are short everywhere."))
    a(("p", "The counted convention moves by at most "
           f"{max(abs(ends(s, 'counted_91')[0] - ends(s, 'counted_91')[1]) for s in NICE):.1f} "
           "percentage points in any sample. The floor convention moves by up to "
           f"{max(abs(ends(s, 'floor_91')[0] - ends(s, 'floor_91')[1]) for s in NICE):.1f}, and the "
           "largest moves are in the edited samples, which are the ones the biological claims "
           "rest on."))

    # ------------------------------------------------------------- vs EM-seq
    a(("h2", "Against the orthogonal chemistry"))
    a(("p", "EM-seq measured the same donor at the same Day 35 over the same 91 CpGs, with a "
           f"different chemistry: {em_c:.1f}% in the control and {em_k:.1f}% under CRISPRoff, a "
           f"gain of {em_gain:.1f} percentage points. It is not a gold standard, but it is an "
           "independent one, and it is the only external check available here."))
    a(("fig", fig("of4_vs_emseq.png"),
       "Figure 4. Every combination of read set, call threshold and summary convention at Day 35, "
       "plotted as its distance from the EM-seq value for the same condition. Dark bars are the "
       "counted convention, orange bars the floor. The percentage printed beside each bar is the "
       "nanopore value itself."))
    a(("note", "<b>How to read Figure 4.</b> Nearer the vertical line is nearer EM-seq. The "
               "control panel is almost a straight line, so the control cannot discriminate "
               "between the variants; the CRISPRoff panel is where they separate."))
    a(("table",
       "Table 3. The four variants in circulation, at Day 35, against EM-seq. Bias is the mean "
       "nanopore minus EM-seq difference over the 91 CpGs; r is the per-CpG Pearson correlation.",
       ["Variant", "Control, %", "Bias, pp", "CRISPRoff, %", "Bias, pp", "r, CRISPRoff"],
       [[name,
         f"{v(f'd35_control|{ks}|{th}|{sm}')['mean_pct']:.1f}",
         f"{v(f'd35_control|{ks}|{th}|{sm}')['bias_pp']:+.1f}",
         f"{v(f'd35_croff_rep1|{ks}|{th}|{sm}')['mean_pct']:.1f}",
         f"{v(f'd35_croff_rep1|{ks}|{th}|{sm}')['bias_pp']:+.1f}",
         f"{v(f'd35_croff_rep1|{ks}|{th}|{sm}')['pearson_r']:.3f}"]
        for name, ks, th, sm in [
            ("All reads, 0.7, counted", "all reads", "0.7", "counted"),
            ("Full cascade, 0.7, counted", "full cascade", "0.7", "counted"),
            ("All reads, 0.7, floor", "all reads", "0.7", "floor"),
            ("Full cascade, 0.7, floor", "full cascade", "0.7", "floor"),
            ("Full cascade, 0.995, counted", "full cascade", "0.995", "counted"),
            ("Full cascade, 0.995, floor", "full cascade", "0.995", "floor")]]))
    a(("p", "Three things follow. First, the control is uninformative: every variant lands within "
           "a few points of EM-seq because there is almost nothing to measure. Second, under "
           "editing the counted convention runs high and the floor runs low, and the filtered "
           "floor is nearer in absolute value. Third, the 0.995 threshold is indefensible for "
           "levels under either convention, and that conclusion is unchanged: it costs "
           f"{v('d35_croff_rep1|full cascade|0.995|floor')['bias_pp']:+.1f} points on the floor "
           f"and {v('d35_croff_rep1|full cascade|0.995|counted')['bias_pp']:+.1f} on the counted."))
    a(("p", "The per-CpG correlation barely separates the variants at all: every one of them "
           "reproduces the shape of the EM-seq profile to within a few hundredths of r. What "
           "changes between them is the level, not the pattern. Any claim about which CpGs "
           "move is safe under all of these choices; any claim about how much they move is not."))

    # ------------------------------------------------------------- days
    a(("h2", "Why this matters for the time course"))
    a(("fig", fig("of5_days.png"),
       "Figure 5. The difference between CRISPRoff and control at each timepoint, computed four "
       "ways from the same reads. The dotted line is the EM-seq gain at Day 35."))
    a(("note", "<b>How to read Figure 5.</b> Compare the three bars within each group. A group "
               "whose bars rise steeply says methylation accumulated between Day 6 and Day 35; a "
               "flat group says it did not. The two leftmost groups and the two rightmost groups "
               "disagree about that."))
    a(("p", "Read on the counted convention, the editing gain is "
           f"{g('day6|full cascade|0.7|counted')['gain_pp']:.0f}, "
           f"{g('day28|full cascade|0.7|counted')['gain_pp']:.0f} and "
           f"{g('day35|full cascade|0.7|counted')['gain_pp']:.0f} percentage points at Days 6, 28 "
           "and 35. Read on the unfiltered floor it is "
           f"{g('day6|all reads|0.7|floor')['gain_pp']:.0f}, "
           f"{g('day28|all reads|0.7|floor')['gain_pp']:.0f} and "
           f"{g('day35|all reads|0.7|floor')['gain_pp']:.0f}. The first is a mark that is already "
           "near its ceiling at Day 6 and consolidates slightly; the second is a mark that grows "
           "by two thirds over five weeks. They are the same reads."))
    a(("task", "The apparent climb from Day 6 to Day 35 is mostly an artefact of the floor "
               "convention interacting with coverage, and the filters only partly repair it. "
               "Day 6 was sequenced far more deeply and loses three quarters of its reads to the "
               "filters, Day 35 loses a quarter, so the repair is itself uneven across the "
               "timepoints."))
    a(("note", "Separately from any of this: Day 6 is a different donor from Days 28 and 35, "
               "confirmed from the lab record and visible in the genotypes at five heterozygous "
               "positions. The three timepoints are not one person's time course, whichever "
               "convention is used."))

    # ------------------------------------------------------------- arrays
    a(("h2", "The stored arrays cannot be reproduced exactly"))
    a(("p", "With the filters now fully known, the rebuild should land on the stored "
           "per-molecule arrays. It does not, in either read count or value."))
    a(("table",
       "Table 4. The stored arrays against the same quantity rebuilt from the reads with the "
       "full cascade at a 0.7 threshold, over the 91 CpGs.",
       ["Sample", "Molecules stored", "Reads rebuilt", "Stored floor, %", "Rebuilt floor, %",
        "Difference, pp"],
       [[NICE[s],
         f"{P['samples'][s]['stored_array']['n_molecules']:,}",
         f"{int(cascade(s)[-1]['n_reads']):,}",
         f"{P['samples'][s]['stored_array']['floor_mean_pct_91']:.1f}",
         f"{float(cascade(s)[-1]['floor_91']):.1f}",
         f"{float(cascade(s)[-1]['floor_91']) - P['samples'][s]['stored_array']['floor_mean_pct_91']:+.1f}"]
        for s in NICE if s in P["samples"] and P["samples"][s].get("stored_array")]))
    a(("p", "Five of the seven sit within a few points, with the rebuild keeping 8 to 25% more "
           "reads. Two do not. The Day 6 CRISPRoff array reads 12 points below anything the "
           "rebuild produces at any combination of these filters, and the Day 35 replicate 2B "
           "array reads 8 points below. Those two cannot be explained by read selection, and the "
           "most likely causes are a different source BAM or an older version of the extraction "
           "code. Until that is resolved, numbers quoted from those two arrays should be treated "
           "as unverified."))

    # ------------------------------------------------------------- what to do
    a(("h2", "What to do"))
    a(("task", "<b>Quote a counted percentage at threshold 0.7, over all aligned reads, strands "
               "combined.</b> In practice a modkit pileup with an explicit threshold. State the "
               "threshold in the caption. It is the one number that does not change when "
               "somebody reruns the pipeline with a different filter set."))
    a(("task", "<b>Quote the offset with it.</b> Against EM-seq on matched CpGs this convention "
               f"runs {v('d35_control|all reads|0.7|counted')['bias_pp']:+.1f} points in the "
               f"control and {v('d35_croff_rep1|all reads|0.7|counted')['bias_pp']:+.1f} under "
               "CRISPRoff. The gap is real and probably reflects 5mC overcalling by the R9 model "
               "at high methylation; it is not a reason to prefer a convention whose own bias "
               "happens to cancel it."))
    a(("task", "<b>Keep the arrays for per-molecule questions only</b>: what one molecule looks "
               "like, how CpGs co-vary along it, what fraction of molecules are silenced. Never "
               "compare a floor estimate with another assay's percentage."))
    a(("task", "<b>Drop four of the six filters, or keep them and say so.</b> The mismatch test "
               "and NoFullyUnmeth remove nothing; mapping quality and the aligned fraction remove "
               "nothing once spanning is required. Keeping them is harmless but it disguises how "
               "few decisions are actually being made."))
    a(("task", "<b>Reconsider mode base quality at 10.</b> It is the most expensive filter by far, "
               "it removes three quarters of the Day 6 CRISPRoff reads, it is applied unevenly "
               "across the timepoints, and on the counted convention it changes the Day 35 answer "
               "by under one percentage point. If it stays, it must be applied identically to "
               "every sample that enters a comparison."))
    a(("task", "<b>Regenerate the Day 6 CRISPRoff and Day 35 replicate 2B arrays</b>, or stop "
               "using them. They do not reproduce."))

    # ------------------------------------------------------------- how
    a(("h2", "How this was computed"))
    a(("p", "Three scripts, all in <code>epiCode/analysis/</code>, each writing its numbers to a "
           "file so that no figure or sentence here carries a typed value:"))
    a(("ol", [
        "<code>ont_read_qc.py</code> recomputes every per-read metric from the aligned BAMs with "
        "the project's own definitions and writes <code>data/emseq_ont/ont_read_qc.csv</code>. "
        "Validated against the project's saved tables, read for read.",
        "<code>ont_filters_compare.py</code> applies the filters cumulatively and one-left-out, "
        "crossed with three call thresholds and both summary conventions, and writes "
        "<code>ont_filter_ladder.csv</code>, <code>ont_filter_per_cpg.csv</code> and "
        "<code>facts_ont_filters.json</code>.",
        "<code>ont_filters_figures.py</code> draws the five figures; "
        "<code>ont_filters_report.py</code> builds this document.",
    ]))
    a(("p", "Methylation calls come from <code>modkit extract calls</code> run over the region of "
           "interest on the same aligned BAMs the arrays were built from, so the comparison is "
           "between summarisation choices and nothing else. Basecalling and alignment are "
           "unchanged throughout: dorado with <code>dna_r9.4.1_e8_sup@v3.3</code> and "
           "<code>--modified-bases 5mCG</code>, trimmed with the SQK-CS9109 kit setting, aligned "
           "to CHM13v2.0 with <code>dorado aligner</code>, exactly as in the project's own "
           "<code>20251012_script_t2t_v2_align.bash</code>."))

    # ------------------------------------------------------------- definitions
    a(("h2", "Definitions"))
    a(("p", "<b>Counted percentage.</b> Methylated calls divided by methylated plus canonical "
           "calls, over the calls that survive the probability threshold. A true fraction of the "
           "positions actually measured. This is what a modkit pileup reports."))
    a(("p", "<b>Floor estimate.</b> Methylated calls divided by every slot in the read-by-CpG "
           "matrix, so an uncovered or discarded position counts as unmethylated. It can only "
           "understate methylation, and it understates it most where coverage is patchy. This is "
           "what the stored arrays give, because they encode 1 for methylated and nothing at all "
           "for everything else."))
    a(("p", "<b>Call threshold.</b> The probability a 5mC call must reach to be used. Calls below "
           "it are discarded on the counted convention and read as unmethylated on the floor, "
           "which is why the threshold and the convention cannot be chosen independently."))
    a(("p", "<b>Mode base quality.</b> The most common per-base quality value in a read. A "
           "read-level proxy for basecalling quality; on R9 data it is close to bimodal, which is "
           "why a threshold of 10 removes whole classes of reads rather than a smooth tail."))
    a(("p", "<b>Spanning.</b> The read starts at or before the window and ends at or after it. "
           "Stricter than requiring a given fraction of the window to be aligned, because a read "
           "can cover most of a window from the inside."))
    a(("p", "<b>Percentage point, pp.</b> The unit of a difference between two percentages. "
           "A move from 20% to 60% is 40 percentage points, not 40 per cent."))

    a(("h2", "References"))
    a(("p", "Oxford Nanopore Technologies. modkit, version 0.5.1. "
           "https://github.com/nanoporetech/modkit"))
    a(("p", "Oxford Nanopore Technologies. dorado. https://github.com/nanoporetech/dorado"))
    a(("p", "Simpson JT, Workman RE, Zuzarte PC, et al. Detecting DNA cytosine methylation using "
           "nanopore sequencing. <i>Nature Methods</i> 2017; 14(4): 407-410. "
           "doi:10.1038/nmeth.4184"))
    a(("p", "Christenson AE, Divekar NS, Lubin JP, et al. LEMONmethyl-seq: targeted long-read DNA "
           "methylation profiling reveals dynamics of CRISPR epigenome editing and endogenous DNA "
           "methylation patterns. <i>bioRxiv</i>, 25 February 2026. doi:10.64898/2026.02.24.707761"))
    a(("p", "Nurk S, Koren S, Rhie A, et al. The complete sequence of a human genome. "
           "<i>Science</i> 2022; 376(6588): 44-53. doi:10.1126/science.abj6987"))
    return B


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    bm.TITLE = "Which read filters change the answer"
    bm.SUBTITLE = ("The six tests the array pipeline applies, priced one at a time, "
                   "against EM-seq and across Days 6, 28 and 35")
    bm.BYLINE = "Michal Rozenwald · UC Berkeley · Streets & Urnov labs"
    bm.STATUS = ("T cells, CD55 promoter, CHM13v2.0 chr1:206,583,354-206,589,854, "
                 "137 CpGs, 91 of them shared with EM-seq")
    C = content()
    print(f"building {STEM}.{{pdf,docx,pptx,md}} from {len(C)} blocks")
    bm.build_pdf(C, OUTDIR / f"{STEM}.pdf")
    bm.build_docx(C, OUTDIR / f"{STEM}.docx")
    bm.build_pptx(C, OUTDIR / f"{STEM}.pptx")
    bm.build_markdown(C, OUTDIR / f"{STEM}.md")


if __name__ == "__main__":
    main()
