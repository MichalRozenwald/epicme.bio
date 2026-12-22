#!/usr/bin/env python3
"""Strands and alleles at CD55, as PDF, DOCX and PPTX.

Run:  ~/miniconda3/envs/cd55mo/bin/python epiCode/analysis/strands_alleles_report.py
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
STEM = "STRANDS_AND_ALLELES"

sys.path.insert(0, str(REPO / "manuscript"))
import build_manuscript as bm  # noqa: E402

S = json.loads((DATA / "facts_strands.json").read_text(encoding="utf-8"))
AP = DATA / "facts_alleles.json"
A = json.loads(AP.read_text(encoding="utf-8")) if AP.exists() else None


def fig(name):
    return str(FIGS / name)


def content():
    B = []
    a = B.append
    ss = S["samples"]
    deep = ss.get("d6_croff", {})
    d35 = ss.get("d35_croff_rep1", {})
    ctl6 = ss.get("d6_control", {})

    a(("h1", "Strands and alleles at CD55"))

    a(("h2", "What this answers"))
    a(("task", "The two cytosines of a CpG can be read separately, and they mostly agree. Where "
               "they disagree, the same CpGs disagree in independent libraries, so the difference "
               "is a property of the position rather than noise."))
    a(("task", "In nanopore data of this kind the strand question and the read-orientation "
               "question are the same question. A forward read reports the top cytosine and a "
               "reverse read the bottom one, with no exceptions in any of these files, so "
               "hemimethylation and a strand-specific basecaller bias cannot be told apart from "
               "nanopore alone."))
    a(("task", "EM-seq breaks that tie, because it amplifies one converted strand. It agrees "
               "slightly better with the nanopore bottom strand than with the top, which argues "
               "for a small top-strand overcall by the basecaller rather than for real "
               "hemimethylation."))
    if A:
        a(("task", "<b>Day 6 is a different donor from Day 28 and Day 35, and the lab record "
                   "confirms it.</b> Two positions in the window are homozygous in the Day 6 "
                   "libraries, at a depth of one to three thousand reads, and heterozygous in "
                   "every later library. The genotypes said two genomes before anyone was asked; "
                   "Michal then confirmed from the notebook that Day 6 is one donor and Day 28 "
                   "and Day 35 are a second. Anything that treats the three as one time course is "
                   "comparing two people."))
        a(("task", "Within the later donor the two alleles behave almost alike: the control "
                   "carries a small allelic difference at a handful of CpGs, and the editor "
                   "treats both alleles the same, which is the question reviewers ask of an "
                   "epigenome editor."))
        a(("task", "One of the 137 CpGs, CpG_24, is destroyed by a variant on one allele. Its "
                   "measured methylation comes from one chromosome only, and its depth is half "
                   "that of its neighbours in every library of the later donor."))

    a(("h2", "1. One axis, not two"))
    a(("p", "Every base modification call in these files sits on the strand its read aligned to. "
           "Across all seven libraries the only combinations that occur are a forward read "
           "reporting a plus-strand cytosine and a reverse read reporting a minus-strand one. "
           "That is expected, since a nanopore read passes one strand of the original duplex, but "
           "it has a consequence worth stating plainly in any methods section: a difference "
           "between the two cytosines of a CpG is also a difference between two sets of reads, "
           "and no amount of nanopore data separates the two explanations."))

    a(("h2", "2. What the strands say"))
    a(("table", "<b>Table 1.</b> The two cytosines of each CpG, at a 0.7 threshold, over the 91 "
                "CpGs. Depth is median calls per CpG, top / bottom.",
       ["sample", "top, %", "bottom, %", "difference, pp", "median absolute, pp", "r",
        "CpGs differing, q<0.05", "depth"],
       [[s.replace("_", " "), f"{v['top_mean_pct']:.1f}", f"{v['bottom_mean_pct']:.1f}",
         f"{v['mean_difference_pp']:+.1f}", f"{v['median_abs_difference_pp']:.1f}",
         f"{v['pearson_r']:.3f}", f"{v['n_cpgs_significant_q05']} of {v['n_cpgs_both_strands']}",
         f"{v['median_depth']['top']:.0f} / {v['median_depth']['bottom']:.0f}"]
        for s, v in ss.items()]))
    a(("p", "The averages agree to a point or two everywhere. Individual CpGs do not: at Day 6, "
           f"where depth runs into the thousands, {deep.get('n_cpgs_significant_q05', 0)} of the "
           f"91 CpGs differ between strands at a 5% false discovery rate, with a median absolute "
           f"difference of {deep.get('median_abs_difference_pp', 0):.1f} points. At Day 35, with a "
           f"tenth of the depth, only {d35.get('n_cpgs_significant_q05', 0)} reach significance. "
           "The effect is real and small, and only deep libraries can see it."))
    rep = S.get("difference_reproducibility", {}).get("pairs", {})
    if rep:
        best = sorted(rep.items(), key=lambda kv: -kv[1]["pearson_r"])[:4]
        a(("table", "<b>Table 2.</b> Does the same CpG show the same strand difference in another "
                    "library? Correlation of the per-CpG difference between pairs of samples.",
           ["pair", "r", "CpGs"],
           [[k.replace("_", " "), f"{v['pearson_r']:+.3f}", str(v["n_cpgs"])] for k, v in best]))
        a(("p", "Within a condition the pattern repeats strongly, including across a year and "
               "different flow cells. Between conditions it repeats much less. A fixed property of "
               "the sequence alone would repeat everywhere; a property of the methylation state "
               "would not. What is seen is in between, which is what a basecaller bias that scales "
               "with how much methylation is present would look like."))
    a(("fig", fig("os1_strands.png"),
       "<b>Figure 1.</b> (A) The two cytosines of each CpG against each other. (B) How large the "
       "differences get, as cumulative distributions. (C) Where they sit along the locus, for the "
       "Day 35 CRISPRoff library; shading marks the protospacer and PAM."))
    a(("note", "How to read it. In A, points on the diagonal are CpGs whose two strands agree. The "
               "spread around it is the strand difference, and it is wider in the edited samples "
               "simply because there is more methylation to disagree about. C shows no obvious "
               "clustering, in particular none at the editor site, so whatever drives the "
               "difference is not the editor."))
    if "top_vs_emseq" in d35:
        a(("p", "EM-seq settles the direction. It reads one converted strand, the top one, so if "
               "the nanopore top strand were simply correct it should match EM-seq best. It does "
               f"not: at Day 35 the top strand sits {d35['top_vs_emseq']['bias_pp']:+.1f} points "
               f"from EM-seq and the bottom strand {d35['bottom_vs_emseq']['bias_pp']:+.1f}, and "
               "the same ordering holds in the control and in the second library. The simplest "
               "reading is a small top-strand overcall in the nanopore calls, not hemimethylation."))

    if A:
        a(("h2", "3. Two alleles, and two donors"))
        a(("p", "Five positions in the window carry a second base in these libraries. They were "
               "found in the reads rather than taken from a database: a position qualifies if a "
               "second base reaches between a quarter and three quarters of calls, at depth, in "
               "more than one library."))
        a(("p", "<b>The first thing they show is not methylation at all.</b> This part was "
               "written before the donor assignment was known and is left as it was, because it "
               "is a worked example of reading the genotype out of methylation reads. The "
               "conclusion it reaches was afterwards confirmed from the lab record. At two of the "
               "five, "
               "the Day 6 libraries are homozygous for the reference base while every Day 28 and "
               "Day 35 library is heterozygous. The Day 6 numbers rest on 1,258 to 3,342 reads "
               "with the alternative base at 0.1 to 1.0 per cent, so this is not a depth or a "
               "noise effect. Two discordant genotypes at that depth mean two genomes."))
        a(("fig", fig("oa2_genotypes.png"),
           "<b>Figure 2.</b> The alternative allele's share at each variant, in each library. "
           "Marker size follows read count. Blue marks a position called homozygous for the "
           "reference."))
        a(("note", "How to read it. Read across each row: a library heterozygous everywhere shows "
                   "five dark markers near 0.5. The two blue markers in the Day 6 rows are the "
                   "mismatch. Day 28 agrees with Day 35 at all five positions, on few reads, so "
                   "the later timepoints are one person and Day 6 is another."))
        a(("p", "This changes how the timepoints may be used, and the change is now settled rather "
               "than suspected. Day 28 and Day 35 are one donor and can be read as a course "
               "within that person, with the caveat that Day 28 rests on a few dozen reads. Day 6 "
               "is a second donor at a single early timepoint. Put beside each other the two "
               "donors agree well, which is a result in itself: the gain over control is about 58 "
               "points in donor 1 at Day 6 and 61 and 65 points in donor 2 at Day 28 and Day 35. "
               "What cannot be said from these data alone is that methylation rose between Day 6 "
               "and Day 35, because the comparison crosses donors."))
        a(("p", "Two consequences for figures. Any time-course panel must name the donor at each "
               "point. And the EM-seq comparison is unaffected, since those libraries come from "
               "the Day 35 donor, as do both nanopore replicates."))
        a(("table", "<b>Table 3.</b> The variants used for phasing.",
           ["T2T position", "hg38 position", "change"],
           [[f"chr1:{v['t2t']:,}", f"chr1:{v['hg38']:,}", f"{v['ref']} to {v['alt']}"]
            for v in A["variants"]]))
        a(("p", "Reads were split by which alleles travel together, and a read was used only if it "
               "agrees with its haplotype at every variant it covers."))
        a(("table", "<b>Table 4.</b> Methylation by haplotype. Only CpGs with at least ten calls "
                    "on each haplotype are tested.",
           ["sample", "reads phased", "CpGs tested", "haplotype 1, %", "haplotype 2, %",
            "difference, pp", "CpGs differing, q<0.05"],
           [[s.replace("_", " "), str(v["reads_phased"]), str(v["n_cpgs_tested"]),
             f"{v['haplotype_1_mean_pct']:.1f}", f"{v['haplotype_2_mean_pct']:.1f}",
             f"{v['mean_difference_pp']:+.1f}" if v["mean_difference_pp"] is not None else "-",
             str(v["n_cpgs_significant_q05"])] for s, v in A["samples"].items()]))
        a(("fig", fig("oa1_alleles.png"),
           "<b>Figure 2.</b> Methylation of one haplotype against the other, per CpG, with the "
           "significant CpGs marked, and the size of the allelic differences."))
        a(("note", "How to read it. Points on the diagonal are CpGs where the two alleles carry "
                   "the same methylation. A systematic departure from the diagonal would be "
                   "allele-specific methylation; a few scattered points are what counting noise "
                   "and a handful of real sites look like together."))
        a(("p", "No variant falls inside the protospacer or the PAM, so there is no sequence reason "
               "for the editor to prefer one allele, and the data give none: the two haplotypes "
               "take up methylation to within a few points of each other in the edited samples."))
        a(("p", "One variant does sit inside a measured CpG. At CpG_24, 805 bases upstream of the "
               "TSS, the reference C is replaced by an A on one allele, which removes the CpG "
               "there. Only the other chromosome can be methylated at that position, and the "
               "depth shows it: about 117 calls against 210 to 250 at the CpGs on either side in "
               "the same library. Every percentage reported for CpG_24 in the later donor is a "
               "single-allele measurement, and EM-seq, which aligns to a reference carrying the "
               "CpG, has the same problem there."))

    a(("h2", "4. What to do with this"))
    a(("task", "Keep combining strands for every reported level. The two differ by a point or two "
               "on average, and the difference is not interpretable as biology from nanopore alone."))
    a(("task", "Where a strand difference matters to a claim, say which strand EM-seq measured, "
               "and quote the nanopore value for the same strand."))
    a(("task", "Do not call any of this hemimethylation without a method that separates the "
               "strands independently of read orientation, such as duplex reads or two EM-seq "
               "primer pairs."))
    if A:
        a(("task", "The phasing is cheap and already written; rerun it on any new library to check "
                   "that editing stays allele-balanced, which is a question reviewers do ask of "
                   "epigenome editors."))

    a(("h2", "5. Limits"))
    a(("task", "Strand differences are measurable only where depth allows it, which here means "
               "Day 6. The Day 28 libraries are too thin for either analysis."))
    a(("task", "The variants were called from nanopore reads, which have their own error profile. "
               "They are consistent across seven libraries and sit at half frequency, which is "
               "strong, but they are not confirmed by an orthogonal assay."))
    a(("task", "Phasing uses variants spread over the window, so reads that cover few of them "
               "carry less certain assignment; reads that disagree with themselves were dropped "
               "rather than forced."))

    a(("h2", "6. How it was done"))
    a(("p", "Calls come from the same per-read tables as the processing audit, at a 0.7 threshold. "
           "Strand assignment is taken from the aligned strand of the modified base. Variants were "
           "found by scanning the window for positions where a second base reaches between a "
           "quarter and three quarters of calls at depth in several libraries, and read-level "
           "alleles were read out of samtools pileups. Significance is Fisher exact at each CpG "
           "with Benjamini-Hochberg correction across the 91 CpGs."))
    a(("p", "The code is <b>epiCode/analysis/strand_analysis.py</b> and "
           "<b>allele_analysis.py</b>; outputs sit beside them in "
           "<b>data/emseq_ont/</b>."))

    a(("h2", "7. Terms"))
    a(("p", "<b>Hemimethylation.</b> A CpG methylated on one strand and not the other. It occurs "
           "transiently after replication, before maintenance methylation copies the mark to the "
           "new strand."))
    a(("p", "<b>Haplotype.</b> The set of alleles that travel together on one copy of a "
           "chromosome. Long reads can carry several variants at once, which is what makes "
           "phasing possible without parental data."))
    a(("p", "<b>Allele-specific methylation.</b> A stable difference in methylation between the "
           "two copies of a locus, as at imprinted genes."))
    return B


def main() -> None:
    OUTDIR.mkdir(parents=True, exist_ok=True)
    bm.TITLE = "Strands and alleles at CD55"
    bm.SUBTITLE = ("What the two cytosines of each CpG say, what the two chromosomes say, "
                   "and which of the two questions nanopore can answer")
    bm.BYLINE = "Michal Rozenwald · UC Berkeley · Streets & Urnov labs"
    bm.STATUS = "T cells, Day 6, Day 28 and Day 35 · CHM13v2.0 chr1:206,583,000-206,590,000"
    C = content()
    print(f"building {STEM}.{{pdf,docx,pptx,md}} from {len(C)} blocks")
    bm.build_pdf(C, OUTDIR / f"{STEM}.pdf")
    bm.build_docx(C, OUTDIR / f"{STEM}.docx")
    bm.build_pptx(C, OUTDIR / f"{STEM}.pptx")
    bm.build_markdown(C, OUTDIR / f"{STEM}.md")


if __name__ == "__main__":
    main()
