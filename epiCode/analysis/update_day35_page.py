#!/usr/bin/env python3
"""Bring docs/day35-emseq.html up to date with the coordinate-matched comparison.

The page was written before the EM-seq positions had been mapped onto the nanopore
CpGs. It therefore reports, honestly for the time, that the per-position
correlation between the two assays is essentially zero, and it describes the assay
as short read. Both are now known to be wrong, and the numbers it quotes for
nanopore come from the filtered floor arrays rather than from a pileup.

This script rewrites the affected parts in both languages, from the facts files, and
writes the same page into the tellmemore copy so the two stay identical.

Run:  ~/miniconda3/envs/cd55mo/bin/python epiCode/analysis/update_day35_page.py
"""
from __future__ import annotations

import csv
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / "data" / "emseq_ont"
PAGES = [Path("/home/michalula/code/epicme.bio/docs/day35-emseq.html"),
         Path("/home/michalula/code/tellmemore/docs/day35-emseq.html")]

F = json.loads((DATA / "facts_emseq_ont.json").read_text())
L = json.loads((DATA / "facts_emseq_libraries.json").read_text())
P = json.loads((DATA / "facts_ont_processing.json").read_text())
RR = json.loads((DATA / "facts_rep1_vs_rep2.json").read_text())

M, FP, Z = F["mapping"], F["footprint"], F["zfpoff"]
AG, DG = F["agreement"], F["delta"]["pileup_thr0.7"]
D35 = P["days_consistent"]["day35"]
EM = L["conditions"]


def matched_js() -> str:
    rows = sorted(csv.DictReader((DATA / "emseq_vs_ont_per_cpg.csv").open()),
                  key=lambda r: int(r["amplicon_pos"]))
    g = lambda k: "[" + ",".join(f"{float(r[k]):.1f}" for r in rows) + "]"
    return ("const MATCHED = {"
            f'"cpg": [{",".join(r["cpg_index"] for r in rows)}], '
            f'"rel": [{",".join(r["rel_to_TSS"] for r in rows)}], '
            f'"emseq_nt": {g("emseq_nt_pct")}, "emseq_coff": {g("emseq_crisproff_pct")}, '
            f'"ont_nt": {g("ont_nt_pileup_pct")}, "ont_coff": {g("ont_crisproff_pileup_pct")}}};\n'
            "MATCHED.emseq_delta = MATCHED.emseq_coff.map((v,i)=> v - MATCHED.emseq_nt[i]);\n"
            "MATCHED.ont_delta = MATCHED.ont_coff.map((v,i)=> v - MATCHED.ont_nt[i]);\n")


def set_inline(html: str, key: str, ru: str) -> str:
    """Keep the page's own Russian text in step with the dictionary.

    The markup carries Russian inline and swaps it through the dictionary on load,
    so a key changed only in the dictionary would leave stale text in the source and
    for the moment before the script runs.
    """
    pat = re.compile(r'<(?P<tag>\w+)(?P<attrs>[^>]*data-i18n="' + re.escape(key) +
                     r'"[^>]*)>(?P<body>.*?)</(?P=tag)>', re.S)
    m = pat.search(html)
    if not m:
        return html
    return html[:m.start()] + f"<{m.group('tag')}{m.group('attrs')}>{ru}</{m.group('tag')}>" + \
        html[m.end():]


def set_i18n(html: str, key: str, ru: str, en: str) -> str:
    """Replace one key in both dictionaries, or add it if missing."""
    out = set_inline(html, key, ru)
    for lang, text in (("ru", ru), ("en", en)):
        start = out.index(f"  {lang}: {{")
        end = out.index("\n  }", start + 10)
        block = out[start:end]
        pat = re.compile(r"(?m)^(\s*)'" + re.escape(key) + r"':\s*'(?:[^'\\]|\\.)*',?$")
        value = text.replace("\\", "\\\\").replace("'", "\\'")
        if pat.search(block):
            block = pat.sub(lambda m: f"{m.group(1)}'{key}': '{value}',", block, count=1)
        else:
            tail = block.rstrip()
            if not tail.endswith(","):
                tail += ","
            block = tail + f"\n    '{key}': '{value}',"
        out = out[:start] + block + out[end:]
    return out


def main() -> None:
    src = PAGES[0].read_text(encoding="utf-8")
    html = src

    # ---------------------------------------------------------------- banner
    banner_html = '''
    <div class="donor-banner" style="border-color:var(--orange);">
      <svg width="17" height="17" viewBox="0 0 16 16" fill="none" style="margin-top:1px; flex-shrink:0;"><circle cx="8" cy="8" r="7" stroke="#E69F00" stroke-width="1.5"/><path d="M8 4.5v4.2M8 11.2v.6" stroke="#E69F00" stroke-width="1.5" stroke-linecap="round"/></svg>
      <span data-i18n="update-banner"></span>
    </div>
'''
    anchor = '''    </div>
  </section>

  <section id="design" style="padding-top:0;">'''
    assert anchor in html
    html = html.replace(anchor, "    </div>\n" + banner_html + "  </section>\n\n"
                        "  <section id=\"design\" style=\"padding-top:0;\">", 1)

    html = set_i18n(
        html, "update-banner",
        "<strong>Обновлено 23 декабря 2026.</strong> 91 позиция EM-seq сопоставлена с "
        "координатами генома, и вывод раздела 4 о нулевой корреляции отозван: методы "
        "совпадают. Ниже также исправлены длина ампликона и описание химии, а значения "
        "нанопоры пересчитаны пайлапом вместо floor-оценки. Что именно изменилось, видно по "
        "подписям «обновлено».",
        "<strong>Updated 23 December 2026.</strong> The 91 EM-seq positions have been mapped onto "
        "genomic coordinates, and section 4's conclusion that the correlation is essentially zero "
        "is withdrawn: the two methods agree. The amplicon length and the description of the "
        "chemistry are corrected below, and the nanopore values are recomputed from a pileup "
        "rather than a floor estimate.")

    # ------------------------------------------------------------- hero text
    html = set_i18n(
        html, "hero-sub",
        "Эта страница сравнивает два способа прочитать метилирование CD55 у одного донора на "
        "35-й день. Первый — нанопора по нативной ДНК, где метилирование вызывает модель по "
        "сырому сигналу. Второй — ферментативная конверсия (EM-seq) по протоколу "
        "LEMONmethyl-seq: неметилированные цитозины превращаются в тимины, ампликон CD55 "
        "амплифицируется и читается той же нанопорой. То есть различаются химия и способ "
        "считывания, а не прибор.",
        "This page compares two ways of reading CD55 methylation in one donor at Day 35. The "
        "first is nanopore on native DNA, where a model calls methylation from the raw signal. "
        "The second is enzymatic conversion (EM-seq) following the LEMONmethyl-seq protocol: "
        "unmethylated cytosines become thymines, the CD55 amplicon is amplified and sequenced on "
        "the same nanopore platform. What differs is the chemistry and the readout, not the "
        "instrument.")

    html = set_i18n(
        html, "design-note",
        f"91 CpG-позиция на ампликоне (33–1450 п.н. внутри прочтения). <strong>Обновлено:</strong> "
        f"эти позиции сопоставлены с геномом и соответствуют CpG_{M['cpg_index_first']}–"
        f"CpG_{M['cpg_index_last']} из 137 нанопорового окна, hg38 chr1:{M['hg38_first']:,}–"
        f"{M['hg38_last']:,} ({M['rel_to_TSS_first']:+}…{M['rel_to_TSS_last']:+} п.н. от TSS). "
        f"Сам продукт ПЦР — {L['amplicon']['product_with_primers_bp']:,} п.н. с праймерами и "
        f"{L['amplicon']['insert_between_primers_bp']:,} п.н. между ними. Покрытие на позицию: "
        "Coff ≈ 800–840×, ZFPoff ≈ 1800–3300×, NT неравномерно (39–48× у пары 1B против "
        "800–1400× у 3B).",
        f"91 CpG positions on the amplicon (33–1450 bp within the read). <strong>Updated:</strong> "
        f"these have been mapped to the genome and are CpG_{M['cpg_index_first']} to "
        f"CpG_{M['cpg_index_last']} of the 137-CpG nanopore window, hg38 chr1:{M['hg38_first']:,}-"
        f"{M['hg38_last']:,} ({M['rel_to_TSS_first']:+} to {M['rel_to_TSS_last']:+} bp from the "
        f"TSS). The PCR product itself is {L['amplicon']['product_with_primers_bp']:,} bp with "
        f"primers and {L['amplicon']['insert_between_primers_bp']:,} bp between them. Coverage per "
        "position: Coff about 800-840x, ZFPoff about 1800-3300x, NT uneven (39-48x for the 1B "
        "pair against 800-1400x for 3B).")

    html = set_i18n(
        html, "igv-caption",
        f"IGV, покрытие по всем 10 баркодам вдоль ампликона CD55 "
        f"({L['amplicon']['product_with_primers_bp']:,} п.н. с праймерами; раньше на этой "
        "странице стояло 1,341 п.н.). Сверху вниз: Coff_1.1/1.2, NT_1B.1/1B.2, NT_3B.1/3B.2, "
        "ZFP_1A.1/1A.2, ZFP_3A.1/3A.2. Заметен провал покрытия у пары NT_1B.",
        f"IGV, coverage across all 10 barcodes along the CD55 amplicon "
        f"({L['amplicon']['product_with_primers_bp']:,} bp with primers; this page previously said "
        "1,341 bp). Top to bottom: Coff_1.1/1.2, NT_1B.1/1B.2, NT_3B.1/3B.2, ZFP_1A.1/1A.2, "
        "ZFP_3A.1/3A.2. The NT_1B pair's coverage dip is visible.")

    # ------------------------------------------------- cross-method section
    old_table = '''          <th data-i18n="th-ont">ONT Day 35 (наивная floor-оценка)</th>
          <th data-i18n="th-nmol">N молекул (ONT)</th>'''
    new_table = '''          <th data-i18n="th-ont2">ONT, пайлап (все прочтения, порог 0.7)</th>
          <th data-i18n="th-ont">ONT, старая floor-оценка</th>
          <th data-i18n="th-nmol">N молекул (ONT)</th>'''
    assert old_table in html
    html = html.replace(old_table, new_table, 1)

    html = html.replace(
        '''<td class="num"><strong>4.9%</strong></td><td class="num">19.7%</td>''',
        f'''<td class="num"><strong>4.9%</strong></td>'''
        f'''<td class="num"><strong>{D35['control']['counted_pct']:.1f}%</strong></td>'''
        f'''<td class="num" style="opacity:.6;">19.7%</td>''', 1)
    html = html.replace(
        '''<td class="num"><strong>62.7%</strong></td><td class="num">58.7%</td>''',
        f'''<td class="num"><strong>62.7%</strong></td>'''
        f'''<td class="num"><strong>{D35['CRISPRoff']['counted_pct']:.1f}%</strong></td>'''
        f'''<td class="num" style="opacity:.6;">58.7%</td>''', 1)
    html = re.sub(
        r'(<strong>\+57\.8 <span data-i18n="pp">[^<]*</span></strong></td>)<td class="num">\+39\.0 ',
        lambda m: m.group(1) + f'<td class="num"><strong>+{D35["gain_pp"]:.1f} '
                  f'<span data-i18n="pp">п.п.</span></strong></td><td class="num" style="opacity:.6;">+39.0 ',
        html, count=1)

    html = set_i18n(html, "th-ont2",
                    "ONT, пайлап (все прочтения, порог 0.7)",
                    "ONT, pileup (every read, threshold 0.7)")
    html = set_i18n(html, "th-ont",
                    "ONT, старая floor-оценка", "ONT, the old floor estimate")

    html = set_i18n(
        html, "cross-lede",
        "Данные Day 35 ONT — тот же донор и тот же день, что и EM-seq выше. "
        "<strong>Обновлено:</strong> в таблице теперь две колонки нанопоры. Жирная — "
        "рекомендованная статистика: все выровненные прочтения, явный порог вызова 0.7, цепи "
        "объединены, доля считается как метилированные / (метилированные + канонические). "
        "Бледная — прежняя floor-оценка из отфильтрованных массивов, оставлена для сравнения.",
        "The Day 35 ONT data come from the same donor and day as the EM-seq above. "
        "<strong>Updated:</strong> the table now carries two nanopore columns. The bold one is the "
        "recommended statistic: every aligned read, an explicit 0.7 call threshold, strands "
        "combined, methylation counted as methylated over methylated plus canonical. The faded one "
        "is the old floor estimate from the filtered arrays, kept for comparison.")

    html = set_i18n(
        html, "cross-read-p1",
        f"<strong>На рекомендованной статистике обе химии читают одно и то же.</strong> "
        f"Контроль: 4.9% у EM-seq против {D35['control']['counted_pct']:.1f}% у нанопоры. "
        f"CRISPRoff: 62.7% против {D35['CRISPRoff']['counted_pct']:.1f}%. Остаточное расхождение "
        f"под CRISPRoff около {AG['CRISPRoff']['pileup_thr0.7']['mean_bias_pp']:.0f} п.п. "
        "воспроизводится на второй независимой нанопоровой библиотеке, то есть оно "
        "систематическое между методами, а не особенность одного прогона. Кандидаты: смещение "
        "ПЦР на конвертированной матрице, полнота конверсии, порог вызова.",
        f"<strong>On the recommended statistic the two chemistries read the same thing.</strong> "
        f"Control: 4.9% by EM-seq against {D35['control']['counted_pct']:.1f}% by nanopore. "
        f"CRISPRoff: 62.7% against {D35['CRISPRoff']['counted_pct']:.1f}%. The residual gap under "
        f"CRISPRoff, about {AG['CRISPRoff']['pileup_thr0.7']['mean_bias_pp']:.0f} points, "
        "reproduces in a second independent nanopore library, so it is systematic between methods "
        "rather than a property of one run. Candidates: PCR bias on the converted template, "
        "conversion efficiency, the call threshold.")

    html = set_i18n(
        html, "cross-read-p2",
        "<strong>Старое расхождение в контроле объяснилось полностью.</strong> 4.9% против 19.7% "
        "возникало по двум причинам сразу. Первая: массив отфильтрован "
        "<code>NoFullyUnmeth</code>, то есть полностью неметилированные молекулы выброшены до "
        f"подсчёта. Вторая, более крупная: 19.7% считались по всем 137 CpG, а EM-seq видит только "
        f"{M['n_positions']} из них; остальные {F['coverage']['n_outside']} лежат во флангах и "
        f"метилированы на {F['coverage']['ont_nt_pileup_mean_outside']:.0f}%. На общих CpG и с "
        "честной статистикой противоречия нет.",
        "<strong>The old control disagreement is fully explained.</strong> The 4.9% against 19.7% "
        "came from two causes at once. First, the array was filtered with "
        "<code>NoFullyUnmeth</code>, so fully unmethylated molecules were dropped before counting. "
        f"Second, and larger: the 19.7% was computed over all 137 CpGs while EM-seq sees only "
        f"{M['n_positions']} of them; the other {F['coverage']['n_outside']} lie in the flanks and "
        f"are {F['coverage']['ont_nt_pileup_mean_outside']:.0f}% methylated. On shared CpGs with an "
        "honest statistic there is no contradiction.")

    html = set_i18n(
        html, "cross-disclaimer",
        "<strong>Донор:</strong> все данные на этой странице, и EM-seq, и обе нанопоровые "
        "библиотеки Day 35, получены от одного донора. Данные 6-го дня на других страницах — "
        "другой донор, это показано генотипами в том же окне и подтверждено лабораторным "
        "журналом.",
        "<strong>Donor:</strong> everything on this page, the EM-seq libraries and both Day 35 "
        "nanopore libraries, comes from one donor. The Day 6 data on other pages are a different "
        "donor, shown by the genotypes in the same window and confirmed from the lab record.")

    html = set_i18n(
        html, "tercile-p",
        "<strong>Обновлено: этот раздел устарел, см. раздел 4.</strong> Он писался, когда точного "
        "сопоставления CpG между методами не было, и сравнивал форму грубо: каждый профиль делится "
        "на три равные по числу CpG части, и смотрится среднее метилирование в каждой. Оставлен "
        "как есть, чтобы видно было, что именно изменило сопоставление по координатам.",
        "<strong>Updated: this section is superseded by section 4.</strong> It was written when "
        "no exact CpG match between the methods existed, and compares the shapes crudely: each "
        "profile is split into three equal thirds by CpG count and the mean methylation of each is "
        "taken. It is left as it was, so that what the coordinate match changed can be seen.")

    # ------------------------------------------------------------ section 4
    old4_start = html.index('<h3 class="sub-h" data-i18n="align-h3">')
    old4_end = html.index('<h3 class="sub-h" data-i18n="overlay-h3">')
    new4 = '''<h3 class="sub-h" data-i18n="align2-h3">4. Сопоставление по геномным координатам — сделано</h3>
    <p data-i18n="align2-p1"></p>
    <div class="res-tablewrap">
      <table>
        <thead><tr><th data-i18n="th-metric">Метрика</th><th data-i18n="th-value">Значение</th></tr></thead>
        <tbody>
          <tr><td data-i18n="m-map">Куда легли 91 позиция EM-seq</td><td class="num">CpG_%d–CpG_%d</td></tr>
          <tr><td data-i18n="m-nt">Контроль, корреляция по CpG</td><td class="num">r = %.2f</td></tr>
          <tr><td data-i18n="m-coff">CRISPRoff, корреляция по CpG</td><td class="num">r = %.2f</td></tr>
          <tr><td data-i18n="m-delta">Прирост на каждом CpG</td><td class="num">r = %.2f (p = %.0e)</td></tr>
        </tbody>
      </table>
    </div>
    <div class="disclaimer" data-i18n="align2-disclaimer"></div>

    <div class="chart-panel">
      <div class="chart-title" data-i18n="chart3-title"></div>
      <svg id="scatterChart" viewBox="0 0 720 320" preserveAspectRatio="none"></svg>
      <div class="legend">
        <span><span class="dot" style="background:var(--orange)"></span><span data-i18n="scatter-legend"></span></span>
      </div>
    </div>
    <p class="caveat-inline" data-i18n="chart3-note"></p>

    ''' % (M["cpg_index_first"], M["cpg_index_last"],
           AG["NT"]["pileup_thr0.7"]["pearson_r"], AG["CRISPRoff"]["pileup_thr0.7"]["pearson_r"],
           DG["pearson_r"], DG["pearson_p"])
    html = html[:old4_start] + new4 + html[old4_end:]

    html = set_i18n(
        html, "align2-h3",
        "4. Сопоставление по геномным координатам — сделано",
        "4. The genomic coordinate match, now done")
    html = set_i18n(
        html, "align2-p1",
        "Раньше здесь стоял честный отрицательный результат: корреляция профилей по "
        "«относительной позиции в окне» была нулевой. Теперь позиции сопоставлены по-настоящему. "
        "91 позиция EM-seq опознана по рисунку расстояний между CpG: при одном-единственном "
        "сдвиге все 91 попадают на реальные CpG генома, у ближайшего конкурента совпадает 12. "
        "Нанопора берётся пайлапом по всем прочтениям с порогом 0.7.",
        "This section used to report an honest negative result: the correlation between the two "
        "profiles on a relative-position axis was zero. The positions are now matched properly. "
        "The 91 EM-seq positions were identified from their CpG spacing fingerprint: at one single "
        "offset all 91 land on real genomic CpGs, against 12 for the nearest rival. Nanopore is "
        "taken as a pileup over every read at a 0.7 threshold.")
    html = set_i18n(
        html, "align2-disclaimer",
        "<strong>Прежний вывод отозван.</strong> Нулевая корреляция была артефактом оси, а не "
        "расхождением методов. На общих CpG обе химии дают один и тот же профиль.",
        "<strong>The earlier conclusion is withdrawn.</strong> The zero correlation was an "
        "artefact of the axis, not a disagreement between methods. On shared CpGs the two "
        "chemistries give the same profile.")
    for key, ru, en in (
            ("m-map", "Куда легли 91 позиция EM-seq", "Where the 91 EM-seq positions land"),
            ("m-nt", "Контроль, корреляция по CpG", "Control, per-CpG correlation"),
            ("m-coff", "CRISPRoff, корреляция по CpG", "CRISPRoff, per-CpG correlation"),
            ("m-delta", "Прирост на каждом CpG", "Gain at each CpG")):
        html = set_i18n(html, key, ru, en)

    html = set_i18n(
        html, "chart3-title",
        "Прирост метилирования на каждом CpG: EM-seq против нанопоры, общие координаты",
        "Methylation gained at each CpG: EM-seq against nanopore, on shared coordinates")
    html = set_i18n(
        html, "scatter-legend",
        "каждая точка — один из 91 общего CpG",
        "each point is one of the 91 shared CpGs")
    html = set_i18n(
        html, "chart3-note",
        "Точки ложатся вдоль диагонали, а не облаком. Это и есть кросс-платформенная проверка, "
        "которой раньше не хватало.",
        "The points follow the diagonal rather than scattering. This is the cross-platform check "
        "that was missing before.")

    # --------------------------------------------------------- conclusions
    html = set_i18n(
        html, "concl-p1",
        "Основной результат Day 35 — CRISPRoff молчит CD55 через метилирование промотора — "
        "подтверждён вторым способом измерения на том же материале, и теперь подтверждён "
        f"по каждому CpG, а не только по общему проценту: r = "
        f"{AG['CRISPRoff']['pileup_thr0.7']['pearson_r']:.2f} по уровню и "
        f"r = {DG['pearson_r']:.2f} по приросту.",
        "The core Day 35 finding, that CRISPRoff silences CD55 through promoter methylation, is "
        "confirmed by a second readout on the same material, and now confirmed CpG by CpG rather "
        f"than only as a global percentage: r = "
        f"{AG['CRISPRoff']['pileup_thr0.7']['pearson_r']:.2f} on the level and "
        f"r = {DG['pearson_r']:.2f} on the gain.")
    html = set_i18n(
        html, "concl-disclaimer",
        f"<strong>Что добавилось с прошлой версии.</strong> Отпечаток редактора виден обеими "
        f"химиями: четыре CpG под протоспейсером и PAM набирают "
        f"{FP['emseq_median_gain_pp']:.0f} п.п. по EM-seq против "
        f"{FP['emseq_neighbour_median_gain_pp']:.0f} п.п. у соседей. ZFPoff щадит свой сайт, а не "
        f"сайт CRISPRoff: на CpG_77 CRISPRoff добавляет {FP['emseq_gain_pp'][3]:.0f} п.п., а "
        f"ZFPoff {Z['gain_pp_at_footprint_cpgs'][3]:.0f}. Вторая нанопоровая библиотека Day 35 "
        f"совпадает с первой (r = {RR['per_cpg']['0.7']['pearson_r']:.3f}, ни один CpG не "
        "различается значимо). Тот же провал у сайта гида независимо описан в препринте "
        "Christenson и соавторов (bioRxiv 2026, doi:10.64898/2026.02.24.707761), чей протокол "
        "LEMONmethyl-seq здесь и использован.",
        f"<strong>What is new since the previous version.</strong> The editor footprint is visible "
        f"to both chemistries: the four CpGs under the protospacer and PAM gain "
        f"{FP['emseq_median_gain_pp']:.0f} points by EM-seq against "
        f"{FP['emseq_neighbour_median_gain_pp']:.0f} in their neighbours. ZFPoff spares its own "
        f"site rather than CRISPRoff's: at CpG_77 CRISPRoff adds {FP['emseq_gain_pp'][3]:.0f} "
        f"points and ZFPoff {Z['gain_pp_at_footprint_cpgs'][3]:.0f}. The second Day 35 nanopore "
        f"library agrees with the first (r = {RR['per_cpg']['0.7']['pearson_r']:.3f}, no CpG "
        "differs significantly). The same depletion at the guide site is independently reported by "
        "Christenson and colleagues (bioRxiv 2026, doi:10.64898/2026.02.24.707761), whose "
        "LEMONmethyl-seq protocol is the one used here.")

    # ------------------------------------------------------------ the data
    html = html.replace("const EXTRA = {", matched_js() + "\nconst EXTRA = {", 1)
    old_call = re.search(r"drawScatter\(\s*document\.getElementById\('scatterChart'\)[^;]*;", html)
    if old_call:
        html = html.replace(
            old_call.group(0),
            "drawScatter(document.getElementById('scatterChart'), MATCHED.ont_delta, "
            "MATCHED.emseq_delta, '#E69F00');")
    html = html.replace("ONT &#916; (naive), %", "ONT gain, pp (pileup 0.7)")

    for page in PAGES:
        page.write_text(html, encoding="utf-8")
        print(f"updated {page}")


if __name__ == "__main__":
    main()
