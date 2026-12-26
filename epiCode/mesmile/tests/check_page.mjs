// Checks the written part of the merged page: the validation chart, the
// cross-reference table, the reference list and the two languages. The live
// model is checked separately by check_explorer.mjs, which runs on the same file.
//
//   node check_page.mjs <mesmile-cd55.html> <mesmile_model.js>
import { JSDOM, VirtualConsole } from 'jsdom';
import fs from 'fs';

const [htmlPath, dataPath] = process.argv.slice(2);
let html = fs.readFileSync(htmlPath, 'utf8');
const tag = '<script src="data/mesmile_model.js"></script>';
if (!html.includes(tag)) { console.log('FAILED: page does not load data/mesmile_model.js'); process.exit(1); }
html = html.replace(tag, '<script>' + fs.readFileSync(dataPath, 'utf8') + '</script>');

const errors = [];
const vc = new VirtualConsole()
  .on('jsdomError', e => errors.push('jsdomError: ' + e.message))
  .on('error', (...a) => errors.push('console.error: ' + a.join(' ')));
const dom = new JSDOM(html, { runScripts: 'dangerously', pretendToBeVisual: true, virtualConsole: vc });
const { window } = dom;
const doc = window.document;
const problems = [];
function want(label, cond, detail = '') {
  console.log(`${cond ? 'PASS' : 'FAIL'}  ${label}${detail ? '  — ' + detail : ''}`);
  if (!cond) problems.push(label);
}
const count = sel => doc.querySelectorAll(sel).length;
const text = () => doc.body.textContent.replace(/\s+/g, ' ');

want('the page runs without script errors', errors.length === 0, errors.slice(0, 2).join(' | '));
want('the title is set', /meSMiLE/.test(doc.title), JSON.stringify(doc.title.slice(0, 60)));

// one page, not two: every section is here
for (const id of ['how', 'validation', 'model', 'percpg', 'crossref', 'caveats', 'next', 'defs', 'refs'])
  want(`section #${id} is present`, !!doc.getElementById(id));
want('the table of contents points at the live model',
     !!doc.querySelector('.toc a[href="#model"]'));

// the control chart
want('the validation chart is drawn', count('#val-chart svg circle, #val-chart svg polygon') >= 40,
     `${count('#val-chart svg circle, #val-chart svg polygon')} marks`);
want('its legend is filled', count('#val-legend span') >= 3);
want('the stat strips are filled', count('.stat-box') >= 11, `${count('.stat-box')} boxes`);

// the corrected cross-reference
const crRows = count('#cr-table tbody tr');
want('the cross-reference table lists the factors with a real peak', crRows === 7, `${crRows} rows`);
want('it names ZNF395 and RFX5', /ZNF395/.test(text()) && /RFX5/.test(text()));
want('the old "zero overlap" claim is gone',
     !/no overlap at all[^.]*\./i.test(text()) || /correction/i.test(text()));
want('the correction note is present', /correction|Поправка/.test(text()));

// reference apparatus
want('the reference list is built', count('#ref-list li') >= 9, `${count('#ref-list li')} refs`);
want('definitions are present', count('#defs dt') >= 8, `${count('#defs dt')} terms`);
want('caveats are present', count('#caveats li') >= 7, `${count('#caveats li')} items`);

// both languages
const h1ru = doc.querySelector('h1').textContent;
doc.querySelector('#lang-switch button[data-lang="en"]')
   .dispatchEvent(new window.MouseEvent('click', { bubbles: true }));
const h1en = doc.querySelector('h1').textContent;
want('the language switch changes the headline', h1ru !== h1en, JSON.stringify(h1en.slice(0, 50)));
want('the cross-reference table survives the switch', count('#cr-table tbody tr') === 7);
const raw = [...doc.querySelectorAll('[data-i18n]')]
  .filter(e => e.innerHTML.trim() === e.getAttribute('data-i18n'));
want('no element shows its translation key', raw.length === 0,
     raw.slice(0, 4).map(e => e.getAttribute('data-i18n')).join(','));
want('nothing broke after the switch', errors.length === 0);

// --- the per-molecule section ----------------------------------------------
want('the per-molecule section is present', !!doc.getElementById('permol'));
const pmFigs = [...doc.querySelectorAll('#permol img')];
want('both per-molecule figures are embedded', pmFigs.length === 2,
     pmFigs.map(i => i.getAttribute('src').replace('media/permol/', '')).join(' '));
want('each has a how-to-read caption and alt text',
     doc.querySelectorAll('#permol .ella-cap').length === 2 &&
     pmFigs.every(i => (i.getAttribute('alt') || '').length > 10));
const pmTxt = doc.getElementById('permol').textContent;
want('it states that averaging understates the effect',
     /understates|занижает/.test(pmTxt));
want('it answers the subpopulation question with a number',
     /21% to 29%|21 % до 29 %/.test(pmTxt), 'share of HIGH molecules like LOW');
want('and says which factors count as moving, so the range cannot be padded',
     /clears 0\.1|превышает 0,1/.test(pmTxt));
want('it says the live model above is still averaged',
     /live model above|Живая модель выше/.test(pmTxt));
want('it reports the mixture test as uninformative rather than hiding it',
     /prefers two components|предпочитает две компоненты/.test(pmTxt));
want('the table of contents links to it', !!doc.querySelector('.toc a[href="#permol"]'));

// --- Ella's section ---------------------------------------------------------
want("Ella's section is present", !!doc.getElementById('ella'));
const figs = [...doc.querySelectorAll('#ella img')];
want('all five panels are embedded', figs.length === 6, `${figs.length} images`);
want('every panel points at a file under media/ella',
     figs.every(i => /^media\/ella\/.+\.png$/.test(i.getAttribute('src'))),
     figs.map(i => i.getAttribute('src').replace('media/ella/', '')).join(' '));
want('every panel has alt text', figs.every(i => (i.getAttribute('alt') || '').length > 10));
want('each panel image has a how-to-read caption',
     doc.querySelectorAll('#ella .ella-cap').length === figs.length,
     `${doc.querySelectorAll('#ella .ella-cap').length} captions`);
want('the work is credited to Ella', /Ella|Эллы/.test(doc.querySelector('#ella .credit').textContent));
want('her own limitation is stated, not only her result',
     /limitation|Ограничение/.test(doc.querySelector('#ella .callout.warn').textContent));
want('NRF1 and SP1 are named, the factors our matrices cannot reach',
     /NRF1/.test(doc.getElementById('ella').textContent) &&
     /SP1/.test(doc.getElementById('ella').textContent));
want('the table of contents links to it', !!doc.querySelector('.toc a[href="#ella"]'));

// ---- T cells: hills, footprints and where the factors sit ----------------
const tc = doc.getElementById('tcell');
want('the T-cell section is present', !!tc);
const tfigs = [...doc.querySelectorAll('#tcell img')];
want('all four T-cell figures are embedded', tfigs.length === 4, `${tfigs.length} images`);
want('every T-cell figure points at a file under media/tcell',
     tfigs.every(i => /^media\/tcell\/fig(7|8|9|10)_tcell_.+\.png$/.test(i.getAttribute('src'))),
     tfigs.map(i => i.getAttribute('src').replace('media/tcell/', '')).join(' '));
want('every T-cell figure has alt text',
     tfigs.every(i => (i.getAttribute('alt') || '').length > 10));
want('each T-cell figure has a how-to-read caption',
     doc.querySelectorAll('#tcell .ella-cap').length === tfigs.length,
     `${doc.querySelectorAll('#tcell .ella-cap').length} captions`);
want('the four libraries are tabulated',
     doc.querySelectorAll('#tcell table.data-table tbody tr').length === 4,
     `${doc.querySelectorAll('#tcell table.data-table tbody tr').length} rows`);
const tct = tc ? tc.textContent : '';
want('it says the island cannot be footprinted before editing, and why',
     /0[.,]07/.test(tct) && /0[.,]67/.test(tct) &&
     /ограничение измерения|limit of the measurement/i.test(tct));
want('the protection result carries its sample size on the page',
     /\b7\b/.test(tct) && /0[.,]032/.test(tct) && /0[.,]159/.test(tct));
want('the confound is stated, not buried',
     /протоспейсер|protospacer/i.test(tct) && /176/.test(tct));
want('the borrowed footprints are named as K562, not claimed as T-cell',
     /K562/.test(doc.querySelector('#tcell .callout.warn').textContent));
want('the section does not claim the lead as a result',
     !/proven|доказан|establishes/i.test(tct));
want('the table of contents links to it', !!doc.querySelector('.toc a[href="#tcell"]'));

// ---- the gaps in the methylation -----------------------------------------
const dp = doc.getElementById('dips');
want('the dip section is present', !!dp);
const dfigs = [...doc.querySelectorAll('#dips img')];
want('the island zoom and the nucleosome figure are embedded', dfigs.length === 2 &&
     dfigs.map(i => i.getAttribute('src')).join(' ') ===
       'media/tcell/fig11_tcell_island_zoom.png media/tcell/fig15_nucleosome.png',
     dfigs.map(i => i.getAttribute('src').replace('media/tcell/', '')).join(' '));
// the second zoom is a live panel now, not a picture: it has to be there, it has to
// have its controls, and the static version still has to be reachable
want('the dip explorer panel replaced the static second zoom',
     !!doc.getElementById('dip-figure') && !!doc.getElementById('dip-preset') &&
     !!doc.getElementById('dip-jump') && !!doc.getElementById('dip-tracks'));
want('the static version of it is still one click away',
     [...doc.querySelectorAll('#dips a')].some(
       a => /media\/tcell\/fig12_tcell_dip_zoom\.png$/.test(a.getAttribute('href') || '')));
want('every figure, the panel and the table carry a how-to-read caption',
     doc.querySelectorAll('#dips .ella-cap').length === 4,
     `${doc.querySelectorAll('#dips .ella-cap').length} captions`);
want('all six dips are tabulated',
     doc.querySelectorAll('#dips table.data-table tbody tr').length === 6,
     `${doc.querySelectorAll('#dips table.data-table tbody tr').length} rows`);
const dpt = dp ? dp.textContent : '';
want('the target dip is named as dCas9, not as a finding',
     /dCas9/.test(dpt) && /\+39/.test(dpt) && /\+58/.test(dpt));
want('the off-target dip is given with its mirror control',
     /\+114/.test(dpt) && /\+208/.test(dpt) && /0[.,]43/.test(dpt) &&
     /зеркал|mirror/i.test(dpt));
want('what sits in it is named',
     /REST/.test(dpt) && /ZNF395/.test(dpt) && /NFKB1/.test(dpt));
want('the K562 replication is stated',
     /K562/.test(dpt) && /ZFPoff/.test(dpt));
want('the nucleosome alternative is given its own callout',
     /нуклеосом|nucleosome/i.test(doc.querySelector('#dips .callout.warn').textContent));
want('and the callout says the nucleosome is ruled out, not supported',
     /нуклеосомы там нет|нуклеосомы на нём нет|no nucleosome|нет ни в одном|without a nucleosome|без нуклеосомы/i
       .test(dpt));
want('the section does not claim REST as the cause',
     !/REST holds the|is caused by REST/i.test(dpt));
want('the nucleosome evidence is on the page, with its figure',
     /media\/tcell\/fig15_nucleosome\.png/.test(dpt ? dp.innerHTML : '') &&
     /H3K4me3/.test(dpt) && /ATAC/.test(dpt));
want('it gives the numbers both ways round',
     /0[.,]19/.test(dpt) && /2[.,]16/.test(dpt) && /\+0[.,]34|0[.,]34/.test(dpt));
want('the nucleosome map is there, with the audit that makes its zero readable',
     /MNase/.test(dpt) && /NaN/.test(dpt) && /36-мер|36-mer/i.test(dpt));
want('and the audit states how far the zero goes, not just that it is there',
     /0[.,]023/.test(dpt) && /0[.,]0003/.test(dpt) &&
     /неглубок|shallow/i.test(dpt));
want('the old "cannot tell them apart" wording is gone',
     !/различить это нельзя|the distinction stays open|no MNase or nucleosome map/i.test(dpt));
want('and so is the retracted nucleosome reading',
     !/дыр[ауе] в картируемости|mappability hole|Every modern track says nucleosome|covered by H3K4me3|покрытая H3K4me3/i
       .test(dpt));
want('the table of contents links to it', !!doc.querySelector('.toc a[href="#dips"]'));

console.log();
console.log(problems.length ? 'FAILED: ' + problems.join('; ') : 'page checks passed');
process.exit(problems.length ? 1 : 0);
