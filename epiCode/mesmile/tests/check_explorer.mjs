// Checks the interactive explorer: that its in-browser ddG engine agrees with the
// validated Python scan, and that the controls actually change what is on screen.
//
//   node check_explorer.mjs <explorer.html> <mesmile_model.js>
//
// The data file is inlined rather than fetched, so the check needs no server.
import { JSDOM, VirtualConsole } from 'jsdom';
import fs from 'fs';
import path from 'path';

const [htmlPath, dataPath] = process.argv.slice(2);
let html = fs.readFileSync(htmlPath, 'utf8');
const data = fs.readFileSync(dataPath, 'utf8');
const tag = '<script src="data/mesmile_model.js"></script>';
if (!html.includes(tag)) { console.log('FAILED: page does not load data/mesmile_model.js'); process.exit(1); }
html = html.replace(tag, '<script>' + data + '</script>');
// jsdom does not fetch assets/theme.css, and without it every CSS variable
// resolves to an empty string, so any colour the page reads comes out blank.
// The real stylesheet is injected here, which is also what makes the colour
// assertions below meaningful rather than vacuous.
const themePath = path.join(path.dirname(htmlPath), 'assets', 'theme.css');
if (fs.existsSync(themePath))
  html = html.replace('</head>', `<style>${fs.readFileSync(themePath, 'utf8')}</style></head>`);
else
  console.log(`note: ${themePath} not found, colour checks will be skipped`);

const errors = [];
const vc = new VirtualConsole()
  .on('jsdomError', e => errors.push('jsdomError: ' + e.message))
  .on('error', (...a) => errors.push('console.error: ' + a.join(' ')));
const dom = new JSDOM(html, { runScripts: 'dangerously', pretendToBeVisual: true, virtualConsole: vc });
const { window } = dom;
const doc = window.document;

const problems = [];
const report = (label, v) => console.log(`${label.padEnd(52)} ${v}`);
function want(label, cond, detail = '') {
  console.log(`${cond ? 'PASS' : 'FAIL'}  ${label}${detail ? '  — ' + detail : ''}`);
  if (!cond) problems.push(label);
}

report('script errors', errors.length);
errors.slice(0, 3).forEach(e => console.log('   ! ' + e));
want('the page runs without script errors', errors.length === 0);

// --- the engine agrees with Python -----------------------------------------
const M = window.MESMILE;
want('the model data loaded', !!M && M.motifs.length === 43,
     M ? `${M.motifs.length} motifs, ${M.cpgs.length} CpGs, ${M.window.seq.length} bp` : 'absent');

const note = doc.getElementById('selfcheck').textContent.trim();
report('self-check banner', JSON.stringify(note.slice(0, 96)));
want('the in-browser engine reproduces the Python scan',
     /passed|пройдена/.test(note) && !/Warning|Внимание/.test(note));

// recompute the agreement here too, independently of the banner's wording
const N = M.window.seq.length;
const mk = (pick) => { const f = new Float64Array(N); for (const c of M.cpgs){ f[c.off] = pick(c); f[c.off+1] = pick(c); } return f; };
const states = { low: mk(c => c.low), high: mk(c => c.high), unmeth: mk(() => 0) };
let worst = 0, worstName = '';
for (const [k, f] of Object.entries(states)) {
  const r = window.evaluate(f);
  for (let i = 0; i < M.motifs.length; i++) {
    const d = Math.abs(r[i].logOcc - M.motifs[i].expect[k]);
    if (d > worst) { worst = d; worstName = `${M.motifs[i].name}/${k}`; }
  }
}
// the exported matrices and reference values are rounded, so exact equality is
// not available; a genuine error in the m/g handling would be ~0.1 or larger
want('log occupancy matches Python to 1e-4 in every state and motif',
     worst < 1e-4, `max |difference| = ${worst.toExponential(2)}${worstName ? ' at ' + worstName : ''}`);

// --- the UI renders ---------------------------------------------------------
const rows = () => doc.querySelectorAll('#tf-list .tf-row');
want('every motif gets a row', rows().length === 43, `${rows().length} rows`);
want('the CpG track is drawn', doc.querySelectorAll('#window-figure svg rect').length >= 136,
     `${doc.querySelectorAll('#window-figure svg rect').length} marks`);
want('the readout is filled', doc.querySelectorAll('#readout .stat-box').length === 4);
want('a factor detail is shown', doc.getElementById('detail').textContent.length > 80);
const raw = [...doc.querySelectorAll('[data-i18n]')].filter(e => e.innerHTML.trim() === e.getAttribute('data-i18n'));
want('no element shows its translation key', raw.length === 0,
     raw.slice(0, 3).map(e => e.getAttribute('data-i18n')).join(','));

// --- the controls do something ---------------------------------------------
const firstNum = () => rows()[0].querySelector('.num').textContent;
const click = el => el.dispatchEvent(new window.MouseEvent('click', { bubbles: true }));

const atHigh = firstNum();
click(doc.querySelector('#preset-seg button[data-preset="none"]'));
const atNone = firstNum();
want('switching to an unmethylated window changes the ranking', atHigh !== atNone,
     `${atHigh} -> ${atNone}`);
const allZero = [...rows()].every(r => parseFloat(r.querySelector('.num').textContent) === 0);
want('with nothing methylated every change is exactly zero', allZero);

click(doc.querySelector('#preset-seg button[data-preset="full"]'));
const atFull = firstNum();
want('a fully methylated window gives the largest spread', atFull !== atNone, `${atFull}`);

// by-hand mode: methylate one CpG and check something moves
click(doc.querySelector('#mode-seg button[data-mode="manual"]'));
want('by-hand mode starts from nothing methylated',
     [...rows()].every(r => parseFloat(r.querySelector('.num').textContent) === 0));
const bars = doc.querySelectorAll('#window-figure svg rect[data-cpg]');
click(bars[bars.length - 1]);
const anyMoved = [...rows()].some(r => parseFloat(r.querySelector('.num').textContent) !== 0);
want('clicking a single CpG moves at least one factor', anyMoved);

click(doc.getElementById('man-cluster'));
const clusterTxt = doc.getElementById('readout').textContent;
want('the #78-83 shortcut methylates exactly six CpGs', /6 \/ 136/.test(clusterTxt),
     clusterTxt.replace(/\s+/g, ' ').slice(0, 70));

// filters and sorting
click(doc.querySelector('#class-chips .chip'));
want('a class filter removes rows', rows().length < 43, `${rows().length} rows left`);
click(doc.querySelector('#class-chips .chip'));
want('clicking it again restores them', rows().length === 43);

const sel = doc.getElementById('sort-sel');
const before = [...rows()].map(r => r.querySelector('.nm').textContent).join(',');
sel.value = 'name';
sel.dispatchEvent(new window.Event('change', { bubbles: true }));
const after = [...rows()].map(r => r.querySelector('.nm').textContent).join(',');
want('changing the sort reorders the list', before !== after);
const names = [...rows()].map(r => r.querySelector('.nm').textContent);
want('sorting by name really is alphabetical',
     names.join(',') === [...names].sort((a, b) => a.localeCompare(b)).join(','));

// selecting a factor
click(rows()[3]);
want('clicking a row selects it', doc.querySelectorAll('.tf-row.sel').length === 1);
const title = doc.getElementById('detail-title').textContent;
want('the detail panel names the selected factor',
     title.includes(rows()[3].querySelector('.nm').textContent), title);

// language switch
const h1ru = doc.querySelector('h1').textContent;
click(doc.querySelector('#lang-switch button[data-lang="en"]'));
want('the language switch works', doc.querySelector('h1').textContent !== h1ru,
     JSON.stringify(doc.querySelector('h1').textContent.slice(0, 48)));
want('nothing broke after switching language', errors.length === 0);

// --- the two factor figures -------------------------------------------------
const mapRows = () => [...doc.querySelectorAll('#window-figure svg text[data-tf]')];
want('the methylation track and the factor rows share one figure',
     doc.querySelectorAll('#window-figure svg').length === 1 && !doc.getElementById('site-map'),
     'one SVG, no separate map card');
want('the factor rows follow the list exactly',
     mapRows().length === rows().length, `${mapRows().length} rows vs ${rows().length} in the list`);
const peakTfs = new Set(M.overlap.panel_factors_with_peaks.map(v => v.tf));
want('the map knows which factors have a measured peak', peakTfs.size === 7,
     [...peakTfs].join(','));
// peaks must not be drawn in the two meaning colours
const mapFills = [...doc.querySelectorAll('#window-figure svg rect[data-peak]')]
  .map(r => (r.getAttribute('fill') || '').toLowerCase());
const neutral = mapFills.filter(f => f === '#6e8079').length;
const themed = fs.existsSync(themePath);
want('measured peaks are drawn in a neutral colour, not blue or orange',
     !themed || neutral >= 7, `${neutral} neutral bands`);
want('no peak band is drawn in a meaning colour',
     !themed || !mapFills.some(f => f === '#56b4e9' || f === '#e69f00'));
const before2 = doc.getElementById('detail-title').textContent;
const hits = [...doc.querySelectorAll('#window-figure svg rect[data-row]')];
want('every map row is clickable', hits.length === mapRows().length, `${hits.length} hit areas`);
click(hits[hits.length - 1]);
want('clicking a map row selects that factor',
     doc.getElementById('detail-title').textContent !== before2,
     doc.getElementById('detail-title').textContent);

const letters = () => doc.querySelectorAll('#motif-card svg g text');
want('the motif logo is drawn', letters().length > 10, `${letters().length} letters`);
const labels = [...doc.querySelectorAll('#motif-card svg > text')];
want('the motif card has its three rows labelled', labels.length >= 3);
const selIdx = +doc.querySelector('.tf-row.sel').dataset.k;
const motifLen = M.motifs[selIdx].psam.length;
want('the genomic sequence row has one letter per motif position',
     labels.length === 3 + motifLen, `${labels.length - 3} letters for a ${motifLen}-position motif`);
const card = doc.querySelector('#motif-card svg');
const vbH = +card.getAttribute('viewBox').split(' ')[3];
const spill = [...doc.querySelectorAll('#motif-card svg rect')]
  .filter(r => +r.getAttribute('y') < 0 || +r.getAttribute('y') + +r.getAttribute('height') > vbH);
want('nothing in the motif card escapes its frame', spill.length === 0);

// --- row ordering -----------------------------------------------------------
const listNames = () => [...rows()].map(r => r.querySelector('.nm').textContent);
const figNames = () => mapRows().map(t => t.getAttribute('data-tf'));
want('the figure and the list are in the same order',
     figNames().join(',') === listNames().join(','));

const dirBtn = doc.getElementById('order-dir');
const beforeDir = listNames().join(',');
click(dirBtn);
want('the direction button reverses the order',
     listNames().join(',') === beforeDir.split(',').reverse().join(','));
want('the figure follows the reversal', figNames().join(',') === listNames().join(','));
click(dirBtn);
want('pressing it again restores the order', listNames().join(',') === beforeDir);

// drag the last row to the top
const resetBtn = doc.getElementById('order-reset');
want('the reset button is hidden until an order is dragged', resetBtn.hidden);
const hitRects = [...doc.querySelectorAll('#window-figure svg rect[data-row]')];
const svgEl2 = doc.querySelector('#window-figure svg');
svgEl2.getBoundingClientRect = () => ({top: 0, left: 0, width: 980, height: 600});
Object.defineProperty(svgEl2, 'viewBox', {value: {baseVal: {height: 600}}, configurable: true});
const movedName = listNames()[listNames().length - 1];
const down = new window.MouseEvent('pointerdown', {bubbles: true, cancelable: true});
hitRects[hitRects.length - 1].dispatchEvent(down);
const mv = new window.MouseEvent('pointermove', {bubbles: true});
Object.defineProperty(mv, 'clientY', {value: 0});
window.dispatchEvent(mv);
window.dispatchEvent(new window.MouseEvent('pointerup', {bubbles: true}));
want('dragging a row moves it to where it was dropped',
     listNames()[0] === movedName, `${movedName} -> position ${listNames().indexOf(movedName) + 1}`);
want('the dragged order keeps every factor',
     listNames().length === 43 && new Set(listNames()).size === 43);
want('the figure shows the dragged order too', figNames().join(',') === listNames().join(','));
want('the reset button appears once an order is dragged', !resetBtn.hidden);
click(resetBtn);
want('resetting returns to the sorted order', listNames().join(',') === beforeDir);
want('nothing broke while reordering', errors.length === 0);

// --- the factors with no matrix -------------------------------------------
const otherRows = () => [...doc.querySelectorAll('#window-figure svg text[data-other]')];
const expectedOther = M.overlap.other_factors_with_peaks.length;
// an absolute floor as well as the data's own count: comparing only against the
// data would pass silently if the export came out empty, which it once did
want('factors that bind here without a matrix get their own band',
     otherRows().length === expectedOther && otherRows().length >= 40,
     `${otherRows().length} rows`);
want('CTCF, SP1 and NRF1 are among them',
     ['CTCF', 'SP1', 'NRF1'].every(tf =>
       doc.querySelector(`#window-figure svg text[data-other="${tf}"]`)),
     otherRows().slice(0, 4).map(t => t.getAttribute('data-other')).join(','));
const otherNames = new Set(otherRows().map(t => t.getAttribute('data-other')));
want('no factor appears in both bands',
     ![...otherNames].some(tf => M.motifs.some(m => m.tf === tf)));
want('they carry measured peaks',
     ['CTCF', 'NRF1'].every(tf => doc.querySelector(`#window-figure svg rect[data-peak="${tf}"]`)));
want('they carry no predicted site, because there is no matrix to predict from',
     ![...otherNames].some(tf => doc.querySelector(`#window-figure svg rect[data-site="${tf}"]`)));
const othersBox = doc.getElementById('show-others');
othersBox.checked = false;
othersBox.dispatchEvent(new window.Event('change', {bubbles: true}));
want('the band can be hidden', otherRows().length === 0);
othersBox.checked = true;
othersBox.dispatchEvent(new window.Event('change', {bubbles: true}));
want('and shown again', otherRows().length === expectedOther);

// --- zoom -------------------------------------------------------------------
const axisLabels = () => [...doc.querySelectorAll('#window-figure svg text')]
  .map(t => t.textContent).filter(x => /^\d[\d\u00a0 ]+$/.test(x));
const wholeAxis = axisLabels().join('|');
const zoomReset = doc.getElementById('zoom-reset');
want('the reset-zoom button is hidden at full extent', zoomReset.hidden);
click(doc.getElementById('zoom-in'));
want('zooming in narrows the axis', axisLabels().join('|') !== wholeAxis,
     axisLabels().join(' .. '));
want('the zoom reset appears once zoomed', !zoomReset.hidden);
const spanOf = () => {
  const n = axisLabels().map(x => +x.replace(/[^\d]/g, ''));
  return n[1] - n[0];
};
const inSpan = spanOf();
click(doc.getElementById('zoom-out'));
want('zooming out widens it again', spanOf() > inSpan, `${inSpan} -> ${spanOf()} bp`);
click(doc.getElementById('zoom-in'));
click(doc.getElementById('zoom-in'));
click(doc.getElementById('zoom-in'));
want('a zoomed view keeps every factor row',
     rows().length === 43 && otherRows().length === expectedOther);
want('the CpG ticks get wider as the view narrows',
     +doc.querySelector('#window-figure svg rect[data-cpg]').getAttribute('width') > 4.2,
     `${doc.querySelector('#window-figure svg rect[data-cpg]').getAttribute('width')} px`);
click(zoomReset);
want('reset returns to the whole window', axisLabels().join('|') === wholeAxis);
want('and hides itself again', zoomReset.hidden);

// --- legend -----------------------------------------------------------------
// one swatch per entry; the dashed lane is a line, the rest are rects
const swatches = [...doc.querySelectorAll('#figure-legend svg')].map(svg => {
  const r = svg.querySelector('rect');
  return r ? `${r.getAttribute('width')}x${r.getAttribute('height')}` : 'dashed-line';
});
want('the legend has an entry per mark', swatches.length === 7, swatches.join(' '));
want('entries that share a colour differ in shape, since blue and orange are reused',
     new Set(swatches).size >= 4, [...new Set(swatches)].join(' '));
want('nothing broke through all of that', errors.length === 0);

// --- why a lane is empty ----------------------------------------------------
const ev = {};
for (const v of M.evidence.factors) ev[v.tf] = v;
const evCount = {};
for (const v of M.evidence.factors) evCount[v.state] = (evCount[v.state] || 0) + 1;
want('every panel factor has an evidence state from every source',
     M.evidence.factors.length === 48,
     Object.entries(evCount).map(([k, n]) => `${k} ${n}`).join(', '));
want('the four states are all represented',
     ['bound', 'no_peak', 'elsewhere', 'never'].every(k => evCount[k] > 0));
want('each state is justified by counts, not asserted',
     M.evidence.factors.every(v =>
       v.state !== 'never' || (v.assays_anywhere === 0 && !v.k562_assays)) &&
     M.evidence.factors.every(v =>
       v.state !== 'elsewhere' || v.assays_anywhere > 0));

// the badge is the thing that has to be legible, so it is checked by name
const badgeOf = tf => {
  const e = doc.querySelector(`#window-figure svg text[data-ev-tf="${tf}"]`);
  return e && e.getAttribute('data-ev');
};
want('every row carries an evidence badge',
     doc.querySelectorAll('#window-figure svg text[data-ev]').length === rows().length,
     `${doc.querySelectorAll('#window-figure svg text[data-ev]').length} badges`);
want('a factor with a peak here is badged as such', badgeOf('ZNF395') === 'bound');
want('MBD1 is badged as a real negative — looked for in K562, not found',
     badgeOf('MBD1') === 'no_peak' && ev['MBD1'].k562_assays > 0);
want('a factor assayed only in other cell types is badged apart from both',
     badgeOf('TET2') === 'elsewhere' && ev['TET2'].assays_anywhere > 0 &&
     ev['TET2'].k562_assays === 0,
     `TET2: ${ev['TET2'].assays_anywhere} experiments, ${ev['TET2'].cell_types_assayed} cell types`);
want('a factor nobody has ever ChIP-ed is badged apart again',
     badgeOf('ZNF831') === 'never' && ev['ZNF831'].assays_anywhere === 0);
want('the four badges carry four different labels',
     new Set(['ZNF395', 'MBD1', 'TET2', 'ZNF831'].map(tf =>
       doc.querySelector(`#window-figure svg text[data-ev-tf="${tf}"]`).textContent)).size === 4,
     ['ZNF395', 'MBD1', 'TET2', 'ZNF831'].map(tf =>
       doc.querySelector(`#window-figure svg text[data-ev-tf="${tf}"]`).textContent).join(' / '));
want('a real negative also gets a dashed lane',
     doc.querySelectorAll('#window-figure svg line[data-assayed]').length === evCount.no_peak,
     `${doc.querySelectorAll('#window-figure svg line[data-assayed]').length} dashed lanes`);
want('an unexpressed factor is marked as such',
     doc.querySelector('#window-figure svg text[data-tf="POU5F1"]').getAttribute('font-style') === 'italic',
     `POU5F1 at ${ev['POU5F1'].k562_tpm} TPM`);
want('peak quality is carried, so a weak peak can be told from a strong one',
     ev['ZNF395'].best_q > ev['POU5F1'].best_q,
     `ZNF395 q* ${ev['ZNF395'].best_q} vs POU5F1 q* ${ev['POU5F1'].best_q}`);
const mbd1Row = [...rows()].find(r => r.querySelector('.nm').textContent === 'MBD1');
click(mbd1Row);
want('the detail panel states the evidence, not just the prediction',
     /assayed in K562, no peak here|профилирован в K562/.test(doc.getElementById('detail').textContent));
want('the legend gained an entry for the dashed lane',
     doc.querySelectorAll('#figure-legend > span').length === 7);

// --- the wheel must not hijack the page scroll ------------------------------
// the figure is redrawn on every interaction, so the SVG has to be re-queried:
// dispatching on a detached node would make both of these pass for nothing
const figSvg = () => doc.querySelector('#window-figure svg');
const axisNow = () => [...doc.querySelectorAll('#window-figure svg text')]
  .map(t => t.textContent).filter(x => /^\d[\d\u00a0 ]+$/.test(x)).join('|');
const before3 = axisNow();
const plainWheel = new window.Event('wheel', {bubbles: true, cancelable: true});
Object.defineProperties(plainWheel, {deltaY: {value: 120}, clientX: {value: 400},
                                     ctrlKey: {value: false}, metaKey: {value: false}});
figSvg().dispatchEvent(plainWheel);
want('a plain wheel scrolls the page instead of zooming', axisNow() === before3);
want('and the event is not swallowed', !plainWheel.defaultPrevented);
const ctrlWheel = new window.Event('wheel', {bubbles: true, cancelable: true});
// scrolling up zooms in; scrolling down from the full extent would clamp back
// to the whole window and look like nothing happened
Object.defineProperties(ctrlWheel, {deltaY: {value: -120}, clientX: {value: 400},
                                    ctrlKey: {value: true}, metaKey: {value: false}});
figSvg().dispatchEvent(ctrlWheel);
want('Ctrl plus the wheel does zoom', axisNow() !== before3);
click(doc.getElementById('zoom-reset'));

// --- moving along the DNA ---------------------------------------------------
const axisPair = () => [...doc.querySelectorAll('#window-figure svg text')]
  .map(t => t.textContent).filter(x => /^\d[\d\u00a0 ]+$/.test(x))
  .map(x => +x.replace(/[^\d]/g, ''));
const panL = doc.getElementById('pan-left'), panR = doc.getElementById('pan-right');
const zoomReset2 = doc.getElementById('zoom-reset');
want('the pan arrows are disabled at full extent', panL.disabled && panR.disabled);
want('there is no overview strip when the whole window is shown',
     !doc.querySelector('#window-figure svg rect[data-viewport]'));

click(doc.getElementById('zoom-in'));
click(doc.getElementById('zoom-in'));
const [s1, e1] = axisPair();
want('zoomed in, the overview strip appears',
     !!doc.querySelector('#window-figure svg rect[data-viewport]'));
want('and the arrows become usable', !panL.disabled && !panR.disabled);

click(panR);
const [s2, e2] = axisPair();
want('the right arrow moves towards the end of the window', s2 > s1 && e2 > e1,
     `${s1}-${e1} -> ${s2}-${e2}`);
want('it moves by half the visible span, not a random jump',
     Math.abs((s2 - s1) - (e1 - s1) / 2) <= 2, `${s2 - s1} bp of ${e1 - s1}`);
click(panL);
const [s3] = axisPair();
want('the left arrow brings it back', Math.abs(s3 - s1) <= 2);

// the keyboard
const key = k => {
  const ev = new window.KeyboardEvent('keydown', {key: k, bubbles: true, cancelable: true});
  doc.getElementById('window-figure').dispatchEvent(ev);
  return ev;
};
const [s4] = axisPair();
key('ArrowRight');
want('the right arrow key pans too', axisPair()[0] > s4);
key('ArrowLeft');
want('the left arrow key pans back', Math.abs(axisPair()[0] - s4) <= 2);
const spanBefore = (p => p[1] - p[0])(axisPair());
key('ArrowUp');
want('the up key zooms in', (p => p[1] - p[0])(axisPair()) < spanBefore);
key('Home');
want('Home returns to the whole window', zoomReset2.hidden && panL.disabled);

// panning must stop at the ends rather than running off the chromosome
click(doc.getElementById('zoom-in'));
for (let i = 0; i < 40; i++) click(panL);
const [sMin] = axisPair();
want('panning left stops at the start of the window',
     sMin === M.window.start && panL.disabled, `${sMin} vs ${M.window.start}`);
for (let i = 0; i < 80; i++) click(panR);
const [, eMax] = axisPair();
want('panning right stops at the end of the window',
     eMax === M.window.end && panR.disabled, `${eMax} vs ${M.window.end}`);
want('every factor row survives panning',
     rows().length === 43 && otherRows().length === expectedOther);
click(zoomReset2);
want('nothing broke while moving about', errors.length === 0);

console.log();
console.log(problems.length ? 'FAILED: ' + problems.join('; ') : 'explorer checks passed');
process.exit(problems.length ? 1 : 0);
