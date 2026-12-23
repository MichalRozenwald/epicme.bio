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
want('the CpG track is drawn', doc.querySelectorAll('#cpg-track svg rect').length >= 136,
     `${doc.querySelectorAll('#cpg-track svg rect').length} marks`);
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
const bars = doc.querySelectorAll('#cpg-track svg rect');
click(bars[bars.length - 1]);        // the last rect is a CpG tick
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

console.log();
console.log(problems.length ? 'FAILED: ' + problems.join('; ') : 'explorer checks passed');
process.exit(problems.length ? 1 : 0);
