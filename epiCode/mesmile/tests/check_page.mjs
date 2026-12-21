import { JSDOM } from 'jsdom';
import fs from 'fs';

const file = process.argv[2];
const html = fs.readFileSync(file, 'utf8');
const errors = [];
const dom = new JSDOM(html, {
  runScripts: 'dangerously',
  pretendToBeVisual: true,
  virtualConsole: new (await import('jsdom')).VirtualConsole().on('jsdomError', e => errors.push('jsdomError: ' + e.message))
                                                              .on('error', (...a) => errors.push('console.error: ' + a.join(' '))),
});
const { window } = dom;
const doc = window.document;

function count(sel) { return doc.querySelectorAll(sel).length; }
const report = (label, v) => console.log(`${label.padEnd(46)} ${v}`);

report('uncaught script errors', errors.length);
errors.forEach(e => console.log('   ! ' + e));

report('document title', JSON.stringify(doc.title).slice(0, 70));
report('svg elements drawn', count('svg'));
report('  validation chart nodes', count('#val-chart svg *'));
report('  CD55 bar chart bars', count('#cd55-chart svg rect'));
report('  CpG track marks', count('#pc-chart svg circle, #pc-chart svg polygon, #pc-chart svg rect'));
report('  crossref text rows', count('#cr-chart svg text'));
report('candidate table rows', count('#cd55-table tbody tr'));
report('per-CpG table rows', count('#pc-table tbody tr'));
report('reference list items', count('#ref-list li'));
report('stat boxes', count('.stat-box'));
report('untranslated placeholders left', (html.match(/__DATA__|__I18N__/g) || []).length);

// switch to English and re-render, then check nothing broke and the text changed
const h1ru = doc.querySelector('h1').textContent;
doc.querySelector('#lang-switch button[data-lang="en"]').dispatchEvent(
  new window.MouseEvent('click', { bubbles: true }));
const h1en = doc.querySelector('h1').textContent;
report('language switch changed the headline', h1ru !== h1en ? 'yes' : 'NO');
report('  EN headline', JSON.stringify(h1en.slice(0, 58)));
report('svg elements after EN re-render', count('svg'));
report('errors after language switch', errors.length);

// any element still showing a raw i18n key?
const raw = [...doc.querySelectorAll('[data-i18n]')].filter(el => /^[a-z0-9-]+$/.test(el.innerHTML.trim()) && el.innerHTML.trim() === el.getAttribute('data-i18n'));
report('elements rendering their key verbatim', raw.length);
raw.slice(0, 5).forEach(el => console.log('   ! ' + el.getAttribute('data-i18n')));


const problems = [];
if (errors.length) problems.push('script errors');
if (count('#cd55-table tbody tr') !== 43) problems.push('candidate table is not 43 rows');
if (count('#cd55-chart svg rect') !== 43) problems.push('bar chart is not 43 bars');
if (count('svg') < 4) problems.push('fewer than 4 charts drawn');
if (raw.length) problems.push('untranslated keys on the page');
if (h1ru === h1en) problems.push('language switch did nothing');
console.log();
console.log(problems.length ? 'FAILED: ' + problems.join('; ') : 'page checks passed');
process.exit(problems.length ? 1 : 0);
