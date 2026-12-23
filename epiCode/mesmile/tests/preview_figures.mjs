// Rasterise the page's two factor figures so they can actually be looked at.
//
//   node preview_figures.mjs <page.html> <model.js> <out-dir> [TF]
//
// jsdom does not fetch assets/theme.css, so the real stylesheet is injected; without
// it every fill resolves to empty and the preview comes out black. Developer aid,
// not a test: it renders the page's own SVG so the figures can be looked at.
import { JSDOM, VirtualConsole } from 'jsdom';
import fs from 'fs';
import path from 'path';
import sharp from 'sharp';

const [htmlPath, dataPath, outDir, tfWanted = 'ZNF395'] = process.argv.slice(2);

let html = fs.readFileSync(htmlPath, 'utf8')
  .replace('<script src="data/mesmile_model.js"></script>',
           '<script>' + fs.readFileSync(dataPath, 'utf8') + '</script>')
  .replace('</head>', `<style>${fs.readFileSync(
       path.join(path.dirname(htmlPath), 'assets', 'theme.css'), 'utf8')}</style></head>`);

const errors = [];
const vc = new VirtualConsole().on('jsdomError', e => errors.push(e.message));
const { window } = new JSDOM(html, { runScripts: 'dangerously', pretendToBeVisual: true, virtualConsole: vc });
const doc = window.document;
if (errors.length) { console.log('page errors:', errors.slice(0, 2)); process.exit(1); }

const row = [...doc.querySelectorAll('#tf-list .tf-row')]
  .find(r => r.querySelector('.nm').textContent === tfWanted);
if (row) row.dispatchEvent(new window.MouseEvent('click', { bubbles: true }));
else console.log(`note: ${tfWanted} not in the list, previewing whatever is selected`);

fs.mkdirSync(outDir, { recursive: true });
async function dump(sel, name) {
  const svg = doc.querySelector(sel);
  if (!svg) { console.log(`MISSING ${sel}`); return; }
  const vb = svg.getAttribute('viewBox').split(' ').map(Number);
  const s = `<svg xmlns="http://www.w3.org/2000/svg" width="${vb[2]}" height="${vb[3]}" `
          + `viewBox="${svg.getAttribute('viewBox')}">`
          + `<rect width="100%" height="100%" fill="#111C18"/>${svg.innerHTML.replace(/&nbsp;/g, '\u00a0')}</svg>`;
  const out = path.join(outDir, name + '.png');
  await sharp(Buffer.from(s), { density: 200 }).png().toFile(out);
  console.log(`${name}: ${vb[2]} x ${vb[3]} -> ${out}`);
}

await dump('#motif-card svg', 'viz_motif');
await dump('#site-map svg', 'viz_map');
await dump('#cpg-track svg', 'viz_track');
await dump('#val-chart svg', 'viz_validation');
console.log('done, errors:', errors.length);
