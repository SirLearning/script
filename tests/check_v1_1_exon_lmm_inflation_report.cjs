'use strict';

// Minimal local DOM mock for the offline report; no browser binary is needed.
const fs = require('fs');
const vm = require('vm');

const htmlPath = process.argv[2];
if (!htmlPath) {
  console.error('usage: node check_v1_1_exon_lmm_inflation_report.cjs REPORT.html');
  process.exit(2);
}
const html = fs.readFileSync(htmlPath, 'utf8');
const dataMatch = html.match(/<script id="report-data" type="application\/json">([\s\S]*?)<\/script>/);
if (!dataMatch) throw new Error('embedded report JSON was not found');
const scriptMatches = [...html.matchAll(/<script(?:\s[^>]*)?>([\s\S]*?)<\/script>/g)];
const mainScript = scriptMatches.length ? scriptMatches[scriptMatches.length - 1][1] : '';
if (!mainScript.includes('__LMM_REPORT__')) throw new Error('report script was not found');

class Element {
  constructor(id) {
    this.id = id;
    this._innerHTML = '';
    this.textContent = '';
    this.value = '';
    this.options = [];
    this.listeners = {};
    this.dataset = {};
    this.style = {};
  }
  set innerHTML(value) {
    this._innerHTML = String(value);
    if (this.id === 'traitFilter' || this.id === 'maskFilter') {
      this.options = [...this._innerHTML.matchAll(/<option\s+value="([^"]*)"/g)].map(match => ({value: match[1]}));
    }
  }
  get innerHTML() { return this._innerHTML; }
  addEventListener(type, callback) {
    if (!this.listeners[type]) this.listeners[type] = [];
    this.listeners[type].push(callback);
  }
  appendChild() {}
  remove() {}
  click() {}
}

const ids = [
  'report-data', 'title', 'badges', 'cards', 'traitFilter', 'maskFilter', 'methodFilter', 'skatMode',
  'familyCount', 'familyBody', 'lambdaChart', 'detailTitle', 'detailMode', 'detailStats', 'qqChart',
  'nullBox', 'topSearch', 'topMode', 'topBody', 'globalBody', 'validation', 'dlFamilies', 'dlTop',
  'dlQq', 'dlNull', 'dlJson', 'familyTable', 'globalTable',
];
const elements = {};
for (const id of ids) elements[id] = new Element(id);
elements['report-data'].textContent = dataMatch[1];
elements.traitFilter.value = 'all';
elements.maskFilter.value = 'all';
elements.methodFilter.value = 'all';
elements.skatMode.value = 'fallback';
elements.topMode.value = 'p';

const document = {
  getElementById: id => elements[id] || null,
  createElement: () => new Element('created'),
  body: {appendChild() {}},
};
const windowObject = {};
const context = {
  document, window: windowObject, console, JSON, Math, Number, String, Array, Object,
  Blob: function () {}, URL: {createObjectURL: () => 'blob:test', revokeObjectURL() {}},
};
vm.createContext(context);
vm.runInContext(mainScript, context);
const api = windowObject.__LMM_REPORT__;
if (!api) throw new Error('report API was not exposed');

function assert(condition, message) {
  if (!condition) throw new Error(message);
}
function rowCount() {
  return (elements.familyBody.innerHTML.match(/class="familyRow/g) || []).length;
}

assert(api.data.families.length === 84, 'expected 84 families');
assert(rowCount() === 84, `expected 84 family rows, got ${rowCount()}`);
assert(elements.detailTitle.textContent.includes('·'), 'selected-family title was not populated');
assert(elements.qqChart.innerHTML.includes('aria-label="Paired QQ plot"'), 'QQ SVG missing');
assert(elements.lambdaChart.innerHTML.includes('<svg'), 'calibration SVG missing');
assert(elements.lambdaChart.innerHTML.includes('calPoint'), 'calibration points missing');
assert(elements.topBody.innerHTML.includes('<tr>'), 'top-gene table missing');
assert(elements.nullBox.innerHTML.includes('<dt>va</dt>'), 'null va field missing');
assert(elements.nullBox.innerHTML.includes('<dt>ve</dt>'), 'null ve field missing');
assert(elements.nullBox.innerHTML.includes('<dt>n_pcs</dt>'), 'null n_pcs field missing');
assert(elements.nullBox.innerHTML.includes('<dt>converged</dt>'), 'null converged field missing');
assert(elements.nullBox.innerHTML.includes('<dt>boundary</dt>'), 'null boundary field missing');
assert(elements.globalBody.innerHTML.includes('<tr'), 'global leads table missing');

// Filter by trait and by mask through render plus the bound change handler.
api.state.trait = 'DTA_mean';
api.render();
assert(rowCount() === 4, `trait filter expected 4 rows, got ${rowCount()}`);
elements.traitFilter.listeners.change[0]({target: {value: 'DTH_mean'}});
assert(api.state.trait === 'DTH_mean', 'trait change handler did not update state');
assert(rowCount() === 4, 'trait change handler did not re-render');
api.state.mask = 'protein_altering_rare_both';
api.render();
assert(rowCount() === 2, 'mask filter did not reduce rows');
api.state.trait = 'all';
api.state.mask = 'all';
api.state.method = 'all';

// Sort descending by lambda after and verify finite values are non-increasing.
api.state.sortKey = 'lambda_after';
api.state.sortDir = -1;
api.render();
const lambdas = api.sortedFamilies().map(row => row.stats.lambda_after).filter(Number.isFinite);
assert(lambdas.length > 0, 'no finite lambdas for sorting check');
for (let i = 1; i < lambdas.length; i += 1) {
  assert(lambdas[i] <= lambdas[i - 1] + 1e-9, 'lambda_after sort is not descending');
}
// Null values sort to the end for numeric keys.
const sortedRows = api.sortedFamilies();
const firstNull = sortedRows.findIndex(row => row.stats.lambda_after === null);
if (firstNull >= 0) {
  assert(sortedRows.slice(firstNull).every(row => row.stats.lambda_after === null), 'nulls should sort last');
}

// Select a family via the exposed interaction hook.
api.state.sortKey = 'trait';
api.state.sortDir = 1;
api.render();
const target = api.sortedFamilies().find(row => row.family.method === 'skat');
api.selectFamilyKey(target.family.trait + '|' + target.family.mask + '|skat');
assert(elements.detailTitle.textContent.includes(target.family.trait), 'family selection did not update details');
assert(elements.detailStats.innerHTML.includes('Bonferroni threshold'), 'detail stats missing');

// Download builders must produce complete, self-contained CSV text.
const familyCsv = api.buildFamilyCsv();
const familyLines = familyCsv.trimEnd().split('\n');
assert(familyLines.length === 85, `expected 85 family CSV lines, got ${familyLines.length}`);
assert(familyLines[0].includes('skat_strict_lambda_before'), 'strict columns missing from summary CSV');
assert(familyLines[0].includes('skat_fallback_lambda_after'), 'fallback columns missing from summary CSV');
assert(familyLines[0].includes('null_h2') && familyLines[0].includes('null_n_pcs'), 'null columns missing from summary CSV');
assert(familyLines[0].includes('null_converged'), 'null converged column missing from summary CSV');
const topCsv = api.buildTopCsv();
assert(topCsv.trimEnd().split('\n').length >= 2, 'top-gene CSV is empty');
const qqCsv = api.buildQqCsv();
assert(qqCsv.trimEnd().split('\n').length > 2, 'QQ CSV is empty');
const nullCsv = api.buildNullCsv();
assert(nullCsv.trimEnd().split('\n').length === 22, 'null CSV should have header + 21 traits');
assert(nullCsv.includes('k_sha256') && nullCsv.includes('pca_sha256'), 'null hash columns missing from null CSV');

// JSON and HTML download payloads remain local and complete.
const jsonText = JSON.stringify(api.data);
assert(jsonText.includes('skat_strict') && jsonText.includes('global_leads'), 'JSON payload incomplete');
assert(!html.includes('http://') && !html.includes('https://'), 'external URL in report HTML');
assert(!html.includes('fetch(') && !html.includes('XMLHttpRequest'), 'network API in report HTML');
assert(html.includes('Diagnostic λ vs 1') && html.includes('not a formal calibration test'), 'diagnostic lambda wording missing');
assert(html.includes('uncorrected') && html.includes('Bonf threshold'), 'uncorrected p or Bonferroni threshold wording missing');
assert(html.includes('Full baseline n') && html.includes('Baseline-only') && html.includes('Full LMM n'), 'paired-vs-full table columns missing');
assert(elements.validation.innerHTML.includes('paired baseline p subset was verified identical') && elements.validation.innerHTML.includes('unjoined baseline'), 'paired baseline p identity statement missing');
assert(elements.validation.innerHTML.includes('single-valued'), 'null hash validation statement missing');
console.log('SMOKE OK');
