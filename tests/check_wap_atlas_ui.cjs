#!/usr/bin/env node
"use strict";

// Offline checker for scripts/wap_atlas.html. Run with: node tests/check_wap_atlas_ui.cjs
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");

const TEMPLATE = path.join(__dirname, "..", "scripts", "wap_atlas.html");

function readTemplate() {
  return fs.readFileSync(TEMPLATE, "utf8");
}

function test(name, fn) {
  tests.push({ name, fn });
}

const tests = [];

test("template carries the ordered, unique injection markers", () => {
  const html = readTemplate();
  const tiles = html.split("/*__WAP_TILES__*/").length - 1;
  const data = html.split("/*__WAP_DATA__*/").length - 1;
  assert.equal(tiles, 1, "WAP tiles marker must occur once");
  assert.equal(data, 1, "WAP data marker must occur once");
  assert(html.indexOf("/*__WAP_TILES__*/") < html.indexOf("/*__WAP_DATA__*/"),
    "tiles marker must precede the data marker");
  assert.match(html, /<script>\s*\/\*__WAP_TILES__\*\/\s*<\/script>/);
  assert.match(html, /<script>\s*\/\*__WAP_DATA__\*\/\s*<\/script>/);
});

test("template is self-contained and offline", () => {
  const html = readTemplate();
  assert(!/<script[^>]+\bsrc\s*=/i.test(html), "no external scripts");
  assert(!/<link[^>]+\brel\s*=\s*["']stylesheet/i.test(html), "no external stylesheets");
  assert(!/\btype\s*=\s*["']module["']/i.test(html), "no module scripts");
  assert(!/@import\b/i.test(html), "no CSS imports");
  assert(!/https?:\/\//i.test(html), "no remote URLs");
  assert(!/\bfetch\s*\(/.test(html), "the UI itself must not call fetch");
});

test("template defines a unique id for every control and canvas", () => {
  const html = readTemplate();
  const ids = [...html.matchAll(/\bid="([^"]+)"/g)].map(match => match[1]);
  const counts = new Map();
  for (const id of ids) counts.set(id, (counts.get(id) || 0) + 1);
  const duplicates = [...counts].filter(([, count]) => count > 1);
  assert.deepEqual(duplicates, [], "duplicate HTML ids");
  const required = [
    "app", "notice", "traitSelect", "maskSelect", "testSelect", "chromSelect",
    "centerInput", "zoomGenome", "zoomChr", "zoom100mb", "zoom10mb", "zoom1mb",
    "zoom100kb", "zoom10kb", "panLeft", "panRight", "geneSearch", "jumpLead",
    "figureToolbar", "directory", "dirStatus", "printButton", "exportButton", "resetButton",
    "modelBefore", "modelAfter", "modelBoth",
    "geneChooser", "cloneLegend",
    "manhattan", "genes", "heatmap", "kindLd", "kindR", "kindR2",
    "printContext", "heatLegend", "heatNote", "detailsGene", "detailsPosition",
    "detailsBefore", "detailsAfter", "detailsChange",
    "qqBefore", "qqAfter", "qqBeforeStats", "qqAfterStats",
    "geneMeta", "genePager", "genePrev", "genePage", "geneNext",
    "lambdaScatter", "thresholdLegend", "analysisRows", "analysisFilter", "tableCount",
    "sortTrait", "sortMask", "sortMethod", "sortLambdaBefore",
    "sortLambdaAfter", "sortHitsBefore", "sortHitsAfter", "sortLead",
  ];
  for (const id of required) assert(counts.has(id), `missing id="${id}"`);
});

test("plant architecture annotations are optional, hidden by default and read from WapClones", () => {
  const html = readTemplate();
  assert.match(html, /window\.WapClones/);
  assert.doesNotMatch(html, /\bid="cloneDetails"/, "no large annotation panel");
  assert.match(html, /<div[^>]*\bid="cloneLegend"[^>]*\bhidden\b/);
  assert.match(html, /<div[^>]*\bid="geneChooser"[^>]*\bhidden\b/);
  assert.match(html, /Plant architecture/);
});

test("C pager is bounded; desktop E sits beside D and F spans the lower row, stacking narrow", () => {
  const html = readTemplate();
  assert.match(html, /#genes\{height:120px\}/);
  assert.match(html, /\.pager\{display:inline-flex/);
  assert.match(html, /<section class="lower" aria-label="Lambda calibration and all analyses">/);
  assert.match(html, /<section class="lower"[\s\S]*?id="panelE"[\s\S]*?id="panelF"[\s\S]*?<\/section>/);
  assert.match(html, /\.lower\{display:contents\}/);
  assert.match(html, /#panelE\{grid-column:2;grid-row:3;width:100%;max-width:none\}/);
  assert.match(html, /#panelF\{grid-column:1 \/ -1;grid-row:4\}/);
  assert.match(html, /#lambdaScatter\{width:100%;height:auto;aspect-ratio:1\/1\}/);
  assert.match(html, /@media\(max-width:1050px\)\{[\s\S]*?\.lower\{display:grid;grid-column:1;grid-row:6;order:6;grid-template-columns:minmax\(0,1fr\);min-width:0\}/);
  assert.match(html, /@media\(max-width:1050px\)\{[\s\S]*?#panelE\{grid-column:auto;grid-row:auto;order:1;max-width:420px\}\s*#panelF\{grid-column:auto;grid-row:auto;order:2\}/);
});

test("print media overrides narrow stacks and keeps one compact A-E sheet without duplicate legends", () => {
  const html = readTemplate();
  const narrow = html.indexOf("@media(max-width:1050px)");
  const mobile = html.indexOf("@media(max-width:650px)");
  const printStart = html.indexOf("@media print{");
  assert(printStart > narrow && printStart > mobile, "print rules follow and override the narrow layouts");
  const print = html.slice(printStart);
  assert.match(print, /\.controls,[^{]*#cloneLegend,#panelF\{display:none!important\}/,
    "print hides controls, duplicate legends and the F table");
  assert.match(print, /\.figure\{display:grid;grid-template-columns:3fr 1fr;column-gap:6mm;row-gap:0\}/);
  assert.match(print, /\.plots,\.side,\.lower\{display:contents\}[\s\S]*?#panelA\{grid-column:1;grid-row:1;border-top:0\}#panelB\{grid-column:2;grid-row:1;border-top:0\}/);
  assert.match(print, /#panelC\{grid-column:1;grid-row:2\}#panelDetails\{grid-column:2;grid-row:2\}/);
  assert.match(print, /#panelD\{grid-column:1;grid-row:3\}#panelE\{grid-column:2;grid-row:3;width:100%;max-width:none\}/);
  assert.match(print, /#panelF\{display:none!important\}/);
  assert.match(print, /#panelA,#panelB,#panelC,#panelD,#panelDetails,#panelE,#panelF\{align-self:auto;min-width:0;order:0\}/);
  assert.match(print, /#panelA \.panelHead,#panelB \.panelHead\{height:30px;flex-wrap:nowrap;overflow:hidden\}/);
  assert.match(print, /#manhattan,#qq\{height:200px\}/);
  assert.match(print, /#genes\{height:90px\}/);
  assert.match(print, /#heatmap\{height:200px\}/);
  assert.match(print, /html,body\{-webkit-print-color-adjust:exact;print-color-adjust:exact\}/,
    "print preserves the legend gradient colors exactly");
  assert.match(print, /\.printContext\{display:inline\}/, "print shows the context inside the legend row");
  assert.match(html, /\.printContext\{display:none;margin-left:auto;font-size:8px;font-weight:400;color:var\(--muted\);white-space:nowrap\}/,
    "the context stays hidden and compact on screen");
  const panelAStart = html.indexOf('id="panelA"');
  const panelA = html.slice(panelAStart, html.indexOf("</article>", panelAStart));
  assert.match(panelA, /<div class="legend">[\s\S]*<span class="printContext" id="printContext"><\/span><\/div><div class="axisNote" id="manNote" hidden><\/div>/,
    "the context sits inside the existing A legend row without an extra band or heading");
});

test("publication polish removes the page title, subtitle and plot headings but keeps panel letters", () => {
  const html = readTemplate();
  assert.doesNotMatch(html, /<header class="top">/);
  assert.doesNotMatch(html, /<h1\b/);
  assert.doesNotMatch(html, /class="sub"/);
  assert.match(html, /<main id="app" aria-label="WAP Association Atlas">/,
    "the named main landmark gives the page an accessible name without a visible title");
  const h2Labels = [...html.matchAll(/<h2\b[^>]*aria-label="([^"]+)"/g)].map((match) => match[1]);
  assert.deepEqual(h2Labels, ["A Gene-based Manhattan", "C Gene browser", "D Association matrix",
    "B QQ plot", "E Lambda calibration", "F All analyses"],
    "each panel letter has a descriptive accessible name in document order");
  const detailsStart = html.indexOf('id="panelDetails"');
  const details = html.slice(detailsStart, html.indexOf("</section>", detailsStart));
  assert.doesNotMatch(details, /<h2/, "the selected-gene values have no visible heading");
  const headings = [...html.matchAll(/<h2[^>]*>([\s\S]*?)<\/h2>/g)]
    .map((match) => match[1].replace(/<[^>]*>/g, "").trim());
  assert.deepEqual(headings, ["A", "C", "D", "B", "E", "F"], "only the bold panel letters remain as visible headings");
  assert.match(html, /<span class="meta" id="manMeta" hidden><\/span>/);
  assert.match(html, /<div class="edition" id="edition" hidden><\/div>/);
  assert.match(html, /<div class="axisNote" id="manNote" hidden><\/div>/);
  assert.match(html, /<span class="legendKey" id="thresholdLegend"><\/span>/);
  assert.match(html, /\.dash\{[^}]*border-top:1px dashed/);
  const start = html.indexOf("function renderManhattan()");
  const end = html.indexOf("function drawGeneDensity", start);
  const block = html.slice(start, end);
  assert.doesNotMatch(block, /text\(ctx, `threshold /, "threshold value is not painted over the plot data");
  assert.match(block, /thresholdLegend/);
  assert.match(block, /Threshold −log10 p =/);
  assert.doesNotMatch(block, /lead \$\{leadId/, "A does not repeat lead/selected in a note");
  assert.doesNotMatch(html, /click a point/i, "E has no redundant click hint");
  assert.match(html, /<span class="miniStat" id="qqBeforeStats"><span><span class="lambda">λ<\/span> before<\/span>/);
  assert.match(html, /\.miniStat span \.lambda\{text-transform:none\}/);
});

test("model, matrix and pager stay external while table filters remain local to F", () => {
  const html = readTemplate();
  const toolbarStart = html.indexOf('id="figureToolbar"');
  const figureStart = html.indexOf('<div class="figure">');
  const scriptStart = html.indexOf("<script>");
  assert(toolbarStart > 0 && toolbarStart < figureStart, "the toolbar sits outside and before the figure");
  const toolbar = html.slice(toolbarStart, figureStart);
  const figure = html.slice(figureStart, scriptStart);
  for (const id of ["modelBefore", "modelAfter", "modelBoth", "kindLd", "kindR", "kindR2",
    "genePager", "genePrev", "geneNext"]) {
    assert(toolbar.includes(`id="${id}"`), `${id} belongs to the external toolbar`);
    assert(!figure.includes(`id="${id}"`), `${id} does not sit inside the printable figure`);
  }
  const panelFStart = figure.indexOf('id="panelF"');
  const panelFEnd = figure.indexOf("</article>", panelFStart);
  const panelF = figure.slice(panelFStart, panelFEnd);
  for (const id of ["filterTrait", "filterMask", "filterTest", "analysisFilter"]) {
    assert(!toolbar.includes(`id="${id}"`), `${id} stays out of the compact toolbar`);
    assert(panelF.includes(`id="${id}"`), `${id} sits locally in the interactive F table`);
  }
  assert(panelF.indexOf('class="tableFilters"') < panelF.indexOf('class="tableWrap"'),
    "the F table controls lead into the table they filter");
  assert.match(html, /\.figureToolbar\{display:flex/);
  assert.match(html, /@media print\{[\s\S]*?\.figureToolbar[\s\S]*?display:none!important/);
});

test("export keeps aligned A/B, square E and compact legends without visible headings", () => {
  const html = readTemplate();
  assert(!/\bfinalWidth\b/.test(html), "export must not reference undefined finalWidth");
  assert.match(html, /WAP_COMMON_LD_N = 1993/);
  assert.match(html, /function dTriangleTitle\(kind\)/);
  assert.match(html, /ctx\.fillRect\(0, 0, width, finalHeight\);/);
  assert.match(html, /ctx\.fillText\("Before", detailX \+ 12, keyY\)/);
  assert.match(html, /ctx\.fillText\("After", detailX \+ 72, keyY\)/);
  const start = html.indexOf("function exportFigure()");
  const end = html.indexOf("function showLoadError", start);
  const block = html.slice(start, end);
  assert(!/\btableRows\(\)/.test(block), "export must not draw the full interactive table");
  assert(!/\bconst columns = \[/.test(block), "export must not retain the giant table renderer");
  assert(!/rows\.length \* 14/.test(block), "export must not reserve 84 table rows");
  assert.match(block, /const topHeight = Math\.max\(leftWidth \* A\.aspect, rightWidth \* B\.aspect\);/);
  assert.match(block, /const eSize = rightWidth;/);
  assert.match(block, /panel\("manhattan", "A", margin, top, leftWidth, topHeight\);/);
  assert.match(block, /panel\("qq", "B", rightX, top, rightWidth, topHeight\);/);
  assert.match(block, /panel\("genes", "C", margin, cStart, leftWidth, cHeight\);/);
  assert.match(block, /panel\("heatmap", "D", margin, dStart, leftWidth, dHeight\);/);
  assert.match(block, /collapsedPanel\("D", margin, dStart,/);
  assert.match(block, /panel\("lambdaScatter", "E", rightX, eTop, rightWidth, eSize\);/);
  assert.match(block, /Threshold −log10 p = \$\{/);
  assert.match(block, /Plant architecture/);
  assert.match(block, /λ before/);
  assert.match(block, /COLOR_SCALES/);
  assert.doesNotMatch(block, /Gene-based Manhattan|Gene browser|QQ plot|Lambda calibration|Selected gene|All analyses|WAP Association Atlas/);
  assert.doesNotMatch(block, /F  All analyses|footerY/);
  assert.doesNotMatch(block, /Interactive table retained/);
});

let failed = 0;
for (const entry of tests) {
  try {
    entry.fn();
    console.log(`ok ${entry.name}`);
  } catch (error) {
    failed += 1;
    console.error(`FAIL ${entry.name}`);
    console.error(error && error.stack ? error.stack : error);
  }
}
if (failed) {
  console.error(`${failed}/${tests.length} tests failed`);
  process.exitCode = 1;
} else {
  console.log(`${tests.length} tests passed`);
}
