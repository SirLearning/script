#!/usr/bin/env node
"use strict";

// Focused checks for the unified blue panel D color scale.
const assert = require("node:assert/strict");
const { bootAtlas } = require("./check_wap_atlas_ui_harness.cjs");
const fixture = require("./check_wap_atlas_ui_fixture.cjs");

const tests = [];
function test(name, fn) { tests.push({ name, fn }); }

const BLUE_STOPS = ["#edf5fc", "#c6dbef", "#6baed6", "#2171b5", "#08306b"];
const BLUE_GRADIENT = BLUE_STOPS.join(",");
const BLUE_OFFSETS = [0, 0.25, 0.5, 0.75, 1];
const SAMPLE = "trait n=1,981";
const COUNT = 64;
const FRACTIONS = Array.from({ length: COUNT }, (_, index) => (index + 0.5) / COUNT);

function exportLabels(h) {
  const exported = h.created.filter((element) => element.width === 1800).at(-1);
  assert(exported, "export creates an 1800 px figure canvas");
  return exported.__context().calls
    .filter((call) => call.name === "fillText").map((call) => String(call.args[0]));
}

function instrumentExportGradients(h) {
  const gradients = [];
  const originalCreate = h.sandbox.document.createElement;
  h.sandbox.document.createElement = function createElement(tag) {
    const element = originalCreate.call(this, tag);
    const originalGetContext = element.getContext;
    if (typeof originalGetContext === "function") {
      element.getContext = function getContext(kind) {
        const context = originalGetContext.call(this, kind);
        context.createLinearGradient = function createLinearGradient(...args) {
          const gradient = {
            args,
            stops: [],
            addColorStop(offset, color) { this.stops.push([offset, color]); },
          };
          gradients.push(gradient);
          return gradient;
        };
        return context;
      };
    }
    return element;
  };
  return gradients;
}

function assertLegend(h, label) {
  const markup = h.get("heatLegend").innerHTML;
  assert(markup.includes(`<span>${label}</span>`), `legend names ${label}: ${markup}`);
  assert(markup.includes(`linear-gradient(90deg,${BLUE_GRADIENT})`),
    `legend uses the shared blue gradient: ${markup}`);
  assert.doesNotMatch(markup, /#fff5f5|#d00000/i,
    "legend excludes the superseded red palette");
  assert.match(markup, /<span>0<\/span><span>1<\/span>/, "legend endpoints span the 0..1 color domain");
  assert.match(markup, /background:#fff;border:1px solid var\(--rule\)/, "missing cells keep a white key");
}

function coloredFills(h) {
  return h.ops("heatmap").filter((call) => call.name === "fillRect"
    && /^rgb\(/.test(String(call.fillStyle)));
}

function rTiles(pairValue) {
  const base = fixture.makeTiles(fixture.makeData());
  return {
    state: base.state,
    attach: base.attach,
    async query(options) {
      base.state.queries.push({ ...options });
      const start = Number(options.start), end = Number(options.end);
      const positions = FRACTIONS.map((fraction) => Math.round(start + (end - start) * fraction));
      const values = new Float32Array(COUNT * COUNT);
      values.fill(Number.NaN);
      for (let i = 0; i < COUNT; i += 1) {
        values[i * COUNT + i] = 1;
        for (let j = i + 1; j < COUNT; j += 1) values[i * COUNT + j] = pairValue;
      }
      return {
        positions, genes: positions.map((_, index) => `2D.G${index + 1}`),
        values, resolution: 0, note: "Mock r magnitude",
      };
    },
  };
}

async function bootR(pairValue) {
  const h = await bootAtlas({ data: fixture.makeData(), tiles: rTiles(pairValue) });
  assert.equal(h.error, null, h.error && h.error.stack);
  h.click("kindR");
  await h.tick();
  await h.tick();
  assert.equal(h.tiles.state.queries.at(-1).kind, "r");
  return h;
}

function colorSet(fills) {
  return [...new Set(fills.map((call) => String(call.fillStyle)))].sort();
}

function assertPrintScale(h, gradients, label) {
  const labels = exportLabels(h);
  assert(labels.includes(`${label} · ${label === "Common LD r²" ? "WAP n=1,993" : SAMPLE}`),
    `PNG D scale names ${label}: ${labels.join(" | ")}`);
  assert(labels.includes("0") && labels.includes("1"), "PNG D scale shows 0 and 1 endpoints");
  assert(!labels.includes("−1"), "PNG D scale no longer exposes a signed color domain");
  const gradient = gradients.at(-1);
  assert(gradient, "PNG D scale creates a gradient");
  assert.deepEqual(gradient.stops.map(([offset]) => offset), BLUE_OFFSETS,
    "PNG D gradient stops share the 0..1 domain");
  assert.deepEqual(gradient.stops.map(([, color]) => color), BLUE_STOPS,
    "PNG D gradient uses the shared blue stops");
  assert(!gradient.stops.some(([, color]) => /#fff5f5|#d00000/i.test(color)),
    "PNG D gradient excludes the superseded red palette");
}

test("all D views share one blue 0..1 legend and PNG scale; r is named |r|", async () => {
  const h = await bootAtlas({ exportCanvas: true });
  assert.equal(h.error, null, h.error && h.error.stack);
  const gradients = instrumentExportGradients(h);

  assertLegend(h, "Common LD r²");
  h.click("exportButton");
  assertPrintScale(h, gradients, "Common LD r²");

  h.click("zoom100kb");
  await h.tick();
  assertLegend(h, "Common LD r²");
  h.click("kindR");
  await h.tick();
  assertLegend(h, "Gene burden |r|");
  assert.match(h.html, /<button id="kindR">Gene burden r<\/button>/,
    "the signed r selector keeps its name");
  assert.match(h.get("tileMeta").textContent, /Gene burden r · trait n=1,981/);
  h.click("exportButton");
  assertPrintScale(h, gradients, "Gene burden |r|");

  h.click("kindR2");
  await h.tick();
  assertLegend(h, "Gene burden r²");
  h.click("exportButton");
  assertPrintScale(h, gradients, "Gene burden r²");
});

test("signed r colors encode |r| before clamping, keep signed hover, and leave missing cells blank", async () => {
  const negative = await bootR(-0.6);
  const positive = await bootR(0.6);
  const zero = await bootR(0);
  const missing = await bootR(Number.NaN);

  const negativeFills = coloredFills(negative);
  const positiveFills = coloredFills(positive);
  const zeroFills = coloredFills(zero);
  const missingFills = coloredFills(missing);
  assert(negativeFills.length > 0 && positiveFills.length > 0, "magnitude pairs render colored cells");
  assert.deepEqual(colorSet(negativeFills), colorSet(positiveFills),
    "equal positive and negative |r| values share exactly the same color");
  for (const fill of negativeFills.concat(positiveFills)) {
    const match = /^rgb\((\d+),(\d+),(\d+)\)$/.exec(String(fill.fillStyle));
    assert(match, `painted r cells use rgb colors: ${fill.fillStyle}`);
    assert(Number(match[3]) > Number(match[1]) && Number(match[3]) > Number(match[2]),
      "signed r cells stay on the blue gradient regardless of sign");
  }

  assert(zeroFills.length > 0, "zero magnitude still paints a pale blue cell");
  assert(zeroFills.every((fill) => fill.fillStyle === "rgb(237,245,252)"),
    "zero |r| uses #edf5fc instead of the white missing-cell background");
  assert.equal(missingFills.length, 0, "missing r cells remain unpainted white");

  const negativeFill = negativeFills[0];
  negative.fire("heatmap", "mousemove", {
    clientX: negativeFill.args[0] + negativeFill.args[2] / 2,
    clientY: negativeFill.args[1] + negativeFill.args[3] / 2,
  });
  assert.match(negative.get("tip").textContent, /Gene burden r: -0\.600/,
    "hover keeps the signed negative numeric r value");
  const positiveFill = positiveFills[0];
  positive.fire("heatmap", "mousemove", {
    clientX: positiveFill.args[0] + positiveFill.args[2] / 2,
    clientY: positiveFill.args[1] + positiveFill.args[3] / 2,
  });
  assert.match(positive.get("tip").textContent, /Gene burden r: 0\.600/,
    "hover keeps the signed positive numeric r value");

  assert.match(negative.get("heatLegend").innerHTML, /Gene burden \|r\|/);
  assert.match(negative.get("tileMeta").textContent, /Gene burden r · trait n=1,981/);
  assert.match(missing.get("heatLegend").innerHTML, /background:#fff;border:1px solid var\(--rule\)/);
});

(async () => {
  for (const { name, fn } of tests) {
    await fn();
    console.log(`ok ${name}`);
  }
  console.log(`${tests.length} tests passed`);
})().catch((error) => {
  console.error(error && error.stack || error);
  process.exit(1);
});
