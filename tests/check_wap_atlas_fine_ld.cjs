#!/usr/bin/env node
"use strict";

// TDD checks for the fine Common LD contract and per-chromosome Genome strips.
const assert = require("node:assert/strict");
const { bootAtlas } = require("./check_wap_atlas_ui_harness.cjs");
const fixture = require("./check_wap_atlas_ui_fixture.cjs");

const tests = [];
function test(name, fn) { tests.push({ name, fn }); }

const X0 = 56;
const AREA_WIDTH = 828;
const TRI_HEIGHT = 64;
const TRI_TOP = 25;

function upperIndex(n, i, j) {
  return i * n - (i * (i + 1)) / 2 + (j - i - 1);
}
function upperValues(n, entries) {
  const values = new Float32Array(n * (n - 1) / 2);
  values.fill(Number.NaN);
  for (const [i, j, value] of entries) values[upperIndex(n, i, j)] = value;
  return values;
}
function fullValues(n, entries) {
  const values = new Float32Array(n * n);
  values.fill(Number.NaN);
  for (const [i, j, value] of entries) values[i * n + j] = value;
  return values;
}
function coloredFills(h) {
  return h.ops("heatmap").filter((call) => call.name === "fillRect"
    && /^rgb\(/.test(String(call.fillStyle)));
}
function metaCounts(h) {
  const meta = h.get("tileMeta").textContent;
  const match = /^(\d[\d,]*) (SNPs|LD positions) · (\d[\d,]*) display bins · /.exec(meta);
  assert(match, `LD metadata should state positions and display bins: ${meta}`);
  return {
    positions: Number(match[1].replace(/,/g, "")),
    label: match[2],
    bins: Number(match[3].replace(/,/g, "")),
    meta,
  };
}
function chromSortValue(name) {
  const match = /^chr(\d+)([A-Za-z]+)?$/.exec(String(name));
  return match ? [Number(match[1]), String(match[2] || "")] : [999, String(name)];
}
function genomeSegments(data, width = AREA_WIDTH) {
  const chroms = data.chroms.slice().sort((a, b) => {
    const [an, as] = chromSortValue(a.chrom), [bn, bs] = chromSortValue(b.chrom);
    return an - bn || as.localeCompare(bs);
  });
  const gap = Math.max(4, Math.min(14, width * 0.008));
  const total = chroms.reduce((sum, item) => sum + Number(item.length), 0);
  const usable = Math.max(10, width - gap * (chroms.length - 1));
  let x = X0;
  const segments = new Map();
  for (const item of chroms) {
    const segmentWidth = Math.max(1, usable * Number(item.length) / total);
    segments.set(item.chrom, {
      chrom: item.chrom, x0: x, x1: x + segmentWidth,
      length: Number(item.length), width: segmentWidth,
    });
    x += segmentWidth + gap;
  }
  return segments;
}
function autoBins(areaWidth) { return Math.max(50, Math.round(areaWidth / 5)); }
function fractionsPositions(start, end, fractions) {
  return fractions.map((fraction) => Math.round(start + (end - start) * fraction));
}
function fillMatrix(n) {
  return (entries) => fullValues(n, entries);
}

test("LD requests carry fineLd and keep a true triangle at 100 Mb instead of a line", async () => {
  const data = fixture.makeData();
  const base = fixture.makeTiles(data);
  const seen = [];
  const tiles = {
    state: base.state,
    attach: base.attach,
    async query(options) {
      base.state.queries.push({ ...options });
      seen.push({ ...options });
      const start = Number(options.start), end = Number(options.end);
      if (options.kind === "ld") {
        return {
          positions: [start, Math.round((start + end) / 2), end], genes: null,
          values: upperValues(3, [[0, 1, 0.12], [0, 2, 0.34], [1, 2, 0.56]]),
          resolution: 2000000, maxDistance: 100000000, note: "Fine LD mock",
        };
      }
      return {
        positions: [start, Math.round((start + end) / 2), end],
        genes: ["2D.G3", "2D.G3", "2D.G4"],
        values: fullValues(3, [[0, 1, 0.2], [0, 2, 0.4], [1, 2, 0.6]]),
        resolution: 0, note: `Mock ${options.kind}`,
      };
    },
  };
  const h = await bootAtlas({ data, tiles });
  assert.equal(h.error, null, h.error && h.error.stack);
  assert.equal(seen.length, 0, "Genome makes no pair-matrix request");

  h.click("zoom100mb");
  await h.tick();
  let query = seen.at(-1);
  assert.equal(query.kind, "ld");
  assert.equal(query.fineLd, true, "LD requests opt into the fine contract");
  assert.equal(h.get("heatmap").hidden, false);
  assert.equal(h.get("heatmap").getAttribute("title"), "Common LD r² triangle · WAP n=1,993");
  assert.match(h.get("heatLegend").innerHTML, /linear-gradient/);
  assert.match(h.get("heatLegend").innerHTML, /Common LD r²/);
  assert.doesNotMatch(h.get("heatNote").textContent, /Mean LD|regional mean/i);
  const afterLines = h.ops("heatmap").filter((call) => ["moveTo", "lineTo", "stroke"].includes(call.name)
    && String(call.strokeStyle).toLowerCase() === "#ad371f");
  assert.equal(afterLines.length, 0, "100 Mb LD is no longer drawn as a mean r² line");

  h.click("kindR");
  await h.tick();
  query = seen.at(-1);
  assert.equal(query.kind, "r");
  assert.equal(Object.prototype.hasOwnProperty.call(query, "fineLd"), false,
    "burden requests keep their existing contract");

  h.click("kindLd");
  await h.tick();
  query = seen.at(-1);
  assert.equal(query.kind, "ld");
  assert.equal(query.fineLd, true, "every LD request carries fineLd, including kind switches");
});

test("the fine display grid is canvas-only and yields about 5px per physical bin", async () => {
  const data = fixture.makeData();
  const base = fixture.makeTiles(data);
  const count = 442;
  const fractions = Array.from({ length: count }, (_, index) => (index + 0.5) / count);
  const tiles = {
    state: base.state,
    attach: base.attach,
    async query(options) {
      base.state.queries.push({ ...options });
      const start = Number(options.start), end = Number(options.end);
      const n = count;
      const entries = [];
      for (let i = 0; i < n; i += 1) {
        for (let j = i + 1; j < n; j += 1) entries.push([i, j, 0.4]);
      }
      return {
        positions: fractionsPositions(start, end, fractions), genes: null,
        values: upperValues(n, entries), resolution: 2000000, maxDistance: 100000000,
        note: "Fine grid mock",
      };
    },
  };
  const h = await bootAtlas({ data, tiles });
  assert.equal(h.error, null, h.error && h.error.stack);
  h.click("zoom100kb");
  await h.tick();
  await h.tick();
  const wide = metaCounts(h);
  assert.equal(wide.positions, count);
  assert.equal(wide.label, "SNPs");
  assert.equal(wide.bins, autoBins(AREA_WIDTH),
    `900 px canvas (828 px plot) targets 5 px bins: ${wide.meta}`);
  assert(wide.bins >= 150 && wide.bins <= 220, `ordinary canvas keeps detailed bins: ${wide.meta}`);

  h.resize("heatmap", 1143, 340);
  await h.tick();
  await h.tick();
  const resized = metaCounts(h);
  assert.equal(resized.bins, autoBins(1071),
    `1071 px plot targets 180-240 bins: ${resized.meta}`);
  assert(resized.bins >= 180 && resized.bins <= 240);

  h.click("zoom100mb");
  await h.tick();
  await h.tick();
  const wideZoom = metaCounts(h);
  assert.equal(wideZoom.bins, resized.bins,
    "zooming out to 100 Mb does not rescale the physical display grid");
  assert.equal(wideZoom.positions, count);
});

test("Genome draws cached per-chromosome true LD pixel triangles at the top for all 21 segments", async () => {
  const data = fixture.makeData();
  const target = "chr2D";
  const bands = new Map();
  for (const item of data.chroms) {
    const positions = [];
    for (let position = 2000000; position < item.length; position += 2000000) positions.push(position);
    const values = new Float32Array(positions.length * (positions.length - 1) / 2);
    values.fill(0.4);
    bands.set(item.chrom, { positions, values });
  }
  const base = fixture.makeTiles(data);
  const calls = new Map();
  const tiles = {
    state: base.state,
    attach: base.attach,
    genomeLd(chrom) {
      calls.set(chrom, (calls.get(chrom) || 0) + 1);
      const band = bands.get(chrom);
      assert(band, `Genome requests a known chromosome: ${chrom}`);
      return {
        positions: band.positions.slice(), values: band.values,
        resolution: 2000000, maxDistance: 100000000,
      };
    },
    query: base.query.bind(base),
  };
  const h = await bootAtlas({ data, tiles });
  assert.equal(h.error, null, h.error && h.error.stack);
  assert.doesNotMatch(h.html, /console\.(log|debug|info)\s*\(/,
    "no debug console remains in the atlas template");
  assert.equal(calls.size, data.chroms.length, "Genome reads every chromosome once");
  for (const count of calls.values()) assert.equal(count, 1);
  assert.equal(h.tiles.state.queries.length, 0, "Genome uses synchronous genomeLd, not tile queries");
  assert.equal(h.get("heatmap").hidden, false);
  assert.equal(h.get("heatmap").getAttribute("title"), "Common LD r² · WAP n=1,993");
  assert.equal(h.get("heatmap").getAttribute("aria-label"), "Common LD r² · WAP n=1,993");
  assert.equal(h.get("panelDTitle").getAttribute("aria-label"), "D Common LD r² · WAP n=1,993");
  assert.equal(h.get("tileMeta").textContent, "");
  assert.match(h.get("heatLegend").innerHTML, /linear-gradient/);
  assert.match(h.get("heatLegend").innerHTML, /Common LD r²/);
  assert.doesNotMatch(h.get("heatLegend").innerHTML, /Mean LD/);
  assert.doesNotMatch(h.get("heatNote").textContent, /Mean LD|regional mean/i);
  assert.match(h.get("heatNote").textContent, /2Mb pairs/);
  assert.match(h.get("heatNote").textContent, /100Mb/);

  const segments = genomeSegments(data);
  const segment = segments.get(target);
  const fills = coloredFills(h);
  assert(fills.length > 0, "Genome LD triangles contain real colored cells");
  const coloredChroms = new Set();
  const targetRows = new Set();
  for (const call of fills) {
    const [x, y, width, height] = call.args.slice(0, 4).map(Number);
    const owner = [...segments.values()].find((item) => x >= item.x0 - 1e-6 && x < item.x1 + 1e-6);
    assert(owner, "every Genome LD cell starts inside a chromosome segment");
    coloredChroms.add(owner.chrom);
    if (owner.chrom === target) targetRows.add(y);
    assert(x + width <= owner.x1 + 1e-6, "no Genome LD cell crosses into another chromosome");
    assert(y >= TRI_TOP - 1e-6 && y + height <= TRI_TOP + TRI_HEIGHT + 1e-6,
      "Genome triangles sit at the top of the plot with lower space blank");
    const depth = Math.max(0, Math.min(1, (y + height / 2 - TRI_TOP) / TRI_HEIGHT));
    const half = depth * owner.width / 2;
    assert(x >= owner.x0 + half - 1e-6, "upper-triangle cells stay inside the upper triangle");
    assert(x + width <= owner.x1 - half + 1e-6, "lower-triangle space stays blank");
    const color = /^rgb\((\d+),(\d+),(\d+)\)$/.exec(String(call.fillStyle));
    assert(color, `Genome LD cells use the shared blue gradient: ${call.fillStyle}`);
    assert(Number(color[3]) > Number(color[1]) && Number(color[3]) > Number(color[2]),
      "Genome LD cells are blue rather than the superseded red palette");
  }
  assert.equal(segments.size, 21, "the fixture has 21 chromosome segments");
  assert.equal(coloredChroms.size, 21, "all 21 chromosome segments have real colored LD cells");
  assert(targetRows.size >= 10, "Genome LD samples rows at real pixel resolution");
  assert(TRI_HEIGHT > 20 && TRI_HEIGHT < 100, "Genome LD uses a compact but meaningful height");

  const before = [...calls.values()].reduce((sum, count) => sum + count, 0);
  h.click("zoom1mb");
  await h.tick();
  await h.tick();
  h.click("zoomGenome");
  await h.tick();
  assert.equal([...calls.values()].reduce((sum, count) => sum + count, 0), before,
    "returning to Genome reuses the safe per-chromosome cache");

  const firstCell = fills[0].args.slice(0, 4).map(Number);
  h.fire("heatmap", "mousemove", {
    clientX: firstCell[0] + firstCell[2] / 2,
    clientY: firstCell[1] + firstCell[3] / 2,
  });
  assert.equal(h.get("tip").hidden, false, "Genome triangle cells expose a real pair tooltip");
  assert.match(h.get("tip").textContent, /Common LD r²: 0\.400/);
  assert.doesNotMatch(h.get("tip").textContent, /Mean LD r²/);
  assert.match(h.get("tip").textContent, /WAP n=1,993/);

  const blankX = segment.x0 + segment.width * 0.1;
  const blankY = 313;
  h.fire("heatmap", "mousemove", { clientX: blankX, clientY: blankY });
  assert.equal(h.get("tip").hidden, false, "a chromosome segment still has a clickable tooltip");
  assert.match(h.get("tip").textContent, /^Chromosome 2D\n/);
  assert.doesNotMatch(h.get("tip").textContent, /Common LD r²/,
    "the blank area below the visible band does not offer fake LD data");
  assert.match(h.get("tip").textContent, /Click to zoom to this chromosome/);
  h.fire("heatmap", "click", { clientX: blankX, clientY: blankY });
  await h.tick();
  await h.tick();
  assert.equal(h.get("chromSelect").value, target, "clicking a chromosome segment preserves chromosome zoom");
  assert.equal(h.get("zoomChr").getAttribute("aria-pressed"), "true");
});

test("Genome LD without a reader is explicit and never falls back to a mean curve", async () => {
  const data = fixture.makeData();
  const base = fixture.makeTiles(data);
  const tiles = {
    state: base.state,
    attach: base.attach,
    query: base.query.bind(base),
  };
  const h = await bootAtlas({ data, tiles });
  assert.equal(h.error, null, h.error && h.error.stack);
  assert.equal(h.tiles.state.queries.length, 0);
  assert.equal(h.get("heatmap").hidden, false);
  assert.equal(h.get("heatmap").getAttribute("title"), "Common LD r² · WAP n=1,993");
  assert.match(h.get("heatLegend").innerHTML, /linear-gradient/);
  assert.doesNotMatch(h.get("heatLegend").innerHTML, /Mean LD r²/);
  assert.doesNotMatch(h.get("heatNote").textContent, /Mean LD r²|regional mean|1 Mb bins/i);
  assert.match(h.get("heatNote").textContent, /reader unavailable/i);
  assert.equal(coloredFills(h).length, 0, "no fake LD values are painted without a reader");
  const meanLines = h.ops("heatmap").filter((call) => ["moveTo", "lineTo", "stroke"].includes(call.name)
    && String(call.strokeStyle).toLowerCase() === "#ad371f");
  assert.equal(meanLines.length, 0, "the old mean curve is gone");
});

async function run() {
  let failed = 0;
  for (const entry of tests) {
    try {
      await entry.fn();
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
}

run();
