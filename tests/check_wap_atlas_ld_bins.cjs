#!/usr/bin/env node
"use strict";

// TDD regression checks for Common SNP LD display bins in the offline atlas.
const assert = require("node:assert/strict");
const { bootAtlas } = require("./check_wap_atlas_ui_harness.cjs");
const fixture = require("./check_wap_atlas_ui_fixture.cjs");

const tests = [];
function test(name, fn) { tests.push({ name, fn }); }

const X0 = 56;
const X1 = 884;
const TOP = 25;
const HEIGHT = 289;
const AREA_MARGIN = 72;
const COL_CAP = 1100;

function cellFills(h) {
  return h.ops("heatmap").filter((call) => call.name === "fillRect"
    && /^rgb\(/.test(String(call.fillStyle)));
}
function maxFillWidth(h) {
  const widths = cellFills(h).map((call) => Number(call.args[2]));
  return widths.length ? Math.max(...widths) : 0;
}
function pairValues(n, entries) {
  const values = new Float32Array(n * n);
  values.fill(Number.NaN);
  for (const [i, j, value] of entries) {
    values[i * n + j] = value;
    values[j * n + i] = value;
  }
  return values;
}
function denseValues(n, value) {
  const values = new Float32Array(n * n);
  values.fill(value);
  for (let i = 0; i < n; i += 1) values[i * n + i] = Number.NaN;
  return values;
}
function mockTiles(base, makePositions, makeValues, extra) {
  return {
    state: base.state,
    attach: base.attach,
    async query(options) {
      base.state.queries.push({ ...options });
      const start = Number(options.start), end = Number(options.end);
      const positions = makePositions(start, end);
      const n = positions.length;
      const values = makeValues(n);
      const result = {
        positions, genes: null, values, resolution: 0, note: "Display-bin mock",
        ...(extra || {}),
      };
      this.last = result;
      return result;
    },
  };
}
function fixedFractions(fractions, valuesFor, extra) {
  return mockTiles(
    fixture.makeTiles(fixture.makeData()),
    (start, end) => fractions.map((f) => Math.round(start + (end - start) * f)),
    (n) => valuesFor(n),
    extra,
  );
}
function randomFractions(count, seed = 0x1234abcd) {
  let state = seed >>> 0;
  const fractions = [];
  for (let index = 0; index < count; index += 1) {
    state = (Math.imul(state, 1664525) + 1013904223) >>> 0;
    fractions.push((state + 0.5) / 4294967296);
  }
  return fractions.sort((a, b) => a - b);
}
function pairPoint(query, positions, i, j) {
  const xFor = (position) => X0 + (position - query.start) / (query.end - query.start) * (X1 - X0);
  const a = xFor(positions[i]), b = xFor(positions[j]);
  return { x: (a + b) / 2, y: TOP + (b - a) / (X1 - X0) * HEIGHT };
}
function regionPoint(fraction, depth) {
  return { x: X0 + fraction * (X1 - X0), y: TOP + depth * HEIGHT };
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
function emptyBinFraction(positions, query, bins) {
  const occupied = new Set();
  for (const position of positions) {
    const fraction = (Number(position) - query.start) / (query.end - query.start);
    occupied.add(Math.max(0, Math.min(bins - 1, Math.floor(fraction * bins))));
  }
  return 1 - occupied.size / bins;
}
function coloredAt(h, point) {
  return cellFills(h).filter((call) => {
    const [x, y, width, height] = call.args.slice(0, 4).map(Number);
    return point.x >= x && point.x < x + width && point.y >= y && point.y < y + height;
  });
}
async function zoomedSparse(h) {
  h.click("zoom100kb");
  await h.tick();
  await h.tick();
}

test("sparse Common LD maps to canvas-scale display bins and does not stretch cells", async () => {
  const values = () => pairValues(3, [[0, 1, 0.15], [0, 2, 0.45], [1, 2, 0.75]]);
  const tiles = fixedFractions([0.1, 0.5, 0.9], values);
  const h = await bootAtlas({ tiles });
  assert.equal(h.error, null, h.error && h.error.stack);
  await zoomedSparse(h);
  const counts = metaCounts(h);
  assert.equal(counts.positions, 3);
  assert.equal(counts.label, "SNPs");
  assert.equal(counts.bins, Math.max(50, Math.round((X1 - X0) / 5)),
    `display bins follow the canvas-scale grid: ${counts.meta}`);
  assert(cellFills(h).length > 0, "sparse LD still draws real measured pairs");
  const maxWidth = maxFillWidth(h);
  const bound = Math.ceil(3 * (X1 - X0) / counts.bins) + 4;
  assert(maxWidth <= bound,
    `LD cells must stay within display-bin scale (${maxWidth}px > ${bound}px for ${counts.bins} bins)`);
});

test("LD tooltip and click share the restricted mapping and leave empty bins blank", async () => {
  const data = fixture.makeData();
  data.genes.chr2D.splice(
    data.genes.chr2D.findIndex((row) => row[0] === "2D.G3"),
    0,
    ["2D.GX", 249900000, 250200000, "+"],
  );
  const base = fixture.makeTiles(data);
  const tiles = mockTiles(
    base,
    (start, end) => [0.1, 0.5, 0.9].map((f) => Math.round(start + (end - start) * f)),
    () => pairValues(3, [[0, 1, 0.15], [0, 2, 0.45], [1, 2, 0.75]]),
  );
  const h = await bootAtlas({ data, tiles });
  assert.equal(h.error, null, h.error && h.error.stack);
  assert.equal(h.get("detailsGene").textContent, "2D.G3");
  await zoomedSparse(h);
  const query = h.tiles.state.queries.at(-1);
  const empty = regionPoint(0.35, 0.2);
  assert.equal(coloredAt(h, empty).length, 0, "an empty physical display bin has no colored cell");
  h.fire("heatmap", "mousemove", { clientX: empty.x, clientY: empty.y });
  assert.equal(h.get("tip").hidden, true, "an empty display bin is not filled by a nearest outside SNP");
  h.fire("heatmap", "click", { clientX: empty.x, clientY: empty.y });
  assert.equal(h.get("detailsGene").textContent, "2D.G3", "clicking an empty display bin selects nothing");

  const positions = h.tiles.last.positions;
  const valid = pairPoint(query, positions, 0, 1);
  h.fire("heatmap", "mousemove", { clientX: valid.x, clientY: valid.y });
  assert.equal(h.get("tip").hidden, false, "the occupied pair has a hover target");
  assert.match(h.get("tip").textContent, /Common LD r²: 0\.150/);
  h.fire("heatmap", "click", { clientX: valid.x, clientY: valid.y });
  assert.equal(h.get("detailsGene").textContent, "2D.GX",
    "clicking the drawn pair selects the gene at the pair midpoint");
});

test("LD edge rounding separates measured edges from gap interiors across plot widths", async () => {
  const fractions = [11 / 166, 51 / 166];
  const tiles = fixedFractions(fractions, () => pairValues(2, [[0, 1, 0.35]]));
  const h = await bootAtlas({ tiles });
  assert.equal(h.error, null, h.error && h.error.stack);
  await zoomedSparse(h);
  const query = h.tiles.state.queries.at(-1);
  const positions = h.tiles.last.positions;
  const relative = positions.map((position) => (position - query.start) / (query.end - query.start));
  const counts = metaCounts(h);
  const displayBins = counts.bins;
  const binWidth = 1 / displayBins;
  const positionBins = relative.map((fraction) => Math.floor(fraction * displayBins));
  assert.deepEqual(positionBins, [11, 51],
    "fixture positions start measured display bins at their lower boundaries");
  assert.equal(displayBins, Math.max(50, Math.round((X1 - X0) / 5)));
  const cols = X1 - X0;
  const rows = HEIGHT;
  const rounding = Math.min(binWidth / 2, 0.75 / cols + 0.375 / rows);
  const move = (x, y) => h.fire("heatmap", "mousemove", { clientX: x, clientY: y });
  const assertMeasuredPair = (label) => {
    assert.equal(h.get("tip").hidden, false, `${label} should hit the measured pair`);
    assert.match(h.get("tip").textContent, /Common LD r²: 0\.350/, label);
    assert.match(h.get("tip").textContent, /250,056,627 × 250,080,723/, label);
  };
  const searchCell = (accept) => {
    for (let row = 0; row < rows; row += 1) {
      const half = (row + 0.5) / rows / 2;
      for (let col = 0; col < cols; col += 1) {
        const center = (col + 0.5) / cols;
        const targets = [center - half, center + half];
        if (targets.some((target) => target < 0 || target > 1)) continue;
        const info = targets.map((target) => {
          const bin = Math.max(0, Math.min(displayBins - 1, Math.floor(target * displayBins)));
          let nearest = -1, distance = Infinity;
          relative.forEach((position, index) => {
            const delta = Math.abs(position - target);
            if (delta < distance) { distance = delta; nearest = index; }
          });
          return { bin, nearest, distance };
        });
        if (accept(info)) return { col, row, info };
      }
    }
    return null;
  };
  const pointOf = (cell, width) => ({
    x: X0 + ((cell.col + 0.5) / cols) * width,
    y: TOP + ((cell.row + 0.5) / rows) * HEIGHT,
  });

  const marker = pairPoint(query, positions, 0, 1);
  move(marker.x, marker.y);
  assertMeasuredPair("true marker at full plot width");

  const bridge = searchCell((info) => info.every((item) => !positionBins.includes(item.bin)
      && item.distance <= rounding) && info[0].nearest !== info[1].nearest);
  assert(bridge, "a cell whose edges round into the measured bins exists");
  const bridgePoint = pointOf(bridge, X1 - X0);
  move(bridgePoint.x, bridgePoint.y);
  assert(coloredAt(h, bridgePoint).length > 0, "edge rounding paints the measured pair");
  assertMeasuredPair("measured edge rounding");

  const gap = searchCell((info) => info.every((item) => !positionBins.includes(item.bin)
    && item.distance > rounding));
  assert(gap, "a gap cell outside the rounding margin exists");
  const gapPoint = pointOf(gap, X1 - X0);
  move(gapPoint.x, gapPoint.y);
  assert.equal(coloredAt(h, gapPoint).length, 0, "empty gap interiors are not painted");
  assert.equal(h.get("tip").hidden, true, "empty gap interiors stay unhit");

  // areaFor() floors x1 at x0 + 10; with the 56px left and 16px right margins,
  // the minimum full-margin canvas is 82px and its plot area is 10 x 289px.
  // Use the prior 50-bin boundary fixture so the narrow plot still has an
  // edge-rounded pair to hit even though only 10 pixel columns are available.
  const narrowFractions = [0.06, 0.26];
  const narrow = await bootAtlas({
    tiles: fixedFractions(narrowFractions, () => pairValues(2, [[0, 1, 0.35]])),
  });
  assert.equal(narrow.error, null, narrow.error && narrow.error.stack);
  await zoomedSparse(narrow);
  const minPlotWidth = 10;
  const rightMargin = 900 - X1;
  const minFrameWidth = X0 + rightMargin + minPlotWidth;
  assert.equal(minFrameWidth, 82, "full margins plus the 10px plot floor");
  narrow.resize("heatmap", minFrameWidth, 340);
  await narrow.tick();
  await narrow.tick();
  const minCounts = metaCounts(narrow);
  assert.equal(minCounts.bins, 50, "minimum plot width keeps the 50-bin floor");
  const minEdgePoint = { x: X0 + 1.5, y: TOP + 72.5 };
  narrow.fire("heatmap", "mousemove", {
    clientX: minEdgePoint.x, clientY: minEdgePoint.y,
  });
  assert.equal(narrow.get("tip").hidden, false, "minimum-width edge rounding hits the measured pair");
  assert.match(narrow.get("tip").textContent, /Common LD r²: 0\.350/);
  assert(coloredAt(narrow, minEdgePoint).length > 0, "minimum-width edge rounding paints the measured pair");
  const minGapPoint = { x: X0 + 0.8 * minPlotWidth, y: TOP + 0.2 * HEIGHT };
  narrow.fire("heatmap", "mousemove", {
    clientX: minGapPoint.x, clientY: minGapPoint.y,
  });
  assert.equal(coloredAt(narrow, minGapPoint).length, 0, "minimum-width gap interiors are not painted");
  assert.equal(narrow.get("tip").hidden, true, "minimum-width gap interiors stay unhit");
});

test("an all-empty LD lookup is guarded in rendering and hit tests", async () => {
  const base = fixture.makeTiles(fixture.makeData());
  const tiles = {
    state: base.state,
    attach: base.attach,
    async query(options) {
      base.state.queries.push({ ...options });
      const start = Number(options.start), end = Number(options.end);
      const positions = [start - 10000, end + 10000, end + 20000];
      const values = pairValues(positions.length, [[0, 1, 0.15], [0, 2, 0.45], [1, 2, 0.75]]);
      return {
        positions, genes: null, values, resolution: 0, note: "Empty LUT mock",
        maxDistance: 1e9,
      };
    },
  };
  const h = await bootAtlas({ tiles });
  assert.equal(h.error, null, h.error && h.error.stack);
  await zoomedSparse(h);
  assert.equal(cellFills(h).length, 0, "outside-view positions cannot paint an empty visible LUT");
  const point = regionPoint(0.5, 0.8);
  h.fire("heatmap", "mousemove", { clientX: point.x, clientY: point.y });
  assert.equal(h.get("tip").hidden, true, "hover on an empty LUT is guarded");
  h.fire("heatmap", "click", { clientX: point.x, clientY: point.y });
  assert.equal(h.get("detailsGene").textContent, "2D.G3", "click on an empty LUT is guarded");
});

test("dense clustered LD keeps close pairs, missing values and the distance mask", async () => {
  const tiles = fixedFractions(
    [0.401, 0.408, 0.415, 0.8],
    () => pairValues(4, [[0, 1, 0.15], [1, 2, 0.35], [0, 2, Number.NaN], [0, 3, 0.75]]),
  );
  // maxDistance is not supplied by the page here; use the LD resolution default
  // of 100 kb by setting resolution to a layer that allows 100 kb pairs.
  tiles.query = (() => {
    const query = tiles.query.bind(tiles);
    return async (options) => ({ ...(await query(options)), maxDistance: 2000 });
  })();
  const h = await bootAtlas({ tiles });
  assert.equal(h.error, null, h.error && h.error.stack);
  await zoomedSparse(h);
  const query = h.tiles.state.queries.at(-1);
  const positions = h.tiles.last.positions;
  const nearOne = pairPoint(query, positions, 0, 1);
  h.fire("heatmap", "mousemove", { clientX: nearOne.x, clientY: nearOne.y });
  assert.equal(h.get("tip").hidden, false);
  assert.match(h.get("tip").textContent, /Common LD r²: 0\.150/,
    "first close pair remains separately resolvable in one display bin");
  const nearTwo = pairPoint(query, positions, 1, 2);
  h.fire("heatmap", "mousemove", { clientX: nearTwo.x, clientY: nearTwo.y });
  assert.equal(h.get("tip").hidden, false);
  assert.match(h.get("tip").textContent, /Common LD r²: 0\.350/,
    "second close pair remains separately resolvable in one display bin");
  const missing = pairPoint(query, positions, 0, 2);
  const selected = h.get("detailsGene").textContent;
  h.fire("heatmap", "mousemove", { clientX: missing.x, clientY: missing.y });
  assert.equal(h.get("tip").hidden, true, "missing measurements are blank and inert");
  h.fire("heatmap", "click", { clientX: missing.x, clientY: missing.y });
  assert.equal(h.get("detailsGene").textContent, selected, "clicking a missing measurement changes nothing");
  const far = pairPoint(query, positions, 0, 3);
  h.fire("heatmap", "mousemove", { clientX: far.x, clientY: far.y });
  assert.equal(h.get("tip").hidden, true, "the physical distance mask is blank and inert");
  h.fire("heatmap", "click", { clientX: far.x, clientY: far.y });
  assert.equal(h.get("detailsGene").textContent, selected, "clicking a distance-masked pair changes nothing");
});

test("dense random display bins follow canvas width and avoid blank striping", async () => {
  const count = 1200;
  const fractions = randomFractions(count);
  const tiles = fixedFractions(fractions, (n) => denseValues(n, 0.4));
  const h = await bootAtlas({ tiles });
  assert.equal(h.error, null, h.error && h.error.stack);
  await zoomedSparse(h);
  const colsFor = (width) => Math.min(COL_CAP, Math.round(width - AREA_MARGIN));
  const expectedBins = (width) => Math.max(50, Math.round(colsFor(width) / 5));
  const wide = metaCounts(h);
  assert.equal(wide.positions, count);
  assert.equal(wide.label, "SNPs");
  assert.equal(wide.bins, expectedBins(900),
    `dense bins follow the canvas-scale grid: ${wide.meta}`);
  assert(wide.bins > 50, `dense plot uses a fine grid: ${wide.meta}`);
  assert(wide.bins <= COL_CAP, `display bins respect the cap: ${wide.meta}`);
  const query = h.tiles.state.queries.at(-1);
  const empty = emptyBinFraction(h.tiles.last.positions, query, wide.bins);
  assert(empty <= 0.05,
    `dense random positions avoid blank display-bin striping (${(empty * 100).toFixed(1)}% empty bins)`);

  h.resize("heatmap", 400, 340);
  await h.tick();
  await h.tick();
  const medium = metaCounts(h);
  assert.equal(medium.bins, expectedBins(400), `display bins follow area width: ${medium.meta}`);
  assert(medium.bins >= 50, `width never falls below the 50-bin floor: ${medium.meta}`);
  assert(medium.bins < wide.bins, "narrower areas use fewer display bins");
  assert.equal(medium.positions, count);

  h.resize("heatmap", 160, 340);
  await h.tick();
  await h.tick();
  const narrow = metaCounts(h);
  assert.equal(narrow.bins, expectedBins(160), `minimum display bins at narrow width: ${narrow.meta}`);
  assert(narrow.bins >= 50, `narrow width keeps the 50-bin floor: ${narrow.meta}`);
  assert(narrow.bins < medium.bins, "display bins continue to adapt with width");

  h.resize("heatmap", 1400, 340);
  await h.tick();
  await h.tick();
  const capped = metaCounts(h);
  assert.equal(capped.bins, expectedBins(1400), `display bins stay at the current cap: ${capped.meta}`);
  assert(capped.bins <= COL_CAP, `display bins stay at the current cap: ${capped.meta}`);
  assert(capped.bins > wide.bins, "a wider area can increase display bins up to the cap");
});

test("decimated LD metadata labels positions rather than claiming raw SNP counts", async () => {
  const count = 50;
  const fractions = Array.from({ length: count }, (_, index) => (index + 0.5) / count);
  const tiles = fixedFractions(fractions, (n) => denseValues(n, 0.4), {
    note: "Local chr2D.ld: LD r2, all-position layer, decimated to 50 pixel bins (means)",
  });
  const h = await bootAtlas({ tiles });
  assert.equal(h.error, null, h.error && h.error.stack);
  await zoomedSparse(h);
  const counts = metaCounts(h);
  assert.equal(counts.positions, count);
  assert.equal(counts.label, "LD positions");
  assert.equal(counts.bins, Math.max(50, Math.round((X1 - X0) / 5)));
  assert.doesNotMatch(counts.meta, /\bSNPs\b/);
  assert.match(h.get("heatNote").textContent, /decimated to 50 pixel bins \(means\)/);
});

test("sparse gene burden r and r² keep their wide cells and do not use LD display bins", async () => {
  const fractions = [0.1, 0.5, 0.9];
  const values = () => pairValues(3, [[0, 1, 0.2], [0, 2, 0.4], [1, 2, 0.6]]);
  const data = fixture.makeData();
  const tiles = fixedFractions(fractions, values);
  const h = await bootAtlas({ data, tiles });
  assert.equal(h.error, null, h.error && h.error.stack);
  for (const kind of ["r", "r2"]) {
    h.click(kind === "r" ? "kindR" : "kindR2");
    await h.tick();
    h.click("zoom100kb");
    await h.tick();
    await h.tick();
    assert.equal(h.tiles.state.queries.at(-1).kind, kind);
    const meta = h.get("tileMeta").textContent;
    assert.match(meta, kind === "r" ? /Gene burden r / : /Gene burden r² /);
    assert.doesNotMatch(meta, /display bins/,
      "LD display-bin terminology is not applied to gene burden");
    assert(maxFillWidth(h) > 200,
      `sparse gene burden ${kind} keeps its wide cell (${maxFillWidth(h)}px)`);
  }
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
