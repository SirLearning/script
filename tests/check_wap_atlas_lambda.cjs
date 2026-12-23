#!/usr/bin/env node
"use strict";

// Focused checker for the E lambda mask selector and synchronized F filtering.
// Run with: node tests/check_wap_atlas_lambda.cjs
const assert = require("node:assert/strict");
const { bootAtlas } = require("./check_wap_atlas_ui_harness.cjs");
const fixture = require("./check_wap_atlas_ui_fixture.cjs");

const BLUE = "#2868a8";
const ORANGE = "#ad371f";
const INK = "#192227";
const MARK_COLORS = new Set([BLUE, ORANGE]);

function markerFills(calls) {
  return calls.filter((call) => call.name === "fill"
    && MARK_COLORS.has(String(call.fillStyle).toLowerCase()));
}

function markerShapes(calls) {
  const shapes = [];
  for (let index = 0; index < calls.length; index += 1) {
    const call = calls[index];
    const color = String(call.fillStyle).toLowerCase();
    if (call.name !== "fill" || !MARK_COLORS.has(color)) continue;
    let start = index - 1;
    while (start >= 0 && calls[start].name !== "beginPath") start -= 1;
    const path = calls.slice(start, index);
    const arc = path.find((item) => item.name === "arc");
    shapes.push(arc
      ? { shape: "circle", color, x: arc.args[0], y: arc.args[1], radius: arc.args[2] }
      : { shape: "diamond", color });
  }
  return shapes;
}

function selectedRing(calls) {
  return calls.find((call) => call.name === "arc"
    && Math.abs(call.args[2] - 5.5) < 0.01
    && String(call.strokeStyle).toLowerCase() === INK);
}

function lambdaAxis(families) {
  let maxValue = 1;
  for (const family of families) {
    maxValue = Math.max(maxValue, Number(family.lambdaBefore) || 0, Number(family.lambdaAfter) || 0);
  }
  const raw = Math.max(0.1, maxValue / 5);
  const power = Math.pow(10, Math.floor(Math.log10(raw)));
  const fraction = raw / power;
  const nice = fraction <= 1 ? 1 : fraction <= 2 ? 2 : fraction <= 5 ? 5 : 10;
  const step = nice * power;
  return { step, max: Math.max(step, Math.ceil((maxValue * 1.04) / step) * step) };
}

function lambdaPoint(family, visible) {
  const axis = lambdaAxis(visible);
  return {
    x: 48 + Number(family.lambdaBefore) / axis.max * 300,
    y: 319 - Number(family.lambdaAfter) / axis.max * 300,
  };
}

function shapeCounts(calls) {
  const shapes = markerShapes(calls);
  return {
    shapes,
    blueCircles: shapes.filter((item) => item.shape === "circle" && item.color === BLUE).length,
    orangeDiamonds: shapes.filter((item) => item.shape === "diamond" && item.color === ORANGE).length,
  };
}

function test(name, fn) {
  tests.push({ name, fn });
}

const tests = [];

test("E mask buttons are compact, keyed, bidirectional with F, and filter both views without reloading", async () => {
  const h = await bootAtlas();
  assert.equal(h.error, null, h.error && h.error.stack);
  const eBlock = /<article class="panel" id="panelE">([\s\S]*?)<\/article>/.exec(h.html);
  assert(eBlock, "panel E exists");
  assert.match(eBlock[1], /id="lambdaLoF"[\s\S]*?color:#2868a8[\s\S]*?●[\s\S]*?LoF<\/button>/,
    "E shows a LoF button with its blue circle key");
  assert.match(eBlock[1], /id="lambdaProtein"[\s\S]*?color:#ad371f[\s\S]*?◆[\s\S]*?Protein-altering<\/button>/,
    "E shows a Protein-altering button with its orange diamond key");
  assert.match(eBlock[1], /id="lambdaBoth"[^>]*>Both<\/button>/,
    "E has a plain Both button");
  assert.match(h.html, /<option value="">Both<\/option>/,
    "F's all-mask option is labeled Both with the empty value");
  assert.doesNotMatch(h.html, /All masks/, "the old All masks label is gone");
  assert.equal(h.get("lambdaBoth").getAttribute("aria-pressed"), "true", "Both is the default");
  assert.equal(h.get("lambdaLoF").getAttribute("aria-pressed"), "false");
  assert.equal(h.get("lambdaProtein").getAttribute("aria-pressed"), "false");
  assert.equal(h.get("filterMask").value, "");

  const topBefore = {
    trait: h.get("traitSelect").value,
    mask: h.get("maskSelect").value,
    test: h.get("testSelect").value,
  };
  const loFCount = h.data.families.filter((family) => family.mask === "plof").length;
  const proteinCount = h.data.families.filter((family) => family.mask === "protein").length;
  const loadsBeforeFilters = h.pointsCalls.length;

  h.clearOps("lambdaScatter");
  h.click("lambdaLoF");
  await h.tick();
  assert.equal(h.get("filterMask").value, "plof", "E updates F's mask selector");
  assert.equal(h.get("lambdaLoF").getAttribute("aria-pressed"), "true");
  assert.equal(h.get("lambdaBoth").getAttribute("aria-pressed"), "false");
  assert.equal(h.get("tableCount").textContent, `${loFCount} analyses`);
  let counts = shapeCounts(h.ops("lambdaScatter"));
  assert.equal(counts.blueCircles, loFCount, "E draws only filtered LoF circles");
  assert.equal(counts.orangeDiamonds, 0);
  assert.deepEqual({ trait: h.get("traitSelect").value, mask: h.get("maskSelect").value, test: h.get("testSelect").value },
    topBefore, "E's local mask filter leaves the top A-D family controls alone");
  assert.equal(h.pointsCalls.length, loadsBeforeFilters, "mask filtering does not reload family points");

  h.clearOps("lambdaScatter");
  h.choose("filterMask", "protein");
  await h.tick();
  assert.equal(h.get("lambdaProtein").getAttribute("aria-pressed"), "true", "F updates E's pressed button");
  assert.equal(h.get("tableCount").textContent, `${proteinCount} analyses`);
  counts = shapeCounts(h.ops("lambdaScatter"));
  assert.equal(counts.blueCircles, 0);
  assert.equal(counts.orangeDiamonds, proteinCount, "E draws only filtered Protein-altering diamonds");
  assert.equal(h.pointsCalls.length, loadsBeforeFilters, "F mask changes do not reload family points");
  assert.deepEqual({ trait: h.get("traitSelect").value, mask: h.get("maskSelect").value, test: h.get("testSelect").value },
    topBefore, "F's mask filter leaves the top A-D family controls alone");

  h.clearOps("lambdaScatter");
  h.choose("filterMask", "");
  await h.tick();
  assert.equal(h.get("lambdaBoth").getAttribute("aria-pressed"), "true", "empty F mask returns E to Both");
  assert.equal(markerFills(h.ops("lambdaScatter")).length, h.data.families.length);

  h.clearOps("lambdaScatter");
  h.choose("filterTrait", "PH_M_cm_mean");
  await h.tick();
  assert.equal(h.get("tableCount").textContent, "4 analyses");
  assert.equal(markerFills(h.ops("lambdaScatter")).length, 4, "E follows the F trait filter");

  h.clearOps("lambdaScatter");
  h.choose("filterTest", "skat");
  await h.tick();
  assert.equal(h.get("tableCount").textContent, "2 analyses");
  assert.equal(markerFills(h.ops("lambdaScatter")).length, 2, "E follows the F test filter");

  h.clearOps("lambdaScatter");
  h.input("analysisFilter", "mean");
  await h.tick();
  assert.equal(h.get("tableCount").textContent, "2 analyses");
  assert.equal(markerFills(h.ops("lambdaScatter")).length, 2, "E follows the F search filter");

  h.clearOps("lambdaScatter");
  h.input("analysisFilter", "definitely-no-match");
  await h.tick();
  assert.equal(h.get("tableCount").textContent, "0 analyses");
  assert.equal(markerFills(h.ops("lambdaScatter")).length, 0, "an empty F filter leaves E empty");
  assert.equal(h.pointsCalls.length, loadsBeforeFilters, "trait/test/search filtering never reloads points");
});

test("E filtered markers keep mask colors, last rings, inert hidden hits, and survive point or row selection", async () => {
  const data = fixture.makeData();
  const loF = data.families.filter((family) => family.mask === "plof");
  const protein = data.families.filter((family) => family.mask === "protein");
  loF.forEach((family, index) => {
    family.lambdaBefore = index === 0 ? 8 : 1.02 + index * 0.003;
    family.lambdaAfter = index === 0 ? 8.2 : 1.04 + index * 0.002;
  });
  protein.forEach((family, index) => {
    family.lambdaBefore = 1.2 + index * 0.002;
    family.lambdaAfter = 1.1 + index * 0.001;
  });
  const hiddenTarget = protein.find((family) => family.trait === "PH_M_cm_max" && family.method === "skat");
  hiddenTarget.lambdaBefore = 4.3;
  hiddenTarget.lambdaAfter = 4.1;
  const h = await bootAtlas({ data });
  assert.equal(h.error, null, h.error && h.error.stack);

  h.clearOps("lambdaScatter");
  h.choose("maskSelect", "plof");
  await h.tick();
  let calls = h.ops("lambdaScatter");
  let counts = shapeCounts(calls);
  assert.equal(counts.blueCircles, loF.length, "every LoF analysis keeps its blue circle");
  assert.equal(counts.orangeDiamonds, protein.length, "every Protein-altering analysis keeps its orange diamond");
  const ring = selectedRing(calls);
  assert(ring, "the selected analysis gets a ring");
  const markerIndexes = calls
    .map((call, index) => (call.name === "fill" && MARK_COLORS.has(String(call.fillStyle).toLowerCase()) ? index : -1))
    .filter((index) => index >= 0);
  assert(calls.indexOf(ring) > Math.max(...markerIndexes), "the selected ring is drawn last");
  assert.equal(h.get("lambdaBoth").getAttribute("aria-pressed"), "true", "selecting a family does not change E's Both filter");

  h.clearOps("lambdaScatter");
  h.click("lambdaLoF");
  await h.tick();
  calls = h.ops("lambdaScatter");
  counts = shapeCounts(calls);
  assert.equal(counts.blueCircles, loF.length);
  assert.equal(counts.orangeDiamonds, 0);

  const hiddenPoint = lambdaPoint(hiddenTarget, loF);
  const hiddenLead = h.get("detailsGene").textContent;
  const loadsBeforeHidden = h.pointsCalls.length;
  h.fire("lambdaScatter", "mousemove", { clientX: hiddenPoint.x, clientY: hiddenPoint.y });
  assert.equal(h.get("tip").hidden, true, "a filtered-out marker does not own hover");
  h.fire("lambdaScatter", "click", { clientX: hiddenPoint.x, clientY: hiddenPoint.y });
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, hiddenLead, "a filtered-out marker does not own click");
  assert.equal(h.pointsCalls.length, loadsBeforeHidden, "a filtered-out marker does not load its family");

  const visibleHover = loF[0];
  const hoverPoint = lambdaPoint(visibleHover, loF);
  h.fire("lambdaScatter", "mousemove", { clientX: hoverPoint.x, clientY: hoverPoint.y });
  assert.equal(h.get("tip").hidden, false, "a visible marker owns hover");
  assert.match(h.get("tip").textContent, /LoF/, "the hover identifies the filtered mask");

  h.clearOps("lambdaScatter");
  h.input("analysisFilter", "definitely-no-match");
  await h.tick();
  assert.equal(h.get("tableCount").textContent, "0 analyses");
  calls = h.ops("lambdaScatter");
  assert.equal(markerFills(calls).length, 0, "empty filtered rows leave no markers");
  assert.equal(h.get("tip").hidden, true, "empty filtered rows clear the stale tooltip");
  assert.equal(selectedRing(calls), undefined, "empty filtered rows clear the stale selected ring");
  h.fire("lambdaScatter", "click", { clientX: hoverPoint.x, clientY: hoverPoint.y });
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, hiddenLead, "empty filtered rows do not hit hidden markers");

  h.input("analysisFilter", "");
  h.click("lambdaBoth");
  h.click("lambdaLoF");
  h.clearOps("lambdaScatter");
  h.choose("filterTrait", "PH_M_cm_mean");
  await h.tick();
  assert.equal(h.get("tableCount").textContent, "2 analyses");
  assert.equal(markerFills(h.ops("lambdaScatter")).length, 2);
  const visibleRows = data.families.filter((family) => family.mask === "plof" && family.trait === "PH_M_cm_mean");
  assert.equal(visibleRows.length, 2);

  const point = lambdaPoint(visibleRows[0], visibleRows);
  h.clearOps("lambdaScatter");
  h.fire("lambdaScatter", "click", { clientX: point.x, clientY: point.y });
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, visibleRows[0].lead, "clicking a filtered E point selects it");
  assert.equal(h.get("tableCount").textContent, "2 analyses", "point selection preserves F filters");
  assert.equal(h.get("filterMask").value, "plof");
  assert.equal(h.get("filterTrait").value, "PH_M_cm_mean");
  assert.equal(h.get("lambdaLoF").getAttribute("aria-pressed"), "true");
  assert.equal(markerFills(h.ops("lambdaScatter")).length, 2);

  const rowFamily = visibleRows[1];
  const rowIndex = data.families.indexOf(rowFamily);
  h.clearOps("lambdaScatter");
  h.fire("analysisRows", "click", {
    target: {
      closest: (selector) => (selector === "tr[data-family]" ? { dataset: { family: String(rowIndex) } } : null),
    },
  });
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, rowFamily.lead, "clicking a filtered F row selects it");
  assert.match(h.get("analysisRows").innerHTML, new RegExp(`data-family="${rowIndex}" class="sel"`));
  assert.equal(h.get("tableCount").textContent, "2 analyses", "row selection preserves F filters");
  assert.equal(h.get("filterMask").value, "plof");
  assert.equal(h.get("filterTrait").value, "PH_M_cm_mean");
  assert.equal(h.get("lambdaLoF").getAttribute("aria-pressed"), "true");
  assert.equal(markerFills(h.ops("lambdaScatter")).length, 2);

  h.clearOps("lambdaScatter");
  h.click("resetButton");
  await h.tick();
  await h.tick();
  assert.equal(h.get("filterMask").value, "");
  assert.equal(h.get("lambdaBoth").getAttribute("aria-pressed"), "true", "Reset returns E to Both");
  assert.equal(h.get("lambdaLoF").getAttribute("aria-pressed"), "false");
  assert.equal(h.get("tableCount").textContent, "84 analyses");
  assert.equal(markerFills(h.ops("lambdaScatter")).length, 84);
});

test("E rescales to visible lambda values and exports draw a concise mask key", async () => {
  const data = fixture.makeData();
  for (const family of data.families) {
    family.lambdaBefore = 1.05;
    family.lambdaAfter = 1.1;
  }
  const high = data.families.find((family) => family.mask === "protein"
    && family.trait === "PH_M_cm_max" && family.method === "skat");
  high.lambdaBefore = 7.8;
  high.lambdaAfter = 8.2;
  const h = await bootAtlas({ data, exportCanvas: true });
  assert.equal(h.error, null, h.error && h.error.stack);
  let labels = h.ops("lambdaScatter").filter((call) => call.name === "fillText")
    .map((call) => String(call.args[0]));
  assert(labels.includes("10"), "Both includes the visible high protein point in the axis");

  h.clearOps("lambdaScatter");
  h.click("lambdaLoF");
  await h.tick();
  labels = h.ops("lambdaScatter").filter((call) => call.name === "fillText")
    .map((call) => String(call.args[0]));
  assert(!labels.includes("10"), "LoF rescales to the visible LoF values only");
  assert(labels.includes("1.5"), "LoF uses a nice upper tick for its visible maximum");
  const counts = shapeCounts(h.ops("lambdaScatter"));
  assert.equal(counts.blueCircles, h.data.families.filter((family) => family.mask === "plof").length);
  assert.equal(counts.orangeDiamonds, 0);

  h.click("exportButton");
  const exported = h.created.filter((element) => element.width === 1800).at(-1);
  assert(exported, "export creates a figure canvas");
  const exportCalls = exported.__context().calls;
  const exportLabels = exportCalls.filter((call) => call.name === "fillText")
    .map((call) => String(call.args[0]));
  const loFLabel = exportCalls.find((call) => call.name === "fillText" && String(call.args[0]) === "LoF");
  const proteinLabel = exportCalls.find((call) => call.name === "fillText"
    && String(call.args[0]) === "Protein-altering");
  assert(loFLabel && proteinLabel, "export includes the concise LoF/Protein-altering mask key");
  const loFKey = exportCalls.find((call) => call.name === "arc"
    && String(call.fillStyle).toLowerCase() === BLUE
    && Math.abs(call.args[2] - 3) < 0.01
    && Math.abs(call.args[1] - (loFLabel.args[2] - 3)) < 0.01
    && call.args[0] < loFLabel.args[1]);
  assert(loFKey, "export draws the blue circle key beside LoF");
  const proteinKey = exportCalls.find((call) => call.name === "moveTo"
    && String(call.fillStyle).toLowerCase() === ORANGE
    && Math.abs(call.args[1] - (proteinLabel.args[2] - 6)) < 0.01
    && call.args[0] < proteinLabel.args[1]);
  assert(proteinKey, "export draws the orange diamond key beside Protein-altering");
  assert(!exportLabels.includes("Lambda calibration"), "the exported E legend adds no heading");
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
