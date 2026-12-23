#!/usr/bin/env node
"use strict";

// Behavior checks for the offline atlas template, driven through a DOM/canvas shim.
const assert = require("node:assert/strict");
const { bootAtlas } = require("./check_wap_atlas_ui_harness.cjs");

const tests = [];
function test(name, fn) { tests.push({ name, fn }); }

test("boots from WapData, applies the default PH protein SKAT analysis, and draws every canvas", async () => {
  const h = await bootAtlas();
  assert.equal(h.error, null, h.error && h.error.stack);
  assert.equal(h.loadCalls, 1, "WapData.load is used exactly once for the page");
  assert.equal(h.get("traitSelect").value, "PH_M_cm_mean");
  assert.equal(h.get("maskSelect").value, "protein");
  assert.equal(h.get("testSelect").value, "skat");
  assert.equal(h.get("modelBoth").getAttribute("aria-pressed"), "true");
  assert.match(h.get("edition").textContent, /Lite edition/i);
  assert.match(h.get("detailsGene").textContent, /2D\.G3/);
  const defaultFamily = h.data.families.find(f => f.trait === "PH_M_cm_mean" && f.mask === "protein" && f.method === "skat");
  assert.equal(h.get("qqBefore").textContent, defaultFamily.lambdaBefore.toFixed(3));
  assert.equal(h.get("qqAfter").textContent, defaultFamily.lambdaAfter.toFixed(3));
  assert.match(h.get("qqNote").textContent, /1,981 samples/);
  assert.match(h.get("qqNote").textContent, /84 matched genes/);
  assert.match(h.get("manMeta").textContent, /PH_M_cm_mean · Protein-altering · SKAT/);
  assert.equal(h.get("manMeta").textContent, "PH_M_cm_mean · Protein-altering · SKAT",
    "A header keeps the analysis label without repeating B's sample/gene notes");
  assert.equal(h.get("tableCount").textContent, "84 analyses");
  assert.equal((h.get("analysisRows").innerHTML.match(/<tr\b/g) || []).length, 84);
  for (const id of ["manhattan", "genes", "heatmap", "qq", "lambdaScatter"]) {
    assert(h.ops(id).length > 10, `${id} was drawn`);
    assert.equal(h.get(id).width, Math.round(h.get(id).clientWidth * 2), `${id} uses device pixel ratio`);
  }
  assert(!h.tiles.state.queries.length, "genome D uses synchronous genomeLd, not pair queries");
  assert.equal(h.get("kindLd").getAttribute("aria-pressed"), "true");
  assert.equal(h.get("panelDTitle").innerHTML, '<span class="letter">D</span>');
  assert.equal(h.get("heatmap").getAttribute("title"), "Common LD r² · WAP n=1,993");
  assert.equal(h.get("heatmap").getAttribute("aria-label"), "Common LD r² · WAP n=1,993");
  assert.equal(h.get("tileMeta").textContent, "", "the D canvas accessible name already states the view and sample");
  assert.equal(h.get("heatNote").textContent, "Per-chromosome LD reader unavailable.");
  assert.match(h.get("heatLegend").innerHTML, /Common LD r²/);
  assert.match(h.get("heatLegend").innerHTML, /linear-gradient/);
  assert.doesNotMatch(h.get("heatLegend").innerHTML, /Gene density|Mean LD/);
  assert.doesNotMatch(h.get("heatNote").textContent, /gene density|Mean LD|regional mean|1 Mb bins/i);
});

test("a loader failure is shown in the page instead of leaving a blank figure", async () => {
  const error = new Error("WAP Atlas requires browser gzip support (DecompressionStream, Blob and Response).");
  const h = await bootAtlas({ loadError: error });
  assert.equal(h.error, null);
  assert.equal(h.loadCalls, 1);
  assert.match(h.get("notice").textContent, /WAP Atlas requires browser gzip support/);
  assert.equal(h.get("analysisRows").innerHTML, "");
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
