#!/usr/bin/env node
"use strict";

/*
 * Loader/tile probe for tests/test_wap_atlas_data_aux.py.
 * Usage: node tests/test_wap_atlas_data_aux_loader.cjs INLINE_JS TILES_JS
 */

const fs = require("fs");
const vm = require("vm");

const [inlinePath, tilesPath] = process.argv.slice(2);
if (!inlinePath || !tilesPath) {
  console.error("usage: test_wap_atlas_data_aux_loader.cjs INLINE_JS TILES_JS");
  process.exit(2);
}

globalThis.window = globalThis;
vm.runInThisContext(fs.readFileSync(inlinePath, "utf8"), { filename: inlinePath });
const WapData = globalThis.WapData;
if (!WapData) throw new Error("window.WapData was not installed");

vm.runInThisContext(fs.readFileSync(tilesPath, "utf8"), { filename: tilesPath });
const WapTiles = globalThis.WapTiles;
if (!WapTiles) throw new Error("window.WapTiles was not installed");

// Force the embedded-lite path: no local folder and no HTTP fallback.
globalThis.fetch = undefined;
WapTiles.attach([]);

const isFiniteNumber = (value) => typeof value === "number" && Number.isFinite(value);
const isInteger = (value) => Number.isInteger(value);

function uiWindow(windows, position) {
  return (Array.isArray(windows) ? windows : [])
    .filter(
      (window) => window &&
        isFiniteNumber(Number(window.start)) &&
        isFiniteNumber(Number(window.end)) &&
        Number(window.start) <= position &&
        Number(window.end) >= position &&
        Math.abs((Number(window.end) - Number(window.start)) - 100000) <= 1
    )
    .map((window) => ({
      ...window,
      width: Number(window.end) - Number(window.start),
      startNumber: Number(window.start),
    }))
    .sort((left, right) => {
      if (right.width !== left.width) return right.width - left.width;
      return left.startNumber - right.startNumber;
    })[0] || null;
}

function checkTileResult(result, label) {
  if (!result || !Array.isArray(result.positions)) {
    throw new Error(label + ": tile query returned no positions array");
  }
  if (result.positions.length === 0) {
    throw new Error(label + ": tile query returned no positions");
  }
  if (!result.values || result.values.length !== result.positions.length * result.positions.length) {
    throw new Error(label + ": tile values do not match positions");
  }
  if (typeof result.note !== "string" || !result.note.startsWith("Embedded lite ")) {
    throw new Error(label + ": tile query did not use the embedded lite preview");
  }
}

(async () => {
  const data = await WapData.load();
  if (!data.lite || typeof data.lite !== "object") {
    throw new Error("loaded metadata has no lite object");
  }
  if (!data.lite.chromosomes || typeof data.lite.chromosomes !== "object") {
    throw new Error("lite object has no chromosomes");
  }
  if (!data.density || typeof data.density !== "object") {
    throw new Error("loaded metadata has no density object");
  }

  let leadPointMatches = 0;
  let ldQueries = 0;
  let burdenQueries = 0;
  let previewWindows = 0;
  let previewQueries = 0;
  let liteFamilies = 0;

  for (const family of data.families) {
    const points = await WapData.points(family);
    if (points.genes.length !== family.count) {
      throw new Error(
        family.trait + "/" + family.mask + "/" + family.method +
        ": point count does not match the family count"
      );
    }
    const leadIndex = points.genes.findIndex(
      (gene, index) =>
        String(gene) === String(family.lead) &&
        Number(points.positions[index]) === Number(family.leadPosition)
    );
    if (leadIndex < 0) {
      throw new Error(
        family.trait + "/" + family.mask + "/" + family.method +
        ": family lead is not one of the returned points"
      );
    }
    leadPointMatches += 1;

    const info = data.lite.chromosomes[family.leadChrom];
    if (!info) {
      throw new Error("lite has no chromosome " + family.leadChrom);
    }
    const ldWindows = Array.isArray(info.ld) ? info.ld : [];
    const burdenWindows =
      (((info.burden || {})[family.mask] || {})[String(family.n)]) || [];
    const selected = uiWindow([...ldWindows, ...burdenWindows], Number(family.leadPosition));
    if (!selected) {
      throw new Error(
        family.trait + "/" + family.mask + "/" + family.method +
        ": no UI 100 kb window covers the family lead"
      );
    }
    liteFamilies += 1;
    if (selected.preview) previewWindows += 1;

    const ldWindow = uiWindow(ldWindows, Number(family.leadPosition));
    if (!ldWindow) {
      throw new Error(
        family.trait + "/" + family.mask + "/" + family.method +
        ": no lite LD window covers the family lead"
      );
    }
    const burdenWindow = uiWindow(burdenWindows, Number(family.leadPosition));
    if (!burdenWindow) {
      throw new Error(
        family.trait + "/" + family.mask + "/" + family.method +
        ": no lite burden window covers the family lead"
      );
    }

    const ldResult = await WapTiles.query({
      chrom: family.leadChrom,
      start: Number(ldWindow.start),
      end: Number(ldWindow.end),
      kind: "ld",
      width: 80,
      lite: data.lite,
    });
    checkTileResult(
      ldResult,
      family.trait + "/" + family.mask + "/" + family.method + " LD"
    );
    if (ldWindow.preview) {
      if (ldResult.resolution !== 1000 || !ldResult.note.includes("1 kb preview")) {
        throw new Error(
          family.trait + "/" + family.mask + "/" + family.method +
          ": 1 kb preview window was not served as a preview"
        );
      }
      previewQueries += 1;
    }
    ldQueries += 1;

    for (const kind of ["r", "r2"]) {
      const burdenResult = await WapTiles.query({
        chrom: family.leadChrom,
        start: Number(burdenWindow.start),
        end: Number(burdenWindow.end),
        kind,
        mask: family.mask,
        n: family.n,
        width: 80,
        lite: data.lite,
      });
      checkTileResult(
        burdenResult,
        family.trait + "/" + family.mask + "/" + family.method + " " + kind
      );
      burdenQueries += 1;
    }
  }

  const densityChromosomes = Object.keys(data.density);
  let densityRows = 0;
  for (const chrom of densityChromosomes) {
    const rows = data.density[chrom];
    if (!Array.isArray(rows)) {
      throw new Error("density is not an array for " + chrom);
    }
    for (const row of rows) {
      if (!Array.isArray(row) || row.length < 4) {
        throw new Error("density row is malformed for " + chrom);
      }
      if (!isInteger(Number(row[0])) || !isInteger(Number(row[1]))) {
        throw new Error("density coordinates are not integers for " + chrom);
      }
      if (!isInteger(Number(row[2])) || Number(row[2]) < 0) {
        throw new Error("density counts are invalid for " + chrom);
      }
      if (row[3] !== null) {
        const mean = Number(row[3]);
        if (!isFiniteNumber(mean) || mean < 0 || mean > 1) {
          throw new Error("density mean is invalid for " + chrom);
        }
      }
      densityRows += 1;
    }
  }

  process.stdout.write(
    JSON.stringify({
      families: data.families.length,
      liteFamilies,
      leadPointMatches,
      ldQueries,
      burdenQueries,
      previewWindows,
      previewQueries,
      densityChromosomes: densityChromosomes.length,
      densityRows,
      liteChromosomes: Object.keys(data.lite.chromosomes).length,
    })
  );
})().catch((error) => {
  process.stderr.write(String(error && error.stack ? error.stack : error) + "\n");
  process.exit(1);
});
