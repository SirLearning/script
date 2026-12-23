#!/usr/bin/env node
"use strict";

/*
 * Loader probe for tests/test_wap_atlas_data.py.
 * Usage: node tests/test_wap_atlas_data_loader.cjs INLINE_JS [--dump-points] [--load-only]
 */

const fs = require("fs");
const vm = require("vm");

const input = process.argv[2];
if (!input) {
  console.error("missing inline JS path");
  process.exit(2);
}
const dumpPoints = process.argv.includes("--dump-points");
const loadOnly = process.argv.includes("--load-only");

globalThis.window = globalThis;
vm.runInThisContext(fs.readFileSync(input, "utf8"), { filename: input });
const WapData = globalThis.WapData;
if (!WapData) {
  throw new Error("window.WapData was not installed");
}

(async () => {
  const data = await WapData.load();
  const dataAgain = await WapData.load();
  if (dataAgain !== data) {
    throw new Error("load() did not return the cached metadata object");
  }
  if (Object.prototype.hasOwnProperty.call(data, "chunks")) {
    throw new Error("load() leaked the encoded chunk map");
  }
  if (Object.prototype.hasOwnProperty.call(data, "loci")) {
    throw new Error("load() leaked the encoded locus tables");
  }
  const result = {
    version: data.version,
    traits: data.traits,
    chromCount: data.chroms.length,
    geneCount: Object.values(data.genes).reduce((count, rows) => count + rows.length, 0),
    familyCount: data.families.length,
    loadOnly,
    families: [],
  };
  if (!loadOnly) {
    let pointCount = 0;
    for (const family of data.families) {
      const points = await WapData.points(family);
      const pointsAgain = await WapData.points(family);
      if (pointsAgain !== points) {
        throw new Error("points() did not return the cached series object");
      }
      const count = points.genes.length;
      if (count !== family.count) {
        throw new Error("family " + family.trait + "/" + family.mask + "/" + family.method +
          " returned " + count + " points; family.count is " + family.count);
      }
      if (
        points.chroms.length !== count ||
        points.positions.length !== count ||
        points.before.length !== count ||
        points.after.length !== count
      ) {
        throw new Error("point arrays are not parallel for " + family.trait + "/" + family.mask + "/" + family.method);
      }
      for (let i = 0; i < count; i += 1) {
        if (typeof points.genes[i] !== "string" || typeof points.chroms[i] !== "string") {
          throw new Error("non-string gene or chromosome label");
        }
        if (typeof points.positions[i] !== "number" || !Number.isFinite(points.positions[i])) {
          throw new Error("non-numeric position");
        }
        if (
          typeof points.before[i] !== "number" || !Number.isFinite(points.before[i]) ||
          typeof points.after[i] !== "number" || !Number.isFinite(points.after[i]) ||
          points.before[i] < 0 || points.after[i] < 0
        ) {
          throw new Error("invalid -log10(p) value");
        }
      }
      pointCount += count;
      const row = {
        trait: family.trait,
        mask: family.mask,
        method: family.method,
        count,
        lead: family.lead,
        leadChrom: family.leadChrom,
        leadPosition: family.leadPosition,
      };
      if (dumpPoints) {
        row.genes = Array.from(points.genes);
        row.chroms = Array.from(points.chroms);
        row.positions = Array.from(points.positions);
        row.before = Array.from(points.before);
        row.after = Array.from(points.after);
      }
      result.families.push(row);
    }
    result.pointCount = pointCount;
  }
  process.stdout.write(JSON.stringify(result) + "\n");
})().catch((error) => {
  console.error(error && error.stack ? error.stack : String(error));
  process.exit(1);
});
