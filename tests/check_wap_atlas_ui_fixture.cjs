"use strict";

// Deterministic, small stand-ins for the manifest and tile reader.
const MASKS = ["plof", "protein"];
const METHODS = ["burden", "skat"];
const TRAITS = [];
for (const base of ["PH_M_cm_mean", "PH_M_cm_std", "PH_M_cm_max", "PH_M_cm_min", "PH_D_cm_mean", "PH_D_cm_std", "PH_D_cm_max"]) {
  TRAITS.push(base);
  for (const suffix of ["_a", "_b"]) TRAITS.push(base + suffix);
}
const CHROMS = [];
for (let i = 1; i <= 7; i += 1) {
  for (const sub of ["A", "B", "D"]) {
    CHROMS.push({ chrom: `chr${i}${sub}`, length: 520000000 + i * 10000000 });
  }
}

function makeGenes() {
  const genes = {};
  const rows = [];
  for (const { chrom } of CHROMS) {
    genes[chrom] = [];
    const short = chrom.slice(3);
    for (let k = 1; k <= 4; k += 1) {
      const start = 50000000 + (k - 1) * 100000000;
      const id = `${short}.G${k}`;
      const strand = k % 2 ? "+" : "-";
      genes[chrom].push([id, start, start + 200000, strand]);
      rows.push({ id, chrom, start, end: start + 200000, strand });
    }
  }
  return { genes, rows };
}

function makeData() {
  const { genes, rows } = makeGenes();
  const defaultLead = rows.find(row => row.id === "2D.G3");
  const allBefore = [];
  const allAfter = [];
  rows.forEach((row, index) => {
    allBefore.push(1 + ((index * 17) % 90) / 10);
    allAfter.push(1 + ((index * 11) % 70) / 10);
  });
  allBefore[rows.indexOf(defaultLead)] += 10;
  allAfter[rows.indexOf(defaultLead)] += 6;
  const density = {};
  for (const { chrom, length } of CHROMS) {
    density[chrom] = [
      [1, Math.floor(length / 2), 60, 0.18],
      [Math.floor(length / 2) + 1, length, 30, null],
    ];
  }
  const families = [];
  let familyCounter = 0;
  for (const mask of MASKS) {
    for (const method of METHODS) {
      for (const trait of TRAITS) {
        const isDefault = mask === "protein" && method === "skat" && trait === "PH_M_cm_mean";
        const lead = isDefault ? defaultLead : rows[(familyCounter * 5 + 3) % rows.length];
        families.push({
          trait, mask, method, n: 1981, count: rows.length,
          lambdaBefore: 1 + (familyCounter * 7) / 1000,
          lambdaAfter: 1 + (familyCounter * 3) / 1000 + (isDefault ? 0.02 : 0),
          hitsBefore: familyCounter % 5, hitsAfter: familyCounter % 7,
          threshold: 0.05 / rows.length,
          lead: lead.id, leadChrom: lead.chrom, leadPosition: lead.start,
        });
        familyCounter += 1;
      }
    }
  }
  const lite = {
    format: "wap-atlas-tiles-lite", version: 1,
    chromosomes: {
      chr2D: {
        ld: [{
          start: 249950000, end: 250049999, resolution: 0,
          positions: [249960000, 250000000, 250040000],
          values: [254, 101, 20, 254, 60, 254],
        }],
        burden: {
          protein: { "1981": [{
            start: 249950000, end: 250049999, positions: [249960000, 250000000, 250040000],
            genes: ["2D.G2", "2D.G3", "2D.G4"], values: [127, 90, 40, 127, 0, 127],
          }] },
        },
      },
    },
  };
  return {
    version: "lite", chroms: CHROMS, traits: TRAITS, genes, density, families, lite,
    pointsFor(family) {
      const positions = Float64Array.from(rows.map(row => row.start));
      const before = Float64Array.from(allBefore);
      const after = Float64Array.from(allAfter);
      const leadIndex = rows.findIndex(row => row.id === family.lead);
      const bump = family.mask === "protein" ? 4 : 2;
      if (leadIndex >= 0) {
        before[leadIndex] += bump + (familyIndex(family) % 3);
        after[leadIndex] += bump / 2 + (familyIndex(family) % 2);
      }
      return {
        genes: rows.map(row => row.id), chroms: rows.map(row => row.chrom),
        positions, before, after,
      };
    },
  };
}

function familyIndex(family) {
  return Number(family.lambdaBefore ? Math.round((family.lambdaBefore - 1) * 1000 / 7) : 0);
}

function makeTiles(data) {
  const state = { attached: 0, files: [], queries: [] };
  return {
    state,
    attach(files) {
      state.files = Array.from(files || []);
      state.attached = state.files.length;
      return state.attached;
    },
    async query(options) {
      state.queries.push({ ...options });
      const start = Number(options.start);
      const end = Number(options.end);
      const positions = [start, Math.round((start + end) / 2), end];
      const values = new Float32Array([
        1, 0.4, Number.NaN,
        Number.NaN, 1, 0.7,
        Number.NaN, Number.NaN, 1,
      ]);
      return {
        positions, genes: options.kind === "ld" ? null : ["2D.G3", "2D.G3", "2D.G4"],
        values, resolution: 0, note: `Mock ${options.kind} ${options.chrom}`,
      };
    },
  };
}

module.exports = { MASKS, METHODS, TRAITS, CHROMS, makeData, makeTiles };
