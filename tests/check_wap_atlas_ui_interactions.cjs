#!/usr/bin/env node
"use strict";

const assert = require("node:assert/strict");
const { bootAtlas } = require("./check_wap_atlas_ui_harness.cjs");
const fixture = require("./check_wap_atlas_ui_fixture.cjs");

const tests = [];
function test(name, fn) { tests.push({ name, fn }); }
const MASK_LABEL = { plof: "LoF", protein: "Protein-altering" };
const METHOD_LABEL = { burden: "Burden", skat: "SKAT" };
const label = (family) => `${family.trait} · ${MASK_LABEL[family.mask]} · ${METHOD_LABEL[family.method]}`;
function familyOf(data, trait, mask, method) {
  return data.families.find((family) => family.trait === trait && family.mask === mask && family.method === method);
}
const RHT_B = "TraesCS4B02G043100";
const RHT_D = "TraesCS4D02G040400";
const CLONE_COLOR = "#008b8b";
function rhtCloneData() {
  const data = fixture.makeData();
  data.genes.chr4B.push([RHT_B, 300000000, 300002000, "+"]);
  data.genes.chr4D.push([RHT_D, 300000000, 300002000, "-"]);
  return data;
}
function rhtCloneIndex() {
  const ids = [RHT_B, RHT_D];
  const wap = {
    gene: "WAP-only label", phenotype: "Plant height", source: "WAP",
    trait: "plant_height", match: "text_match", doi: "10.1101/2020.01.01.123456",
    sheet: "WAP clones", row: "18", ids,
  };
  const architecture = {
    gene: "Rht-B1, Rht-D1", phenotype: "Plant height", source: "Architecture",
    category: "Height and internode", relevance: "direct phenotype",
    evidence: "Functional validation in planta", doi: "10.1000/architecture",
    sheet: "S2:Architecture", row: "18", ids,
    caution: "Original mapping uncertain",
  };
  const wapOnly = {
    gene: "WAP-only G2", phenotype: "Plant height", source: "WAP",
    trait: "plant_height", match: "text_match", doi: "10.1101/2020.01.01.654321",
    sheet: "WAP clones", row: "19", ids: ["2D.G2"],
  };
  return {
    [RHT_B]: [wap, architecture],
    [RHT_D]: [wap, architecture],
    "2D.G2": [wapOnly],
  };
}
function architecturePointIndex() {
  const ids = ["2D.G2"];
  const wap = {
    gene: "WAP-only G2", phenotype: "Plant height", source: "WAP",
    trait: "plant_height", match: "text_match", doi: "10.1101/2020.01.01.654321",
    sheet: "WAP clones", row: "19", ids,
  };
  const architecture = {
    gene: "TaARCH-G2", phenotype: "Tall <script>alert(1)</script>", source: "Architecture",
    trait: "", match: "",
    category: "<img src=x onerror=alert(2)>",
    relevance: "indirect candidates",
    evidence: "<b>Evidence</b>",
    doi: "10.0000/<script>alert(3)</script>",
    sheet: "S2:<b>sheet</b>", row: "7", ids,
    caution: "<i>Caveat</i> <img src=x onerror=alert(4)>",
  };
  const secondArchitecture = {
    gene: "TaARCH-G2b", phenotype: "Dwarf <b>maize</b>", source: "Architecture",
    trait: "", match: "",
    category: "Stature",
    relevance: "direct candidates",
    evidence: "<i>Degron</i>",
    doi: "10.0000/second",
    sheet: "S2:second", row: "8", ids,
    caution: "",
  };
  const wapOnly = {
    gene: "WAP-only G3", phenotype: "Plant height", source: "WAP",
    trait: "plant_height", match: "text_match", doi: "10.1101/2020.01.01.987654",
    sheet: "WAP clones", row: "21", ids: ["2D.G3"],
  };
  return { "2D.G2": [wap, architecture, secondArchitecture], "2D.G3": [wapOnly] };
}
const ANCHOR_A = "TraesCS5A02G999900";
const ANCHOR_B = "TraesCS5A02G999800";
const ANCHOR_BAD = "TraesCS5A02G999700";
function allTraitsRecord(overrides) {
  return {
    source: "AllTraits",
    gene: "Rht-B1, Rht-D1",
    mapped_name: "Rht-B1",
    category: "Morphology and domestication",
    phenotype: "Plant height",
    evidence: "in_planta",
    validated_in: "Wheat",
    doi: "10.1038/22307",
    sheet: "S1:Func. Val._In-planta",
    row: "18",
    location_status: "literature_model",
    model_confidence: "HC",
    chrom: "chr4B",
    start: 300000000,
    end: 300002000,
    strand: "+",
    caution: "",
    ...overrides,
  };
}
function allTraitsCloneIndex() {
  const anchors = {
    [ANCHOR_A]: [allTraitsRecord({
      gene: "TaAnchorA, TaAnchorB", mapped_name: "TaAnchorA",
      category: "Reproduction and phenology", phenotype: "Flowering time",
      evidence: "no_functional_validation", validated_in: "", doi: "10.1000/anchor-a",
      row: "100", location_status: "symbol_candidate", model_confidence: "LC",
      chrom: "chr5A", start: 300000000, end: 300002000, strand: "+",
      caution: "Tentative placement from a literature model",
    })],
    [ANCHOR_B]: [allTraitsRecord({
      gene: "TaAnchorA, TaAnchorB", mapped_name: "TaAnchorB",
      category: "Reproduction and phenology", phenotype: "Flowering time",
      evidence: "in_vivo_or_in_vitro", validated_in: "Arabidopsis", doi: "10.1000/anchor-b",
      row: "101", location_status: "symbol_hint_unverified", model_confidence: "LC",
      chrom: "chr5A", start: 300020000, end: 300022000, strand: "-",
      caution: "Symbol hint only",
    })],
    [ANCHOR_BAD]: [allTraitsRecord({
      gene: "BadAnchor", mapped_name: "BadAnchor", chrom: "chr5A",
      start: 1, end: 999999999, doi: "10.1000/anchor-bad",
    })],
  };
  return {
    [RHT_B]: [allTraitsRecord({ chrom: "chr4B" })],
    [RHT_D]: [allTraitsRecord({ chrom: "chr4D", mapped_name: "Rht-D1", strand: "-" })],
    "2D.G2": [allTraitsRecord({
      gene: "AllTraits G2", mapped_name: "AllTraits G2", category: "Yield", phenotype: "Grain yield",
      doi: "10.1000/alltraits-g2", chrom: "chr2D", start: 250000000, end: 250002000,
    })],
    ...anchors,
  };
}
function chooserClickTarget(geneId) {
  const target = { dataset: { geneId } };
  target.closest = (selector) => selector === "[data-gene-id]" ? target : null;
  return target;
}
function textLabels(h) {
  return h.ops("genes").filter((call) => call.name === "fillText").map((call) => String(call.args[0]));
}
function filledMarkerShapes(calls, color) {
  const shapes = [];
  let path = [];
  for (let callIndex = 0; callIndex < calls.length; callIndex += 1) {
    const call = calls[callIndex];
    if (call.name === "beginPath") path = [];
    else path.push(call);
    if (call.name !== "fill" || String(call.fillStyle).toLowerCase() !== String(color).toLowerCase()) continue;
    const arc = path.find((item) => item.name === "arc");
    if (arc) {
      shapes.push({
        shape: "circle", x: Number(arc.args[0]), y: Number(arc.args[1]),
        radius: Number(arc.args[2]), index: callIndex,
      });
    } else {
      const vertices = path.filter((item) => item.name === "moveTo" || item.name === "lineTo");
      if (vertices.length) {
        const xs = vertices.map((item) => Number(item.args[0]));
        const ys = vertices.map((item) => Number(item.args[1]));
        const xSpan = Math.max(...xs) - Math.min(...xs);
        const ySpan = Math.max(...ys) - Math.min(...ys);
        shapes.push({
          shape: "diamond",
          x: (Math.min(...xs) + Math.max(...xs)) / 2,
          y: (Math.min(...ys) + Math.max(...ys)) / 2,
          radius: (xSpan + ySpan) / 4,
          index: callIndex,
        });
      }
    }
    path = [];
  }
  return shapes;
}
function assertCloneHaloesMatch(calls, label, ring = null) {
  const colored = filledMarkerShapes(calls, CLONE_COLOR);
  const halos = filledMarkerShapes(calls, "#ffffff");
  assert.equal(halos.length, colored.length, `${label} has one white halo per colored clone marker`);
  for (const marker of colored) {
    const halo = halos.find((candidate) => candidate.shape === marker.shape
      && Math.abs(candidate.x - marker.x) < 1e-6 && Math.abs(candidate.y - marker.y) < 1e-6);
    assert(halo, `${label} white halo is centered on its ${marker.shape} clone marker`);
    if (ring != null) {
      assert.ok(Math.abs(halo.radius - marker.radius - ring) < 0.01,
        `${label} white halo extends ${ring}px beyond its ${marker.shape} clone marker`);
    }
  }
}
function cloneMarkerShapes(h) {
  return filledMarkerShapes(h.ops("manhattan"), CLONE_COLOR);
}
function cloneShapeCounts(h) {
  const counts = { circle: 0, diamond: 0 };
  for (const shape of cloneMarkerShapes(h)) counts[shape.shape] += 1;
  return counts;
}
function firstRowIndex(h) {
  const match = /<tr data-family="(\d+)"/.exec(h.get("analysisRows").innerHTML);
  return match ? Number(match[1]) : null;
}
// Mirrors the ascending resolution candidate order WapTiles uses for its .ld files.
const LD_LAYERS = [
  { tag: "0", maxDistance: 100000 },
  { tag: "1000", maxDistance: 100000 },
  { tag: "5000", maxDistance: 1000000 },
  { tag: "50000", maxDistance: 10000000 },
  { tag: "100000", maxDistance: 100000000 },
];
function expectedLdLayer(span) {
  const ordered = LD_LAYERS.slice().sort((a, b) => Number(a.tag) - Number(b.tag));
  const layer = ordered.find((entry) => entry.maxDistance >= span) || ordered[ordered.length - 1];
  return `${layer.tag}.ld`;
}
function burdenOnlyAtlasData() {
  const data = fixture.makeData();
  const lengthByChrom = new Map(data.chroms.map((item) => [item.chrom, item.length]));
  for (const info of Object.values(data.lite.chromosomes)) info.ld = [];
  for (const family of data.families) {
    const position = Number(family.leadPosition);
    const info = data.lite.chromosomes[family.leadChrom]
      || (data.lite.chromosomes[family.leadChrom] = { ld: [], burden: {} });
    info.ld = [];
    info.burden = info.burden || {};
    info.burden[family.mask] = info.burden[family.mask] || {};
    const key = String(family.n);
    const list = info.burden[family.mask][key] || (info.burden[family.mask][key] = []);
    if (list.some((window) => Number(window.start) <= position && Number(window.end) >= position)) continue;
    const length = lengthByChrom.get(family.leadChrom) || position + 100000;
    const start = Math.max(1, Math.min(position - 50000, length - 100000));
    list.push({
      start, end: Math.min(length, start + 100000),
      positions: [position], genes: [family.lead], values: [127],
    });
  }
  return data;
}
function manhattanCoordinate(h, family, targetId, chrom) {
  const points = h.data.pointsFor(family);
  const length = h.data.chroms.find((item) => item.chrom === chrom).length;
  const target = points.genes.indexOf(targetId);
  assert(target >= 0, `point ${targetId}`);
  let max = 0;
  for (let i = 0; i < points.genes.length; i += 1) {
    if (points.chroms[i] !== chrom) continue;
    max = Math.max(max, Number(points.before[i]), Number(points.after[i]));
  }
  const threshold = -Math.log10(family.threshold);
  const yMax = Math.max(1, max * 1.05, threshold * 1.06);
  return {
    x: 56 + (Number(points.positions[target]) - 1) / (length - 1) * 828,
    y: 260 - Number(points.after[target]) / yMax * 246,
  };
}
function manhattanHitFixture() {
  const data = fixture.makeData();
  const base = data.pointsFor;
  data.pointsFor = function (family) {
    const points = base.call(this, family);
    const split = points.genes.indexOf("2D.G2");
    if (split >= 0) { points.before[split] = 14; points.after[split] = 0.2; }
    const tied = points.genes.indexOf("2D.G4");
    if (tied >= 0) { points.before[tied] = 0.15; points.after[tied] = 0.15; }
    return points;
  };
  const shortGene = (data.genes["chr2D"] || []).find((row) => row[0] === "2D.G2");
  if (shortGene) shortGene[2] = shortGene[1] + 1;
  return data;
}
function manhattanModelValues(points, model) {
  if (model === "before") return [points.before];
  if (model === "after") return [points.after];
  return [points.before, points.after];
}
function genomeManhattanX(data, chrom, position) {
  const width = 828;
  const gap = Math.max(4, Math.min(14, width * 0.008));
  const total = data.chroms.reduce((sum, item) => sum + Number(item.length), 0) || 1;
  const usable = Math.max(10, width - gap * Math.max(0, data.chroms.length - 1));
  let x = 56;
  for (const item of data.chroms) {
    const segment = usable * Number(item.length) / total;
    if (item.chrom === chrom) {
      return x + Math.max(0, Math.min(1, Number(position) / Math.max(1, Number(item.length)))) * segment;
    }
    x += segment + gap;
  }
  return Number.NaN;
}
function manhattanValueCoordinate(h, family, targetId, value, options) {
  const opts = options || {};
  const points = h.data.pointsFor(family);
  const target = points.genes.indexOf(targetId);
  assert(target >= 0, `point ${targetId}`);
  const chrom = opts.genome ? null : (points.chroms[target] || String(family.leadChrom));
  const values = manhattanModelValues(points, opts.model || "both");
  let max = 0;
  for (let i = 0; i < points.genes.length; i += 1) {
    if (!opts.genome && points.chroms[i] !== chrom) continue;
    for (const seriesValues of values) {
      const candidate = Number(seriesValues[i]);
      if (Number.isFinite(candidate)) max = Math.max(max, candidate);
    }
  }
  const threshold = -Math.log10(family.threshold);
  const yMax = Math.max(1, max * 1.05, threshold * 1.06);
  let x;
  if (opts.genome) {
    x = genomeManhattanX(h.data, points.chroms[target], points.positions[target]);
  } else {
    const length = h.data.chroms.find((item) => item.chrom === chrom).length;
    x = 56 + (Number(points.positions[target]) - 1) / (length - 1) * 828;
  }
  return { x, y: 260 - Number(value) / yMax * 246, yMax };
}
function labelCalls(ops, label) {
  return ops.filter((call) => call.name === "fillText" && String(call.args[0]) === label);
}
function modelRingCalls(ops, color, x, y) {
  return ops.filter((call) => call.name === "arc"
    && call.args[2] >= 2.5
    && String(call.strokeStyle).toLowerCase() === color
    && Math.abs(call.args[0] - x) < 1e-6
    && (y == null || Math.abs(call.args[1] - y) < 1e-6));
}
function assertTwoModelRings(ops, x, beforeY, afterY, label) {
  assert(modelRingCalls(ops, "#2868a8", x, beforeY).length >= 1, `${label} draws its Before ring`);
  assert(modelRingCalls(ops, "#ad371f", x, afterY).length >= 1, `${label} draws its After ring`);
  assert.equal(labelCalls(ops, label).length, 1, `${label} is labelled once`);
}
function assertTwoModelRingsAtX(ops, x, label) {
  assert(modelRingCalls(ops, "#2868a8", x).length >= 1, `${label} draws its Before ring`);
  assert(modelRingCalls(ops, "#ad371f", x).length >= 1, `${label} draws its After ring`);
  assert.equal(labelCalls(ops, label).length, 1, `${label} is labelled once`);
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
function lambdaCoordinate(h, target) {
  const axis = lambdaAxis(h.data.families);
  return {
    x: 48 + Number(target.lambdaBefore) / axis.max * 300,
    y: 319 - Number(target.lambdaAfter) / axis.max * 300,
  };
}
function regionalManhattanCoordinate(fixture, targetId) {
  const family = fixture.data.families[0];
  const points = fixture.data.pointsFor(family);
  let max = 0;
  for (let i = 0; i < points.before.length; i += 1) max = Math.max(max, Number(points.before[i]), Number(points.after[i]));
  const threshold = -Math.log10(family.threshold);
  const yMax = Math.max(1, max * 1.05, threshold * 1.06);
  const index = points.genes.indexOf(targetId);
  return {
    x: 56 + (Number(points.positions[index]) - fixture.viewStart) / (fixture.viewEnd - fixture.viewStart) * 828,
    y: 260 - Number(points.after[index]) / yMax * 246,
  };
}
function geneLabels(h) {
  return h.ops("genes").filter((call) => call.name === "fillText" && /^GENE_[A-H]$/.test(String(call.args[0])))
    .map((call) => String(call.args[0]));
}
function assertFamily(h, family) {
  assert.equal(h.get("traitSelect").value, family.trait);
  assert.equal(h.get("maskSelect").value, family.mask);
  assert.equal(h.get("testSelect").value, family.method);
  assert(h.get("manMeta").textContent.startsWith(label(family)),
    `manMeta for ${label(family)} (got ${h.get("manMeta").textContent})`);
}
function cellFills(h) {
  return h.ops("heatmap").filter((call) => call.name === "fillRect" && /^rgb\(/.test(String(call.fillStyle)));
}
function pairHoverPoint(query, positions, i, j) {
  const xFor = (position) => 56 + (position - query.start) / (query.end - query.start) * 828;
  const x0 = xFor(positions[i]), x1 = xFor(positions[j]);
  return { x: (x0 + x1) / 2, y: 25 + (x1 - x0) / 828 * 289 };
}
function markerPath(ops, color) {
  const fillIndex = ops.findIndex((call) => call.name === "fill" && call.fillStyle === color);
  assert(fillIndex >= 0, `main marker fill ${color}`);
  let start = fillIndex - 1;
  while (start >= 0 && ops[start].name !== "beginPath") start -= 1;
  assert(start >= 0, `main marker path start before ${color} fill`);
  return ops.slice(start + 1, fillIndex);
}
function denseManhattanFixture() {
  const CHROM = "chr1A", LENGTH = 520000000;
  const ids = [], positions = [], before = [], after = [];
  const add = (id, position, value) => {
    ids.push(id); positions.push(position); before.push(value); after.push(value);
  };
  add("CLUSTER_LEAD", 199900000, 10.0);
  for (let k = 1; k <= 298; k += 1) {
    add(`DUP_${k}`, [199900000, 200000000, 200100000][k % 3], 10.0 + (k % 2) * 0.1);
  }
  add("CLUSTER_PEAK", 200100000, 10.2);
  add("ANCHOR", 400000000, 100);
  const family = {
    trait: "DENSE", mask: "protein", method: "skat", n: 1981, count: positions.length,
    lambdaBefore: 1.01, lambdaAfter: 1.02, hitsBefore: 1, hitsAfter: 2,
    threshold: 0.05 / positions.length, lead: "CLUSTER_LEAD", leadChrom: CHROM, leadPosition: 199900000,
  };
  const points = {
    genes: ids, chroms: positions.map(() => CHROM),
    positions: Float64Array.from(positions), before: Float64Array.from(before), after: Float64Array.from(after),
  };
  const data = {
    version: "lite", chroms: [{ chrom: CHROM, length: LENGTH }], traits: ["DENSE"],
    genes: { [CHROM]: [
      ["CLUSTER_LEAD", 199900000, 199901000, "+"],
      ["ANCHOR", 400000000, 400001000, "+"],
    ] },
    density: { [CHROM]: [[1, LENGTH, positions.length, null]] },
    families: [family], lite: { format: "wap-atlas-tiles-lite", version: 1, chromosomes: {} },
    pointsFor() { return points; },
  };
  return { data, points, chrom: CHROM, length: LENGTH };
}
function geneWindowFixture() {
  const CHROM = "chr1A", LENGTH = 1000000;
  const specs = [
    ["GENE_A", 360000, 395000, "+"],
    ["GENE_B", 400000, 401000, "+"],
    ["GENE_C", 410000, 411000, "-"],
    ["GENE_D", 420000, 421000, "+"],
    ["GENE_E", 430000, 431000, "-"],
    ["GENE_F", 450000, 451000, "+"],
    ["GENE_G", 460000, 461000, "-"],
    ["GENE_H", 475000, 476000, "+"],
  ];
  const ids = specs.map((row) => row[0]);
  const positions = specs.map((row) => row[1]);
  const family = {
    trait: "GENE", mask: "protein", method: "skat", n: 100, count: ids.length,
    lambdaBefore: 1.01, lambdaAfter: 1.03, hitsBefore: 0, hitsAfter: 0,
    threshold: 0.05 / ids.length, lead: "GENE_E", leadChrom: CHROM, leadPosition: 430000,
  };
  const points = {
    genes: ids, chroms: positions.map(() => CHROM),
    positions: Float64Array.from(positions), before: Float64Array.from(positions.map(() => 2)),
    after: Float64Array.from(positions.map(() => 1)),
  };
  const data = {
    version: "lite", chroms: [{ chrom: CHROM, length: LENGTH }], traits: ["GENE"],
    genes: { [CHROM]: specs }, density: { [CHROM]: [[1, LENGTH, ids.length, null]] },
    families: [family], lite: { format: "wap-atlas-tiles-lite", version: 1, chromosomes: {} },
    pointsFor() { return points; },
  };
  return { data, specs, chrom: CHROM, length: LENGTH, viewStart: 380000, viewEnd: 480000 };
}

function wideGeneFixture() {
  const CHROM = "chr1D", LENGTH = 495000000;
  const specs = [];
  for (let group = 0; group < 15; group += 1) {
    for (let member = 0; member < 4; member += 1) {
      const index = group * 4 + member;
      const start = 5000000 + group * 31000000 + member * 1000000;
      specs.push([
        `WIDE_${String(index + 1).padStart(2, "0")}`, start, start + 6000000,
        index % 2 ? "-" : "+",
      ]);
    }
  }
  const ids = specs.map((row) => row[0]);
  const family = {
    trait: "WIDE", mask: "protein", method: "skat", n: 120, count: ids.length,
    lambdaBefore: 1.01, lambdaAfter: 1.02, hitsBefore: 0, hitsAfter: 0,
    threshold: 0.05 / ids.length, lead: specs[29][0], leadChrom: CHROM, leadPosition: specs[29][1],
  };
  const points = {
    genes: ids, chroms: ids.map(() => CHROM), positions: Float64Array.from(specs.map((row) => row[1])),
    before: Float64Array.from(specs.map(() => 2)), after: Float64Array.from(specs.map(() => 1)),
  };
  const means = [0.1, 0.2, null, 0.4, 0.5, 0.6, 0.7, null, 0.9, 0.8];
  const density = specs.length ? means.map((mean, index) => {
    const start = Math.floor(index * LENGTH / 10) + 1;
    const end = Math.floor((index + 1) * LENGTH / 10);
    return [start, end, mean == null ? 0 : 100, mean];
  }) : [];
  const data = {
    version: "lite", chroms: [{ chrom: CHROM, length: LENGTH }], traits: ["WIDE"],
    genes: { [CHROM]: specs }, density: { [CHROM]: density }, families: [family],
    lite: {
      format: "wap-atlas-tiles-lite", version: 1,
      chromosomes: { [CHROM]: { ld: [{ start: 5000000, end: 5100000 }] } },
    },
    pointsFor() { return points; },
  };
  return { data, specs, chrom: CHROM, length: LENGTH };
}

test("top row aligns Manhattan left and QQ right with the same height and a global QQ axis", async () => {
  const h = await bootAtlas();
  assert.equal(h.error, null, h.error && h.error.stack);
  const html = h.html;
  assert.match(html, /#manhattan,#qq\{height:290px\}/);
  assert.match(html, /grid-template-columns:minmax\(0,3fr\) minmax\(0,1fr\)/);
  assert.match(html, /#panelA,#panelB\{border-top:0;align-self:stretch\}/);
  assert.match(html, /#panelA\{grid-column:1;grid-row:1\}#panelB\{grid-column:2;grid-row:1\}/);
  assert.match(html, /#panelC\{grid-column:1;grid-row:2\}#panelDetails\{grid-column:2;grid-row:2\}/);
  assert.match(html, /#panelD\{grid-column:1;grid-row:3\}/);
  assert.match(html, /<section class="lower" aria-label="Lambda calibration and all analyses">/);
  assert.match(html, /<section class="lower"[\s\S]*?id="panelE"[\s\S]*?id="panelF"[\s\S]*?<\/section>/);
  assert.match(html, /<article class="panel topPanel" id="panelA">/);
  assert.match(html, /<article class="panel topPanel" id="panelB">/);
  assert.match(html, /function renderManhattan\(\)[\s\S]{0,600}?areaFor\(frame, 14, 30\)/);
  assert.match(html, /function renderQQ\(\)[\s\S]{0,900}?areaFor\(frame, 14, 30\)/);
  assert.match(html, /<div class="panelHead"><h2 aria-label="B QQ plot"><span class="letter">B<\/span><\/h2>/);
  assert.match(html, /<div class="panelHead"><h2 aria-label="A Gene-based Manhattan"><span class="letter">A<\/span><\/h2>/);
  assert.match(html, /<div class="qqMini">\s*<span class="miniStat" id="qqBeforeStats">/);
  assert(!/qqNStats|n genes<\/span>/.test(html), "B header carries lambda values only; gene count stays below");
  assert(!/N pairs/.test(html), "sample count is not called N pairs");
  const details = /<section class="panel" id="panelDetails">([\s\S]*?)<\/section>/.exec(html);
  assert(details, "details panel exists");
  assert.match(details[1], /detailsGene/);
  assert(!/detailsFamily|detailsSamples|detailsThreshold|detailsLambda|detailsHits|detailsCounts/.test(details[1]),
    "repeated analysis details are removed from the selected-gene panel");
  assert(!/\bAnalysis\b|\bSamples\b|Lead and threshold|matched genes|Lambda|Hits/.test(details[1]),
    "selected-gene panel keeps gene data only");
  const selectedRows = /<dl class="selected">([\s\S]*?)<\/dl>/.exec(details[1]);
  assert(selectedRows && (selectedRows[1].match(/<dt>/g) || []).length === 5,
    "selected-gene panel carries the five gene fields");
  assert.match(html, /<div class="controlGroup" role="group" aria-label="Analysis">/);
  assert.match(html, /<span class="groupLabel">Analysis<\/span>/);
  assert.match(html, /Loss of function \(LoF\)/);
  assert.match(html, /SKAT \(kernel\)/);
  assert.match(html, />Chromosome<\/button>/);
  assert.match(html, />100 Mb<\/button>/);
  assert(!/>Chr<\/button>|<label>Chr</.test(html), "control labels spell out Chromosome");
  assert(!/<option value="plof">LoF<\/option>/.test(html), "mask control spells out LoF");
  assert.match(html, /button\[aria-pressed="true"\],button\.active\{background:var\(--accent-soft\)/);
  assert.match(html, /\.topPanel \.panelHead\{height:auto;flex-wrap:wrap;overflow:visible\}/);
  assert.match(html, /\.controls \.seg\{flex-wrap:wrap;gap:2px\}/);
  assert.match(html, /id="sortGenes"/);
  assert.match(html, /function drawGeneDensity\(/);
  assert.equal(h.get("manhattan").clientHeight, h.get("qq").clientHeight);
  const labels = h.ops("qq").filter((call) => call.name === "fillText").map((call) => String(call.args[0]));
  for (const expected of ["1.5", "3", "4.5", "6", "y = x", "Expected −log10 p", "Observed −log10 p"]) {
    assert(labels.includes(expected), `QQ label ${expected} (got ${labels.join(" | ")})`);
  }
  assert(!labels.includes("60.0"), "expected QQ axis is not clamped to the largest observed value");
  assert.match(h.get("heatLegend").innerHTML, /Common LD r²/);
  assert.match(h.get("heatLegend").innerHTML, /linear-gradient/);
  assert.doesNotMatch(h.get("heatLegend").innerHTML, /Gene density|Mean LD/);
  assert.equal(h.get("panelDTitle").innerHTML, '<span class="letter">D</span>');
  assert.equal(h.get("heatmap").getAttribute("title"), "Common LD r² · WAP n=1,993");
  assert.equal(h.get("heatmap").getAttribute("aria-label"), "Common LD r² · WAP n=1,993");
  assert.equal(h.get("tileMeta").textContent, "", "D carries no duplicated overview title");
  assert.equal(h.get("heatNote").textContent, "Per-chromosome LD reader unavailable.");
  const geneCalls = h.ops("genes");
  assert(geneCalls.filter((call) => call.name === "fillRect").length >= 42, "C density histogram draws bars");
  assert(geneCalls.some((call) => call.name === "fillText" && /^2D\.G3$/.test(String(call.args[0]))), "C marks the lead");
  const heatCalls = h.ops("heatmap");
  assert.equal(heatCalls.filter((call) => call.name === "fillRect"
    && String(call.fillStyle).toLowerCase() !== "#ffffff").length, 0,
    "D does not fabricate LD cells without a per-chromosome reader");
  const heatLabels = heatCalls.filter((call) => call.name === "fillText").map((call) => String(call.args[0]));
  assert(!heatLabels.includes("Density"));
  assert(!heatLabels.includes("1.00"), "no mean-r² axis remains on the Genome overview");
  assert(!heatLabels.some((label) => /Mean LD|LD r²/.test(label)),
    "the Genome overview does not label a mean LD axis");
});

test("E is square with one linear axis scale, y=x, unit reference and contained points", async () => {
  const data = fixture.makeData();
  data.families[0].lambdaBefore = 7.1;
  data.families[1].lambdaAfter = 8.2;
  const h = await bootAtlas({ data });
  assert.equal(h.error, null, h.error && h.error.stack);
  assert.equal(h.get("lambdaScatter").clientWidth, h.get("lambdaScatter").clientHeight,
    "the calibration canvas is square");
  const axis = lambdaAxis(data.families);
  assert.equal(axis.max, 10);
  const labels = h.ops("lambdaScatter").filter((call) => call.name === "fillText").map((call) => String(call.args[0]));
  for (const expected of ["0", "2", "4", "6", "8", "10", "y = x", "λ = 1", "λ before", "λ after"]) {
    assert(labels.includes(expected), `E label ${expected} (got ${labels.join(" | ")})`);
  }
  const calls = h.ops("lambdaScatter");
  const marks = calls.filter((call) => call.name === "fill"
    && ["#2868a8", "#ad371f"].includes(String(call.fillStyle).toLowerCase()));
  assert.equal(marks.length, data.families.length, "E draws every analysis");
  const circles = calls.filter((call) => call.name === "arc"
    && String(call.fillStyle).toLowerCase() === "#2868a8"
    && Math.abs(call.args[2] - 2.2) < 0.01);
  assert.equal(circles.length, data.families.filter((family) => family.mask === "plof").length,
    "LoF analyses draw blue circles");
  for (const call of circles) {
    const [x, y, radius] = call.args;
    assert(x - radius >= 48 - 1e-6 && x + radius <= 348 + 1e-6, `E point x=${x} is contained`);
    assert(y - radius >= 19 - 1e-6 && y + radius <= 319 + 1e-6, `E point y=${y} is contained`);
  }
  const diamondVertices = calls.filter((call) => ["moveTo", "lineTo"].includes(call.name)
    && String(call.fillStyle).toLowerCase() === "#ad371f");
  assert.equal(diamondVertices.length, data.families.filter((family) => family.mask === "protein").length * 4,
    "Protein-altering analyses draw orange diamonds");
  for (const call of diamondVertices) {
    const [x, y] = call.args;
    assert(x >= 48 - 1e-6 && x <= 348 + 1e-6, `diamond point x=${x} is contained`);
    assert(y >= 19 - 1e-6 && y <= 319 + 1e-6, `diamond point y=${y} is contained`);
  }
});

test("desktop headers stay compact and single-line and stack on narrow screens", async () => {
  const h = await bootAtlas();
  assert.equal(h.error, null, h.error && h.error.stack);
  const html = h.html;
  assert.match(html, /\.topPanel \.panelHead\{height:30px;gap:6px;flex-wrap:nowrap;overflow:hidden\}/);
  assert.match(html, /\.qqMini\{display:inline-flex;align-items:baseline;gap:6px;margin-left:auto;white-space:nowrap;flex-shrink:0\}/);
  assert.match(html, /#manhattan,#qq\{height:290px\}/);
  const bHead = /<article class="panel topPanel" id="panelB">[\s\S]*?<div class="qqMini">([\s\S]*?)<\/div>/.exec(html);
  assert(bHead, "B header has a compact lambda group");
  assert.equal((bHead[1].match(/class="miniStat"/g) || []).length, 2,
    "B header has only the before/after lambda stats");
  const desktop = html.slice(html.indexOf("@media(max-width:1050px)"));
  assert.match(desktop, /\.topPanel \.panelHead\{height:auto;flex-wrap:wrap;overflow:visible\}/,
    "stacked headers release the fixed height so letters and stats cannot clip");
  const mobile = html.slice(html.indexOf("@media(max-width:650px)"));
  assert.match(mobile, /\.controlGroup\{flex:1 1 100%\}/);
  assert.match(mobile, /\.controls \.seg\{flex-wrap:wrap;gap:2px\}/,
    "zoom/pan segments wrap instead of overflowing on mobile");
  assert.match(desktop, /\.figure\{display:grid;grid-template-columns:minmax\(0,1fr\);align-items:stretch;width:100%;min-width:0;max-width:100%\}/,
    "the stacked figure uses one zero-minimum grid track instead of shrink-to-fit flex");
  assert.match(desktop, /#panelA,#panelB,#panelC,#panelD,#panelDetails\{align-self:auto;grid-column:1;min-width:0\}/,
    "all stacked panels reset their desktop grid column");
  assert.match(desktop, /#panelA\{order:1;grid-row:1\}#panelB\{order:2;grid-row:2\}#panelDetails\{order:3;grid-row:3\}#panelC\{order:4;grid-row:4\}#panelD\{order:5;grid-row:5\}/,
    "stacked panels stay in the publication order in separate rows");
  assert.match(desktop, /\.lower\{display:grid;grid-column:1;grid-row:6;order:6;grid-template-columns:minmax\(0,1fr\);min-width:0\}/,
    "E and F stack into one narrow lower column");
  assert.match(desktop, /#panelE\{grid-column:auto;grid-row:auto;order:1;max-width:420px\}\s*#panelF\{grid-column:auto;grid-row:auto;order:2\}/,
    "the narrow E and F release their desktop grid cells");
  const print = html.slice(html.indexOf("@media print{"));
  assert.match(print, /\.figure\{display:grid;grid-template-columns:3fr 1fr;column-gap:6mm;row-gap:0\}/,
    "print restores the desktop grid even under the 1050px rule");
  assert.match(print, /#panelA\{grid-column:1;grid-row:1;border-top:0\}#panelB\{grid-column:2;grid-row:1;border-top:0\}/,
    "print places A and B above the other panels");
  assert.match(print, /#panelC\{grid-column:1;grid-row:2\}#panelDetails\{grid-column:2;grid-row:2\}/);
  assert.match(print, /#panelD\{grid-column:1;grid-row:3\}#panelE\{grid-column:2;grid-row:3;width:100%;max-width:none\}/,
    "print puts square E beside D");
  assert.match(print, /#panelF\{display:none!important\}/, "print excludes the F table");
  assert.match(html, /\.tableWrap\{max-height:380px;max-width:100%;min-width:0;overflow-x:auto;overflow-y:auto;border-top:1px solid var\(--rule\)\}/,
    "the wide analysis table scrolls inside its own wrapper");
  assert.match(html, /\.figure\{display:grid;grid-template-columns:minmax\(0,3fr\) minmax\(0,1fr\);[^}]*min-width:0;max-width:100%\}/,
    "both figure grids permit children to shrink to the viewport");
});

test("accessible page and panel names stay descriptive and print context tracks family and view", async () => {
  const h = await bootAtlas();
  assert.equal(h.error, null, h.error && h.error.stack);
  assert.equal(h.get("app").getAttribute("aria-label"), "WAP Association Atlas",
    "the named main landmark gives the page an accessible name");
  const h2Labels = [...h.html.matchAll(/<h2\b[^>]*aria-label="([^"]+)"/g)].map((match) => match[1]);
  for (const label of ["A Gene-based Manhattan", "B QQ plot", "C Gene browser",
    "D Association matrix", "E Lambda calibration", "F All analyses"]) {
    assert(h2Labels.includes(label), `missing descriptive h2 accessible name: ${label}`);
  }
  assert.equal(h.get("panelDTitle").getAttribute("aria-label"), `D ${h.get("heatmap").getAttribute("title")}`,
    "D's heading tracks its current matrix description");
  assert.match(h.get("panelDTitle").getAttribute("aria-label"), /^D Common LD r²/);

  const defaultFamily = familyOf(h.data, "PH_M_cm_mean", "protein", "skat");
  assert.equal(h.get("printContext").textContent, `${label(defaultFamily)} · Genome-wide`,
    "print context begins with trait, mask and test plus the Genome view");
  h.choose("traitSelect", "PH_M_cm_std");
  await h.tick();
  const stdFamily = familyOf(h.data, "PH_M_cm_std", "protein", "skat");
  assert.equal(h.get("printContext").textContent, `${label(stdFamily)} · Genome-wide`,
    "print context follows the selected family");
  h.click("zoomChr");
  await h.tick();
  const viewChrom = h.get("chromSelect").value;
  const context = h.get("printContext").textContent;
  assert(viewChrom.startsWith("chr") && viewChrom.length > 3, `chromosome view was not selected: ${viewChrom}`);
  assert(context.startsWith(`${label(stdFamily)} · ${viewChrom}:`),
    `print context omits the current chromosome: ${context}`);
  assert.match(context, / · chr[^:]+:\d[\d,]*–\d[\d,]*$/, "print context carries the current chromosome interval");
  h.click("kindR");
  await h.tick();
  assert.equal(h.get("panelDTitle").getAttribute("aria-label"), `D ${h.get("heatmap").getAttribute("title")}`);
  assert.match(h.get("panelDTitle").getAttribute("aria-label"), /^D Gene burden r/,
    "D's accessible heading updates with the matrix kind");
});

test("controls, sortable filters, table and E selection, local directory, print/export and reset work", async () => {
  const h = await bootAtlas();
  assert.equal(h.error, null, h.error && h.error.stack);
  h.choose("traitSelect", "PH_M_cm_std");
  await h.tick();
  assertFamily(h, familyOf(h.data, "PH_M_cm_std", "protein", "skat"));
  assert.equal(h.pointsCalls.length, 2);
  h.choose("maskSelect", "plof");
  await h.tick();
  assertFamily(h, familyOf(h.data, "PH_M_cm_std", "plof", "skat"));
  h.choose("testSelect", "burden");
  await h.tick();
  assertFamily(h, familyOf(h.data, "PH_M_cm_std", "plof", "burden"));
  const testFamily = familyOf(h.data, "PH_M_cm_std", "plof", "burden");
  assert.equal(h.get("traitSelect").value, "PH_M_cm_std");
  assert.equal(h.get("maskSelect").value, "plof");
  assert.equal(h.get("testSelect").value, "burden");

  h.click("modelBefore");
  assert.equal(h.get("modelBefore").getAttribute("aria-pressed"), "true");
  assert.equal(h.get("modelBoth").getAttribute("aria-pressed"), "false");
  h.click("modelAfter");
  assert.equal(h.get("modelAfter").getAttribute("aria-pressed"), "true");
  h.click("modelBoth");
  assert.equal(h.get("modelBoth").getAttribute("aria-pressed"), "true");

  h.choose("filterTrait", "PH_M_cm_std");
  assert.equal(h.get("tableCount").textContent, "4 analyses");
  h.choose("filterMask", "protein");
  assert.equal(h.get("tableCount").textContent, "2 analyses");
  h.choose("filterTest", "skat");
  assert.equal(h.get("tableCount").textContent, "1 analysis");
  h.input("analysisFilter", "definitely-no-match");
  assert.equal(h.get("tableCount").textContent, "0 analyses");
  h.choose("filterTrait", "");
  h.choose("filterMask", "");
  h.choose("filterTest", "");
  h.input("analysisFilter", "");
  assert.equal(h.get("tableCount").textContent, "84 analyses");

  h.click("sortTrait");
  assert.equal(h.get("sortTrait").getAttribute("aria-sort"), "ascending");
  const sorted = h.data.families.slice().sort((a, b) => a.trait.localeCompare(b.trait));
  assert.equal(firstRowIndex(h), h.data.families.indexOf(sorted[0]));
  h.click("sortTrait");
  assert.equal(h.get("sortTrait").getAttribute("aria-sort"), "descending");
  h.click("sortTrait");
  const selectedIndex = firstRowIndex(h);
  const selectedFamily = h.data.families[selectedIndex];
  h.fire("analysisRows", "click", { target: { closest: (selector) => selector === "tr[data-family]" ? { dataset: { family: String(selectedIndex) } } : null } });
  await h.tick();
  assertFamily(h, selectedFamily);
  assert.equal(h.get("traitSelect").value, selectedFamily.trait);
  assert.match(h.get("analysisRows").innerHTML, new RegExp(`data-family="${selectedIndex}" class="sel"`));

  h.choose("geneSearch", "2D.G2");
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, "2D.G2");

  h.get("directory").files = [{ name: "regions.ld" }, { name: "genotypes.bc" }];
  h.fire("directory", "change");
  assert.equal(h.tiles.state.attached, 2);
  assert.match(h.get("dirStatus").textContent, /2 local tile files loaded/);
  h.click("printButton");
  assert.equal(h.printed.length, 1);
  h.click("exportButton");
  assert.match(h.get("notice").textContent, /export is not available/i);

  h.click("resetButton");
  await h.tick();
  await h.tick();
  assert.equal(h.get("traitSelect").value, "PH_M_cm_mean");
  assert.equal(h.get("maskSelect").value, "protein");
  assert.equal(h.get("testSelect").value, "skat");
  assert.equal(h.get("modelBoth").getAttribute("aria-pressed"), "true");
  assert.equal(h.get("chromSelect").value, "");
  assert.equal(h.get("panLeft").disabled, true);
  assert.equal(h.get("analysisFilter").value, "");
  assert.equal(h.get("tableCount").textContent, "84 analyses");
  const defaultFamily = familyOf(h.data, "PH_M_cm_mean", "protein", "skat");
  assert.equal(h.get("detailsGene").textContent, defaultFamily.lead);

  const eTarget = h.data.families[10];
  const ePoint = lambdaCoordinate(h, eTarget);
  h.fire("lambdaScatter", "click", { clientX: ePoint.x, clientY: ePoint.y });
  await h.tick();
  assertFamily(h, eTarget);
});

test("A hover/click, lead jump, C labels, tile kinds, D hover/click, drag pan, wheel zoom and resize work", async () => {
  const h = await bootAtlas();
  assert.equal(h.error, null, h.error && h.error.stack);
  const defaultFamily = familyOf(h.data, "PH_M_cm_mean", "protein", "skat");
  h.clearOps("qq");
  h.clearOps("lambdaScatter");

  h.click("zoomChr");
  await h.tick();
  assert.equal(h.get("chromSelect").value, "chr2D");
  assert.equal(h.get("zoomChr").getAttribute("aria-pressed"), "true");
  assert.equal(h.get("panLeft").disabled, false);
  assert.equal(h.get("centerInput").disabled, false);
  assert.equal(h.ops("qq").length, 0, "B stays global when zooming");
  assert.equal(h.ops("lambdaScatter").length, 0, "E stays global when zooming");

  const point = manhattanCoordinate(h, defaultFamily, "2D.G2", "chr2D");
  h.fire("manhattan", "mousemove", { clientX: point.x, clientY: point.y });
  assert.equal(h.get("tip").hidden, false);
  assert.match(h.get("tip").textContent, /2D\.G2/);
  h.fire("manhattan", "click", { clientX: point.x, clientY: point.y });
  assert.equal(h.get("detailsGene").textContent, "2D.G2");
  assert.equal(h.ops("qq").length, 0);

  h.click("jumpLead");
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, defaultFamily.lead);
  assert.equal(h.get("zoom100kb").getAttribute("aria-pressed"), "true");
  const geneLabels = h.ops("genes").filter((call) => call.name === "fillText").map((call) => String(call.args[0]));
  assert(geneLabels.includes(defaultFamily.lead), `C labels include ${defaultFamily.lead} (got ${geneLabels.join(" | ")})`);
  const firstQuery = h.tiles.state.queries[h.tiles.state.queries.length - 1];
  assert.equal(firstQuery.chrom, "chr2D");
  assert.equal(firstQuery.kind, "ld");
  assert(firstQuery.start <= defaultFamily.leadPosition && firstQuery.end >= defaultFamily.leadPosition);
  assert.match(h.get("tileMeta").textContent, /Common LD r²/);
  assert.match(h.get("heatLegend").innerHTML, /linear-gradient/);
  assert.match(h.get("heatLegend").innerHTML, /Blank: lower triangle, diagonal, missing, or beyond LD distance/);
  const legendMarkup = h.get("heatLegend").innerHTML;
  assert.match(legendMarkup, /<span class="scaleGroup"><span>Common LD r²<\/span><span class="scaleBar"/,
    "the D scale label, bar and endpoints share one group");
  assert.match(legendMarkup, /<span class="scaleBar"[^>]*><\/span><span class="legendText"><span>0<\/span><span>1<\/span><\/span><\/span>/,
    "the D scale endpoints sit below the bar inside the group");
  assert.match(h.html, /\.scaleGroup\{display:flex;flex-direction:column;gap:2px;width:120px\}/,
    "the grouped scale stacks its endpoints below the gradient");

  h.click("kindR");
  await h.tick();
  assert.equal(h.tiles.state.queries.at(-1).kind, "r");
  assert.match(h.get("heatLegend").innerHTML, /Gene burden \|r\|/);
  h.click("kindR2");
  await h.tick();
  assert.equal(h.tiles.state.queries.at(-1).kind, "r2");
  assert.match(h.get("heatLegend").innerHTML, /Gene burden r²/);
  h.click("kindR");
  await h.tick();

  h.choose("geneSearch", "2D.G2");
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, "2D.G2");
  const searchQuery = h.tiles.state.queries.at(-1);
  assert.equal(searchQuery.kind, "r");
  const mid = Math.round((searchQuery.start + searchQuery.end) / 2);
  const xFor = (position) => 56 + (position - searchQuery.start) / (searchQuery.end - searchQuery.start) * 828;
  const xStart = xFor(searchQuery.start), xMid = xFor(mid);
  const heatPoint = {
    x: (xStart + xMid) / 2,
    y: 25 + (xMid - xStart) / 828 * 289,
  };
  h.fire("heatmap", "mousemove", { clientX: heatPoint.x, clientY: heatPoint.y });
  assert.equal(h.get("tip").hidden, false);
  assert.match(h.get("tip").textContent, /Gene burden r: 0\.400/);
  assert.match(h.get("tip").textContent, /2D\.G3/);
  assert.match(h.get("tip").textContent, /2D\.G3 × 2D\.G3/, "tooltip identifies both genes in the cell");
  h.fire("heatmap", "click", { clientX: heatPoint.x, clientY: heatPoint.y });
  assert.equal(h.get("detailsGene").textContent, "2D.G3");
  assert.equal(h.ops("qq").length, 0);

  const centerBefore = Number(h.get("centerInput").value);
  h.fire("manhattan", "mousedown", { button: 0, clientX: 400, clientY: 100 });
  h.fire("manhattan", "mousemove", { clientX: 350, clientY: 100 });
  h.fire("manhattan", "mouseup", { clientX: 350, clientY: 100 });
  await h.tick();
  assert(Number(h.get("centerInput").value) > centerBefore, "dragging pans the view");

  assert.equal(h.get("zoom100kb").getAttribute("aria-pressed"), "true");
  h.fire("manhattan", "wheel", { clientX: 439, clientY: 100, deltaY: -120, preventDefault() {} });
  await h.tick();
  assert.equal(h.get("zoom100kb").getAttribute("aria-pressed"), "false", "wheel zoom changes to a custom span");
  assert.equal(h.get("chromSelect").value, "chr2D");
  assert.equal(h.ops("qq").length, 0);

  h.clearOps("qq");
  h.resize("manhattan", 600, 300);
  await h.tick();
  assert.equal(h.get("manhattan").width, 1200);
  assert.equal(h.get("manhattan").height, 600);
  assert(h.ops("qq").length > 0, "resizing redraws the global panels");
  h.click("resetButton");
  await h.tick();
  await h.tick();
  assertFamily(h, defaultFamily);
});

test("regional C draws one sorted row per gene, exact clipped bars, paged access and row hit-testing", async () => {
  const fixture = geneWindowFixture();
  const h = await bootAtlas({ data: fixture.data });
  assert.equal(h.error, null, h.error && h.error.stack);
  h.click("jumpLead");
  await h.tick();
  assert.equal(h.get("geneMeta").textContent, "8 genes");
  assert.equal(h.get("genePager").hidden, false);
  assert.equal(h.get("genePage").textContent, "1 / 2");
  assert.equal(h.get("genePrev").disabled, true);
  assert.equal(h.get("geneNext").disabled, false);

  h.clearOps("genes");
  h.click("geneNext");
  await h.tick();
  assert.equal(h.get("genePage").textContent, "2 / 2");
  assert.equal(h.get("genePrev").disabled, false);
  assert.equal(h.get("geneNext").disabled, true);
  const page2 = h.ops("genes");
  const page2Labels = page2.filter((call) => call.name === "fillText" && /^GENE_[A-H]$/.test(String(call.args[0])));
  assert.deepEqual(page2Labels.map((call) => String(call.args[0])), ["GENE_G", "GENE_H"],
    "the second page reaches the remaining genes");

  h.clearOps("genes");
  h.click("genePrev");
  await h.tick();
  const page1 = h.ops("genes");
  const page1Labels = page1.filter((call) => call.name === "fillText" && /^GENE_[A-H]$/.test(String(call.args[0])));
  assert.deepEqual(page1Labels.map((call) => String(call.args[0])),
    ["GENE_A", "GENE_B", "GENE_C", "GENE_D", "GENE_E", "GENE_F"],
    "the first page is a coordinate-sorted gene browser");
  const bars = page1.filter((call) => call.name === "fillRect" && call.args[3] > 0 && call.args[3] <= 4);
  assert.equal(bars.length, 6, "one thin bar per visible gene row");
  assert.equal(new Set(bars.map((call) => call.args[1])).size, 6, "each gene takes its own row");
  const xFor = (position) => 56 + (position - fixture.viewStart) / (fixture.viewEnd - fixture.viewStart) * 828;
  for (let index = 0; index < bars.length; index += 1) {
    const [, start, end] = fixture.specs[index];
    const clippedStart = Math.max(start, fixture.viewStart), clippedEnd = Math.min(end, fixture.viewEnd);
    const bar = bars[index].args;
    assert.ok(Math.abs(bar[0] - xFor(clippedStart)) < 1e-6, `C start ${fixture.specs[index][0]} is clipped to the view`);
    assert.ok(Math.abs(bar[0] + bar[2] - xFor(clippedEnd)) < 1e-6, `C end ${fixture.specs[index][0]} is clipped to the view`);
  }

  const targetLabel = page1Labels[2];
  h.fire("genes", "click", { clientX: targetLabel.args[1], clientY: targetLabel.args[2] });
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, "GENE_C", "C hit-testing selects the row's gene");
});

test("C paging follows jumpLead, Manhattan selection, search and zoom while manual paging survives redraws", async () => {
  const fixture = geneWindowFixture();
  const h = await bootAtlas({ data: fixture.data });
  assert.equal(h.error, null, h.error && h.error.stack);
  h.resize("genes", 900, 80);
  await h.tick();
  h.clearOps("genes");
  h.click("jumpLead");
  await h.tick();
  assert.equal(h.get("genePage").textContent, "2 / 3", "jumpLead opens the page holding its lead gene");
  assert.deepEqual(geneLabels(h), ["GENE_D", "GENE_E", "GENE_F"]);

  h.clearOps("genes");
  const hPoint = regionalManhattanCoordinate(fixture, "GENE_H");
  h.fire("manhattan", "click", { clientX: hPoint.x, clientY: hPoint.y });
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, "GENE_H");
  assert.equal(h.get("genePage").textContent, "3 / 3", "Manhattan selection reveals a gene on the later page");
  assert.deepEqual(geneLabels(h), ["GENE_G", "GENE_H"]);

  h.clearOps("genes");
  h.choose("geneSearch", "GENE_F");
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, "GENE_F");
  assert.equal(h.get("genePage").textContent, "2 / 3", "search reveals its selected gene page");
  assert.deepEqual(geneLabels(h), ["GENE_E", "GENE_F", "GENE_G"]);

  h.clearOps("genes");
  h.click("geneNext");
  await h.tick();
  assert.equal(h.get("genePage").textContent, "3 / 3");
  assert.deepEqual(geneLabels(h), ["GENE_H"]);
  h.clearOps("genes");
  h.resize("heatmap", 880, 340);
  await h.tick();
  assert.equal(h.get("genePage").textContent, "3 / 3", "a redraw keeps the manually chosen page");
  assert.deepEqual(geneLabels(h), ["GENE_H"]);

  h.clearOps("genes");
  h.click("zoom100kb");
  await h.tick();
  assert.equal(h.get("genePage").textContent, "2 / 3", "a zoom change returns to the selected gene page");
  assert.deepEqual(geneLabels(h), ["GENE_E", "GENE_F", "GENE_G"]);
});

test("C paging follows the lead gene when another family is selected in a regional view", async () => {
  const fixture = geneWindowFixture();
  const second = {
    ...fixture.data.families[0], trait: "GENE2", lead: "GENE_H", leadPosition: 475000,
  };
  fixture.data.families.push(second);
  fixture.data.traits.push("GENE2");
  const h = await bootAtlas({ data: fixture.data });
  assert.equal(h.error, null, h.error && h.error.stack);
  h.resize("genes", 900, 80);
  await h.tick();
  h.clearOps("genes");
  h.click("jumpLead");
  await h.tick();
  h.clearOps("genes");
  h.choose("traitSelect", "GENE2");
  await h.tick();
  await h.tick();
  assert.match(h.get("manMeta").textContent, /GENE2/);
  assert.equal(h.get("detailsGene").textContent, "GENE_H");
  assert.equal(h.get("geneMeta").textContent, "4 genes");
  assert.equal(h.get("genePage").textContent, "2 / 2", "family selection shows the new lead's page");
  assert.deepEqual(geneLabels(h), ["GENE_H"]);
});

test("the LD triangle places non-uniform marker positions on the physical bp axis", async () => {
  const data = fixture.makeData();
  const base = fixture.makeTiles(data);
  const positions = [150050000, 150060000, 150150000];
  const values = new Float32Array([
    1, 0.2, Number.NaN,
    Number.NaN, 1, 0.9,
    Number.NaN, Number.NaN, 1,
  ]);
  const tiles = {
    state: base.state,
    attach: base.attach,
    async query(options) {
      base.state.queries.push({ ...options });
      return { positions, genes: null, values, resolution: 0, note: "Non-uniform mock" };
    },
  };
  const h = await bootAtlas({ tiles });
  assert.equal(h.error, null, h.error && h.error.stack);
  h.choose("geneSearch", "2D.G2");
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, "2D.G2");
  const query = h.tiles.state.queries.at(-1);
  const xFor = (position) => 56 + (position - query.start) / (query.end - query.start) * 828;
  const x0 = xFor(positions[0]), x1 = xFor(positions[1]);
  const point = { x: (x0 + x1) / 2, y: 25 + (x1 - x0) / 828 * 289 };
  h.fire("heatmap", "mousemove", { clientX: point.x, clientY: point.y });
  assert.equal(h.get("tip").hidden, false);
  assert.match(h.get("tip").textContent, /Common LD r²: 0\.200/);
  const fewFills = cellFills(h);
  assert(fewFills.length > 0, `few-value triangle fills cells (${fewFills.length} runs)`);
  const maxMarkerWidth = Math.max(...fewFills.map((call) => Number(call.args[2])));
  const displayBinWidth = 828 / Math.max(50, Math.round(828 / 5));
  const samplingMargin = 828 * (0.75 / 828 + 0.375 / 289);
  // The screen-scale grid sets the base band; pixel/row rounding can add one margin per edge.
  assert(maxMarkerWidth >= displayBinWidth / 2,
    `sparse markers stay comfortably visible above one-pixel marks (${maxMarkerWidth}px)`);
  assert(maxMarkerWidth <= Math.ceil(displayBinWidth + 2 * samplingMargin),
    `sparse cells stay within the canvas-scale bin width plus sampling margin (${maxMarkerWidth}px)`);
});

test("1Mb and 10kb zoom axes have six finite distinct ticks and dense weak cells are visible", async () => {
  const data = fixture.makeData();
  const base = fixture.makeTiles(data);
  const n = 41;
  const tiles = {
    state: base.state,
    attach: base.attach,
    async query(options) {
      base.state.queries.push({ ...options });
      const start = Number(options.start), end = Number(options.end);
      const positions = Array.from({ length: n }, (_, index) => Math.round(start + (end - start) * index / (n - 1)));
      const values = new Float32Array(n * n);
      for (let i = 0; i < n; i += 1) {
        for (let j = 0; j < n; j += 1) {
          values[i * n + j] = i === j ? 1 : 0.02 + ((i * 31 + j * 17) % 23) * 0.001;
        }
      }
      return { positions, genes: null, values, resolution: 5000, note: "Dense mock 5 kb layer" };
    },
  };
  const h = await bootAtlas({ tiles });
  assert.equal(h.error, null, h.error && h.error.stack);
  h.clearOps("heatmap");
  h.clearOps("manhattan");
  h.click("zoom1mb");
  await h.tick();
  await h.tick();
  const ticks1 = h.ops("manhattan").filter((call) => call.name === "fillText")
    .map((call) => String(call.args[0])).filter((label) => /Mb$/.test(label));
  assert.equal(ticks1.length, 6, `six 1Mb tick labels (got ${ticks1.join(" | ")})`);
  assert(!ticks1.some((label) => /NaN/.test(label)));
  assert.equal(new Set(ticks1).size, ticks1.length, `1Mb ticks distinct: ${ticks1.join(" | ")}`);
  const tickCalls1 = h.ops("manhattan").filter((call) => call.name === "fillText"
    && /Mb$/.test(String(call.args[0])));
  const firstTick1 = tickCalls1[0], lastTick1 = tickCalls1[tickCalls1.length - 1];
  const labelWidth = (call) => String(call.args[0]).length * 6.5;
  assert(firstTick1.args[1] - labelWidth(firstTick1) / 2 >= 56 - 1e-6,
    "the first zoom tick label is contained at the plot left edge");
  assert(lastTick1.args[1] + labelWidth(lastTick1) / 2 <= 900 - 16 + 1e-6,
    "the last zoom tick label is contained at the plot right edge");
  assert(h.ops("manhattan").some((call) => call.name === "measureText"
    && String(call.args[0]) === String(lastTick1.args[0])),
    "label containment measures the endpoint text instead of moving the tick");
  const fills = cellFills(h);
  assert(fills.length > 100, `dense matrix fills cells (${fills.length} runs)`);
  const area = fills.reduce((sum, call) => sum + Number(call.args[2]) * Number(call.args[3]), 0);
  assert(area > 8000, `dense matrix colored area ${area}`);
  const weak = fills.map((call) => /^rgb\((\d+),(\d+),(\d+)\)$/.exec(String(call.fillStyle)))
    .find((match) => match && Math.min(Number(match[1]), Number(match[2]), Number(match[3])) <= 245);
  assert(weak, "weak LD values use the pale-blue gradient rather than blending into white");

  h.clearOps("manhattan");
  h.click("zoom10kb");
  await h.tick();
  await h.tick();
  const ticks10 = h.ops("manhattan").filter((call) => call.name === "fillText")
    .map((call) => String(call.args[0])).filter((label) => /Mb$/.test(label));
  assert.equal(ticks10.length, 6, `six 10kb tick labels (got ${ticks10.join(" | ")})`);
  assert(!ticks10.some((label) => /NaN/.test(label)));
  assert.equal(new Set(ticks10).size, ticks10.length, `10kb ticks distinct: ${ticks10.join(" | ")}`);
  assert(ticks10.every((label) => /\.\d{3}Mb$/.test(label)), `10kb ticks carry kb-scale decimals: ${ticks10.join(" | ")}`);
});

test("NaN, diagonal and beyond-LD-distance pairs stay blank and inert", async () => {
  const data = fixture.makeData();
  const makeTiles = (resolution, offDiagonal, fractions) => {
    const base = fixture.makeTiles(data);
    return {
      state: base.state,
      attach: base.attach,
      async query(options) {
        base.state.queries.push({ ...options });
        const start = Number(options.start), end = Number(options.end);
        const positions = fractions.map((fraction) => Math.round(start + (end - start) * fraction));
        const count = positions.length;
        const values = new Float32Array(count * count);
        for (let i = 0; i < count; i += 1) {
          for (let j = 0; j < count; j += 1) values[i * count + j] = i === j ? 1 : offDiagonal;
        }
        return { positions, genes: null, values, resolution, note: "Neutral mock" };
      },
    };
  };
  const nanFractions = [0.45, 0.5, 0.55];
  const nanTiles = makeTiles(0, Number.NaN, nanFractions);
  const nanAtlas = await bootAtlas({ tiles: nanTiles });
  assert.equal(nanAtlas.error, null, nanAtlas.error && nanAtlas.error.stack);
  nanAtlas.clearOps("heatmap");
  nanAtlas.click("zoom1mb");
  await nanAtlas.tick();
  await nanAtlas.tick();
  assert.equal(nanAtlas.tiles.state.queries.length > 0, true);
  assert.equal(cellFills(nanAtlas).length, 0, "off-diagonal NaNs and the diagonal leave no colored cells");
  const nanQuery = nanAtlas.tiles.state.queries.at(-1);
  const nanPositions = nanFractions.map((fraction) => Math.round(nanQuery.start + (nanQuery.end - nanQuery.start) * fraction));
  const nanPoint = pairHoverPoint(nanQuery, nanPositions, 0, 1);
  const nanSelected = nanAtlas.get("detailsGene").textContent;
  nanAtlas.fire("heatmap", "mousemove", { clientX: nanPoint.x, clientY: nanPoint.y });
  assert.equal(nanAtlas.get("tip").hidden, true, "missing LD cells do not offer a tooltip");
  nanAtlas.fire("heatmap", "click", { clientX: nanPoint.x, clientY: nanPoint.y });
  assert.equal(nanAtlas.get("detailsGene").textContent, nanSelected,
    "clicking a missing LD cell changes nothing");

  const farFractions = [0.2, 0.5, 0.8];
  const farTiles = makeTiles(0, 0.9, farFractions);
  const farAtlas = await bootAtlas({ tiles: farTiles });
  assert.equal(farAtlas.error, null, farAtlas.error && farAtlas.error.stack);
  farAtlas.clearOps("heatmap");
  farAtlas.click("zoom1mb");
  await farAtlas.tick();
  await farAtlas.tick();
  assert.equal(cellFills(farAtlas).length, 0, "pairs beyond the LD distance limit stay neutral");
  const farQuery = farAtlas.tiles.state.queries.at(-1);
  const farPositions = farFractions.map((fraction) => Math.round(farQuery.start + (farQuery.end - farQuery.start) * fraction));
  const farPoint = pairHoverPoint(farQuery, farPositions, 0, 1);
  const farSelected = farAtlas.get("detailsGene").textContent;
  farAtlas.fire("heatmap", "mousemove", { clientX: farPoint.x, clientY: farPoint.y });
  assert.equal(farAtlas.get("tip").hidden, true, "LD cells beyond support do not offer a tooltip");
  farAtlas.fire("heatmap", "click", { clientX: farPoint.x, clientY: farPoint.y });
  assert.equal(farAtlas.get("detailsGene").textContent, farSelected,
    "clicking an LD cell beyond support changes nothing");
});

test("narrow Manhattan keeps threshold and y-axis labels readable", async () => {
  const h = await bootAtlas();
  assert.equal(h.error, null, h.error && h.error.stack);
  h.clearOps("manhattan");
  h.resize("manhattan", 456, 230);
  await h.tick();
  const width = h.get("manhattan").width / 2;
  const height = h.get("manhattan").height / 2;
  const labels = h.ops("manhattan").filter((call) => call.name === "fillText");
  assert(labels.every((call) => !/NaN/.test(String(call.args[0]))), "no collapsed labels");
  assert.equal(labels.filter((call) => /^threshold /.test(String(call.args[0]))).length, 0,
    "the threshold value is not painted over the plot at mobile width");
  assert.match(h.get("thresholdLegend").innerHTML, /Threshold −log10 p = \d+\.\d\d/);

  const yLabels = new Map();
  for (const call of labels) {
    const label = String(call.args[0]);
    if (/^\d+\.\d$/.test(label) && Number(call.args[1]) < 60) {
      yLabels.set(label, Number(call.args[2]));
      assert.equal(call.font, "10px Arial, Helvetica, sans-serif", `y label ${label} keeps its readable font`);
    }
  }
  assert.equal(yLabels.size, 5, `five distinct y-axis labels (${[...yLabels.keys()].join(" | ")})`);
  const yValues = [...yLabels.values()].sort((a, b) => a - b);
  const minGap = Math.min(...yValues.slice(1).map((value, index) => value - yValues[index]));
  assert(minGap >= 20, `y-axis labels are not crowded (${minGap}px minimum gap)`);
  assert([...yLabels.keys()].every((label) => 50 - label.length * 6 > 0), "y-axis labels clear the canvas edge");
  assert(labels.some((call) => String(call.args[0]) === "−log10 p"), "the rotated y-axis title renders");
});

test("large LD matrices rasterize in pixel-bound work without DOM cells", async () => {
  const data = fixture.makeData();
  const base = fixture.makeTiles(data);
  const n = 4096;
  const size = n * n;
  let reads = 0;
  const tiles = {
    state: base.state,
    attach: base.attach,
    async query(options) {
      base.state.queries.push({ ...options });
      const start = Number(options.start), end = Number(options.end);
      const positions = Array.from({ length: n }, (_, index) => Math.round(start + (end - start) * index / (n - 1)));
      const values = new Proxy({ length: size }, {
        get(target, property) {
          if (property === "length") return target.length;
          if (typeof property !== "string") return undefined;
          const index = Number(property);
          if (!Number.isInteger(index) || index < 0 || index >= size) return undefined;
          reads += 1;
          const i = Math.floor(index / n), j = index % n;
          return i === j ? Number.NaN : 0.2;
        },
      });
      return { positions, genes: null, values, resolution: 5000, note: "Scale mock" };
    },
  };
  const h = await bootAtlas({ tiles });
  assert.equal(h.error, null, h.error && h.error.stack);
  const createdBefore = h.createdElements;
  h.clearOps("heatmap");
  reads = 0;
  h.click("zoom1mb");
  await h.tick();
  await h.tick();
  assert(base.state.queries.length > 0, "the 1Mb tile request ran");
  assert(reads > 0, "the renderer read matrix cells");
  assert(reads < 1_000_000, `matrix reads stay pixel-bound (${reads} reads)`);
  assert(reads < size / 4, `no O(n^2) matrix traversal (${reads} reads vs ${size} cells)`);
  assert.equal(h.createdElements, createdBefore, "rasterization creates no DOM cell elements");
  const fills = cellFills(h);
  assert(fills.length > 10, "the large matrix still paints cells");
  assert(fills.length < 2000, `run-length fills stay row-bound (${fills.length} fills)`);
});

test("dense Manhattan keeps one exact peak per pixel and preserves hover, selection and highlights", async () => {
  const { data, points, length } = denseManhattanFixture();
  const beforeSnapshot = Array.from(points.before);
  const afterSnapshot = Array.from(points.after);
  const h = await bootAtlas({ data, tiles: fixture.makeTiles(data) });
  assert.equal(h.error, null, h.error && h.error.stack);
  assert.equal(points.genes.length, 301);

  const ops = h.ops("manhattan");
  const beforePath = markerPath(ops, "#2868a8");
  const afterPath = markerPath(ops, "#ad371f");
  const beforeMoves = beforePath.filter((call) => call.name === "moveTo");
  const beforeArcs = beforePath.filter((call) => call.name === "arc");
  const afterMoves = afterPath.filter((call) => call.name === "moveTo");
  assert.equal(beforeMoves.length, 2, "301 points collapse to the two occupied pixels");
  assert.equal(beforeArcs.length, 2, "the circular series draws one mark per occupied pixel");
  assert.equal(afterMoves.length, 2, "the diamond series also draws one mark per occupied pixel");
  assert.equal(afterPath.filter((call) => call.name === "lineTo").length, 6);
  assert.equal(afterPath.filter((call) => call.name === "closePath").length, 2);

  const threshold = -Math.log10(data.families[0].threshold);
  let max = 0;
  for (let i = 0; i < points.genes.length; i += 1) {
    max = Math.max(max, Number(points.before[i]), Number(points.after[i]));
  }
  const yMax = Math.max(1, max * 1.05, threshold * 1.06);
  const xFor = (position) => 56 + position / length * 828;
  const yFor = (value) => 260 - value / yMax * 246;
  const peakX = xFor(200100000), peakY = yFor(10.2);
  const leadX = xFor(199900000), leadY = yFor(10.0);
  const anchorX = xFor(400000000), anchorY = yFor(100);

  const peakArc = beforeArcs.find((call) => Math.abs(call.args[0] - peakX) < 1e-6);
  assert(peakArc, "the higher point in the occupied pixel is drawn");
  assert(Math.abs(peakArc.args[1] - peakY) < 1e-6, "the peak keeps its exact y coordinate");
  assert.equal(peakArc.args[2], 1.9);
  assert(beforeArcs.some((call) => Math.abs(call.args[0] - anchorX) < 1e-6 && Math.abs(call.args[1] - anchorY) < 1e-6),
    "the separate anchor pixel remains visible");
  assert(!beforeArcs.some((call) => Math.abs(call.args[0] - leadX) < 1e-6 && Math.abs(call.args[1] - leadY) < 1e-6),
    "the lower point sharing the peak pixel is not drawn as a main mark");
  assert(afterMoves.some((call) => Math.abs(call.args[0] - peakX) < 1e-6
    && Math.abs(call.args[1] - (peakY - 2.3)) < 1e-6), "the diamond peak keeps its coordinate");

  h.fire("manhattan", "mousemove", { clientX: leadX, clientY: leadY });
  assert.equal(h.get("tip").hidden, false);
  assert.match(h.get("tip").textContent, /CLUSTER_LEAD/);
  assert.match(h.get("tip").textContent, /before 10\.00\s+after 10\.00/);
  h.fire("manhattan", "click", { clientX: leadX, clientY: leadY });
  assert.equal(h.get("detailsGene").textContent, "CLUSTER_LEAD");
  let rings = h.ops("manhattan").filter((call) => call.name === "arc" && call.args[2] === 8.6);
  assert(rings.some((call) => Math.abs(call.args[0] - leadX) < 1e-6 && Math.abs(call.args[1] - leadY) < 1e-6
    && call.strokeStyle === "#192227"), "the selected lower point keeps its exact highlight ring");

  h.clearOps("manhattan");
  h.fire("manhattan", "click", { clientX: anchorX, clientY: anchorY });
  assert.equal(h.get("detailsGene").textContent, "ANCHOR");
  rings = h.ops("manhattan").filter((call) => call.name === "arc" && call.args[2] === 8.6);
  assert(rings.some((call) => Math.abs(call.args[0] - anchorX) < 1e-6 && Math.abs(call.args[1] - anchorY) < 1e-6
    && call.strokeStyle === "#192227"), "the selected gene highlight moves to the clicked point");
  assert(!rings.some((call) => call.strokeStyle === "#b58a00"), "the extra lead overlay is suppressed when another gene is selected");
  assert.equal(labelCalls(h.ops("manhattan"), "CLUSTER_LEAD").length, 0, "the lead label does not compete with the selection");

  assert.deepEqual(Array.from(points.before), beforeSnapshot);
  assert.deepEqual(Array.from(points.after), afterSnapshot);
});

test("points cache keeps only the four most recently used families", async () => {
  const h = await bootAtlas();
  assert.equal(h.pointsCalls.length, 1);
  const others = h.data.traits.filter((trait) => trait !== "PH_M_cm_mean").slice(0, 5);
  for (let i = 0; i < others.length; i += 1) {
    h.choose("traitSelect", others[i]);
    await h.tick();
    assert.equal(h.pointsCalls.length, i + 2, `new family ${others[i]} loads its points`);
  }
  const recent = others[2];
  h.choose("traitSelect", recent);
  await h.tick();
  assert.equal(h.pointsCalls.length, 6, "a family inside the four-entry window is reused");

  h.choose("traitSelect", "PH_M_cm_mean");
  await h.tick();
  assert.equal(h.pointsCalls.length, 7, "the evicted initial family loads again");
  h.choose("traitSelect", recent);
  await h.tick();
  assert.equal(h.pointsCalls.length, 7, "the cache hit refreshed the recent family before the eviction");
});

test("chr6D half-integer preset and re-center bounds keep exact integer spans and LD layers", async () => {
  const h = await bootAtlas();
  assert.equal(h.error, null, h.error && h.error.stack);
  h.choose("chromSelect", "chr6D");
  await h.tick();
  const length = 580000000;
  const center = 290000000.5;
  const presets = [
    ["zoom10kb", 10000, "0.ld"],
    ["zoom100kb", 100000, "0.ld"],
    ["zoom1mb", 1000000, "5000.ld"],
    ["zoom10mb", 10000000, "50000.ld"],
    ["zoom100mb", 100000000, "100000.ld"],
  ];
  for (const [button, width, layer] of presets) {
    h.click(button);
    await h.tick();
    const query = h.tiles.state.queries.at(-1);
    assert.equal(query.chrom, "chr6D");
    assert(Number.isInteger(query.start) && Number.isInteger(query.end), `${button} uses integer positions`);
    assert.equal(query.end - query.start, width, `${button} keeps the exact preset width`);
    assert.equal(query.start, Math.floor(center - width / 2), `${button} starts at the exact left position`);
    assert.equal(query.end, query.start + width);
    assert.equal(expectedLdLayer(query.end - query.start), layer, `${button} chooses the expected LD layer`);
  }

  h.click("zoom100kb");
  await h.tick();
  h.get("centerInput").value = "100000000.5";
  h.fire("centerInput", "change");
  await h.tick();
  let query = h.tiles.state.queries.at(-1);
  assert.equal(query.end - query.start, 100000, "half-integer re-centering keeps 100kb exactly");
  assert.equal(query.start, 99950000);
  assert.equal(expectedLdLayer(query.end - query.start), "0.ld");

  h.click("panLeft");
  await h.tick();
  query = h.tiles.state.queries.at(-1);
  assert.equal(query.end - query.start, 100000, "panning from a half center keeps 100kb exactly");
  assert.equal(query.start, 99925000);
  assert.equal(expectedLdLayer(query.end - query.start), "0.ld");

  h.get("centerInput").value = "1.5";
  h.fire("centerInput", "change");
  await h.tick();
  query = h.tiles.state.queries.at(-1);
  assert.equal(query.start, 1, "left boundary clamps to chromosome base 1");
  assert.equal(query.end, 100001);
  assert.equal(query.end - query.start, 100000);
  h.get("centerInput").value = "580000000.5";
  h.fire("centerInput", "change");
  await h.tick();
  query = h.tiles.state.queries.at(-1);
  assert.equal(query.start, 579900000);
  assert.equal(query.end, length, "right boundary ends at the chromosome length");
  assert.equal(query.end - query.start, 100000);
});

test("gene centering at a half-integer midpoint keeps exact preset spans", async () => {
  const data = fixture.makeData();
  const gene = data.genes.chr2D.find((row) => row[0] === "2D.G3");
  gene[2] = gene[1] + 200001;
  const h = await bootAtlas({ data });
  assert.equal(h.error, null, h.error && h.error.stack);
  const midpoint = (gene[1] + gene[2]) / 2;
  h.choose("geneSearch", "2D.G3");
  await h.tick();
  await h.tick();
  let query = h.tiles.state.queries.at(-1);
  assert.equal(query.chrom, "chr2D");
  assert.equal(query.end - query.start, 100000, "a half-integer gene midpoint keeps 100kb exactly");
  assert.equal(query.start, Math.floor(midpoint - 50000));
  assert.equal(query.end, query.start + 100000);
  assert.equal(expectedLdLayer(query.end - query.start), "0.ld");

  h.click("zoom1mb");
  await h.tick();
  query = h.tiles.state.queries.at(-1);
  assert.equal(query.end - query.start, 1000000, "the 1Mb preset keeps its exact width");
  assert.equal(query.start, Math.floor(midpoint - 500000));
  assert.equal(expectedLdLayer(query.end - query.start), "5000.ld");

  h.choose("geneSearch", "2D.G3");
  await h.tick();
  await h.tick();
  query = h.tiles.state.queries.at(-1);
  assert.equal(query.end - query.start, 1000000, "same-chrom gene centering preserves the 1Mb span");
  assert.equal(query.start, Math.floor(midpoint - 500000));
});

test("loadFamily keeps an odd custom span exact instead of padding it", async () => {
  const data = fixture.makeData();
  const length = 300000003;
  data.chroms = [{ chrom: "chr1A", length }];
  const h = await bootAtlas({ data });
  assert.equal(h.error, null, h.error && h.error.stack);
  h.fire("manhattan", "wheel", { clientX: 400, clientY: 100, deltaY: -120, preventDefault() {} });
  await h.tick();
  const width = Math.round(length * 0.25);
  let query = h.tiles.state.queries.at(-1);
  assert.equal(query.chrom, "chr1A");
  assert.equal(query.end - query.start, width, "the custom odd wheel span stays exact");
  assert(Number.isInteger(query.start) && Number.isInteger(query.end));
  assert.equal(h.get("zoom100kb").getAttribute("aria-pressed"), "false");

  const target = h.data.families.find((family) => family.trait === "PH_M_cm_std"
    && family.mask === "protein" && family.method === "skat");
  assert(target, "target family exists");
  h.choose("traitSelect", target.trait);
  await h.tick();
  await h.tick();
  query = h.tiles.state.queries.at(-1);
  const expectedStart = Math.floor(Number(target.leadPosition) - width / 2);
  assert.equal(query.end - query.start, width, "loadFamily keeps the odd custom span exact");
  assert.equal(query.start, expectedStart);
  assert.equal(query.end, expectedStart + width);
});

test("genuinely custom drag intervals keep their fractional bounds", async () => {
  const { data, length } = denseManhattanFixture();
  const h = await bootAtlas({ data, tiles: fixture.makeTiles(data) });
  assert.equal(h.error, null, h.error && h.error.stack);
  h.fire("manhattan", "mousedown", { button: 0, clientX: 300, clientY: 100 });
  h.fire("manhattan", "mousemove", { clientX: 500, clientY: 100 });
  h.fire("manhattan", "mouseup", { clientX: 500, clientY: 100 });
  await h.tick();
  const query = h.tiles.state.queries.at(-1);
  const startPosition = (300 - 56) / 828 * length;
  const endPosition = (500 - 56) / 828 * length;
  assert.equal(query.chrom, "chr1A");
  assert.equal(query.start, Math.floor(startPosition));
  assert.equal(query.end, Math.ceil(endPosition));
  assert.equal(query.end - query.start, Math.ceil(endPosition) - Math.floor(startPosition));
  assert.equal(h.get("zoom100kb").getAttribute("aria-pressed"), "false");
});

test("burden-only lite presentation defaults to gene burden and removes LD wording", async () => {
  const h = await bootAtlas({ data: burdenOnlyAtlasData() });
  assert.equal(h.error, null, h.error && h.error.stack);
  assert.equal(h.get("kindLd").hidden, true);
  assert.equal(h.get("kindLd").disabled, true);
  assert.equal(h.get("kindLd").textContent, "");
  assert.equal(h.get("kindR").getAttribute("aria-pressed"), "true");
  assert.equal(h.get("kindR2").getAttribute("aria-pressed"), "false");
  assert.equal(h.get("panelDTitle").innerHTML, '<span class="letter">D</span>');
  assert.match(h.get("heatmap").getAttribute("aria-label"), /gene-burden/i);
  assert.doesNotMatch(h.get("heatmap").getAttribute("aria-label"), /\bLD\b|linkage/i);
  assert.match(h.get("directoryLabelText").textContent, /burden \.bc folder \(optional\)/i);
  assert.doesNotMatch(h.get("directoryLabelText").textContent, /full data/i);
  assert.match(h.get("directory").getAttribute("aria-label"), /burden \.bc/i);
  assert.match(h.get("edition").textContent, /embedded gene burden/i);
  assert.doesNotMatch(h.get("edition").textContent, /\bLD\b/i);
  assert.equal(h.get("heatNote").textContent, "Use Lead gene ±50 kb to open an embedded view.");
  assert.doesNotMatch(h.get("heatNote").textContent, /84|\bLD\b|density/i);
  assert.doesNotMatch(h.get("tileMeta").textContent, /84|\bLD\b|density/i);
  assert.equal(h.get("tileMeta").textContent, "Gene burden");
  assert.equal(h.get("heatmap").hidden, true, "Genome burden-only D collapses instead of drawing a blank guide");
  assert.equal(h.get("heatLegend").hidden, true);
  assert.equal(h.ops("heatmap").filter((call) => call.name === "fillText").length, 0,
    "collapsed D does not paint an empty messaging canvas");

  h.get("directory").files = [{ name: "chr2D.protein.1981.bc" }];
  h.fire("directory", "change");
  assert.equal(h.tiles.state.attached, 1);
  assert.match(h.get("dirStatus").textContent, /local burden files loaded/i);
  assert.doesNotMatch(h.get("dirStatus").textContent, /\bLD\b|full data/i);
});

test("optional WapBurdenFiles in lite are not mistaken for local files and keep r/r² switches usable", async () => {
  const data = fixture.makeData();
  for (const info of Object.values(data.lite.chromosomes)) info.burden = {};
  const embedded = {
    "chr2D.protein.1981.bc": "H4sIAAAA",
    "chr2D.protein.1981.genes.tsv": "H4sIAAAA",
  };
  const h = await bootAtlas({ data, burdenFiles: embedded });
  assert.equal(h.error, null, h.error && h.error.stack);
  assert.equal(h.tiles.state.attached, 0, "the embedded base64 map is not attached as a local folder");
  assert.equal(h.get("kindLd").hidden, false);
  h.tiles.query = async (options) => {
    h.tiles.state.queries.push({ ...options });
    return {
      positions: [Number(options.start)], genes: ["2D.G3"], values: new Float32Array([1]),
      resolution: 0, note: `Mock ${options.kind} ${options.chrom}`,
    };
  };
  h.click("kindR");
  await h.tick();
  assert.equal(h.tiles.state.queries.at(-1).kind, "r");
  assert.equal(h.get("kindR").getAttribute("aria-pressed"), "true");
  assert.equal(h.get("kindR2").getAttribute("aria-pressed"), "false");
  h.click("kindR2");
  await h.tick();
  assert.equal(h.tiles.state.queries.at(-1).kind, "r2");
  assert.equal(h.get("kindR").getAttribute("aria-pressed"), "false");
  assert.equal(h.get("kindR2").getAttribute("aria-pressed"), "true");
  const cachedQueries = h.tiles.state.queries.length;
  h.click("kindR");
  await h.tick();
  assert.equal(h.tiles.state.queries.length, cachedQueries,
    "selecting r again reuses the per-chromosome Genome summary cache");
  assert.equal(h.get("kindR").getAttribute("aria-pressed"), "true");
  assert.equal(h.get("kindR2").getAttribute("aria-pressed"), "false");
});

test("burden-only Lead button opens a window in one click; r² toggles and reset restores r", async () => {
  const h = await bootAtlas({ data: burdenOnlyAtlasData() });
  assert.equal(h.error, null, h.error && h.error.stack);
  h.tiles.query = async (options) => {
    h.tiles.state.queries.push({ ...options });
    return {
      positions: [Number(options.start)], genes: ["2D.G3"], values: new Float32Array([1]),
      resolution: 0, note: `Mock one-gene ${options.kind} ${options.chrom}`,
    };
  };
  h.click("jumpLead");
  await h.tick();
  let query = h.tiles.state.queries.at(-1);
  assert.equal(query.chrom, "chr2D");
  assert.equal(query.start, 249950000);
  assert.equal(query.end, 250049999);
  assert.equal(query.kind, "r");
  assert.equal(h.get("tileMeta").textContent, "1 tested gene");
  assert.equal(h.get("heatNote").textContent,
    "Only one tested gene in this window (trait n=1,981). Correlation needs two.");
  assert.equal(h.get("heatmap").hidden, true, "a no-pairs window collapses instead of an empty triangle");
  assert.equal(h.get("heatLegend").hidden, true);
  assert.doesNotMatch(h.get("heatNote").textContent, /\bLD\b|density/i);

  h.click("kindR2");
  await h.tick();
  assert.equal(h.get("kindR").getAttribute("aria-pressed"), "false");
  assert.equal(h.get("kindR2").getAttribute("aria-pressed"), "true");
  assert.equal(h.get("kindLd").hidden, true);
  query = h.tiles.state.queries.at(-1);
  assert.equal(query.kind, "r2");
  assert.equal(h.get("tileMeta").textContent, "1 tested gene");
  assert.equal(h.get("heatmap").hidden, true);
  assert.equal(h.get("heatNote").textContent,
    "Only one tested gene in this window (trait n=1,981). Correlation needs two.");

  h.click("resetButton");
  await h.tick();
  await h.tick();
  assert.equal(h.get("kindR").getAttribute("aria-pressed"), "true");
  assert.equal(h.get("kindR2").getAttribute("aria-pressed"), "false");
  assert.equal(h.get("kindLd").hidden, true);
  assert.equal(h.get("heatmap").hidden, true);
  assert.equal(h.get("heatNote").textContent, "Use Lead gene ±50 kb to open an embedded view.");
  assert.equal(h.get("tileMeta").textContent, "Gene burden");
});

test("an empty tested-gene window is unavailable correlation data, not an untested-gene claim", async () => {
  const h = await bootAtlas({ data: burdenOnlyAtlasData() });
  assert.equal(h.error, null, h.error && h.error.stack);
  h.tiles.query = async (options) => {
    h.tiles.state.queries.push({ ...options });
    return { positions: [], genes: [], values: new Float32Array(0), resolution: 0, note: "Mock empty window" };
  };
  h.click("jumpLead");
  await h.tick();
  assert.equal(h.get("heatNote").textContent,
    "No correlation data for gene burden in this window (trait n=1,981).");
  assert.equal(h.get("tileMeta").textContent, "Unavailable");
  assert.equal(h.get("heatmap").hidden, true);
});

test("full edition keeps the LD presentation when embedded lite LD windows are empty", async () => {
  const data = burdenOnlyAtlasData();
  data.version = "full";
  const h = await bootAtlas({ data });
  assert.equal(h.error, null, h.error && h.error.stack);
  assert.equal(h.get("kindLd").hidden, false);
  assert.equal(h.get("kindLd").disabled, false);
  assert.match(h.get("kindLd").textContent, /Common LD r²/);
  assert.equal(h.get("kindLd").getAttribute("aria-pressed"), "true");
  assert.equal(h.get("kindR").getAttribute("aria-pressed"), "false");
  assert.equal(h.get("panelDTitle").innerHTML, '<span class="letter">D</span>');
  assert.equal(h.get("heatmap").getAttribute("title"), "Common LD r² · WAP n=1,993");
  assert.equal(h.get("heatmap").getAttribute("aria-label"), "Common LD r² · WAP n=1,993");
  assert.match(h.get("directoryLabelText").textContent, /Load full data folder/);
  assert.match(h.get("heatLegend").innerHTML, /Common LD r²/);
  assert.match(h.get("heatLegend").innerHTML, /linear-gradient/);
  assert.equal(h.get("heatNote").textContent, "Per-chromosome LD reader unavailable.");
  assert.match(h.get("edition").textContent, /Full edition/i);
});

test("genome D draws real per-chromosome LD triangles without a mean curve", async () => {
  const data = fixture.makeData();
  const target = "chr2D";
  const targetLength = data.chroms.find((item) => item.chrom === target).length;
  const positions = [];
  for (let position = 2000000; position < targetLength; position += 2000000) positions.push(position);
  const values = new Float32Array(positions.length * positions.length);
  values.fill(0.4);
  const base = fixture.makeTiles(data);
  const tiles = {
    state: base.state,
    attach: base.attach,
    genomeLd(chrom) {
      return chrom === target
        ? { positions: positions.slice(), values, resolution: 2000000, maxDistance: 100000000 }
        : { positions: [], values: new Float32Array(0), resolution: 2000000, maxDistance: 100000000 };
    },
    query: base.query.bind(base),
  };
  const h = await bootAtlas({ data, tiles });
  assert.equal(h.error, null, h.error && h.error.stack);
  assert.equal(h.tiles.state.queries.length, 0, "Genome does not request per-window pair matrices");
  const calls = h.ops("heatmap");
  const trace = calls.filter((call) => ["moveTo", "lineTo"].includes(call.name)
    && String(call.strokeStyle).toLowerCase() === "#ad371f");
  assert.equal(trace.length, 0, "the old mean r² curve is gone");
  assert.equal(calls.filter((call) => call.name === "fillRect"
    && String(call.fillStyle).toLowerCase() === "#edf1f3").length, 0,
    "SNP-pair counts are not drawn as gene-density bars");
  assert(cellFills(h).length > 0, "Genome LD triangles contain real colored cells");
  assert.equal(h.get("tileMeta").textContent, "", "the Genome heading is not repeated as meta");
  assert.equal(h.get("heatNote").textContent,
    "Per-chromosome true LD triangles · 2Mb pairs · ≤100Mb.");
  assert.match(h.get("heatLegend").innerHTML, /Common LD r²/);
  assert.match(h.get("heatLegend").innerHTML, /linear-gradient/);
  assert.doesNotMatch(h.get("heatLegend").innerHTML, /Mean LD|Gene density/);
  const labels = calls.filter((call) => call.name === "fillText").map((call) => String(call.args[0]));
  assert(!labels.includes("Density"), "the spurious density label is removed");
  assert(!labels.includes("1.00"), "no mean-r² scale remains on the overview");
  const fill = cellFills(h)[0].args.slice(0, 4).map(Number);
  h.fire("heatmap", "mousemove", {
    clientX: fill[0] + fill[2] / 2, clientY: fill[1] + fill[3] / 2,
  });
  assert.equal(h.get("tip").hidden, false);
  assert.match(h.get("tip").textContent, /Common LD r²: 0\.400/);
  assert.match(h.get("tip").textContent, /WAP n=1,993/);
  assert.doesNotMatch(h.get("tip").textContent, /Mean LD r²|gene density/i);
  assert.equal(h.get("panelDTitle").innerHTML, '<span class="letter">D</span>');
  assert.equal(h.get("heatmap").getAttribute("title"), "Common LD r² · WAP n=1,993");
  assert.equal(h.get("heatmap").getAttribute("aria-label"), "Common LD r² · WAP n=1,993");
});

test("Genome keeps the selected burden kind without jumping and reuses summaries across navigation", async () => {
  const h = await bootAtlas();
  assert.equal(h.error, null, h.error && h.error.stack);
  const family = familyOf(h.data, "PH_M_cm_mean", "protein", "skat");
  assert.equal(h.get("kindLd").getAttribute("aria-pressed"), "true");
  assert.equal(h.get("tileMeta").textContent, "");
  assert.equal(h.tiles.state.queries.length, 0);

  const initialCenter = h.get("centerInput").value;
  h.click("kindR");
  await h.tick();
  const genomeR = h.tiles.state.queries.slice();
  assert.equal(genomeR.length, h.data.chroms.length, "Genome reads every chromosome once for r");
  assert.equal(h.get("kindR").getAttribute("aria-pressed"), "true");
  assert.equal(h.get("zoomGenome").getAttribute("aria-pressed"), "true",
    "selecting r in Genome stays in Genome instead of jumping to the lead");
  assert.equal(h.get("zoom100kb").getAttribute("aria-pressed"), "false");
  assert.equal(h.get("centerInput").value, initialCenter);
  for (const query of genomeR) {
    const length = h.data.chroms.find((item) => item.chrom === query.chrom).length;
    assert.equal(query.kind, "r");
    assert.equal(query.start, 1);
    assert.equal(query.end, length);
    assert.equal(query.mask, family.mask);
    assert.equal(query.n, family.n);
    assert.equal(query.width, 192);
    assert.equal(query.lite, h.data.lite);
  }
  assert.equal(new Set(genomeR.map((query) => query.chrom)).size, h.data.chroms.length);
  assert.equal(h.get("panelDTitle").innerHTML, '<span class="letter">D</span>');
  assert.equal(h.get("tileMeta").textContent, "Gene burden r · trait n=1,981");
  assert.match(h.get("heatmap").getAttribute("title"), /^Gene burden r · trait n=1,981$/);
  assert.match(h.get("heatmap").getAttribute("aria-label"), /gene-burden r overview/i);
  assert.doesNotMatch(h.get("heatmap").getAttribute("title"), /Common LD|LD r²|WAP n/);
  assert.match(h.get("heatNote").textContent, /No per-chromosome gene-burden r pairs within ≤10Mb\./);

  h.click("kindR2");
  await h.tick();
  assert.equal(h.tiles.state.queries.length, h.data.chroms.length * 2,
    "Genome reads every chromosome once for r²");
  assert.equal(h.get("kindR2").getAttribute("aria-pressed"), "true");
  assert.equal(h.get("zoomGenome").getAttribute("aria-pressed"), "true");
  assert.match(h.get("heatmap").getAttribute("title"), /^Gene burden r² · trait n=1,981$/);
  assert.doesNotMatch(h.get("heatmap").getAttribute("title"), /Common LD|LD r²|WAP n/);

  const cachedR2 = h.tiles.state.queries.length;
  h.click("kindR");
  await h.tick();
  assert.equal(h.tiles.state.queries.length, cachedR2, "returning to r reuses its Genome summaries");
  assert.equal(h.get("kindR").getAttribute("aria-pressed"), "true");
  assert.match(h.get("heatmap").getAttribute("title"), /^Gene burden r · trait n=1,981$/);

  h.click("zoom1mb");
  await h.tick();
  const zoomQuery = h.tiles.state.queries.at(-1);
  assert.equal(zoomQuery.kind, "r", "leaving Genome keeps the selected kind");
  assert.equal(h.get("zoom1mb").getAttribute("aria-pressed"), "true");
  assert.equal(h.get("kindR").getAttribute("aria-pressed"), "true");

  const afterZoom = h.tiles.state.queries.length;
  h.click("zoomGenome");
  await h.tick();
  assert.equal(h.tiles.state.queries.length, afterZoom,
    "returning to Genome reuses summaries rather than redrawing queries");
  assert.equal(h.get("kindR").getAttribute("aria-pressed"), "true");
  assert.equal(h.get("zoomGenome").getAttribute("aria-pressed"), "true");

  h.choose("chromSelect", "");
  await h.tick();
  assert.equal(h.get("kindR").getAttribute("aria-pressed"), "true",
    "All chromosomes keeps the selected kind");
  assert.equal(h.tiles.state.queries.length, afterZoom);

  h.choose("chromSelect", "chr2D");
  await h.tick();
  assert.equal(h.get("kindR").getAttribute("aria-pressed"), "true",
    "chromosome navigation keeps the selected kind");
  assert.equal(h.get("zoomChr").getAttribute("aria-pressed"), "true");
  assert.equal(h.tiles.state.queries.at(-1).kind, "r");

  const beforeGenome = h.tiles.state.queries.length;
  h.click("zoomGenome");
  await h.tick();
  assert.equal(h.tiles.state.queries.length, beforeGenome);
  assert.equal(h.get("kindR").getAttribute("aria-pressed"), "true");
  assert.match(h.get("heatmap").getAttribute("title"), /^Gene burden r · trait n=1,981$/);
});

test("Genome gene-burden overview draws binned r/r² cells, signed tooltips and invalidates on attach", async () => {
  const data = fixture.makeData();
  familyOf(data, "PH_M_cm_mean", "protein", "skat").n = 1986;
  const target = "chr2D";
  const targetLength = data.chroms.find((item) => item.chrom === target).length;
  const positions = [2000000, 5000000, 261000000, 262000000];
  const genes = ["2D.G1", "2D.G2", "2D.G3", "2D.G4"];
  const pairValues = (entries, n = 4) => {
    const values = new Float32Array(n * n);
    values.fill(Number.NaN);
    for (const [i, j, value] of entries) {
      values[i * n + j] = value;
      values[j * n + i] = value;
    }
    return values;
  };
  const rValues = pairValues([[0, 0, 0.2], [0, 1, -0.6], [2, 3, 0.25]]);
  const r2Values = pairValues([[0, 0, 0.04], [0, 1, 0.36], [2, 3, 0.0625]]);
  const base = fixture.makeTiles(data);
  const genomeQueries = [];
  const tiles = {
    state: base.state,
    attach: base.attach,
    async query(options) {
      base.state.queries.push({ ...options });
      const length = data.chroms.find((item) => item.chrom === options.chrom).length;
      if (options.width === 192 && options.start === 1 && options.end === length) {
        genomeQueries.push({ ...options });
        if (options.chrom !== target) {
          return {
            positions: [], genes: [], values: new Float32Array(0),
            resolution: 0, note: `Empty genome ${options.kind}`,
          };
        }
        return {
          positions: positions.slice(), genes: genes.slice(),
          values: options.kind === "r" ? rValues : r2Values,
          resolution: 0,
          note: `Mock genome ${options.kind} decimated to 192 pixel bins (means)`,
        };
      }
      return base.query(options);
    },
  };
  const h = await bootAtlas({ data, tiles });
  assert.equal(h.error, null, h.error && h.error.stack);
  assert.equal(h.get("kindLd").getAttribute("aria-pressed"), "true");
  assert.equal(genomeQueries.length, 0, "the default LD Genome does not request burden summaries");

  h.click("kindR");
  await h.tick();
  assert.equal(genomeQueries.length, data.chroms.length);
  assert(genomeQueries.every((query) => query.n === 1986),
    "Genome burden requests carry the family's actual positive integer n");
  assert.equal(h.get("heatmap").hidden, false);
  assert.equal(h.get("tileMeta").textContent, "Gene burden r · trait n=1,986");
  assert.equal(h.get("heatmap").getAttribute("title"), "Gene burden r · trait n=1,986");
  assert.match(h.get("heatmap").getAttribute("aria-label"), /gene-burden r overview/i);
  assert.match(h.get("heatLegend").innerHTML, /Gene burden \|r\|/);
  assert.match(h.get("heatLegend").innerHTML, /Blank: missing or outside the 10 Mb burden window/);
  assert.doesNotMatch(h.get("heatLegend").innerHTML, /Common LD|beyond LD distance|lower triangle/);
  assert.equal(h.get("heatNote").textContent,
    "Per-chromosome gene-burden r pairs · ≤10Mb · binned means.");

  const calls = h.ops("heatmap");
  const fills = cellFills(h);
  assert(fills.length > 0, "Genome burden r cells are drawn");
  const chroms = data.chroms.slice().sort((a, b) => {
    const parse = (name) => {
      const match = /^chr(\d+)([A-Za-z]+)?$/.exec(String(name.chrom));
      return match ? [Number(match[1]), String(match[2] || "")] : [999, String(name.chrom)];
    };
    const [an, as] = parse(a), [bn, bs] = parse(b);
    return an - bn || as.localeCompare(bs);
  });
  const areaWidth = 828;
  const gap = Math.max(4, Math.min(14, areaWidth * 0.008));
  const usable = Math.max(10, areaWidth - gap * (chroms.length - 1));
  const total = chroms.reduce((sum, item) => sum + Number(item.length), 0);
  let x = 56;
  let targetSegment = null;
  for (const item of chroms) {
    const width = Math.max(1, usable * Number(item.length) / total);
    if (item.chrom === target) targetSegment = { x0: x, x1: x + width, width };
    x += width + gap;
  }
  assert(targetSegment);
  for (const call of fills) {
    const [fx, fy, fw, fh] = call.args.slice(0, 4).map(Number);
    assert(fx >= targetSegment.x0 - 1e-6 && fx + fw <= targetSegment.x1 + 1e-6,
      "Genome burden cells stay inside their chromosome");
    assert(fy >= 25 - 1e-6 && fy + fh <= 89 + 1e-6,
      "Genome burden cells stay inside the 10 Mb overview band");
    const color = /^rgb\((\d+),(\d+),(\d+)\)$/.exec(String(call.fillStyle));
    assert(color && Number(color[3]) > Number(color[1]) && Number(color[3]) > Number(color[2]),
      "Genome burden cells use the shared blue magnitude scale");
  }
  const bandHeight = 89 - 25;
  const cellWidth = Number(fills[0].args[2]);
  const cellHeight = Number(fills[0].args[3]);
  const distanceRows = Math.round(bandHeight / cellHeight);
  assert(distanceRows >= 4 && distanceRows <= 8,
    `Genome burden uses 4-8 distance rows, not 1 px stripes (${distanceRows})`);
  assert(cellWidth > 1, `Genome burden cells are wider than 1 px (${cellWidth})`);
  assert(fills.some((call) => Math.abs(Number(call.args[1]) - 25) < 1e-6),
    "a valid decimated diagonal-bin mean is retained at distance zero");

  const diagonal = fills
    .filter((call) => Math.abs(Number(call.args[1]) - 25) < 1e-6)
    .sort((a, b) => Number(a.args[0]) - Number(b.args[0]))[0];
  h.fire("heatmap", "mousemove", {
    clientX: Number(diagonal.args[0]) + Number(diagonal.args[2]) / 2,
    clientY: 25.5,
  });
  assert.match(h.get("tip").textContent, /Gene burden r: 0\.200/);
  assert.match(h.get("tip").textContent, /trait n=1,986/);
  assert.match(h.get("tip").textContent, /Within-bin mean · distinct gene pairs/);
  assert.doesNotMatch(h.get("tip").textContent, /Common LD|WAP n=|LD r²/);

  const offDiagonal = fills
    .filter((call) => Math.abs(Number(call.args[1]) - 49) < 1e-6)
    .sort((a, b) => Number(a.args[0]) - Number(b.args[0]))[0];
  assert(offDiagonal, "an off-diagonal pair cell at 3 Mb is drawn");
  h.fire("heatmap", "mousemove", {
    clientX: Number(offDiagonal.args[0]) + Number(offDiagonal.args[2]) / 2,
    clientY: Number(offDiagonal.args[1]) + Number(offDiagonal.args[3]) / 2,
  });
  assert.match(h.get("tip").textContent, /Gene burden r: -0\.600/,
    "r tooltips retain the sign of a negative correlation");
  assert.match(h.get("tip").textContent, /Binned mean over 1 pair/,
    "decimated tooltips describe a bin mean rather than an exact locus pair");
  assert.doesNotMatch(h.get("tip").textContent, /2D\.G1 × 2D\.G2/);
  assert.doesNotMatch(h.get("tip").textContent, /Common LD|WAP n=|LD r²/);
  h.fire("heatmap", "click", {
    clientX: Number(offDiagonal.args[0]) + Number(offDiagonal.args[2]) / 2,
    clientY: Number(offDiagonal.args[1]) + Number(offDiagonal.args[3]) / 2,
  });
  await h.tick();
  assert.equal(h.get("chromSelect").value, target, "clicking a burden segment zooms to the chromosome");
  assert.equal(h.get("zoomChr").getAttribute("aria-pressed"), "true");
  assert.equal(h.get("kindR").getAttribute("aria-pressed"), "true");
  assert.equal(h.tiles.state.queries.at(-1).kind, "r");
  assert(calls.length > 0);

  const genomeBeforeReturn = genomeQueries.length;
  h.click("zoomGenome");
  await h.tick();
  assert.equal(genomeQueries.length, genomeBeforeReturn, "returning to Genome reuses r summaries");
  assert.equal(h.get("kindR").getAttribute("aria-pressed"), "true");

  h.clearOps("heatmap");
  h.click("kindR2");
  await h.tick();
  assert.equal(genomeQueries.length, data.chroms.length * 2);
  assert.equal(h.get("kindR2").getAttribute("aria-pressed"), "true");
  assert.equal(h.get("heatmap").getAttribute("title"), "Gene burden r² · trait n=1,986");
  assert.match(h.get("heatLegend").innerHTML, /Gene burden r²/);
  assert.doesNotMatch(h.get("heatLegend").innerHTML, /Common LD|beyond LD distance|lower triangle/);
  assert.equal(h.get("heatNote").textContent,
    "Per-chromosome gene-burden r² pairs · ≤10Mb · binned means.");
  const r2Fills = cellFills(h);
  assert(r2Fills.length > 0, "Genome burden r² cells are drawn");
  const r2Diagonal = r2Fills.find((call) => Math.abs(Number(call.args[1]) - 25) < 1e-6);
  assert(r2Diagonal);
  h.fire("heatmap", "mousemove", {
    clientX: Number(r2Diagonal.args[0]) + Number(r2Diagonal.args[2]) / 2,
    clientY: 25.5,
  });
  assert.match(h.get("tip").textContent, /Gene burden r²: 0\.040/);
  assert.match(h.get("tip").textContent, /trait n=1,986/);
  assert.doesNotMatch(h.get("tip").textContent, /Common LD|WAP n=|LD r²/);

  const beforeAttach = genomeQueries.length;
  h.get("directory").files = [{ name: "chr2D.protein.1981.bc" }];
  h.fire("directory", "change");
  await h.tick();
  assert.equal(genomeQueries.length, beforeAttach + data.chroms.length,
    "attaching local files invalidates and refreshes cached Genome burden summaries");
  assert.equal(h.get("kindR2").getAttribute("aria-pressed"), "true");
  assert.equal(h.get("heatmap").getAttribute("title"), "Gene burden r² · trait n=1,986");
  assert.equal(h.get("tileMeta").textContent, "Gene burden r² · trait n=1,986");
});

test("Genome burden overview fails closed when trait n is not a positive integer", async () => {
  const data = fixture.makeData();
  familyOf(data, "PH_M_cm_mean", "protein", "skat").n = 0;
  const base = fixture.makeTiles(data);
  const h = await bootAtlas({ data, tiles: base });
  assert.equal(h.error, null, h.error && h.error.stack);
  h.click("kindR");
  await h.tick();
  assert.equal(base.state.queries.length, 0, "invalid n issues no Genome burden query");
  assert.equal(h.get("kindR").getAttribute("aria-pressed"), "true");
  assert.equal(h.get("heatmap").hidden, true);
  assert.match(h.get("heatNote").textContent, /positive integer trait n/);
  assert.doesNotMatch(h.get("heatNote").textContent, /Common LD|LD r²/);
  h.click("kindR2");
  await h.tick();
  assert.equal(base.state.queries.length, 0, "invalid n also issues no r² query");
  assert.equal(h.get("kindR2").getAttribute("aria-pressed"), "true");
});

test("Genome burden shows loading and partial query failures and retries only failed chromosomes", async () => {
  const data = fixture.makeData();
  const h = await bootAtlas({ data });
  assert.equal(h.error, null, h.error && h.error.stack);
  const requests = [];
  const genomeQueries = [];
  const lengthFor = (chrom) => Number(data.chroms.find((item) => item.chrom === chrom).length) || 1;
  const emptyResult = (options) => ({
    positions: [], genes: [], values: new Float32Array(0), resolution: 0,
    note: `No local or HTTP burden data for ${options.chrom} ${options.mask} n=${options.n} in [1,${lengthFor(options.chrom)}]; no embedded lite window covers this interval.`,
  });
  const pairResult = {
    positions: [2000000, 5000000], genes: ["1A.G1", "1A.G2"],
    values: new Float32Array([Number.NaN, 0.2, 0.2, Number.NaN]),
    resolution: 0, note: "Mock genome r",
  };
  h.tiles.query = (options) => {
    h.tiles.state.queries.push({ ...options });
    genomeQueries.push({ ...options });
    return new Promise((resolve, reject) => {
      requests.push({ options: { ...options }, resolve, reject, settled: false });
    });
  };
  h.click("kindR");
  await h.tick();
  assert.equal(genomeQueries.length, data.chroms.length);
  assert.equal(h.get("heatNote").textContent, "Loading per-chromosome gene-burden r overview…",
    "a dual edition shows loading while Genome burden summaries are pending");
  assert.equal(h.get("heatmap").hidden, true);
  const first = (chrom) => requests.find((request) => request.options.chrom === chrom && !request.settled);
  const settle = (request, result) => { request.settled = true; request.resolve(result); };
  settle(first("chr1A"), pairResult);
  settle(first("chr2D"), {
    positions: [], genes: [], values: new Float32Array(0), resolution: 0,
    note: "Burden tile read failed for chr2D.protein.1981: mock read failed",
  });
  await h.tick();
  await h.tick();
  assert.equal(h.get("heatmap").hidden, false, "usable pairs remain visible with a partial failure");
  assert.match(h.get("heatNote").textContent, /Per-chromosome gene-burden r pairs/);
  assert.match(h.get("heatNote").textContent, /Gene burden query failed for chr2D: Burden tile read failed/);
  assert.match(h.get("heatNote").textContent, /Loading remaining chromosomes/);
  assert.doesNotMatch(h.get("heatNote").textContent, /No per-chromosome gene-burden r pairs/);
  for (const request of requests) if (!request.settled) settle(request, emptyResult(request.options));
  await h.tick();
  await h.tick();
  assert.match(h.get("heatNote").textContent, /Gene burden query failed for chr2D/);
  assert.doesNotMatch(h.get("heatNote").textContent, /Loading remaining chromosomes/);

  const beforeRetry = genomeQueries.length;
  h.click("zoomGenome");
  await h.tick();
  assert.equal(genomeQueries.length, beforeRetry + 1,
    "explicit Genome re-entry retries only the failed chromosome");
  const retry = requests.at(-1);
  assert.equal(retry.options.chrom, "chr2D");
  assert.equal(retry.options.n, 1981);
  assert.match(h.get("heatNote").textContent, /Loading remaining chromosomes/);
  assert.doesNotMatch(h.get("heatNote").textContent, /Gene burden query failed/);
  retry.settled = true;
  retry.reject(new Error("mock retry exploded"));
  await h.tick();
  await h.tick();
  assert.match(h.get("heatNote").textContent, /Gene burden query failed for chr2D: Tile query failed: mock retry exploded/);
  assert.equal(h.get("heatmap").hidden, false, "usable pairs stay visible after a rejected retry");
  const afterReject = genomeQueries.length;
  await h.tick();
  await h.tick();
  assert.equal(genomeQueries.length, afterReject, "query failures do not start an automatic retry loop");

  h.click("kindR2");
  await h.tick();
  assert.equal(genomeQueries.length, afterReject + data.chroms.length,
    "a context change clears errors and loads the new kind");
  assert.equal(h.get("kindR2").getAttribute("aria-pressed"), "true");
  assert.equal(h.get("heatNote").textContent, "Loading per-chromosome gene-burden r² overview…");
  assert.doesNotMatch(h.get("heatNote").textContent, /Gene burden query failed/);
});

test("Genome burden shows loading and reader-unavailable for both editions", async () => {
  const cases = [
    { name: "dual", dual: true, data: fixture.makeData() },
    { name: "burden-only", dual: false, data: burdenOnlyAtlasData() },
  ];
  for (const { name, dual, data } of cases) {
    const base = fixture.makeTiles(data);
    const tiles = {
      state: base.state,
      attach: base.attach,
      query(options) {
        base.state.queries.push({ ...options });
        return new Promise(() => {});
      },
    };
    const h = await bootAtlas({ data, tiles });
    assert.equal(h.error, null, `${name}: ${h.error && h.error.stack}`);
    if (dual) {
      h.click("kindR");
      await h.tick();
    }
    await h.tick();
    assert.equal(h.get("kindR").getAttribute("aria-pressed"), "true", name);
    assert.equal(h.get("heatNote").textContent, "Loading per-chromosome gene-burden r overview…", name);
    assert.equal(h.get("heatmap").hidden, true, name);
    assert.doesNotMatch(h.get("heatNote").textContent, /No per-chromosome gene-burden r pairs/, name);
    h.tiles.query = undefined;
    h.click("kindR");
    await h.tick();
    assert.equal(h.get("heatNote").textContent, "Per-chromosome gene-burden tile reader is unavailable.", name);
    assert.equal(h.get("heatmap").hidden, true, name);
  }
});

test("dual single-SNP and empty windows use kind-specific notes, metadata and samples", async () => {
  const data = fixture.makeData();
  const base = fixture.makeTiles(data);
  const family = familyOf(data, "PH_M_cm_mean", "protein", "skat");
  let ldCalls = 0;
  const tiles = {
    state: base.state,
    attach: base.attach,
    async query(options) {
      base.state.queries.push({ ...options });
      if (options.kind === "ld") {
        ldCalls += 1;
        if (ldCalls === 1) {
          return {
            positions: [Number(options.start)], genes: null, values: new Float32Array([1]),
            resolution: 0, note: "Mock single SNP",
          };
        }
        return { positions: [], genes: null, values: new Float32Array(0), resolution: 0, note: "Mock empty LD" };
      }
      if (options.kind === "r") {
        return {
          positions: [Number(options.start)], genes: [family.lead], values: new Float32Array([1]),
          resolution: 0, note: "Mock single gene",
        };
      }
      return { positions: [], genes: [], values: new Float32Array(0), resolution: 0, note: "Mock empty burden" };
    },
  };
  const h = await bootAtlas({ tiles });
  assert.equal(h.error, null, h.error && h.error.stack);

  h.click("kindR");
  await h.tick();
  h.click("zoom100kb");
  await h.tick();
  assert.equal(h.get("tileMeta").textContent, "1 tested gene");
  assert.equal(h.get("heatNote").textContent,
    "Only one tested gene in this window (trait n=1,981). Correlation needs two.");
  assert.equal(h.get("panelDTitle").innerHTML, '<span class="letter">D</span>');

  h.click("kindLd");
  await h.tick();
  assert.equal(h.get("tileMeta").textContent, "1 tested SNP");
  assert.equal(h.get("heatNote").textContent,
    "Only one tested SNP in this window (WAP n=1,993). LD needs two.");
  assert.doesNotMatch(h.get("heatNote").textContent, /tested gene|\bgene\b/i);
  assert.equal(h.get("panelDTitle").innerHTML, '<span class="letter">D</span>');

  h.click("kindR2");
  await h.tick();
  assert.equal(h.get("tileMeta").textContent, "Unavailable");
  assert.equal(h.get("heatNote").textContent,
    "No correlation data for gene burden in this window (trait n=1,981).");
  assert.equal(h.get("panelDTitle").innerHTML, '<span class="letter">D</span>');

  h.click("kindLd");
  await h.tick();
  assert.equal(h.get("tileMeta").textContent, "Unavailable");
  assert.equal(h.get("heatNote").textContent,
    "No correlation data for LD in this window (WAP n=1,993).");
  assert.equal(h.get("panelDTitle").innerHTML, '<span class="letter">D</span>');
});

test("dual burden and LD tooltips, distance and blank notes keep their kind and sample size", async () => {
  const data = fixture.makeData();
  const base = fixture.makeTiles(data);
  const fractions = [0.2, 0.5, 0.8];
  const tiles = {
    state: base.state,
    attach: base.attach,
    async query(options) {
      base.state.queries.push({ ...options });
      const start = Number(options.start), end = Number(options.end);
      const positions = fractions.map((fraction) => Math.round(start + (end - start) * fraction));
      const values = new Float32Array(9).fill(0.9);
      for (let i = 0; i < 3; i += 1) values[i * 3 + i] = 1;
      return {
        positions, genes: null, values, resolution: 0, maxDistance: 1000,
        note: `Mock ${options.kind} distance`,
      };
    },
  };
  const h = await bootAtlas({ tiles });
  assert.equal(h.error, null, h.error && h.error.stack);
  h.click("zoom100kb");
  await h.tick();
  let query = h.tiles.state.queries.at(-1);
  assert.equal(query.kind, "ld");
  const interval = { start: query.start, end: query.end };
  let positions = fractions.map((fraction) => Math.round(query.start + (query.end - query.start) * fraction));
  let point = pairHoverPoint(query, positions, 0, 1);
  const ldSelected = h.get("detailsGene").textContent;
  h.fire("heatmap", "mousemove", { clientX: point.x, clientY: point.y });
  assert.equal(h.get("tip").hidden, true, "LD beyond its distance support is inert");
  h.fire("heatmap", "click", { clientX: point.x, clientY: point.y });
  assert.equal(h.get("detailsGene").textContent, ldSelected,
    "clicking LD beyond its distance support changes nothing");

  h.click("kindR");
  await h.tick();
  query = h.tiles.state.queries.at(-1);
  assert.equal(query.kind, "r");
  assert.deepEqual({ start: query.start, end: query.end }, interval, "kind switch keeps the region");
  assert.match(h.get("heatLegend").innerHTML, /Blank: diagonal, missing, or outside a gene-burden window/);
  assert.doesNotMatch(h.get("heatLegend").innerHTML, /beyond LD distance/);
  positions = fractions.map((fraction) => Math.round(query.start + (query.end - query.start) * fraction));
  point = pairHoverPoint(query, positions, 0, 1);
  h.fire("heatmap", "mousemove", { clientX: point.x, clientY: point.y });
  assert.match(h.get("tip").textContent, /Gene burden r: outside burden window/);
  assert.match(h.get("tip").textContent, /trait n=1,981/);
  assert.doesNotMatch(h.get("tip").textContent, /outside LD distance/);
  assert.equal(h.get("panelDTitle").innerHTML, '<span class="letter">D</span>');
});

test("PNG export uses compact panel letters, stats and scale keys without visible headings", async () => {
  const h = await bootAtlas({ exportCanvas: true });
  assert.equal(h.error, null, h.error && h.error.stack);
  const exportCalls = () => {
    h.click("exportButton");
    const exported = h.created.filter((element) => element.width === 1800).at(-1);
    assert(exported, "export creates a 1800 px figure canvas");
    return exported.__context().calls;
  };
  const labelsOf = (calls) => calls.filter((call) => call.name === "fillText")
    .map((call) => String(call.args[0]));
  const exportLabels = () => labelsOf(exportCalls());
  const forbidden = ["WAP Association Atlas", "Gene-based Manhattan", "Gene browser", "QQ plot",
    "Lambda calibration", "Selected gene", "All analyses"];
  const assertPublicationText = (labels) => {
    for (const letter of ["A", "B", "C", "D", "E"]) assert(labels.includes(letter), `PNG keeps panel letter ${letter}`);
    for (const title of forbidden) assert(!labels.some((value) => value.includes(title)), `PNG omits heading ${title}`);
    assert(labels.some((value) => /^λ before .* · λ after .* · 1,981 samples$/.test(value)),
      "PNG keeps lambda stats and sample size");
    assert(labels.some((value) => value.startsWith("Threshold −log10 p =")), "PNG keeps the threshold");
    for (const field of ["Gene  ", "Position  ", "Before  ", "After  ", "Change  "]) {
      assert(labels.some((value) => value.startsWith(field)), `PNG keeps selected ${field.trim()} value`);
    }
  };
  let labels = exportLabels();
  assertPublicationText(labels);
  assert(labels.includes("Common LD r² · WAP n=1,993"),
    "Genome PNG names the Common LD overview and WAP n without a D title");
  const contextCalls = exportCalls();
  const contextLabel = h.get("printContext").textContent;
  const contextCall = contextCalls.find((call) => call.name === "fillText"
    && String(call.args[0]) === contextLabel);
  const thresholdCall = contextCalls.find((call) => call.name === "fillText"
    && String(call.args[0]).startsWith("Threshold −log10 p ="));
  assert(contextCall && thresholdCall, "PNG keeps the trait/mask/test/view context beside the threshold key");
  assert.equal(contextCall.font, "8px Arial, Helvetica, sans-serif",
    "PNG context is tiny and regular-weight");
  assert.equal(contextCall.args[2], thresholdCall.args[2],
    "PNG context shares the existing A legend baseline instead of adding a band");
  const bLetterCall = contextCalls.find((call) => call.name === "fillText" && String(call.args[0]) === "B");
  const lambdaCall = contextCalls.find((call) => call.name === "fillText"
    && String(call.args[0]).startsWith("λ before"));
  assert(bLetterCall && lambdaCall, "PNG draws the B letter and lambda stats");
  assert(lambdaCall.args[1] - bLetterCall.args[1] >= 24,
    "PNG leaves a clear gap between the B letter and lambda text");
  const dLetterCall = contextCalls.find((call) => call.name === "fillText" && String(call.args[0]) === "D");
  const eLetterCall = contextCalls.find((call) => call.name === "fillText" && String(call.args[0]) === "E");
  assert(dLetterCall && eLetterCall, "PNG draws the D and E letters");
  assert.equal(eLetterCall.args[2], dLetterCall.args[2],
    "PNG aligns the D and E letters on the same top line");

  h.click("kindR");
  await h.tick();
  h.click("zoom100kb");
  await h.tick();
  labels = exportLabels();
  assertPublicationText(labels);
  assert(labels.includes("Gene burden |r| · trait n=1,981"),
    "PNG burden scale reports |r| and the trait sample size");
  assert(labels.includes("0") && labels.includes("1"), "PNG burden scale shows its 0..1 endpoint values");
  assert(labels.includes("Blank: diagonal, missing, or outside a gene-burden window"),
    "PNG burden scale explains blank cells");

  h.click("kindLd");
  await h.tick();
  labels = exportLabels();
  assertPublicationText(labels);
  assert(labels.includes("Common LD r² · WAP n=1,993"),
    "PNG LD scale reports common LD and WAP n");
  assert(labels.includes("0") && labels.includes("1"), "PNG LD scale shows its endpoint values");
  assert(labels.includes("Blank: lower triangle, diagonal, missing, or beyond LD distance"),
    "PNG LD scale explains blank cells");
  assert(!labels.some((value) => value.startsWith("D  ")), "PNG D has a letter, not a title");
});

test("PNG export retains the clone key and selected values without headings", async () => {
  const h = await bootAtlas({ data: rhtCloneData(), clones: rhtCloneIndex(), exportCanvas: true });
  assert.equal(h.error, null, h.error && h.error.stack);
  h.click("exportButton");
  const exported = h.created.filter((element) => element.width === 1800).at(-1);
  assert(exported, "export creates a 1800 px figure canvas");
  const labels = exported.__context().calls
    .filter((call) => call.name === "fillText").map((call) => String(call.args[0]));
  assert(labels.includes("◆ Plant architecture"), "PNG keeps the teal plant-architecture clone key");
  assert(!labels.includes("WAP Association Atlas"));
  assert(!labels.includes("Selected gene"));
  assert(!labels.includes("F  All analyses"));
  for (const prefix of ["Gene  ", "Position  ", "Before  ", "After  ", "Change  "]) {
    assert(labels.some((value) => value.startsWith(prefix)), `PNG keeps ${prefix.trim()} for the selected clone`);
  }
});

test("full edition on file:// gives a one-line instruction to load the full data folder", async () => {
  const data = burdenOnlyAtlasData();
  data.version = "full";
  const base = fixture.makeTiles(data);
  const noLocalTiles = {
    state: base.state,
    attach: base.attach,
    async query(options) {
      base.state.queries.push({ ...options });
      return {
        positions: [], genes: null, values: new Float32Array(0), resolution: 0,
        note: "No local or HTTP tile data for " + options.chrom + " LD; no embedded lite window covers this interval.",
      };
    },
  };
  const h = await bootAtlas({ data, tiles: noLocalTiles, location: { protocol: "file:" } });
  assert.equal(h.error, null, h.error && h.error.stack);
  h.click("zoom100kb");
  await h.tick();
  assert.equal(h.get("heatNote").textContent,
    "On file://, load the full data folder to view LD and burden tiles.");
  assert.equal(h.get("tileMeta").textContent, "Missing");
  assert.equal(h.get("heatmap").hidden, true);
  assert.equal(h.get("panelDTitle").innerHTML, '<span class="letter">D</span>');

  const httpData = burdenOnlyAtlasData();
  httpData.version = "full";
  const httpBase = fixture.makeTiles(httpData);
  const httpTiles = {
    state: httpBase.state,
    attach: httpBase.attach,
    async query(options) {
      httpBase.state.queries.push({ ...options });
      return {
        positions: [], genes: null, values: new Float32Array(0), resolution: 0,
        note: "No local or HTTP tile data for " + options.chrom + " LD; no embedded lite window covers this interval.",
      };
    },
  };
  const http = await bootAtlas({ data: httpData, tiles: httpTiles, location: { protocol: "http:" } });
  assert.equal(http.error, null, http.error && http.error.stack);
  http.click("zoom100kb");
  await http.tick();
  assert.doesNotMatch(http.get("heatNote").textContent, /^On file:\/\//);
  assert.match(http.get("heatNote").textContent, /No correlation data for LD in this window \(WAP n=1,993\)\./);
});

test("plant architecture UI stays quiet when no WapClones index is present", async () => {
  const h = await bootAtlas();
  assert.equal(h.error, null, h.error && h.error.stack);
  assert.equal(h.get("cloneLegend").hidden, true);
  assert.equal(h.get("cloneLegendA").hidden, true);
  assert.equal(h.get("geneChooser").hidden, true);
  assert.equal(h.get("geneList").innerHTML, "");
  assert(!textLabels(h).some((value) => value.includes("◆")), "no-annotation mode keeps C ID labels unchanged");
});

test("Rht-B1/D1 plant architecture annotations require a chooser, ignore WAP and search aliases", async () => {
  const h = await bootAtlas({ data: rhtCloneData(), clones: rhtCloneIndex() });
  assert.equal(h.error, null, h.error && h.error.stack);
  assert.equal(h.get("detailsGene").textContent, "2D.G3");
  assert.equal(h.get("cloneDetails"), undefined, "no large annotation panel");
  assert.match(h.get("geneList").innerHTML, /Rht-B1, Rht-D1/);
  assert.match(h.get("geneList").innerHTML, new RegExp(RHT_B));
  assert.match(h.get("geneList").innerHTML, new RegExp(RHT_D));
  assert(!h.get("geneList").innerHTML.includes("WAP-only"), "WAP records are ignored");
  assert(!h.get("geneList").innerHTML.includes("2D.G2"), "a WAP-only locus is not marked");

  h.choose("geneSearch", "WAP-only G2");
  await h.tick();
  assert.match(h.get("notice").textContent, /No gene matches/, "a WAP alias is not searchable");
  assert.equal(h.get("detailsGene").textContent, "2D.G3");

  h.choose("geneSearch", "Rht-B1");
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, "2D.G3", "a grouped name must not assign one ambiguous locus");
  assert.equal(h.get("geneChooser").hidden, false);
  assert.match(h.get("geneChooser").innerHTML, new RegExp(RHT_B));
  assert.match(h.get("geneChooser").innerHTML, new RegExp(RHT_D));
  assert.match(h.get("geneChooser").innerHTML, /plant architecture loci/);

  h.fire("geneChooser", "click", { target: chooserClickTarget(RHT_B) });
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, RHT_B);
  assert.equal(h.get("geneChooser").hidden, true);
  assert.equal(h.get("cloneDetails"), undefined, "no large annotation panel");
  assert.equal(h.createdElements, 0);

  h.choose("geneSearch", RHT_D);
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, RHT_D, "an exact ID selects directly");
});

test("Both-mode architecture tooltips cover each point, stay escaped and viewport-bound, and keep dual highlights", async () => {
  const data = manhattanHitFixture();
  const h = await bootAtlas({ data, clones: architecturePointIndex() });
  assert.equal(h.error, null, h.error && h.error.stack);
  const family = familyOf(data, "PH_M_cm_mean", "protein", "skat");
  assert.match(h.get("geneList").innerHTML, /TaARCH-G2/);
  assert.match(h.get("geneList").innerHTML, /2D\.G2/);
  assert(!h.get("geneList").innerHTML.includes("WAP-only"), "architecture display ignores WAP records");
  assert.equal(h.get("cloneDetails"), undefined, "no large annotation panel");

  h.choose("geneSearch", "TaARCH-G2");
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, "2D.G2", "the architecture alias is searchable");
  h.click("zoomChr");
  await h.tick();
  const beforePoint = manhattanValueCoordinate(h, family, "2D.G2", 14, { model: "both" });
  const afterPoint = manhattanValueCoordinate(h, family, "2D.G2", 0.2, { model: "both" });
  const expected = [
    "Clone catalogue: Architecture",
    "Gene group: TaARCH-G2",
    "ID: 2D.G2",
    "Category: <img src=x onerror=alert(2)>",
    "Relevance: indirect candidates",
    "Phenotype: Tall <script>alert(1)</script>",
    "Evidence: <b>Evidence</b>",
    "DOI: 10.0000/<script>alert(3)</script>",
    "Caveat: <i>Caveat</i> <img src=x onerror=alert(4)>",
    "",
    "Gene group: TaARCH-G2b",
    "ID: 2D.G2",
    "Category: Stature",
    "Relevance: direct candidates",
    "Phenotype: Dwarf <b>maize</b>",
    "Evidence: <i>Degron</i>",
    "DOI: 10.0000/second",
    "−log10 p  before 14.00  after 0.20",
  ].join("\n");

  h.fire("manhattan", "mousemove", { clientX: beforePoint.x, clientY: beforePoint.y });
  assert.equal(h.get("tip").textContent, expected, "Before point shows raw architecture details");
  assert.match(h.get("tip").textContent, /Relevance: indirect candidates/, "architecture relevance is shown");
  assert.equal((h.get("tip").textContent.match(/−log10 p/g) || []).length, 1,
    "association values appear once across records");
  assert(!h.get("tip").textContent.includes("WAP"));
  assert.equal(h.createdElements, 0, "annotation text does not create DOM elements");
  h.clearOps("manhattan");
  h.fire("manhattan", "mousemove", { clientX: afterPoint.x, clientY: afterPoint.y });
  assert.equal(h.get("tip").textContent, expected, "After point shows the same architecture details");

  const ordinaryPoint = manhattanCoordinate(h, family, "2D.G3", "chr2D");
  h.fire("manhattan", "mousemove", { clientX: ordinaryPoint.x, clientY: ordinaryPoint.y });
  assert.match(h.get("tip").textContent, /^PH_M_cm_mean · Protein-altering · SKAT\n2D\.G3/, "ordinary hover remains compact");
  assert.match(h.get("tip").textContent, /−log10 p/);
  assert(!h.get("tip").textContent.includes("Clone catalogue"));
  assert(!h.get("tip").textContent.includes("WAP-only G3"));

  h.fire("manhattan", "click", { clientX: beforePoint.x, clientY: beforePoint.y });
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, "2D.G2");
  assertTwoModelRings(h.ops("manhattan"), beforePoint.x, beforePoint.y, afterPoint.y, "2D.G2");
  h.clearOps("manhattan");
  h.fire("manhattan", "click", { clientX: afterPoint.x, clientY: afterPoint.y });
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, "2D.G2");
  assertTwoModelRings(h.ops("manhattan"), afterPoint.x, beforePoint.y, afterPoint.y, "2D.G2");

  h.sandbox.innerWidth = 320;
  h.sandbox.innerHeight = 160;
  h.get("tip").clientWidth = 320;
  h.get("tip").clientHeight = 180;
  h.fire("manhattan", "mousemove", { clientX: beforePoint.x, clientY: beforePoint.y });
  assert.equal(h.get("tip").style.maxWidth, "312px");
  assert.equal(h.get("tip").style.maxHeight, "152px");
  assert.equal(h.get("tip").style.left, "4px");
  assert.equal(h.get("tip").style.top, "4px");
});

test("Manhattan keeps every data-bearing architecture locus teal across views and model modes", async () => {
  const fixture = denseManhattanFixture();
  const { data, points, chrom } = fixture;
  data.genes[chrom].push(
    ["DUP_1", 200000000, 200001000, "+"],
    ["DUP_2", 200100000, 200101000, "-"],
  );
  points.before[1] = 2;
  points.after[1] = 1;
  points.before[2] = 1.8;
  points.after[2] = 0.8;
  const architecture = (gene) => ({
    source: "Architecture", gene, phenotype: "Plant height", category: "Stature",
    relevance: "direct candidates", evidence: "Functional validation", doi: "10.0/dense",
  });
  const h = await bootAtlas({
    data,
    clones: { DUP_1: [architecture("Dense architecture 1")], DUP_2: [architecture("Dense architecture 2")] },
  });
  assert.equal(h.error, null, h.error && h.error.stack);

  const check = (label, circles, diamonds) => {
    const counts = cloneShapeCounts(h);
    assert.deepEqual(counts, { circle: circles, diamond: diamonds }, `${label} marks every architecture locus`);
    const ops = h.ops("manhattan");
    const background = ops.filter((call) => call.name === "fill"
      && ["#2868a8", "#ad371f"].includes(String(call.fillStyle).toLowerCase()));
    const teal = ops.filter((call) => call.name === "fill"
      && String(call.fillStyle).toLowerCase() === CLONE_COLOR);
    assert(background.length > 0, `${label} has background points`);
    const lastBackground = ops.lastIndexOf(background[background.length - 1]);
    assert(ops.indexOf(teal[0]) > lastBackground, `${label} draws architecture markers above the point background`);
    assertCloneHaloesMatch(ops, label, 1);
  };

  check("Genome/Both", 2, 2);
  h.clearOps("manhattan");
  h.click("modelBefore");
  await h.tick();
  check("Genome/Before", 2, 0);
  h.clearOps("manhattan");
  h.click("modelAfter");
  await h.tick();
  check("Genome/After", 0, 2);
  h.clearOps("manhattan");
  h.click("modelBoth");
  await h.tick();
  check("Genome/Both restored", 2, 2);
  h.clearOps("manhattan");
  h.click("zoomChr");
  await h.tick();
  check("Chromosome/Both", 2, 2);
  // Resolved Zoom/Both fixture issue (seq10074→10086): the 1 Mb control keeps the
  // current view center, which after Chromosome view is mid-chromosome and misses
  // these 200 Mb loci. Center on DUP_1 after zooming; 100 kb then shows one locus.
  h.clearOps("manhattan");
  h.click("zoom1mb");
  await h.tick();
  h.clearOps("manhattan");
  h.choose("geneSearch", "DUP_1");
  await h.tick();
  check("Zoom/Both", 2, 2);
  h.clearOps("manhattan");
  h.click("zoom100kb");
  await h.tick();
  h.clearOps("manhattan");
  h.choose("geneSearch", "DUP_1");
  await h.tick();
  check("Zoom100kb/Both", 1, 1);
});

test("overlapping architecture points keep hover and paired selection above an ordinary rival", async () => {
  const data = manhattanHitFixture();
  const basePoints = data.pointsFor;
  data.pointsFor = function (family) {
    const points = basePoints.call(this, family);
    const target = points.genes.indexOf("2D.G2");
    const rival = points.genes.indexOf("2D.G1");
    if (target >= 0 && rival >= 0) {
      points.positions[rival] = points.positions[target];
      points.before[rival] = points.before[target];
      points.after[rival] = points.after[target];
    }
    return points;
  };
  const h = await bootAtlas({ data, clones: architecturePointIndex() });
  assert.equal(h.error, null, h.error && h.error.stack);
  const family = familyOf(data, "PH_M_cm_mean", "protein", "skat");
  h.click("zoomChr");
  await h.tick();
  const beforePoint = manhattanValueCoordinate(h, family, "2D.G2", 14, { model: "both" });
  const afterPoint = manhattanValueCoordinate(h, family, "2D.G2", 0.2, { model: "both" });

  h.fire("manhattan", "mousemove", { clientX: beforePoint.x, clientY: beforePoint.y });
  assert.match(h.get("tip").textContent, /^Clone catalogue: Architecture\n/, "the overdraw-last marker owns hover");
  assert.match(h.get("tip").textContent, /ID: 2D\.G2/);

  h.fire("manhattan", "click", { clientX: beforePoint.x, clientY: beforePoint.y });
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, "2D.G2", "the architecture locus is selected");
  assertTwoModelRings(h.ops("manhattan"), beforePoint.x, beforePoint.y, afterPoint.y, "2D.G2");
});

test("off-center hover and click inside architecture markers beat a closer background center", async () => {
  const data = manhattanHitFixture();
  const basePoints = data.pointsFor;
  data.pointsFor = function (family) {
    const points = basePoints.call(this, family);
    const target = points.genes.indexOf("2D.G2");
    const rival = points.genes.indexOf("2D.G1");
    if (target < 0 || rival < 0) return points;
    const chrom = points.chroms[target];
    let maxBefore = 0, maxAfter = 0;
    for (let i = 0; i < points.genes.length; i += 1) {
      if (points.chroms[i] !== chrom) continue;
      if (Number.isFinite(Number(points.before[i]))) maxBefore = Math.max(maxBefore, Number(points.before[i]));
      if (Number.isFinite(Number(points.after[i]))) maxAfter = Math.max(maxAfter, Number(points.after[i]));
    }
    const threshold = -Math.log10(family.threshold);
    const yMaxBefore = Math.max(1, maxBefore * 1.05, threshold * 1.06);
    const yMaxAfter = Math.max(1, maxAfter * 1.05, threshold * 1.06);
    points.positions[rival] = points.positions[target];
    points.before[rival] = points.before[target] - 2 * yMaxBefore / 246;
    points.after[rival] = points.after[target] + 2.7 * yMaxAfter / 246;
    return points;
  };
  const h = await bootAtlas({ data, clones: architecturePointIndex() });
  assert.equal(h.error, null, h.error && h.error.stack);
  const family = familyOf(data, "PH_M_cm_mean", "protein", "skat");
  h.click("zoomChr");
  await h.tick();
  const points = h.data.pointsFor(family);
  const rival = points.genes.indexOf("2D.G1");
  const ordinary = points.genes.indexOf("2D.G3");

  h.click("modelBefore");
  await h.tick();
  const beforeCenter = manhattanValueCoordinate(h, family, "2D.G2", 14, { model: "before" });
  const beforePointer = { x: beforeCenter.x, y: beforeCenter.y + 2 };
  const rivalBefore = manhattanValueCoordinate(h, family, "2D.G1", points.before[rival], { model: "before" });
  assert.ok(Math.abs(rivalBefore.y - beforePointer.y) < 1e-6, "the ordinary center lies on the pointer");
  assert.ok(Math.hypot(beforePointer.x - beforeCenter.x, beforePointer.y - beforeCenter.y) <= 2.5,
    "the pointer is inside the colored circle but not at its center");
  h.fire("manhattan", "mousemove", { clientX: beforePointer.x, clientY: beforePointer.y });
  assert.match(h.get("tip").textContent, /^Clone catalogue: Architecture\n/, "off-center circle owns hover");
  h.fire("manhattan", "click", { clientX: beforePointer.x, clientY: beforePointer.y });
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, "2D.G2", "off-center circle owns click");

  h.click("modelAfter");
  await h.tick();
  const afterCenter = manhattanValueCoordinate(h, family, "2D.G2", 0.2, { model: "after" });
  const afterPointer = { x: afterCenter.x, y: afterCenter.y - 2.7 };
  const rivalAfter = manhattanValueCoordinate(h, family, "2D.G1", points.after[rival], { model: "after" });
  assert.ok(Math.abs(rivalAfter.y - afterPointer.y) < 1e-6, "the ordinary center lies on the diamond pointer");
  const diamondDx = Math.abs(afterPointer.x - afterCenter.x), diamondDy = Math.abs(afterPointer.y - afterCenter.y);
  assert.ok(diamondDx + diamondDy <= 2.9, "the pointer is inside the colored diamond");
  assert.ok(Math.hypot(diamondDx, diamondDy) > 2.5, "the diamond pointer is outside a circle of the same size");
  h.fire("manhattan", "mousemove", { clientX: afterPointer.x, clientY: afterPointer.y });
  assert.match(h.get("tip").textContent, /^Clone catalogue: Architecture\n/, "off-center diamond owns hover");
  h.fire("manhattan", "click", { clientX: afterPointer.x, clientY: afterPointer.y });
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, "2D.G2", "off-center diamond owns click");

  const ordinaryPoint = manhattanValueCoordinate(h, family, "2D.G3", points.after[ordinary], { model: "after" });
  h.fire("manhattan", "mousemove", { clientX: ordinaryPoint.x, clientY: ordinaryPoint.y });
  assert.doesNotMatch(h.get("tip").textContent, /Clone catalogue/, "ordinary hit tests still work away from clone markers");
});

test("C marks curated plant architecture with teal symbols in rows and only diamonds in Genome", async () => {
  const data = rhtCloneData();
  const h = await bootAtlas({ data, clones: rhtCloneIndex() });
  assert.equal(h.error, null, h.error && h.error.stack);
  assert.equal(h.get("cloneLegend").hidden, true, "C drops its duplicate legend while A is visible");
  assert.equal(h.get("cloneLegend").innerHTML, "", "C does not repeat the Plant architecture key");
  assert.equal(h.get("cloneLegendA").hidden, false, "panel A carries the clone legend");
  assert.match(h.get("cloneLegendA").innerHTML, /◆/);
  assert.match(h.get("cloneLegendA").innerHTML, /Plant architecture/);
  assert.match(h.get("cloneLegendA").innerHTML, /#008b8b/i);

  const overview = h.ops("genes");
  const cloneStrokes = overview.filter((call) => call.name === "stroke"
    && (String(call.strokeStyle).toLowerCase() === CLONE_COLOR
      || String(call.strokeStyle).toLowerCase() === "#ffffff"));
  assert.equal(cloneStrokes.length, 0,
    "Genome clone markers draw no vertical stripes or white stripe underlays");
  assert.equal(overview.filter((call) => call.name === "fillRect"
    && String(call.fillStyle).toLowerCase() === CLONE_COLOR).length, 0,
    "Genome clones add no clone-colored rectangles");
  assert(!textLabels(h).some((value) => value.includes("Rht-B1") || value.includes("◆")),
    "Genome markers do not add architecture ID labels");
  const overviewMarkers = filledMarkerShapes(overview, CLONE_COLOR);
  assert.equal(overviewMarkers.length, 2, "Genome gets one architecture diamond per locus");
  assert(overviewMarkers.every((marker) => marker.shape === "diamond"), "the overview symbol matches the legend");
  assert(overviewMarkers.every((marker) => Math.abs(marker.radius - 2.7) < 0.01), "overview diamonds keep their 2.7px core");
  assertCloneHaloesMatch(overview, "C Genome overview");
  const overviewHalos = filledMarkerShapes(overview, "#ffffff");
  assert(overviewHalos.every((halo) => Math.abs(halo.radius - 4.1) < 0.01), "overview diamonds keep their 4.1px white halo");
  const densityBars = overview.filter((call) => call.name === "fillRect"
    && String(call.fillStyle).toLowerCase() === "#92a8b6");
  const overviewFills = overview.filter((call) => call.name === "fill"
    && String(call.fillStyle).toLowerCase() === CLONE_COLOR);
  assert(overview.indexOf(overviewFills[0]) > overview.lastIndexOf(densityBars[densityBars.length - 1]),
    "architecture overview markers are overdraw-last");

  h.clearOps("genes");
  h.choose("geneSearch", RHT_B);
  await h.tick();
  const rowCalls = h.ops("genes");
  const marked = rowCalls.filter((call) => call.name === "fillText"
    && String(call.args[0]) === `${RHT_B} ◆`);
  assert.equal(marked.length, 1, "the exact indexed ID gets the architecture symbol in C");
  assert.equal(String(marked[0].fillStyle).toLowerCase(), CLONE_COLOR, "architecture ID text is teal");
  const cloneBars = rowCalls.filter((call) => call.name === "fillRect"
    && String(call.fillStyle).toLowerCase() === CLONE_COLOR);
  assert.equal(cloneBars.length, 1, "the detailed architecture row gets one teal span");
  const rowCenter = (300000000 + 300002000) / 2;
  const rowViewStart = rowCenter - 50000;
  const rowX = 56 + (300000000 - rowViewStart) / 100000 * 828;
  const rowWidth = 2000 / 100000 * 828;
  assert.ok(Math.abs(cloneBars[0].args[0] - rowX) < 1e-6, "the teal row starts at the gene start");
  assert.ok(Math.abs(cloneBars[0].args[2] - rowWidth) < 1e-6, "the teal row retains the full gene span");
  const rowRects = rowCalls.filter((call) => call.name === "fillRect"
    && Math.abs(call.args[0] - cloneBars[0].args[0]) < 1e-6
    && Math.abs(call.args[2] - cloneBars[0].args[2]) < 1e-6);
  assert.equal(rowRects.length, 1, "the architecture row paints its span teal directly once");
  assert.equal(rowCalls.filter((call) => call.name === "fill").length, 1,
    "the architecture row does not duplicate the strand arrow painter");
  const rowOutline = rowCalls.find((call) => call.name === "strokeRect");
  assert(rowOutline, "the selected architecture row keeps its outline");
  assert.equal(String(rowOutline.strokeStyle).toLowerCase(), "#b58a00");
  const manLabels = h.ops("manhattan").filter((call) => call.name === "fillText").map((call) => String(call.args[0]));
  assert(!manLabels.some((value) => value.includes(RHT_B) || value.includes("Rht-B1") || value.includes("◆")),
    "architecture annotations stay out of the Manhattan labels");
});

test("C Genome clone diamonds keep one outline each and never become a striped rectangle", async () => {
  const data = fixture.makeData();
  data.genes.chr2D.push(
    ["2D.H1", 150000000, 150002000, "+"],
    ["2D.H2", 150500000, 150502000, "-"],
  );
  const record = (gene, id) => ({
    source: "Architecture", gene, phenotype: "Plant height", category: "Stature",
    relevance: "direct candidates", evidence: "Functional validation",
    doi: "10.1000/close-clone", sheet: "S2:close", row: "1", ids: [id],
  });
  const clones = {
    "2D.H1": [record("Close architecture 1", "2D.H1")],
    "2D.H2": [record("Close architecture 2", "2D.H2")],
  };
  const h = await bootAtlas({ data, clones });
  assert.equal(h.error, null, h.error && h.error.stack);
  const overview = h.ops("genes");
  const cores = filledMarkerShapes(overview, CLONE_COLOR);
  const halos = filledMarkerShapes(overview, "#ffffff");
  assert.equal(cores.length, 2, "the crowded genome keeps one diamond per clone");
  assert.equal(halos.length, 2, "each crowded clone diamond keeps one white outline");
  assert(cores.every((marker) => marker.shape === "diamond"
    && Math.abs(marker.radius - 2.7) < 0.01), "each clone keeps a single 2.7px teal diamond");
  assert(halos.every((marker) => marker.shape === "diamond"
    && Math.abs(marker.radius - 4.1) < 0.01), "each clone keeps a single 4.1px white halo");
  for (const core of cores) {
    assert(halos.some((halo) => Math.abs(halo.x - core.x) < 1e-6 && Math.abs(halo.y - core.y) < 1e-6),
      "each crowded diamond's halo stays centered on it");
  }
  assert.equal(overview.filter((call) => call.name === "stroke"
    && (String(call.strokeStyle).toLowerCase() === CLONE_COLOR
      || String(call.strokeStyle).toLowerCase() === "#ffffff")).length, 0,
  "crowded clone markers add no stripes or white underlays");
  assert.equal(overview.filter((call) => call.name === "fillRect"
    && String(call.fillStyle).toLowerCase() === CLONE_COLOR).length, 0,
  "crowded clone markers add no clone-colored rectangles");
  const order = [
    ...cores.map((shape) => ({ kind: "core", index: shape.index, x: shape.x })),
    ...halos.map((shape) => ({ kind: "halo", index: shape.index, x: shape.x })),
  ].sort((a, b) => a.index - b.index);
  assert.deepEqual(order.map((shape) => shape.kind), ["halo", "core", "halo", "core"],
    "each diamond keeps its own outline before the next crowded marker");
  const markerXs = cores.map((shape) => shape.x).sort((a, b) => a - b);
  const gap = Math.max(4, Math.min(14, 828 * 0.008));
  const total = data.chroms.reduce((sum, item) => sum + item.length, 0);
  const usable = 828 - gap * (data.chroms.length - 1);
  const expectedGap = 500000 * usable / total;
  assert.ok(Math.abs((markerXs[1] - markerXs[0]) - expectedGap) < 1e-6,
    "crowded clone diamonds keep their true chromosome coordinates");
  assert(overview.some((call) => call.name === "fillRect"
    && String(call.fillStyle).toLowerCase() === "#92a8b6"),
  "the underlying gene density remains drawn");
});

test("C detailed architecture rows overdraw labels and keep the clipped gene span", async () => {
  const fixture = geneWindowFixture();
  const h = await bootAtlas({
    data: fixture.data,
    clones: {
      GENE_C: [{
        source: "Architecture", gene: "Architecture C", phenotype: "Plant height",
        category: "Stature", relevance: "direct candidates", evidence: "Functional validation", doi: "10.0/gene-c",
      }],
    },
  });
  assert.equal(h.error, null, h.error && h.error.stack);
  h.click("jumpLead");
  await h.tick();
  const calls = h.ops("genes");
  const labels = calls.filter((call) => call.name === "fillText" && String(call.args[0]) === "GENE_C ◆");
  assert.equal(labels.length, 1, "the detailed architecture ID gets one teal symbol label");
  const halos = calls.filter((call) => call.name === "strokeText" && String(call.args[0]) === "GENE_C ◆"
    && String(call.strokeStyle).toLowerCase() === "#ffffff");
  assert.equal(halos.length, 1, "the architecture label is haloed for legibility over other rows");
  const cloneBar = calls.find((call) => call.name === "fillRect"
    && String(call.fillStyle).toLowerCase() === CLONE_COLOR);
  assert(cloneBar, "the detailed architecture row has a teal bar");
  const xFor = (position) => 56 + (position - fixture.viewStart) / (fixture.viewEnd - fixture.viewStart) * 828;
  assert.ok(Math.abs(cloneBar.args[0] - xFor(410000)) < 1e-6, "the architecture bar starts at the gene start");
  assert.ok(Math.abs(cloneBar.args[2] - (xFor(411000) - xFor(410000))) < 1e-6,
    "the architecture bar retains the full gene span");
  const sameSpanBars = calls.filter((call) => call.name === "fillRect"
    && Math.abs(call.args[0] - cloneBar.args[0]) < 1e-6
    && Math.abs(call.args[2] - cloneBar.args[2]) < 1e-6);
  assert.equal(sameSpanBars.length, 1, "the architecture span is painted teal directly without a duplicate base bar");
  const baseLabels = calls.filter((call) => call.name === "fillText" && /^GENE_[A-H]$/.test(String(call.args[0])));
  assert.equal(calls.filter((call) => call.name === "fill").length, fixture.specs.length,
    "each detailed row, including the architecture row, draws one strand arrow");
  assert(calls.indexOf(labels[0]) > calls.lastIndexOf(baseLabels[baseLabels.length - 1]),
    "the architecture label overdraws the base labels");
});

test("AllTraits cloned genes use concise legends, alias priority and C-only anchored models", async () => {
  const data = rhtCloneData();
  const h = await bootAtlas({ data, clones: allTraitsCloneIndex(), exportCanvas: true });
  assert.equal(h.error, null, h.error && h.error.stack);
  assert.match(h.get("cloneLegendA").innerHTML, /Cloned genes/);
  assert.doesNotMatch(h.get("cloneLegendA").innerHTML, /Plant architecture/);
  assert.match(h.get("cloneLegendA").innerHTML, /◆/);
  assert.match(h.get("cloneLegendA").innerHTML, /#008b8b/i);
  assert.equal(h.get("cloneLegend").hidden, true, "C still hides its duplicate legend");
  assert.match(h.get("geneList").innerHTML, /TaAnchorA/);
  assert.match(h.get("geneList").innerHTML, /Rht-B1/);
  assert(!h.get("geneList").innerHTML.includes(ANCHOR_BAD), "out-of-bounds anchored models are dropped");

  const genesBefore = h.data.genes.chr5A.map((row) => row[0]);
  h.choose("geneSearch", "Rht-B1");
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, RHT_B, "exact mapped name wins over another group alias");
  assert.equal(h.get("geneChooser").hidden, true);

  h.choose("geneSearch", "2D.G2");
  await h.tick();
  h.click("zoomChr");
  await h.tick();
  const family = familyOf(data, "PH_M_cm_mean", "protein", "skat");
  const point = manhattanCoordinate(h, family, "2D.G2", "chr2D");
  h.fire("manhattan", "mousemove", { clientX: point.x, clientY: point.y });
  let tip = h.get("tip").textContent;
  assert.match(tip, /^Clone catalogue: AllTraits/);
  assert.match(tip, /Gene group: AllTraits G2/);
  assert.match(tip, /Mapped name: AllTraits G2/);
  assert.match(tip, /Evidence: in_planta · validated in Wheat/);
  assert.match(tip, /10\.1000\/alltraits-g2/);
  assert.match(tip, /−log10 p  before /);
  assert.equal((tip.match(/−log10 p/g) || []).length, 1, "association is stated once");
  assert.doesNotMatch(tip, /Plant architecture/);
  assert.doesNotMatch(tip, /tentative/, "literature_model with HC does not imply a tentative mapping");

  h.choose("geneSearch", "Rht");
  await h.tick();
  assert.equal(h.get("geneChooser").hidden, false);
  assert.match(h.get("geneChooser").innerHTML, new RegExp(RHT_B));
  assert.match(h.get("geneChooser").innerHTML, new RegExp(RHT_D));
  assert.match(h.get("geneChooser").innerHTML, /Rht-D1/, "chooser names the actual mapped match");
  h.fire("geneChooser", "click", { target: chooserClickTarget(RHT_B) });
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, RHT_B);

  h.clearOps("manhattan");
  h.clearOps("genes");
  h.choose("geneSearch", "TaAnchorA");
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, ANCHOR_A, "mapped name finds an anchored model absent from the atlas");
  assert.equal(h.get("detailsPosition").textContent, "chr5A:300,000,000–300,002,000 +");
  assert.equal(h.get("detailsBefore").textContent, "not in this family");
  assert.equal(h.get("detailsAfter").textContent, "not in this family");
  assert.equal(h.get("detailsChange").textContent, "—", "anchored models never fabricate association values");
  assert.deepEqual(filledMarkerShapes(h.ops("manhattan"), CLONE_COLOR), [],
    "anchored models do not add Manhattan points or markers");
  assert.deepEqual(cloneShapeCounts(h), { circle: 0, diamond: 0 });
  assert.equal(h.get("geneMeta").textContent, "2 genes", "both sorted anchored models are in the C window");
  const labels = textLabels(h);
  const indexA = labels.findIndex((value) => value.includes(ANCHOR_A));
  const indexB = labels.findIndex((value) => value.includes(ANCHOR_B));
  assert(indexA >= 0 && indexB >= 0 && indexA < indexB, "C sorts anchored models by start");
  assert.deepEqual(h.data.genes.chr5A.map((row) => row[0]), genesBefore, "anchored models never mutate DATA");

  const anchorLabel = h.ops("genes").find((call) => call.name === "fillText"
    && String(call.args[0]).includes(ANCHOR_A));
  h.fire("genes", "mousemove", { clientX: anchorLabel.args[1], clientY: anchorLabel.args[2] });
  tip = h.get("tip").textContent;
  assert.match(tip, /^Clone catalogue: AllTraits/);
  assert.match(tip, /Gene group: TaAnchorA, TaAnchorB/);
  assert.match(tip, /Mapped name: TaAnchorA/);
  assert.match(tip, /no_functional_validation/);
  assert.match(tip, /unvalidated/);
  assert.match(tip, /Location: symbol_candidate · LC · tentative/);
  assert.match(tip, /Caveat: Tentative placement from a literature model/);
  assert.match(tip, /10\.1000\/anchor-a/);
  assert.match(tip, /Association: not in this family/);
  assert.doesNotMatch(tip, /−log10 p/);

  h.choose("geneSearch", ANCHOR_B);
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, ANCHOR_B, "an anchored model ID is searchable directly");
  assert.equal(h.get("detailsBefore").textContent, "not in this family");
  h.choose("geneSearch", "BadAnchor");
  await h.tick();
  assert.equal(h.get("geneChooser").hidden, true);
  assert.match(h.get("notice").textContent, /No gene matches/);

  h.click("exportButton");
  const exported = h.created.filter((element) => element.width === 1800).at(-1);
  assert(exported, "PNG export palette");
  const exportedText = exported.__context().calls.filter((call) => call.name === "fillText")
    .map((call) => String(call.args[0]));
  assert(exportedText.includes("◆ Cloned genes"), "PNG uses the cloned-gene key");
  assert(!exportedText.some((value) => value.includes("Plant architecture")), "PNG drops the legacy key");
});

test("AllTraits tentative labels require exact symbol statuses and keep HC/LC independent", async () => {
  const data = rhtCloneData();
  const chromosome = data.chroms.find((entry) => entry.chrom === "chr7A");
  chromosome.length = 700000000;
  const WAPO1 = "TraesCS7A02G481600";
  const base = 674081462;
  const cases = [
    { id: WAPO1, gene: "WAPO1", status: "literature_model", confidence: "HC", tentative: false, end: 674082918 },
    { id: "TraesCS7A02G900001", gene: "Source model", status: "source_model", confidence: "HC", tentative: false },
    { id: "TraesCS7A02G900002", gene: "Supplement match", status: "publication_supplement", confidence: "HC", tentative: false },
    { id: "TraesCS7A02G900003", gene: "Strong LC", status: "doi_and_symbol", confidence: "LC", tentative: false },
    { id: "TraesCS7A02G900004", gene: "Literature region", status: "literature_region", confidence: "HC", tentative: false },
    { id: "TraesCS7A02G900005", gene: "Unresolved", status: "unresolved", confidence: "HC", tentative: false },
    { id: "TraesCS7A02G900006", gene: "Unanchored model", status: "unanchored_model", confidence: "HC", tentative: false },
    { id: "TraesCS7A02G900007", gene: "Symbol candidate", status: "symbol_candidate", confidence: "HC", tentative: true },
    { id: "TraesCS7A02G900008", gene: "Symbol hint", status: "symbol_hint_unverified", confidence: "HC", tentative: true },
  ];
  const clones = Object.fromEntries(cases.map((entry, index) => [entry.id, [allTraitsRecord({
    gene: entry.gene, mapped_name: entry.gene,
    chrom: "chr7A", start: base + index * 2000, end: entry.end || base + index * 2000 + 1500,
    strand: "+", location_status: entry.status, model_confidence: entry.confidence,
    caution: "", doi: `10.1000/status-${index}`, row: String(index + 1),
  })]]));
  const h = await bootAtlas({ data, clones });
  assert.equal(h.error, null, h.error && h.error.stack);
  h.choose("geneSearch", "WAPO1");
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, WAPO1);

  const seen = new Map();
  for (let page = 0; page < cases.length; page += 1) {
    if (page) {
      if (h.get("geneNext").disabled) break;
      h.clearOps("genes");
      h.click("geneNext");
      await h.tick();
    }
    const calls = h.ops("genes");
    for (const entry of cases) {
      if (seen.has(entry.id)) continue;
      const label = calls.find((call) => call.name === "fillText"
        && String(call.args[0]).includes(entry.id));
      if (!label) continue;
      h.fire("genes", "mousemove", { clientX: label.args[1], clientY: label.args[2] });
      const tip = h.get("tip").textContent;
      const locationLine = tip.split("\n").find((line) => line.includes("Location: ")) || "";
      const expected = `Location: ${entry.status} · ${entry.confidence}`;
      assert(locationLine.includes(expected), `${entry.id} shows ${entry.status} with ${entry.confidence}`);
      if (entry.tentative) {
        assert(locationLine.endsWith(`${expected} · tentative`),
          `${entry.id} is tentative only from its exact symbol status`);
      } else {
        assert(!locationLine.includes("tentative"),
          `${entry.id} does not become tentative from ${entry.status} or ${entry.confidence}`);
      }
      if (entry.id === WAPO1) {
        assert.doesNotMatch(tip, /tentative/i, "WAPO1 literature_model is not marked tentative");
      }
      seen.set(entry.id, true);
    }
    if (seen.size === cases.length) break;
  }
  assert.equal(seen.size, cases.length, "all exact-status examples are reachable in C");
});

test("AllTraits supplemental anchors stay p-free and all 21 tentative models carry caveats", async () => {
  const data = rhtCloneData();
  const candidateIds = Array.from({ length: 21 },
    (_, index) => `TraesCS5A02G${String(900001 + index)}`);
  const SUPP = "TraesCS5A02G990001";
  const clones = Object.fromEntries(candidateIds.map((id, index) => {
    const start = 1000 + index * 2000;
    return [id, [allTraitsRecord({
      gene: "Tentative candidates", mapped_name: `Tentative ${String(index + 1).padStart(2, "0")}`,
      chrom: "chr5A", start, end: start + 1500, strand: "+",
      location_status: "symbol_candidate", model_confidence: "HC",
      caution: "symbol_candidate", doi: `10.1000/tentative-${index + 1}`,
      row: String(index + 1),
    })]];
  }));
  clones[SUPP] = [allTraitsRecord({
    gene: "Supplement-only locus", mapped_name: "SupplementOnly",
    chrom: "chr5A", start: 200000, end: 202000, strand: "-",
    location_status: "publication_supplement", model_confidence: "HC",
    evidence: "no_functional_validation", validated_in: "",
    caution: "no_functional_validation", doi: "10.1000/supplement-only",
    row: "500",
  })];
  const familyCounts = data.families.map((family) => ({ n: family.n, count: family.count }));
  const burdenTrials = Object.keys(data.lite.chromosomes["chr2D"].burden.protein);
  const h = await bootAtlas({ data, clones });
  assert.equal(h.error, null, h.error && h.error.stack);
  assert.deepEqual(h.data.families.map((family) => ({ n: family.n, count: family.count })), familyCounts,
    "AllTraits models do not alter family trial counts");
  assert.deepEqual(Object.keys(h.data.lite.chromosomes["chr2D"].burden.protein), burdenTrials,
    "AllTraits models do not alter burden trial windows");

  h.choose("geneSearch", candidateIds[0]);
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, candidateIds[0]);
  assert.equal(h.get("detailsBefore").textContent, "not in this family");
  assert.equal(h.get("detailsChange").textContent, "—", "tentative anchored models never fabricate p values");

  const seen = new Set();
  for (let page = 0; page < candidateIds.length; page += 1) {
    if (page) {
      if (h.get("geneNext").disabled) break;
      h.clearOps("genes");
      h.click("geneNext");
      await h.tick();
    }
    const calls = h.ops("genes");
    for (const id of candidateIds) {
      if (seen.has(id)) continue;
      const label = calls.find((call) => call.name === "fillText"
        && String(call.args[0]).includes(id));
      if (!label) continue;
      h.fire("genes", "mousemove", { clientX: label.args[1], clientY: label.args[2] });
      const tip = h.get("tip").textContent;
      assert.match(tip, /^Clone catalogue: AllTraits/);
      assert.match(tip, /Location: symbol_candidate · HC · tentative/);
      assert.match(tip, /Caveat: symbol_candidate/);
      assert.doesNotMatch(tip, /−log10 p/);
      seen.add(id);
    }
    if (seen.size === candidateIds.length) break;
  }
  assert.equal(seen.size, 21, "every tentative model shows its caveat across C pages");

  h.clearOps("genes");
  h.choose("geneSearch", SUPP);
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, SUPP);
  assert.equal(h.get("detailsBefore").textContent, "not in this family");
  assert.equal(h.get("detailsAfter").textContent, "not in this family");
  assert.equal(h.get("detailsChange").textContent, "—", "supplement-only anchored models do not get fake p values");
  const suppLabel = h.ops("genes").find((call) => call.name === "fillText"
    && String(call.args[0]).includes(SUPP));
  assert(suppLabel, "the supplement-only anchor is shown in C");
  h.fire("genes", "mousemove", { clientX: suppLabel.args[1], clientY: suppLabel.args[2] });
  const suppTip = h.get("tip").textContent;
  assert.match(suppTip, /Location: publication_supplement · HC/);
  assert.match(suppTip, /no_functional_validation · unvalidated/);
  assert.match(suppTip, /Association: not in this family/);
  assert.doesNotMatch(suppTip, /tentative|−log10 p/);
});

test("AllTraits hover caps long record lists while keeping teal markers in Both modes", async () => {
  const data = fixture.makeData();
  const records = Array.from({ length: 12 }, (_, index) => allTraitsRecord({
    gene: "Overflow group", mapped_name: "Overflow alias", phenotype: `Trait ${index}`,
    chrom: "chr2D", start: 250000000, end: 250002000, strand: index % 2 ? "-" : "+",
    doi: `10.1000/overflow-${index}`, sheet: "S1:overflow", row: String(index + 1),
  }));
  const h = await bootAtlas({ data, clones: { "2D.G2": records } });
  assert.equal(h.error, null, h.error && h.error.stack);
  assert.match(h.get("cloneLegendA").innerHTML, /Cloned genes/);
  assert.deepEqual(cloneShapeCounts(h), { circle: 1, diamond: 1 }, "Both modes keep teal clone markers");
  h.choose("geneSearch", "Overflow alias");
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, "2D.G2");
  h.click("zoomChr");
  await h.tick();
  const family = familyOf(data, "PH_M_cm_mean", "protein", "skat");
  const point = manhattanCoordinate(h, family, "2D.G2", "chr2D");
  h.fire("manhattan", "mousemove", { clientX: point.x, clientY: point.y });
  const tip = h.get("tip").textContent;
  assert.match(tip, /^Clone catalogue: AllTraits/);
  assert.match(tip, /Mapped name: Overflow alias/);
  assert.equal((tip.match(/DOI:/g) || []).length, 4, "hover shows four records, not a dozen");
  assert.match(tip, /\+8 more records/);
  assert.equal((tip.match(/−log10 p/g) || []).length, 1);
});

test("Both-mode Manhattan hit-tests Before-only and After-only locations and marks both values", async () => {
  const data = manhattanHitFixture();
  const h = await bootAtlas({ data });
  assert.equal(h.error, null, h.error && h.error.stack);
  const family = familyOf(data, "PH_M_cm_mean", "protein", "skat");
  h.click("zoomChr");
  await h.tick();
  const beforePoint = manhattanValueCoordinate(h, family, "2D.G2", 14, { model: "both" });
  const afterPoint = manhattanValueCoordinate(h, family, "2D.G2", 0.2, { model: "both" });

  h.clearOps("manhattan");
  h.fire("manhattan", "mousemove", { clientX: beforePoint.x, clientY: beforePoint.y });
  assert.match(h.get("tip").textContent, /2D\.G2/, "a Before-only location identifies its gene");
  h.fire("manhattan", "click", { clientX: beforePoint.x, clientY: beforePoint.y });
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, "2D.G2");
  assertTwoModelRings(h.ops("manhattan"), beforePoint.x, beforePoint.y, afterPoint.y, "2D.G2");

  h.clearOps("manhattan");
  h.fire("manhattan", "click", { clientX: afterPoint.x, clientY: afterPoint.y });
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, "2D.G2", "an After-only location selects the same gene");
  assertTwoModelRings(h.ops("manhattan"), afterPoint.x, beforePoint.y, afterPoint.y, "2D.G2");

  h.click("zoomGenome");
  await h.tick();
  h.clearOps("manhattan");
  h.choose("geneSearch", "2D.G2");
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, "2D.G2");
  const searchLabel = labelCalls(h.ops("manhattan"), "2D.G2")[0];
  assert(searchLabel, "search highlights the selected gene after locating it");
  const searchX = searchLabel.textAlign === "right" ? searchLabel.args[1] + 8 : searchLabel.args[1] - 8;
  assertTwoModelRingsAtX(h.ops("manhattan"), searchX, "2D.G2");

  const cLabel = h.ops("genes").find((call) => call.name === "fillText" && String(call.args[0]) === "2D.G2");
  assert(cLabel, "search places 2D.G2 in C");
  h.clearOps("manhattan");
  h.fire("genes", "click", { clientX: cLabel.args[1], clientY: cLabel.args[2] });
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, "2D.G2");
  assertTwoModelRingsAtX(h.ops("manhattan"), searchX, "2D.G2");

  h.click("zoomGenome");
  await h.tick();
  const genomeBefore = manhattanValueCoordinate(h, family, "2D.G2", 14, { model: "both", genome: true });
  const genomeAfter = manhattanValueCoordinate(h, family, "2D.G2", 0.2, { model: "both", genome: true });
  h.clearOps("manhattan");
  h.fire("manhattan", "click", { clientX: genomeBefore.x, clientY: genomeBefore.y });
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, "2D.G2");
  assertTwoModelRings(h.ops("manhattan"), genomeBefore.x, genomeBefore.y, genomeAfter.y, "2D.G2");
});

test("Both-mode coincident highlights are distinct, low labels stay inside axes, and single modes stay single", async () => {
  const data = manhattanHitFixture();
  const h = await bootAtlas({ data });
  assert.equal(h.error, null, h.error && h.error.stack);
  const family = familyOf(data, "PH_M_cm_mean", "protein", "skat");
  h.click("zoomChr");
  await h.tick();
  const tie = manhattanValueCoordinate(h, family, "2D.G4", 0.15, { model: "both" });
  assert(tie.y > 137, "the tie sits in the low-p-score part of the plot");

  h.clearOps("manhattan");
  h.fire("manhattan", "click", { clientX: tie.x, clientY: tie.y });
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, "2D.G4");
  let ops = h.ops("manhattan");
  const beforeRings = modelRingCalls(ops, "#2868a8", tie.x, tie.y);
  const afterRings = modelRingCalls(ops, "#ad371f", tie.x, tie.y);
  assert.equal(beforeRings.length, 1);
  assert.equal(afterRings.length, 1);
  assert.equal(beforeRings[0].args[2], 7, "the Before ring uses the outer radius");
  assert.equal(afterRings[0].args[2], 4, "the After ring uses the inner radius");
  assert(beforeRings[0].args[2] - afterRings[0].args[2] > 1.6,
    "Before/After radii are separated by more than the stroke width");
  const halos = ops.filter((call) => call.name === "arc" && call.args[2] >= 2.5
    && call.strokeStyle === "#192227" && Math.abs(call.args[0] - tie.x) < 1e-6
    && Math.abs(call.args[1] - tie.y) < 1e-6);
  assert.equal(halos.length, 1, "a coincident group gets one outer halo");
  assert(halos[0].args[2] > beforeRings[0].args[2], "the halo stays outside the model rings");
  const labels = labelCalls(ops, "2D.G4");
  assert.equal(labels.length, 1, "a tied gene gets one ID label");
  const axisIndex = ops.findIndex((call) => call.name === "fillText" && String(call.args[0]) === "−log10 p");
  assert(axisIndex >= 0);
  assert(ops.indexOf(beforeRings[0]) > axisIndex, "Before ring overlays the axes");
  assert(ops.indexOf(afterRings[0]) > axisIndex, "After ring overlays the axes");
  assert(ops.indexOf(labels[0]) > axisIndex, "low-p-score label overlays the axes");
  const width = String(labels[0].args[0]).length * 6.5;
  const align = labels[0].textAlign;
  const left = align === "right" ? labels[0].args[1] - width
    : align === "center" ? labels[0].args[1] - width / 2 : labels[0].args[1];
  assert(left >= 56, "label is not clipped on the left");
  assert(left + width <= 884, "label is not clipped on the right");
  assert(labels[0].args[2] >= 14 && labels[0].args[2] <= 260, "label is not clipped vertically");

  h.clearOps("manhattan");
  h.click("modelBefore");
  await h.tick();
  assert.equal(modelRingCalls(h.ops("manhattan"), "#ad371f", tie.x).length, 0, "Before mode has no After highlight");
  assert.equal(modelRingCalls(h.ops("manhattan"), "#2868a8", tie.x).length, 1, "Before mode has one Before highlight");
  assert.equal(labelCalls(h.ops("manhattan"), "2D.G4").length, 1);

  h.clearOps("manhattan");
  h.click("modelAfter");
  await h.tick();
  assert.equal(modelRingCalls(h.ops("manhattan"), "#2868a8", tie.x).length, 0, "After mode has no Before highlight");
  assert.equal(modelRingCalls(h.ops("manhattan"), "#ad371f", tie.x).length, 1, "After mode has one After highlight");
  assert.equal(labelCalls(h.ops("manhattan"), "2D.G4").length, 1);
});

test("Both-mode near-coincident highlights keep exact centers, one outer halo and separated radii", async () => {
  const data = manhattanHitFixture();
  const base = data.pointsFor;
  data.pointsFor = function (family) {
    const points = base.call(this, family);
    const index = points.genes.indexOf("2D.G1");
    points.before[index] = 14;
    points.after[index] = 13.6;
    return points;
  };
  const h = await bootAtlas({ data });
  assert.equal(h.error, null, h.error && h.error.stack);
  const family = familyOf(data, "PH_M_cm_mean", "protein", "skat");
  h.click("zoomChr");
  await h.tick();
  const beforePoint = manhattanValueCoordinate(h, family, "2D.G1", 14, { model: "both" });
  const afterPoint = manhattanValueCoordinate(h, family, "2D.G1", 13.6, { model: "both" });
  const centerGap = Math.abs(afterPoint.y - beforePoint.y);
  assert(centerGap > 2 && centerGap <= 6, `the two centers are near-coincident (${centerGap}px)`);

  h.clearOps("manhattan");
  h.fire("manhattan", "click", { clientX: beforePoint.x, clientY: beforePoint.y });
  await h.tick();
  const ops = h.ops("manhattan");
  const beforeRings = modelRingCalls(ops, "#2868a8", beforePoint.x, beforePoint.y);
  const afterRings = modelRingCalls(ops, "#ad371f", afterPoint.x, afterPoint.y);
  assert.equal(beforeRings.length, 1, "Before keeps its actual center");
  assert.equal(afterRings.length, 1, "After keeps its actual center");
  assert.equal(beforeRings[0].args[2], 7);
  assert.equal(afterRings[0].args[2], 4);
  assert(beforeRings[0].args[2] - afterRings[0].args[2] > 1.6,
    "adjacent model rings keep the stroke separation");
  assert.equal(labelCalls(ops, "2D.G1").length, 1);

  const halos = ops.filter((call) => call.name === "arc" && call.args[2] >= 2.5
    && call.strokeStyle === "#192227" && Math.abs(call.args[0] - beforePoint.x) < 1e-6);
  assert.equal(halos.length, 1, "a near-coincident group gets one outer halo");
  assert(Math.abs(halos[0].args[1] - beforePoint.y) < 1e-6, "the outer halo follows the outer ring center");
  assert(halos[0].args[2] > beforeRings[0].args[2], "the halo stays outside both model rings");
  assert(ops.indexOf(halos[0]) < ops.indexOf(afterRings[0]),
    "the halo is painted before the inner model ring");
  assert(ops.indexOf(halos[0]) < ops.indexOf(beforeRings[0]),
    "the halo is painted before the outer model ring");
  assert.equal(h.createdElements, 0);
});

test("a different selected gene suppresses a colliding lead label and mark", async () => {
  const data = manhattanHitFixture();
  const base = data.pointsFor;
  data.pointsFor = function (family) {
    const points = base.call(this, family);
    const lead = points.genes.indexOf("2D.G3");
    const selected = points.genes.indexOf("2D.G1");
    points.positions[selected] = points.positions[lead];
    points.before[selected] = points.before[lead];
    points.after[selected] = points.after[lead];
    return points;
  };
  const h = await bootAtlas({ data });
  assert.equal(h.error, null, h.error && h.error.stack);
  const family = familyOf(data, "PH_M_cm_mean", "protein", "skat");
  const points = data.pointsFor(family);
  const lead = points.genes.indexOf("2D.G3");
  const shared = manhattanValueCoordinate(h, family, "2D.G3", points.before[lead], { model: "both" });
  h.click("zoomChr");
  await h.tick();
  h.clearOps("manhattan");
  h.fire("manhattan", "click", { clientX: shared.x, clientY: shared.y });
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, "2D.G1", "the earlier pixel owner becomes the selection");
  const ops = h.ops("manhattan");
  assert.equal(labelCalls(ops, "2D.G1").length, 1, "the selected gene keeps its label");
  assert.equal(labelCalls(ops, "2D.G3").length, 0, "the colliding lead label is suppressed");
  assert(ops.some((call) => call.name === "arc" && call.args[2] === 8.6
    && Math.abs(call.args[0] - shared.x) < 1e-6 && Math.abs(call.args[1] - shared.y) < 1e-6
    && call.strokeStyle === "#192227"), "the selection halo owns the shared pixel");
  assert(!ops.some((call) => call.name === "arc" && call.strokeStyle === "#b58a00"),
    "the colliding lead mark is suppressed");
});

test("C wide spans draw all nonclone genes as aligned strand lanes without names or pages", async () => {
  const fixtureWide = wideGeneFixture();
  const h = await bootAtlas({
    data: fixtureWide.data, exportCanvas: true,
    clones: {
      WIDE_01: [{
        source: "Architecture", gene: "Wide architecture locus", phenotype: "Test phenotype",
        category: "Test category", relevance: "direct phenotype", evidence: "Test evidence", doi: "10.0/wide",
      }],
    },
  });
  assert.equal(h.error, null, h.error && h.error.stack);
  h.clearOps("genes");
  h.click("zoomChr");
  await h.tick();
  assert.equal(h.get("genePager").hidden, true, "wide views do not expose gene pages");
  assert.equal(h.get("genePage").textContent, "");
  assert.equal(h.get("geneMeta").textContent, "60 genes", "the lane view reports every visible gene");

  const xFor = (position) => 56 + (position - 1) / (fixtureWide.length - 1) * 828;
  const colorSet = new Set(["#2868a8", "#ad371f", "#b58a00"]);
  const laneBars = (ops) => ops.filter((call) => call.name === "fillRect"
    && call.args[3] > 0 && call.args[3] <= 2.5 && colorSet.has(String(call.fillStyle).toLowerCase()));
  let calls = h.ops("genes");
  let bars = laneBars(calls);
  const visibleSpecs = fixtureWide.specs.filter(([id]) => id !== "WIDE_01");
  assert.equal(bars.length, visibleSpecs.length, "every nonclone visible gene is drawn as one thin stroke");
  assert(new Set(bars.map((call) => call.args[1])).size >= 2, "overlapping genes use compact multiple lanes");
  assert(bars.some((call) => String(call.fillStyle).toLowerCase() === "#2868a8"), "forward-strand genes retain their strand color");
  assert(bars.some((call) => String(call.fillStyle).toLowerCase() === "#ad371f"), "reverse-strand genes retain their strand color");
  for (let index = 0; index < visibleSpecs.length; index += 1) {
    const [id, start, end] = visibleSpecs[index];
    const bar = bars[index].args;
    assert.ok(Math.abs(bar[0] - xFor(start)) < 1e-6, `C lane start for ${id} is aligned to the shared bp axis`);
    assert.ok(Math.abs(bar[0] + bar[2] - xFor(end)) < 1e-6, `C lane end for ${id} is aligned to the shared bp axis`);
  }
  const labels = calls.filter((call) => call.name === "fillText").map((call) => String(call.args[0]));
  assert(!labels.some((value) => /^WIDE_/.test(value)), "wide lanes carry no gene names");
  assert(!labels.some((value) => /page \d/i.test(value)), "wide lanes carry no page text");
  assert.equal(calls.filter((call) => call.name === "fillRect"
    && String(call.fillStyle).toLowerCase() === CLONE_COLOR).length, 0,
  "the compact clone lane suppresses base and teal lane rectangles");
  assert.equal(calls.filter((call) => call.name === "strokeRect").length, 0,
    "the compact clone lane suppresses rectangular outlines");
  assert.equal(filledMarkerShapes(calls, CLONE_COLOR).length, 1,
    "curated architecture genes retain their one teal diamond marker");

  const target = fixtureWide.specs[1];
  const targetBar = bars.find((call) => Math.abs(call.args[0] - xFor(target[1])) < 1e-6).args;
  h.fire("genes", "mousemove", { clientX: targetBar[0] + targetBar[2] / 2, clientY: targetBar[1] + targetBar[3] / 2 });
  assert.match(h.get("tip").textContent, new RegExp(target[0]), "lane hover identifies the gene");
  h.clearOps("genes");
  h.fire("genes", "click", { clientX: targetBar[0] + targetBar[2] / 2, clientY: targetBar[1] + targetBar[3] / 2 });
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, target[0], "lane click selects the gene");
  calls = h.ops("genes");
  bars = laneBars(calls);
  const selectedBar = bars.find((call) => Math.abs(call.args[0] - xFor(target[1])) < 1e-6);
  assert(selectedBar, "the selected lane remains visible");
  assert.equal(String(selectedBar.fillStyle).toLowerCase(), "#b58a00", "selection is highlighted on its lane");
  assert(!calls.some((call) => call.name === "fillText" && /^WIDE_/.test(String(call.args[0]))),
    "selection does not reintroduce names in a wide view");

  const chrGeometry = bars.map((call) => call.args.slice(0, 4));
  h.clearOps("genes");
  h.click("zoom100mb");
  await h.tick();
  for (let step = 0; step < 5; step += 1) {
    h.fire("manhattan", "wheel", { clientX: 439, clientY: 100, deltaY: 500, preventDefault() {} });
  }
  h.clearOps("genes");
  h.fire("manhattan", "wheel", { clientX: 439, clientY: 100, deltaY: 0, preventDefault() {} });
  await h.tick();
  assert.equal(h.get("zoomChr").getAttribute("aria-pressed"), "false", "wheel zoom reaches a custom whole-chromosome span");
  assert.equal(h.get("genePager").hidden, true);
  calls = h.ops("genes");
  bars = laneBars(calls);
  assert.equal(bars.length, visibleSpecs.length, "the custom wide view keeps every nonclone gene");
  assert.deepEqual(bars.map((call) => call.args.slice(0, 4)), chrGeometry,
    "the explicit Chromosome and wheel/custom full-span views are geometrically equivalent");
  assert(!calls.some((call) => call.name === "fillText" && /^WIDE_/.test(String(call.args[0]))));

  h.click("exportButton");
  const exported = h.created.filter((element) => element.width === 1800).at(-1);
  assert(exported, "export creates a figure canvas");
  const exportedLabels = exported.__context().calls
    .filter((call) => call.name === "fillText").map((call) => String(call.args[0]));
  assert(exportedLabels.includes("C"), "wide PNG export keeps the C panel letter");
  assert(!exportedLabels.some((value) => /Gene browser/i.test(value)), "wide PNG export omits the C heading");
  assert(!exportedLabels.some((value) => /page \d/i.test(value)), "wide PNG export carries no stale page title");

  h.click("zoom100mb");
  await h.tick();
  h.get("centerInput").value = String(fixtureWide.specs[29][1] + 3000000);
  h.fire("centerInput", "change");
  await h.tick();
  h.clearOps("genes");
  h.click("zoom1mb");
  await h.tick();
  calls = h.ops("genes");
  const fineLabels = calls.filter((call) => call.name === "fillText").map((call) => String(call.args[0]));
  assert(fineLabels.some((value) => /^WIDE_/.test(value)), "detailed rows return at a 1 Mb span");
  assert.equal(h.get("genePager").hidden, true, "the small fine view has no multi-page pager");
});

test("C chromosome lanes keep all 3,556 genes compactly inside the plot", async () => {
  const fixtureWide = wideGeneFixture();
  const genes = Array.from({ length: 3556 }, (_, index) => {
    const start = 1 + Math.floor(index * (fixtureWide.length - 200000) / 3556);
    return [`SCALE_${String(index + 1).padStart(4, "0")}`, start, start + 100000, index % 2 ? "-" : "+"];
  });
  fixtureWide.data.genes[fixtureWide.chrom] = genes;
  fixtureWide.data.families[0].lead = genes[1778][0];
  fixtureWide.data.families[0].leadPosition = genes[1778][1];
  const h = await bootAtlas({
    data: fixtureWide.data,
    clones: {
      SCALE_3000: [{
        source: "Architecture", gene: "Dense architecture locus", phenotype: "Plant height",
        category: "Stature", relevance: "direct candidates", evidence: "Functional validation", doi: "10.0/dense",
      }],
    },
  });
  assert.equal(h.error, null, h.error && h.error.stack);
  h.clearOps("genes");
  h.click("zoomChr");
  await h.tick();
  assert.equal(h.get("geneMeta").textContent, "3,556 genes");
  assert.equal(h.get("genePager").hidden, true);
  const callList = h.ops("genes");
  const colorSet = new Set(["#2868a8", "#ad371f", "#b58a00"]);
  const bars = callList.filter((call) => call.name === "fillRect"
    && call.args[3] > 0 && call.args[3] <= 2.5 && colorSet.has(String(call.fillStyle).toLowerCase()));
  assert.equal(bars.length, 3555, "every nonclone chromosome-scale gene gets its own lane stroke");
  assert(new Set(bars.map((call) => call.args[1])).size >= 2);
  for (const call of bars) {
    assert(call.args[1] >= 7.5 && call.args[1] + call.args[3] <= 106.5,
      "compact lane packing keeps all strokes inside the C plotting area");
  }
  assert(!callList.some((call) => call.name === "fillText" && /^SCALE_/.test(String(call.args[0]))),
    "thousands of lanes carry no gene names");
  assert.equal(callList.filter((call) => call.name === "fillRect"
    && String(call.fillStyle).toLowerCase() === CLONE_COLOR).length, 0,
  "the cloned gene draws no teal lane rectangle in a 3,556-gene view");
  assert.equal(callList.filter((call) => call.name === "strokeRect").length, 0,
    "the cloned gene draws no rectangular outline in a 3,556-gene view");
  const denseCloneMarkers = filledMarkerShapes(callList, CLONE_COLOR);
  assert.equal(denseCloneMarkers.length, 1, "the dense lane keeps its architecture diamond");
  assert.equal(denseCloneMarkers[0].shape, "diamond");
  assert.ok(Math.abs(denseCloneMarkers[0].radius - 4) < 0.01, "the dense architecture diamond has a 4px radius");
  const denseHalo = filledMarkerShapes(callList, "#ffffff");
  assert.equal(denseHalo.length, 1, "the dense architecture diamond has one white halo");
  assert.equal(denseHalo[0].shape, "diamond");
  assert.ok(Math.abs(denseHalo[0].radius - 5) < 0.01, "the dense architecture halo is 1px wider than its diamond");
  assert.ok(Math.abs(denseHalo[0].x - denseCloneMarkers[0].x) < 1e-6
    && Math.abs(denseHalo[0].y - denseCloneMarkers[0].y) < 1e-6,
  "the dense architecture white halo is centered on its colored diamond");
});

test("C compact architecture diamond keeps its thin selected outline and owns off-center hit testing", async () => {
  const fixtureWide = wideGeneFixture();
  const h = await bootAtlas({
    data: fixtureWide.data,
    clones: {
      WIDE_01: [{
        source: "Architecture", gene: "Wide architecture locus", phenotype: "Test phenotype",
        category: "Test category", relevance: "direct phenotype", evidence: "Test evidence", doi: "10.0/wide-hit",
      }],
    },
  });
  assert.equal(h.error, null, h.error && h.error.stack);
  h.choose("geneSearch", "WIDE_01");
  await h.tick();
  h.clearOps("genes");
  h.click("zoomChr");
  await h.tick();
  let calls = h.ops("genes");
  const xFor = (position) => 56 + (position - 1) / (fixtureWide.length - 1) * 828;
  let markers = filledMarkerShapes(calls, CLONE_COLOR);
  assert.equal(markers.length, 1, "the compact architecture locus keeps one diamond");
  assert.ok(Math.abs(markers[0].radius - 4) < 0.01, "the compact architecture diamond is 4px radius");
  let halos = filledMarkerShapes(calls, "#ffffff");
  assert.equal(halos.length, 1, "the compact architecture diamond keeps one white halo");
  assert.ok(Math.abs(halos[0].radius - 5) < 0.01, "the halo is 1px wider than the colored diamond");
  assert.ok(Math.abs(halos[0].x - markers[0].x) < 1e-6 && Math.abs(halos[0].y - markers[0].y) < 1e-6,
    "the compact white halo is centered on its colored diamond");
  const cloneSpec = fixtureWide.specs[0];
  assert.ok(Math.abs(markers[0].x - (xFor(cloneSpec[1]) + xFor(cloneSpec[2])) / 2) < 1e-6,
    "the compact clone diamond stays on its original gene-model coordinates");
  assert.equal(calls.filter((call) => call.name === "fillRect"
    && String(call.fillStyle).toLowerCase() === CLONE_COLOR).length, 0,
  "the selected compact clone draws no teal lane rectangle");
  assert.equal(calls.filter((call) => call.name === "strokeRect").length, 0,
    "the selected compact clone draws no rectangular outline");
  const outline = calls.find((call) => call.name === "stroke"
    && String(call.strokeStyle).toLowerCase() === "#b58a00");
  assert(outline, "the selected compact clone keeps a thin diamond outline");
  assert(calls.indexOf(outline) < halos[0].index,
    "the selected diamond outline is painted before the white halo and cannot cover the diamond");
  const outlineStart = calls.slice(0, calls.indexOf(outline)).map((call) => call.name).lastIndexOf("beginPath");
  const outlinePath = calls.slice(outlineStart, calls.indexOf(outline));
  assert.equal(outlinePath.filter((call) => call.name === "moveTo").length, 1,
    "the selected clone outline is a diamond, not a rectangle");
  assert.equal(outlinePath.filter((call) => call.name === "lineTo").length, 3,
    "the selected clone outline has diamond edges");
  assert(halos[0].index < markers[0].index, "the colored diamond is painted last");

  const colorSet = new Set(["#2868a8", "#ad371f", "#b58a00"]);
  const bars = calls.filter((call) => call.name === "fillRect"
    && call.args[3] > 0 && call.args[3] <= 2.5 && colorSet.has(String(call.fillStyle).toLowerCase()));
  const target = fixtureWide.specs[1];
  const targetBar = bars.find((call) => Math.abs(call.args[0] - xFor(target[1])) < 1e-6);
  assert(targetBar, "the second wide gene remains available for selection");
  h.clearOps("genes");
  h.fire("genes", "click", { clientX: targetBar.args[0] + targetBar.args[2] / 2, clientY: targetBar.args[1] + targetBar.args[3] / 2 });
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, target[0], "the ordinary lane click still selects its gene");
  calls = h.ops("genes");
  markers = filledMarkerShapes(calls, CLONE_COLOR);
  assert.equal(markers.length, 1, "the architecture diamond remains after another gene is selected");
  const markerPoint = { x: markers[0].x, y: markers[0].y + 3.5 };
  h.fire("genes", "mousemove", { clientX: markerPoint.x, clientY: markerPoint.y });
  assert.match(h.get("tip").textContent, /^WIDE_01\n/, "an off-center compact diamond owns hover without a lane rectangle");
  h.fire("genes", "click", { clientX: markerPoint.x, clientY: markerPoint.y });
  await h.tick();
  assert.equal(h.get("detailsGene").textContent, "WIDE_01", "an off-center compact marker owns click");
});

test("D hides tile filenames but keeps stats, warnings and provenance tooltip", async () => {
  const data = fixture.makeData();
  const base = fixture.makeTiles(data);
  let note = "Local chr2D.0.ld: LD r2, all-position layer, pairs limited to 100000 bp";
  const tiles = {
    state: base.state,
    attach: base.attach,
    async query(options) {
      const result = await base.query(options);
      result.note = note;
      return result;
    },
  };
  const h = await bootAtlas({ tiles });
  assert.equal(h.error, null, h.error && h.error.stack);
  h.click("zoom1mb");
  await h.tick();
  await h.tick();
  assert.equal(h.get("heatNote").textContent,
    "LD r2, all-position layer, pairs limited to 100000 bp",
    "the successful local filename prefix is suppressed from the D note");
  assert.equal(h.get("heatNote").getAttribute("title"), note,
    "the full local dataset provenance stays available as a tooltip");
  assert.doesNotMatch(h.get("heatNote").textContent, /Local |\.ld/);

  note = "Embedded lite chr2D [1,1000000]: LD r2, all-position layer; "
    + "full burden unavailable (Missing); using embedded lite";
  h.click("zoom100kb");
  await h.tick();
  await h.tick();
  assert.equal(h.get("heatNote").textContent,
    "LD r2, all-position layer; full burden unavailable (Missing); using embedded lite",
    "the embedded lite window prefix is suppressed but its warning suffix stays");
  assert.equal(h.get("heatNote").getAttribute("title"), note,
    "the embedded dataset provenance stays available as a tooltip");
  assert.match(h.get("heatNote").textContent, /full burden unavailable/);
  assert.doesNotMatch(h.get("heatNote").textContent, /Embedded lite/);
});

test("D strips embedded full burden prefixes but keeps warnings and raw provenance", async () => {
  const data = fixture.makeData();
  const base = fixture.makeTiles(data);
  const note = "Embedded full chr7A.protein.1981.bc: burden r, mask protein, n 1981; "
    + "warning: partial bin coverage";
  const tiles = {
    state: base.state,
    attach: base.attach,
    async query(options) {
      const result = await base.query(options);
      result.note = note;
      return result;
    },
  };
  const h = await bootAtlas({ tiles });
  assert.equal(h.error, null, h.error && h.error.stack);
  h.click("zoom1mb");
  await h.tick();
  await h.tick();
  assert.equal(h.get("heatNote").textContent, "burden r, mask protein, n 1981; warning: partial bin coverage",
    "the embedded full filename prefix is suppressed while its warning stays");
  assert.equal(h.get("heatNote").getAttribute("title"), note,
    "the raw embedded full dataset title remains available as provenance");
  assert.match(h.get("heatNote").textContent, /warning: partial bin coverage/);
  assert.doesNotMatch(h.get("heatNote").textContent, /Embedded full|\.bc/);
  assert.equal(Number(h.tiles.state.queries.at(-1)?.n), 1981,
    "the dataset trial count is unchanged by display-note stripping");
});

test("wide D requests fine LD pairs, draws a true triangle, and exports no mean curve", async () => {
  const fixtureWide = wideGeneFixture();
  const h = await bootAtlas({ data: fixtureWide.data, exportCanvas: true });
  assert.equal(h.error, null, h.error && h.error.stack);
  h.clearOps("heatmap");
  h.tiles.query = async (options) => {
    h.tiles.state.queries.push({ ...options });
    const start = Number(options.start), end = Number(options.end);
    const positions = [];
    for (let position = start + 2000000; position <= end; position += 2000000) positions.push(position);
    if (positions.length < 2) positions.push(start, end);
    const count = positions.length;
    const values = new Float32Array(count * count);
    values.fill(0.4);
    return {
      positions, genes: null, values, resolution: 2000000,
      maxDistance: 10000000, note: "Fine wide mock",
    };
  };
  h.click("zoomChr");
  await h.tick();
  await h.tick();
  const query = h.tiles.state.queries.at(-1);
  assert.equal(query.kind, "ld");
  assert.equal(query.fineLd, true, "whole-chromosome LD requests pair LD instead of a mean fallback");
  assert.equal(h.get("heatmap").hidden, false, "the true LD triangle keeps the D surface visible");
  assert.match(h.get("tileMeta").textContent, /SNPs · \d[\d,]* display bins · 2,000,000 bp bins/);
  assert.equal(h.get("panelDTitle").innerHTML, '<span class="letter">D</span>');
  assert.equal(h.get("heatmap").getAttribute("title"), "Common LD r² triangle · WAP n=1,993");
  assert.equal(h.get("heatmap").getAttribute("aria-label"), "Inverted triangular common LD r² heatmap");
  assert.doesNotMatch(h.get("heatNote").textContent, /Regional mean|Zoom to ≤100 Mb|data folder/i);
  assert.match(h.get("heatLegend").innerHTML, /Common LD r²/);
  assert.match(h.get("heatLegend").innerHTML, /linear-gradient/);
  assert.doesNotMatch(h.get("heatLegend").innerHTML, /Regional mean|Mean LD/);

  const calls = h.ops("heatmap");
  const trace = calls.filter((call) => ["moveTo", "lineTo"].includes(call.name)
    && String(call.strokeStyle).toLowerCase() === "#ad371f");
  assert.equal(trace.length, 0, "no mean LD curve is drawn for a wide view");
  const fills = cellFills(h);
  assert(fills.length > 0, "wide LD is drawn as real pair-matrix cells, not a fabricated curve");
  const fill = fills[0].args.slice(0, 4).map(Number);
  h.fire("heatmap", "mousemove", {
    clientX: fill[0] + fill[2] / 2, clientY: fill[1] + fill[3] / 2,
  });
  assert.match(h.get("tip").textContent, /Common LD r²: 0\.400/);
  assert.match(h.get("tip").textContent, /WAP n=1,993/);
  assert.doesNotMatch(h.get("tip").textContent, /Regional mean|data folder/i);

  h.get("directory").files = [{ name: "chr1D.100000.ld" }];
  h.fire("directory", "change");
  await h.tick();
  assert.doesNotMatch(h.get("heatLegend").innerHTML, /Regional mean/,
    "attaching a local folder never reintroduces a mean LD fallback");
  assert.equal(h.ops("heatmap").filter((call) => ["moveTo", "lineTo"].includes(call.name)
    && String(call.strokeStyle).toLowerCase() === "#ad371f").length, 0);

  h.click("exportButton");
  const exported = h.created.filter((element) => element.width === 1800).at(-1);
  assert(exported, "export creates a figure canvas");
  const exportedLabels = exported.__context().calls.filter((call) => call.name === "fillText")
    .map((call) => String(call.args[0]));
  assert(exportedLabels.includes("Common LD r² · WAP n=1,993"),
    "wide PNG export labels the true Common LD matrix");
  assert(exportedLabels.includes("0") && exportedLabels.includes("1"));
  assert(exportedLabels.includes("Blank: lower triangle, diagonal, missing, or beyond LD distance"));
  assert(!exportedLabels.some((label) => /Regional mean|Mean LD/.test(label)));
});

test("fine outside lite LD coverage requests true pairs and never falls back to a regional mean", async () => {
  const data = fixture.makeData();
  const window = data.lite.chromosomes.chr2D.ld[0];
  data.lite.chromosomes.chr2D.ld = [];
  data.lite.chromosomes.chr2E = { ld: [window] };
  const h = await bootAtlas({ data });
  assert.equal(h.error, null, h.error && h.error.stack);
  h.tiles.query = async (options) => {
    h.tiles.state.queries.push({ ...options });
    const start = Number(options.start), end = Number(options.end);
    const positions = [0.2, 0.5, 0.8].map((fraction) => Math.round(start + (end - start) * fraction));
    const count = positions.length;
    const values = new Float32Array(count * count);
    for (let i = 0; i < count; i += 1) {
      for (let j = 0; j < count; j += 1) values[i * count + j] = i === j ? 1 : 0.4;
    }
    return {
      positions, genes: null, values, resolution: 0, maxDistance: 100000000,
      note: "Fine coverage mock",
    };
  };
  h.clearOps("heatmap");
  h.click("jumpLead");
  await h.tick();
  const query = h.tiles.state.queries.at(-1);
  assert.equal(query.kind, "ld");
  assert.equal(query.fineLd, true, "pair LD is requested outside lite coverage");
  assert.equal(h.get("heatmap").hidden, false);
  assert.equal(h.get("panelDTitle").innerHTML, '<span class="letter">D</span>');
  assert.equal(h.get("heatmap").getAttribute("title"), "Common LD r² triangle · WAP n=1,993");
  assert.doesNotMatch(h.get("heatNote").textContent,
    /outside embedded LD coverage|data folder|Zoom to ≤100 Mb|Regional mean/i);
  assert.match(h.get("heatLegend").innerHTML, /Common LD r²/);
  assert.match(h.get("heatLegend").innerHTML, /linear-gradient/);
  assert.doesNotMatch(h.get("heatLegend").innerHTML, /Regional mean/);
  assert.equal(h.ops("heatmap").filter((call) => ["moveTo", "lineTo"].includes(call.name)
    && String(call.strokeStyle).toLowerCase() === "#ad371f").length, 0,
    "no regional mean curve is drawn");
  assert(cellFills(h).length > 0, "the fine LD triangle contains real cells");

  const one = await bootAtlas({ data });
  assert.equal(one.error, null, one.error && one.error.stack);
  one.tiles.query = async (options) => {
    one.tiles.state.queries.push({ ...options });
    return { positions: [Number(options.start)], genes: null, values: new Float32Array([1]), resolution: 0, note: "Mock single SNP" };
  };
  one.click("jumpLead");
  await one.tick();
  assert.equal(one.get("heatmap").hidden, true, "a single tested SNP collapses instead of drawing a fake curve");
  assert.equal(one.get("tileMeta").textContent, "1 tested SNP");
  assert.equal(one.get("heatNote").textContent,
    "Only one tested SNP in this window (WAP n=1,993). LD needs two.");
  assert.equal(one.get("panelDTitle").innerHTML, '<span class="letter">D</span>');
});

test("all-NA density means no longer replace a missing pair LD result", async () => {
  const data = fixture.makeData();
  const window = data.lite.chromosomes.chr2D.ld[0];
  data.lite.chromosomes.chr2D.ld = [];
  data.lite.chromosomes.chr2E = { ld: [window] };
  data.density.chr2D = data.density.chr2D.map((row) => [row[0], row[1], row[2], null]);
  const h = await bootAtlas({ data });
  assert.equal(h.error, null, h.error && h.error.stack);
  h.tiles.query = async (options) => {
    h.tiles.state.queries.push({ ...options });
    return { positions: [], genes: null, values: new Float32Array(0), resolution: 0, maxDistance: 0, note: "Mock empty LD" };
  };
  h.clearOps("heatmap");
  h.click("jumpLead");
  await h.tick();
  assert.equal(h.get("heatmap").hidden, true);
  assert.equal(h.get("tileMeta").textContent, "Unavailable");
  assert.equal(h.get("panelDTitle").innerHTML, '<span class="letter">D</span>');
  assert.equal(h.get("heatNote").textContent,
    "No correlation data for LD in this window (WAP n=1,993).");
  assert.doesNotMatch(h.get("heatNote").textContent, /regional mean/i);
  const calls = h.ops("heatmap");
  const trace = calls.filter((call) => ["moveTo", "lineTo"].includes(call.name)
    && String(call.strokeStyle).toLowerCase() === "#ad371f");
  assert.equal(trace.length, 0, "no fake regional segment is drawn from all-NA bins");
  assert(!calls.some((call) => call.name === "fillText"
    && /regional mean/i.test(String(call.args[0]))),
    "the D canvas does not describe a regional mean");
});

test("sampled LD preview note stays visible and its resolution controls the LD distance limit", async () => {
  const data = fixture.makeData();
  const window = data.lite.chromosomes.chr2D.ld[0];
  data.lite.chromosomes.chr2D.ld = [];
  data.lite.chromosomes.chr2E = { ld: [window] };
  const h = await bootAtlas({ data });
  assert.equal(h.error, null, h.error && h.error.stack);
  let note = "";
  h.tiles.query = async (options) => {
    h.tiles.state.queries.push({ ...options });
    const start = Number(options.start), end = Number(options.end);
    const positions = [0.1, 0.15, 0.3, 0.7].map((fraction) => Math.round(start + (end - start) * fraction));
    const count = positions.length;
    const values = new Float32Array(count * count);
    for (let i = 0; i < count; i += 1) {
      for (let j = 0; j < count; j += 1) values[i * count + j] = i === j ? 1 : 0.8;
    }
    note = `Sampled LD preview chr2D [${start},${end}]: 15000 bp spacing; load full data for all LD.`;
    return { positions, genes: null, values, resolution: 15000, note };
  };
  h.clearOps("heatmap");
  h.click("zoom1mb");
  await h.tick();
  assert.equal(h.get("heatmap").hidden, false, "sampled LD pairs draw the true triangle");
  assert.equal(h.get("panelDTitle").innerHTML, '<span class="letter">D</span>');

  assert.match(h.get("tileMeta").textContent, /15,000 bp bins · Common LD r² · WAP n=1,993/);
  assert.equal(h.get("heatNote").textContent, note, "the sampled preview note stays visible unchanged");
  assert.match(h.get("heatLegend").innerHTML, /linear-gradient/);
  assert(cellFills(h).length > 0, "pairs inside the sampled layer distance are drawn");

  const query = h.tiles.state.queries.at(-1);
  const positions = [0.1, 0.15, 0.3, 0.7].map((fraction) => Math.round(query.start + (query.end - query.start) * fraction));
  const near = pairHoverPoint(query, positions, 0, 1);
  h.fire("heatmap", "mousemove", { clientX: near.x, clientY: near.y });
  assert.match(h.get("tip").textContent, /Common LD r²: 0\.8/, "a 15 kb sampled pair within 100 kb reports its r²");
  assert.doesNotMatch(h.get("tip").textContent, /outside LD distance/);
  const far = pairHoverPoint(query, positions, 1, 2);
  const selected = h.get("detailsGene").textContent;
  h.fire("heatmap", "mousemove", { clientX: far.x, clientY: far.y });
  assert.equal(h.get("tip").hidden, true,
    "a sampled pair beyond 100 kb is unpainted and inert");
  h.fire("heatmap", "click", { clientX: far.x, clientY: far.y });
  assert.equal(h.get("detailsGene").textContent, selected,
    "clicking a sampled pair beyond 100 kb changes nothing");
});

test("unavailable sampled LD preview requests full data instead of claiming one SNP", async () => {
  for (const count of [1, 0]) {
    const data = fixture.makeData();
    const window = data.lite.chromosomes.chr2D.ld[0];
    data.lite.chromosomes.chr2D.ld = [];
    data.lite.chromosomes.chr2E = { ld: [window] };
    const h = await bootAtlas({ data });
    assert.equal(h.error, null, h.error && h.error.stack);
    h.tiles.query = async (options) => {
      h.tiles.state.queries.push({ ...options });
      const start = Number(options.start);
      const positions = count === 1 ? [start] : [];
      const values = new Float32Array(count * count);
      if (count === 1) values[0] = 1;
      return {
        positions, genes: null, values, resolution: 0,
        note: `Sampled LD preview chr2D [${options.start},${options.end}] has fewer than 2 markers; load the full data folder for all LD.`,
      };
    };
    h.click("zoom1mb");
    await h.tick();
    assert.equal(h.get("heatmap").hidden, true, `a ${count}-marker preview collapses D`);
    assert.equal(h.get("heatNote").textContent, "Load full data folder for LD at this scale.",
      "unavailable sampled data at this scale asks for the full folder");
    assert.equal(h.get("tileMeta").textContent, "Missing");
    assert.doesNotMatch(h.get("heatNote").textContent, /1 tested SNP|Only one tested SNP|No correlation data/);
    assert.equal(h.get("panelDTitle").innerHTML, '<span class="letter">D</span>');
  }
});

test("A true LD triangle remains at 100 Mb when pair LD is available", async () => {
  const h = await bootAtlas();
  assert.equal(h.error, null, h.error && h.error.stack);
  h.click("zoom100mb");
  await h.tick();
  assert.equal(h.get("heatmap").hidden, false);
  assert.equal(h.get("panelDTitle").innerHTML, '<span class="letter">D</span>');

  assert.match(h.get("tileMeta").textContent, /Common LD r²/);
  assert.match(h.get("heatLegend").innerHTML, /linear-gradient/);
});

test("D stays visible while tiles load and a pending query survives a resize safely", async () => {
  const data = fixture.makeData();
  const h = await bootAtlas({ data });
  assert.equal(h.error, null, h.error && h.error.stack);
  let firstResolve = null;
  let firstOptions = null;
  let calls = 0;
  const resultFor = (options) => {
    const start = Number(options.start), end = Number(options.end);
    return {
      positions: [start, Math.round((start + end) / 2), end], genes: null,
      values: new Float32Array([1, 0.4, Number.NaN, Number.NaN, 1, 0.7, Number.NaN, Number.NaN, 1]),
      resolution: 0, note: `Mock ${options.kind} ${options.chrom}`,
    };
  };
  h.tiles.query = (options) => {
    calls += 1;
    h.tiles.state.queries.push({ ...options });
    if (calls === 1) {
      firstOptions = { ...options };
      return new Promise((resolve) => { firstResolve = resolve; });
    }
    return Promise.resolve(resultFor(options));
  };
  h.click("zoom100kb");
  await h.tick();
  assert.equal(calls, 1);
  assert.equal(h.get("heatmap").hidden, false, "tile loading does not collapse D");
  assert.equal(h.get("heatNote").textContent, "Reading local or embedded LD tiles…");
  assert.equal(h.get("tileMeta").textContent, "Reading tiles");

  h.resize("heatmap", 880, 340);
  await h.tick();
  assert.equal(calls, 1, "resizing during a pending query does not start a competing request");
  assert.equal(h.get("heatmap").hidden, false, "the resize redraw keeps the loading surface visible");
  assert.equal(h.get("heatNote").textContent, "Reading local or embedded LD tiles…");

  firstResolve(resultFor(firstOptions));
  for (let step = 0; step < 3; step += 1) await h.tick();
  assert.equal(calls, 2, "the settled query requeries at the resized width");
  assert.equal(h.tiles.state.queries.at(-1).width, 880, "the follow-up query uses the resized D width");
  assert.equal(h.get("heatmap").hidden, false);
  assert.match(h.get("heatLegend").innerHTML, /linear-gradient/);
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
