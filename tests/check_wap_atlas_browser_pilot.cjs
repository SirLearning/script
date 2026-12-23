#!/usr/bin/env node
"use strict";

/*
 * Real-browser PH pilot preflight for the WAP Association Atlas.
 *
 * This is deliberately a PILOT check, not final full-edition acceptance.  The
 * current 63run pilot embeds four PH_M_cm_mean families and may not yet carry
 * density/embedded tile windows or completed event bindings.  The final gate is
 * tests/check_wap_atlas_browser.cjs.  This preflight opens the pilot
 * WAP_Atlas.html through file:// in real Chromium, validates the DOM/data it
 * does provide, records blockers without hiding them, takes non-golden
 * screenshots, measures first-load medians, and (when --data-dir is given)
 * attaches real local tile files through the webkitdirectory input and
 * exercises the event code against them.
 *
 * Usage:
 *   node tests/check_wap_atlas_browser_pilot.cjs --out NEW_DIR
 *   node tests/check_wap_atlas_browser_pilot.cjs --lite FILE --data-dir DIR --out NEW_DIR
 */

const assert = require("node:assert/strict");
const crypto = require("node:crypto");
const fs = require("node:fs");
const path = require("node:path");
const { pathToFileURL } = require("node:url");

const DEFAULT_LITE = "/data/home/tusr1/01projects/vmap4/20stats.genome/63run_wap_atlas_data/pilot/WAP_Atlas.html";
const DEFAULT_SUMMARY = "/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v1_1_exon/analysis_results/abd.lmm.inflation.production/abd.lmm.inflation.summary.tsv";
const DEFAULT_CHROMIUM = "/data/home/tusr1/.local/opt/codebuddy-cli/tmp/chromium";
const DEFAULT_PLAYWRIGHT = "/data/home/tusr1/.local/opt/codebuddy-cli/web/node_modules/playwright-core";
const REQUIRED_IDS = [
  "app", "notice", "traitSelect", "maskSelect", "testSelect", "chromSelect",
  "centerInput", "zoomGenome", "zoomChr", "zoom100mb", "zoom10mb", "zoom1mb",
  "zoom100kb", "zoom10kb", "panLeft", "panRight", "geneSearch", "jumpLead",
  "directory", "dirStatus", "printButton", "resetButton",
  "modelBefore", "modelAfter", "modelBoth",
  "manhattan", "genes", "heatmap", "kindLd", "kindR", "kindR2",
  "heatLegend", "heatNote", "detailsGene", "detailsPosition",
  "detailsBefore", "detailsAfter", "detailsChange",
  "qqBefore", "qqAfter", "qqBeforeStats", "qqAfterStats",
  "lambdaScatter", "analysisRows", "analysisFilter", "tableCount",
  "sortTrait", "sortMask", "sortMethod", "sortLambdaBefore",
  "sortLambdaAfter", "sortHitsBefore", "sortHitsAfter", "sortLead",
  "sortSamples", "sortGenes", "filterTrait", "filterMask", "filterTest",
  "exportButton",
];
const COLORS = { before: [40, 104, 168], after: [173, 55, 31] };
const now = () => globalThis.performance.now();

function usage() {
  console.error([
    "Usage: node tests/check_wap_atlas_browser_pilot.cjs --out NEW_DIR [options]",
    "  --lite FILE             pilot WAP_Atlas.html",
    "  --inline FILE           source embedded-data JS (default: sibling of --lite)",
    "  --template FILE         source UI template (recorded as assembly provenance)",
    "  --tiles-js FILE         source tiles JS (recorded as assembly provenance)",
    "  --data-dir DIR          real local tile directory to attach (webkitdirectory)",
    "  --summary FILE          60run summary TSV",
    "  --reps N                first-load repetitions (default 5)",
    "  --timeout-ms N          browser timeout (default 180000)",
    "  --chromium PATH         Chromium executable",
    "  --playwright-core PATH  playwright-core package directory",
  ].join("\n"));
}

function parseArgs(argv) {
  const allowed = new Set(["lite", "out", "inline", "template", "tiles-js", "data-dir", "summary", "reps", "timeout-ms", "chromium", "playwright-core"]);
  const args = {};
  for (let i = 0; i < argv.length; i += 1) {
    const arg = argv[i];
    if (arg === "--help" || arg === "-h") { usage(); process.exit(0); }
    if (!arg.startsWith("--")) { usage(); process.exit(2); }
    const key = arg.slice(2);
    if (!allowed.has(key)) { console.error("unknown option --" + key); usage(); process.exit(2); }
    const value = argv[i + 1];
    if (value === undefined || value.startsWith("--")) { console.error("missing value for --" + key); usage(); process.exit(2); }
    args[key] = value; i += 1;
  }
  if (!args.out) { console.error("--out is required"); usage(); process.exit(2); }
  const reps = Number(args.reps === undefined ? 5 : args.reps);
  if (!Number.isInteger(reps) || reps < 1 || reps > 20) { console.error("--reps must be 1..20"); process.exit(2); }
  return {
    lite: path.resolve(args.lite || DEFAULT_LITE),
    inline: args.inline ? path.resolve(args.inline) : null,
    template: args.template ? path.resolve(args.template) : null,
    tilesJs: args["tiles-js"] ? path.resolve(args["tiles-js"]) : null,
    dataDir: args["data-dir"] ? path.resolve(args["data-dir"]) : null,
    summary: path.resolve(args.summary || DEFAULT_SUMMARY),
    out: path.resolve(args.out),
    reps,
    timeoutMs: Number(args["timeout-ms"] || 180000),
    chromium: path.resolve(args.chromium || process.env.WAP_CHROMIUM || DEFAULT_CHROMIUM),
    playwrightCore: path.resolve(args["playwright-core"] || process.env.WAP_PLAYWRIGHT_CORE || DEFAULT_PLAYWRIGHT),
  };
}

function prepareOutDir(dir) {
  if (fs.existsSync(dir)) {
    assert(fs.statSync(dir).isDirectory(), "--out is not a directory");
    assert.equal(fs.readdirSync(dir).length, 0, "refusing to overwrite non-empty --out: " + dir);
  } else {
    fs.mkdirSync(dir, { recursive: true });
  }
}

function sha(file) {
  return crypto.createHash("sha256").update(fs.readFileSync(file)).digest("hex");
}

function fileInfo(file) {
  if (!file || !fs.existsSync(file)) return null;
  const stat = fs.statSync(file);
  return { path: file, bytes: stat.size, sha256: sha(file) };
}

function readPhSummary(file) {
  const lines = fs.readFileSync(file, "utf8").split(/\r?\n/).filter(Boolean);
  const header = lines[0].split("\t");
  const rows = [];
  for (let i = 1; i < lines.length; i += 1) {
    const cells = lines[i].split("\t");
    const raw = Object.fromEntries(header.map((field, j) => [field, cells[j] ?? ""]));
    if (raw.trait !== "PH_M_cm_mean") continue;
    const mask = raw.mask === "plof_rare_wap" ? "plof"
      : raw.mask === "protein_altering_rare_both" ? "protein" : null;
    assert(mask, "unexpected summary mask " + raw.mask);
    rows.push({
      mask, method: raw.method, n: Number(raw.n_samples), count: Number(raw.n_paired),
      lambdaBefore: Number(raw.lambda_before), lambdaAfter: Number(raw.lambda_after),
      hitsBefore: Number(raw.hits_before), hitsAfter: Number(raw.hits_after),
      threshold: raw.threshold === "NA" || raw.threshold === "" ? null : Number(raw.threshold),
    });
  }
  return rows;
}

async function newPage(browser, options, viewport) {
  const context = await browser.newContext({
    viewport, deviceScaleFactor: 1, locale: "en-US", colorScheme: "light", serviceWorkers: "block",
  });
  const info = { blocked: [], requests: [], errors: [] };
  await context.addInitScript(() => {
    window.__wapCanvasNaNs = [];
    const originalFillText = CanvasRenderingContext2D.prototype.fillText;
    CanvasRenderingContext2D.prototype.fillText = function (text, x, y, maxWidth) {
      if (String(text).includes("NaN")) {
        window.__wapCanvasNaNs.push({
          text: String(text), x, y, canvas: this.canvas ? this.canvas.id : "",
        });
      }
      return originalFillText.call(this, text, x, y, maxWidth);
    };
  });
  await context.route("**/*", async (route) => {
    const request = route.request();
    let url = null;
    try { url = new URL(request.url()); } catch (_error) { /* nonstandard URL */ }
    if (url && (url.protocol === "http:" || url.protocol === "https:")) {
      info.blocked.push({ url: request.url(), method: request.method() });
      return route.abort("blockedbyclient");
    }
    return route.continue();
  });
  const page = await context.newPage();
  page.setDefaultTimeout(options.timeoutMs);
  page.setDefaultNavigationTimeout(options.timeoutMs);
  page.on("request", (request) => info.requests.push({
    url: request.url(), method: request.method(), type: request.resourceType(),
  }));
  page.on("pageerror", (error) => info.errors.push(String(error && error.stack ? error.stack : error)));
  return { context, page, info };
}

async function waitReady(page) {
  await page.waitForFunction(() => {
    const rows = document.querySelectorAll("#analysisRows tr");
    const notice = document.getElementById("notice");
    const gene = document.getElementById("detailsGene");
    return !!window.WapData && !!window.WapTiles && rows.length > 0 && !!notice &&
      notice.textContent === "" && !!gene && gene.textContent &&
      gene.textContent !== "—" && gene.textContent !== "No gene selected";
  }, null, { timeout: 180000, polling: 100 });
  await page.evaluate(() => new Promise((resolve) => {
    requestAnimationFrame(() => requestAnimationFrame(resolve));
  }));
}

function assertFileOnly(info, label) {
  assert.deepEqual(info.blocked, [], label + ": external HTTP attempted");
  assert.equal(info.requests.some((request) => /^https?:/i.test(request.url)), false,
    label + ": HTTP request observed");
  assert.equal(info.requests.some((request) => !["GET", "HEAD"].includes(request.method)), false,
    label + ": non-GET request observed");
  assert.deepEqual(info.errors, [], label + ": page errors");
}

async function inspectPage(page) {
  return await page.evaluate(({ requiredIds, colors }) => {
    const missing = requiredIds.filter((id) => !document.getElementById(id));
    function ink(id) {
      const canvas = document.getElementById(id);
      if (!canvas) return { ok: false, reason: "missing" };
      const data = canvas.getContext("2d").getImageData(0, 0, canvas.width, canvas.height).data;
      const background = [data[0], data[1], data[2], data[3]];
      let differing = 0;
      for (let i = 0; i < data.length; i += 4) {
        if (Math.abs(data[i] - background[0]) + Math.abs(data[i + 1] - background[1]) +
            Math.abs(data[i + 2] - background[2]) + Math.abs(data[i + 3] - background[3]) > 10) {
          differing += 1;
          if (differing >= 400) break;
        }
      }
      return { ok: differing >= 50, differingAtLeast: differing, width: canvas.width, height: canvas.height };
    }
    function colorCounts(id, spec) {
      const canvas = document.getElementById(id);
      const data = canvas.getContext("2d").getImageData(0, 0, canvas.width, canvas.height).data;
      const counts = Object.fromEntries(Object.keys(spec).map((name) => [name, 0]));
      for (let i = 0; i < data.length; i += 4) {
        for (const name of Object.keys(spec)) {
          const color = spec[name];
          if (Math.abs(data[i] - color[0]) <= 8 && Math.abs(data[i + 1] - color[1]) <= 8 &&
              Math.abs(data[i + 2] - color[2]) <= 8) counts[name] += 1;
        }
      }
      return counts;
    }
    return {
      missing,
      title: document.title,
      edition: (document.getElementById("edition") || {}).textContent || "",
      rows: document.querySelectorAll("#analysisRows tr").length,
      traitOptions: document.getElementById("traitSelect").options.length,
      trait: document.getElementById("traitSelect").value,
      mask: document.getElementById("maskSelect").value,
      method: document.getElementById("testSelect").value,
      modelStates: [modelBefore, modelAfter, modelBoth].map((element) => element.getAttribute("aria-pressed")),
      kindStates: [kindLd, kindR, kindR2].map((element) => element.getAttribute("aria-pressed")),
      zoomStates: [zoomGenome, zoomChr].map((element) => element.getAttribute("aria-pressed")),
      ink: Object.fromEntries(["manhattan", "genes", "heatmap", "qq", "lambdaScatter"].map((id) => [id, ink(id)])),
      qqColors: colorCounts("qq", colors),
      lambdaColors: colorCounts("lambdaScatter", colors),
      manhattanColors: colorCounts("manhattan", colors),
      heatNote: (document.getElementById("heatNote") || {}).textContent || "",
      tileMeta: (document.getElementById("tileMeta") || {}).textContent || "",
      overflowX: document.documentElement.scrollWidth - innerWidth,
      documentHeight: document.documentElement.scrollHeight,
    };
  }, { requiredIds: REQUIRED_IDS, colors: COLORS });
}

async function inspectData(page) {
  return await page.evaluate(async () => {
    const data = await WapData.load();
    const floorValue = -Math.log10(2.2250738585072014e-308);
    const result = {
      version: data.version, chroms: data.chroms.length, traits: data.traits,
      genesTotal: Object.values(data.genes || {}).reduce((sum, rows) => sum + rows.length, 0),
      densityEntries: Object.values(data.density || {}).reduce((sum, rows) => sum + rows.length, 0),
      liteKeys: Object.keys(data.lite || {}), families: [],
      points: { total: 0, zeros: 0, floorValues: 0, overflowValues: 0, max: 0 },
    };
    for (const family of data.families) {
      const points = await WapData.points(family);
      let max = -Infinity, zeros = 0, floor = 0, overflow = 0;
      for (let i = 0; i < points.before.length; i += 1) {
        for (const value of [points.before[i], points.after[i]]) {
          if (!Number.isFinite(value) || value < 0) throw new Error("invalid point value");
          if (value === 0) zeros += 1;
          if (Math.abs(value - floorValue) < 1e-6) floor += 1;
          if (value > 131.07) overflow += 1;
          if (value > floorValue + 1e-6) throw new Error("value exceeds p=0 numerical floor");
          if (value > max) max = value;
        }
      }
      if (!(points.genes.length === family.count && points.chroms.length === family.count &&
            points.positions.length === family.count && points.before.length === family.count &&
            points.after.length === family.count)) throw new Error("point arrays are not parallel/count-mismatched");
      const leadIndex = points.genes.indexOf(family.lead);
      if (leadIndex < 0) throw new Error("lead missing from points");
      result.families.push({
        trait: family.trait, mask: family.mask, method: family.method, n: family.n, count: family.count,
        lambdaBefore: family.lambdaBefore, lambdaAfter: family.lambdaAfter,
        hitsBefore: family.hitsBefore, hitsAfter: family.hitsAfter, threshold: family.threshold,
        lead: family.lead, leadChrom: family.leadChrom, leadPosition: family.leadPosition,
        leadIsStrongestAfter: points.after[leadIndex] >= Math.max(...points.after) - 0.0011,
        pointsCount: points.genes.length,
      });
      result.points.total += points.genes.length;
      result.points.zeros += zeros;
      result.points.floorValues += floor;
      result.points.overflowValues += overflow;
      result.points.max = Math.max(result.points.max, max);
    }
    return result;
  });
}

async function waitFrames(page) {
  await page.evaluate(() => new Promise((resolve) => {
    requestAnimationFrame(() => requestAnimationFrame(resolve));
  }));
}

async function clickId(page, id) {
  await page.evaluate((elementId) => {
    const element = document.getElementById(elementId);
    if (!element) throw new Error("missing element " + elementId);
    element.click();
  }, id);
  await waitFrames(page);
}

async function waitHeatNote(page, expectedPrefix, timeoutMs) {
  await page.waitForFunction((expected) => {
    const note = document.getElementById("heatNote");
    return !!note && (note.textContent || "").trim().startsWith(expected);
  }, expectedPrefix, { timeout: timeoutMs });
  await waitFrames(page);
}

function directoryInfo(dir) {
  if (!dir || !fs.existsSync(dir)) return null;
  assert(fs.statSync(dir).isDirectory(), "local tile path is not a directory: " + dir);
  const names = fs.readdirSync(dir).filter((name) => fs.statSync(path.join(dir, name)).isFile()).sort();
  const files = names.map((name) => {
    const file = path.join(dir, name);
    return { name, bytes: fs.statSync(file).size, sha256: sha(file) };
  });
  return { path: dir, fileCount: files.length, bytes: files.reduce((sum, file) => sum + file.bytes, 0), files };
}

function pngInfo(file, viewport) {
  const bytes = fs.readFileSync(file);
  assert(bytes.length >= 24, "short PNG: " + file);
  assert.equal(bytes.toString("hex", 0, 8), "89504e470d0a1a0a", "not a PNG: " + file);
  const result = {
    path: file, bytes: bytes.length, width: bytes.readUInt32BE(16), height: bytes.readUInt32BE(20), sha256: sha(file),
  };
  if (viewport) {
    result.expectedViewport = viewport;
    if (viewport.fullPage) {
      assert(result.width >= viewport.width, "full-page PNG narrower than viewport: " + file);
      assert(result.height >= viewport.height, "full-page PNG shorter than viewport: " + file);
    } else {
      assert.equal(result.width, viewport.width, "PNG width != viewport: " + file);
      assert.equal(result.height, viewport.height, "PNG height != viewport: " + file);
    }
  }
  return result;
}

async function inspectLayout(page) {
  return await page.evaluate(() => {
    const boxIds = ["app", "panelA", "panelB", "panelC", "panelD", "panelE", "panelF",
      "manhattan", "genes", "heatmap", "qq", "lambdaScatter", "analysisRows", "topbar", "controls"];
    const box = (element) => {
      const rect = element.getBoundingClientRect();
      return {
        left: Math.round(rect.left * 10) / 10, top: Math.round(rect.top * 10) / 10,
        right: Math.round(rect.right * 10) / 10, bottom: Math.round(rect.bottom * 10) / 10,
        width: Math.round(rect.width * 10) / 10, height: Math.round(rect.height * 10) / 10,
        clientWidth: element.clientWidth, scrollWidth: element.scrollWidth,
      };
    };
    const boxes = {};
    for (const id of boxIds) {
      const element = document.getElementById(id);
      boxes[id] = element ? box(element) : null;
    }
    const offenders = [];
    for (const element of document.querySelectorAll("body, body *")) {
      const rect = element.getBoundingClientRect();
      if (!(rect.width > 0) || !(rect.height > 0)) continue;
      if (rect.right <= innerWidth + 1 && rect.left >= -1) continue;
      const style = getComputedStyle(element);
      const className = typeof element.className === "string" ? element.className : "";
      offenders.push({
        tag: element.tagName.toLowerCase(), id: element.id, class: className.slice(0, 100),
        left: Math.round(rect.left * 10) / 10, right: Math.round(rect.right * 10) / 10,
        width: Math.round(rect.width * 10) / 10, position: style.position,
        overflowX: style.overflowX, text: (element.textContent || "").replace(/\s+/g, " ").trim().slice(0, 90),
      });
    }
    offenders.sort((a, b) => (b.right - innerWidth) - (a.right - innerWidth));
    return {
      viewport: { width: innerWidth, height: innerHeight },
      document: {
        scrollWidth: document.documentElement.scrollWidth, clientWidth: document.documentElement.clientWidth,
        scrollHeight: document.documentElement.scrollHeight,
      },
      overflowX: document.documentElement.scrollWidth - innerWidth,
      boxes, offenders: offenders.slice(0, 25),
    };
  });
}

async function canvasInk(page, id) {
  return await page.evaluate((canvasId) => {
    const canvas = document.getElementById(canvasId);
    if (!canvas) return { ok: false, reason: "missing" };
    const data = canvas.getContext("2d").getImageData(0, 0, canvas.width, canvas.height).data;
    const background = [data[0], data[1], data[2], data[3]];
    let differing = 0;
    for (let i = 0; i < data.length; i += 4) {
      if (Math.abs(data[i] - background[0]) + Math.abs(data[i + 1] - background[1]) +
          Math.abs(data[i + 2] - background[2]) + Math.abs(data[i + 3] - background[3]) > 10) {
        differing += 1;
        if (differing >= 400) break;
      }
    }
    return { ok: differing >= 50, differingAtLeast: differing, width: canvas.width, height: canvas.height };
  }, id);
}

async function readState(page) {
  return await page.evaluate(() => {
    const byId = (id) => document.getElementById(id);
    const text = (id) => {
      const element = byId(id);
      return element ? (element.textContent || "").replace(/\s+/g, " ").trim() : "";
    };
    const pressed = (ids) => ids.map((id) => {
      const element = byId(id);
      return element ? element.getAttribute("aria-pressed") : null;
    });
    const rows = Array.from(document.querySelectorAll("#analysisRows tr")).map((row) => ({
      family: row.dataset.family || "",
      label: (row.innerText || "").replace(/\s+/g, " ").trim().slice(0, 140),
    }));
    return {
      chrom: byId("chromSelect") ? byId("chromSelect").value : "",
      center: byId("centerInput") ? byId("centerInput").value : "",
      mask: byId("maskSelect") ? byId("maskSelect").value : "",
      method: byId("testSelect") ? byId("testSelect").value : "",
      model: pressed(["modelBefore", "modelAfter", "modelBoth"]),
      kind: pressed(["kindLd", "kindR", "kindR2"]),
      zoom: pressed(["zoomGenome", "zoomChr", "zoom100mb", "zoom10mb", "zoom1mb", "zoom100kb", "zoom10kb"]),
      detailsGene: text("detailsGene"), detailsPosition: text("detailsPosition"),
      detailsBefore: text("detailsBefore"), detailsAfter: text("detailsAfter"),
      heatNote: text("heatNote"),
      tileMeta: text("tileMeta"), dirStatus: text("dirStatus"), notice: text("notice"),
      analysisFilter: byId("analysisFilter") ? byId("analysisFilter").value : "",
      filterMask: byId("filterMask") ? byId("filterMask").value : "",
      tableCount: text("tableCount"),
      sortGenesAria: byId("sortGenes") ? byId("sortGenes").getAttribute("aria-sort") : null,
      rows, rowCount: rows.length,
    };
  });
}

async function attachLocalTiles(page, dir, timeoutMs) {
  const started = now();
  await page.setInputFiles("#directory", dir);
  let last = null;
  const deadline = Date.now() + timeoutMs;
  while (Date.now() < deadline) {
    last = await page.evaluate(async () => {
      try {
        const data = await WapData.load();
        const family = data.families.find((item) => item.mask === "protein" && item.method === "burden") ||
          data.families.find((item) => item.method === "burden") || data.families[0];
        const result = await WapTiles.query({
          chrom: "chr1B", start: 625758910, end: 625858910, kind: "r", mask: family.mask,
          n: family.n, width: 850, lite: data.lite,
        });
        return {
          note: result.note || "", positions: result.positions ? result.positions.length : 0,
          valuesLength: result.values ? result.values.length : 0,
        };
      } catch (error) {
        return { note: "", positions: 0, valuesLength: 0, error: String(error) };
      }
    });
    if (last.note.startsWith("Local ")) return { elapsedMs: now() - started, query: last };
    await page.waitForTimeout(100);
  }
  throw new Error("local tiles did not become ready: " + JSON.stringify(last));
}

async function main() {
  const options = parseArgs(process.argv.slice(2));
  prepareOutDir(options.out);
  assert(fs.existsSync(options.lite), "missing --lite " + options.lite);
  assert(fs.existsSync(options.summary), "missing --summary " + options.summary);
  const html = fs.readFileSync(options.lite, "utf8");
  assert(!/https?:\/\//i.test(html), "pilot HTML contains a remote URL");
  const inlinePath = options.inline || path.join(path.dirname(options.lite), "wap_atlas_data.inline.js");
  const localTiles = directoryInfo(options.dataDir);
  if (options.dataDir) {
    assert(localTiles && localTiles.fileCount > 0, "local tile directory has no readable files: " + options.dataDir +
      " (entries=" + (localTiles ? localTiles.fileCount : "null") + ")");
  }
  const report = {
    generated_at: new Date().toISOString(),
    scope: "63run PH pilot preflight with optional local-tile attach; not final full-edition acceptance",
    files: {
      lite: fileInfo(options.lite),
      meta: fileInfo(path.join(path.dirname(options.lite), "meta.json")),
      inline: fileInfo(inlinePath),
      template: fileInfo(options.template),
      tilesJs: fileInfo(options.tilesJs),
      localTiles,
    },
    markers: {
      tilesMarker: html.includes("/*__WAP_TILES__*/"),
      dataMarker: html.includes("/*__WAP_DATA__*/"),
      bindPlaceholder: html.includes("__PART_BIND__"),
    },
    blockers: [],
    local: null,
  };
  const summaryRows = readPhSummary(options.summary);
  assert.equal(summaryRows.length, 4, "expected four PH_M_cm_mean summary families");

  const playwright = require(options.playwrightCore);
  assert(fs.existsSync(options.chromium), "missing Chromium executable");
  const browser = await playwright.chromium.launch({
    executablePath: options.chromium, headless: true,
    args: ["--no-sandbox", "--disable-dev-shm-usage", "--disable-background-networking"],
  });
  report.browser = {
    version: browser.version(), executablePath: options.chromium, playwrightCore: options.playwrightCore,
  };
  try {
    const primary = await newPage(browser, options, { width: 1600, height: 1000 });
    await primary.page.goto(pathToFileURL(options.lite).href, { waitUntil: "load" });
    await waitReady(primary.page);
    assertFileOnly(primary.info, "primary");
    const dom = await inspectPage(primary.page);
    const data = await inspectData(primary.page);
    const initialWideLayout = await inspectLayout(primary.page);
    const initialCanvasNaNs = await primary.page.evaluate(() => window.__wapCanvasNaNs || []);
    assert.deepEqual(dom.missing, [], "pilot is missing required DOM ids");
    assert.equal(data.version, "lite", "pilot version");
    assert.equal(data.chroms, 21, "pilot chromosome count");
    assert.deepEqual(data.traits, ["PH_M_cm_mean"], "pilot trait scope");
    assert.equal(data.families.length, 4, "pilot family count");
    assert.equal(data.points.total, 281740, "pilot point total");
    for (const family of data.families) {
      const expected = summaryRows.find((row) => row.mask === family.mask && row.method === family.method);
      assert(expected, "pilot family not in PH summary");
      assert.equal(family.n, expected.n, "pilot n");
      assert.equal(family.count, expected.count, "pilot count");
      assert.equal(family.lambdaBefore, expected.lambdaBefore, "pilot lambda before");
      assert.equal(family.lambdaAfter, expected.lambdaAfter, "pilot lambda after");
      assert.equal(family.hitsBefore, expected.hitsBefore, "pilot hits before");
      assert.equal(family.hitsAfter, expected.hitsAfter, "pilot hits after");
      assert(family.leadIsStrongestAfter, "pilot lead is not strongest after");
    }
    assert.equal(dom.rows, 4, "pilot analysis-row count");
    assert.equal(dom.traitOptions, 1, "pilot trait-selector option count");
    for (const id of ["manhattan", "genes", "heatmap", "qq", "lambdaScatter"]) {
      assert(dom.ink[id].ok, "initial canvas appears blank: " + id);
    }
    assert(dom.qqColors.before > 0 && dom.qqColors.after > 0, "QQ missing before/after series");
    assert(dom.lambdaColors.before > 0 && dom.lambdaColors.after > 0, "lambda scatter missing series");
    assert(dom.manhattanColors.before > 0 && dom.manhattanColors.after > 0, "Manhattan missing series");
    if (dom.overflowX > 0) report.blockers.push("desktop horizontal overflow " + dom.overflowX + "px");
    if (report.markers.bindPlaceholder) report.blockers.push("UI still contains __PART_BIND__; bindEvents is an implementation stub");
    if (data.densityEntries === 0) report.blockers.push("pilot WapData has no density entries");
    if (data.liteKeys.length === 0) report.blockers.push("pilot WapData.lite is empty; no embedded LD/burden windows");
    report.initial = { dom, data, canvasNaNLabels: initialCanvasNaNs };
    report.layout = { initialWide: initialWideLayout };
    if (initialCanvasNaNs.length > 0) {
      report.blockers.push("initial UI draws NaN canvas text (" + initialCanvasNaNs.length + " occurrences)");
    }

    const wide = path.join(options.out, "pilot_ph_1600x1000.png");
    await primary.page.screenshot({ path: wide });
    report.screenshots = [{ label: "pilot_ph_1600x1000", path: wide, viewport: { width: 1600, height: 1000 }, golden: false }];
    await primary.page.evaluate(() => document.getElementById("modelBefore").click());
    await primary.page.waitForTimeout(300);
    await primary.page.evaluate(() => new Promise((resolve) => {
      requestAnimationFrame(() => requestAnimationFrame(resolve));
    }));
    const states = await primary.page.evaluate(() => [modelBefore, modelAfter, modelBoth]
      .map((element) => element.getAttribute("aria-pressed")));
    report.controls = {
      modelStatesAfterClickingBefore: states,
      modelBindingResponded: states[0] === "true" && states[1] === "false" && states[2] === "false",
    };
    if (!report.controls.modelBindingResponded) {
      report.blockers.push("clicking modelBefore did not change the exclusive model state; event binding is inactive");
    }
    let local = null;
    if (options.dataDir) {
      local = {
        dataDir: options.dataDir,
        ldFiles: localTiles.files.filter((file) => file.name.endsWith(".ld")).length,
      };
      const attach = await attachLocalTiles(primary.page, options.dataDir, options.timeoutMs);
      local.attach = attach;
      assert(attach.query.positions > 0, "local burden query returned no positions near the PH lead");
      await waitFrames(primary.page);
      local.afterAttach = await readState(primary.page);
      assert(local.afterAttach.dirStatus.includes("local tile files loaded"),
        "local directory attach did not update the on-screen directory status");
      const jumpStarted = now();
      await clickId(primary.page, "jumpLead");
      await primary.page.waitForFunction(() => document.getElementById("chromSelect").value === "chr1B",
        null, { timeout: options.timeoutMs });
      await waitFrames(primary.page);
      local.jumpLeadMs = now() - jumpStarted;
      local.afterJump = await readState(primary.page);
      const burdenStarted = now();
      await clickId(primary.page, "kindR");
      await waitHeatNote(primary.page, "Local ", options.timeoutMs);
      local.burdenRLocalReadyMs = now() - burdenStarted;
      local.burdenR = await readState(primary.page);
      local.burdenR.heatmapInk = await canvasInk(primary.page, "heatmap");
      assert(local.burdenR.heatNote.startsWith("Local "), "local burden view did not report a local tile source");
      assert(local.burdenR.heatmapInk.ok, "local burden heatmap canvas appears blank");
      const zoomStarted = now();
      await clickId(primary.page, "zoom1mb");
      await primary.page.waitForTimeout(300);
      await waitFrames(primary.page);
      local.zoom1mbMs = now() - zoomStarted;
      local.zoom1mb = await readState(primary.page);
      local.zoom1mb.heatmapInk = await canvasInk(primary.page, "heatmap");
      assert(local.zoom1mb.heatmapInk.ok, "zoomed local burden heatmap canvas appears blank");
      local.zoom1mb.directQuery = await primary.page.evaluate(async () => {
        const result = await WapTiles.query({
          chrom: "chr1B", start: 625308910, end: 626308910, kind: "r", mask: "protein",
          n: 1981, width: 1137, lite: {},
        });
        const values = result && result.values ? Array.from(result.values) : [];
        const finite = values.filter((value) => Number.isFinite(value));
        return {
          note: result && result.note ? result.note : "",
          positions: result && result.positions ? result.positions.length : 0,
          valuesLength: values.length, finite: finite.length,
          min: finite.length ? Math.min(...finite) : null,
          max: finite.length ? Math.max(...finite) : null,
          resolution: result && result.resolution,
        };
      });
      const localWide = path.join(options.out, "pilot_local_burden_1600x1000.png");
      await primary.page.screenshot({ path: localWide });
      report.screenshots.push({
        label: "pilot_local_burden_1600x1000", path: localWide,
        viewport: { width: 1600, height: 1000 }, golden: false,
      });
      report.layout.localWide = await inspectLayout(primary.page);
      await primary.page.setViewportSize({ width: 480, height: 900 });
      await waitFrames(primary.page);
      const localNarrow = path.join(options.out, "pilot_local_480x900.png");
      const localNarrowFull = path.join(options.out, "pilot_local_480w_fullpage.png");
      await primary.page.screenshot({ path: localNarrow });
      await primary.page.screenshot({ path: localNarrowFull, fullPage: true });
      report.screenshots.push({
        label: "pilot_local_480x900", path: localNarrow,
        viewport: { width: 480, height: 900 }, golden: false,
      });
      report.screenshots.push({
        label: "pilot_local_480w_fullpage", path: localNarrowFull,
        viewport: { width: 480, height: 900, fullPage: true }, golden: false,
      });
      report.layout.localNarrow = await inspectLayout(primary.page);
      await primary.page.setViewportSize({ width: 1600, height: 1000 });
      await waitFrames(primary.page);
      await primary.page.waitForTimeout(150);
      await clickId(primary.page, "kindR2");
      await primary.page.waitForTimeout(300);
      await waitFrames(primary.page);
      local.kindR2 = await readState(primary.page);
      local.kindR2.heatmapInk = await canvasInk(primary.page, "heatmap");
      assert(local.kindR2.kind[2] === "true", "kindR2 did not become the exclusive heatmap kind");
      await primary.page.selectOption("#maskSelect", "plof");
      await primary.page.waitForTimeout(300);
      await waitFrames(primary.page);
      local.maskPlof = await readState(primary.page);
      assert.equal(local.maskPlof.mask, "plof", "mask selector did not change to plof");
      await primary.page.selectOption("#testSelect", "burden");
      await primary.page.waitForTimeout(300);
      await waitFrames(primary.page);
      local.testBurden = await readState(primary.page);
      assert.equal(local.testBurden.method, "burden", "test selector did not change to burden");
      await primary.page.selectOption("#filterMask", "protein");
      await primary.page.waitForFunction(() => document.querySelectorAll("#analysisRows tr").length === 2,
        null, { timeout: options.timeoutMs });
      local.filterMask = await readState(primary.page);
      await primary.page.selectOption("#filterMask", "");
      await primary.page.waitForFunction(() => document.querySelectorAll("#analysisRows tr").length === 4,
        null, { timeout: options.timeoutMs });
      await primary.page.selectOption("#filterTest", "burden");
      await primary.page.waitForFunction(() => document.querySelectorAll("#analysisRows tr").length === 2,
        null, { timeout: options.timeoutMs });
      local.filterTest = await readState(primary.page);
      await primary.page.selectOption("#filterTest", "");
      await primary.page.waitForFunction(() => document.querySelectorAll("#analysisRows tr").length === 4,
        null, { timeout: options.timeoutMs });
      await primary.page.fill("#analysisFilter", "protein");
      await primary.page.waitForFunction(() => document.querySelectorAll("#analysisRows tr").length === 2,
        null, { timeout: options.timeoutMs });
      local.analysisFilter = await readState(primary.page);
      await primary.page.fill("#analysisFilter", "");
      await primary.page.waitForFunction(() => document.querySelectorAll("#analysisRows tr").length === 4,
        null, { timeout: options.timeoutMs });
      const rowsBeforeSort = (await readState(primary.page)).rows.map((row) => row.family);
      await clickId(primary.page, "sortGenes");
      local.sortGenesDesc = await readState(primary.page);
      assert.equal(local.sortGenesDesc.sortGenesAria, "descending", "sortGenes did not enter descending order");
      await clickId(primary.page, "sortGenes");
      local.sortGenesAsc = await readState(primary.page);
      assert.equal(local.sortGenesAsc.sortGenesAria, "ascending", "sortGenes did not enter ascending order");
      local.sortGenes = {
        rowsBefore: rowsBeforeSort, rowsDesc: local.sortGenesDesc.rows.map((row) => row.family),
        rowsAsc: local.sortGenesAsc.rows.map((row) => row.family),
      };
      const beforeRowClick = await readState(primary.page);
      await primary.page.evaluate(() => {
        const row = document.querySelector('#analysisRows tr[data-family="1"]');
        if (!row) throw new Error("analysis row 1 missing");
        row.click();
      });
      await primary.page.waitForTimeout(300);
      await waitFrames(primary.page);
      local.rowClick = await readState(primary.page);
      assert(
        local.rowClick.detailsGene !== beforeRowClick.detailsGene ||
        local.rowClick.detailsPosition !== beforeRowClick.detailsPosition,
        "clicking an analysis row did not change the selected gene/position",
      );
      await clickId(primary.page, "resetButton");
      await primary.page.waitForTimeout(300);
      await waitFrames(primary.page);
      local.reset = await readState(primary.page);
      assert.equal(local.reset.chrom, "", "reset did not return to the genome view");
      assert(local.reset.kind[0] === "true", "reset did not restore the LD heatmap kind");
      local.canvasNaNLabels = await primary.page.evaluate(() => window.__wapCanvasNaNs || []);
      const manhattanNaNs = local.canvasNaNLabels.filter((entry) => entry.canvas === "manhattan");
      if (manhattanNaNs.length > 0) {
        report.blockers.push("zoomed Manhattan x-axis labels are drawn as NaN text (" + manhattanNaNs.length + " occurrences)");
      }
      local.ldLocalUnavailable = local.ldFiles === 0;
      if (local.ldFiles === 0) {
        report.blockers.push("local pilot tiles contain no .ld files; the local LD heatmap path remains unexercised (61 trial pending)");
      }
      assertFileOnly(primary.info, "primary after local and event checks");
    } else {
      assertFileOnly(primary.info, "primary after model check");
    }
    report.local = local;
    await primary.context.close();

    const narrow = await newPage(browser, options, { width: 480, height: 900 });
    await narrow.page.goto(pathToFileURL(options.lite).href, { waitUntil: "load" });
    await waitReady(narrow.page);
    assertFileOnly(narrow.info, "narrow");
    const narrowDom = await inspectPage(narrow.page);
    const initialNarrowLayout = await inspectLayout(narrow.page);
    report.layout.initialNarrow = initialNarrowLayout;
    const narrowShot = path.join(options.out, "pilot_ph_480x900.png");
    const narrowFull = path.join(options.out, "pilot_ph_480w_fullpage.png");
    await narrow.page.screenshot({ path: narrowShot });
    await narrow.page.screenshot({ path: narrowFull, fullPage: true });
    report.narrow = {
      viewport: { width: 480, height: 900 }, overflowX: narrowDom.overflowX,
      documentHeight: narrowDom.documentHeight, screenshot: narrowShot, fullPageScreenshot: narrowFull,
    };
    report.screenshots.push({ label: "pilot_ph_480x900", path: narrowShot, viewport: { width: 480, height: 900 }, golden: false });
    report.screenshots.push({ label: "pilot_ph_480w_fullpage", path: narrowFull, viewport: { width: 480, height: 900, fullPage: true }, golden: false });
    await narrow.context.close();

    const times = [];
    for (let i = 0; i < options.reps; i += 1) {
      const start = now();
      const fresh = await newPage(browser, options, { width: 1600, height: 1000 });
      await fresh.page.goto(pathToFileURL(options.lite).href, { waitUntil: "load" });
      await waitReady(fresh.page);
      times.push(now() - start);
      assertFileOnly(fresh.info, "first-load-" + i);
      await fresh.context.close();
    }
    times.sort((a, b) => a - b);
    const middle = Math.floor(times.length / 2);
    const median = times.length % 2 ? times[middle] : (times[middle - 1] + times[middle]) / 2;
    report.benchmarks = {
      reps: times.length,
      firstLoadReadyMs: { samples: times, median, min: times[0], max: times[times.length - 1] },
    };
    report.screenshots = report.screenshots.map((shot) => ({
      ...shot, png: pngInfo(shot.path, shot.viewport),
    }));
    const reportPath = path.join(options.out, "pilot_browser_report.json");
    fs.writeFileSync(reportPath, JSON.stringify(report, null, 2) + "\n", { flag: "wx" });
    console.log(JSON.stringify({
      out: options.out, report: reportPath, markers: report.markers, blockers: report.blockers,
      families: report.initial.data.families.length, firstLoadMedianMs: median,
      modelBindingResponded: report.controls.modelBindingResponded,
      narrowOverflowX: report.narrow.overflowX,
      local: report.local ? {
        attachReadyMs: report.local.attach.elapsedMs, positions: report.local.attach.query.positions,
        ldFiles: report.local.ldFiles, burdenRHeatNote: report.local.burdenR.heatNote,
        wideOverflowX: report.layout.localWide.overflowX,
        narrowOverflowX: report.layout.localNarrow.overflowX,
        filters: report.local.filterMask.rowCount + "/" + report.local.filterTest.rowCount,
        sortGenesAria: [report.local.sortGenesDesc.sortGenesAria, report.local.sortGenesAsc.sortGenesAria],
        resetChrom: report.local.reset.chrom,
      } : null,
    }, null, 2));
  } finally {
    await browser.close();
  }
}

main().catch((error) => {
  console.error(error && error.stack ? error.stack : error);
  process.exitCode = 1;
});
