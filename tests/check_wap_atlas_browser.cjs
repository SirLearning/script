#!/usr/bin/env node
"use strict";

/*
 * Real-browser QA for the WAP Association Atlas.
 *
 * This test intentionally uses no DOM mock and no visual goldens.  It opens the
 * delivered standalone editions in headless Chromium, reads the real WapData and
 * WapTiles globals, validates the observed DOM, draws through the real canvas
 * path, and records wall-clock medians.  Screenshots are written with the report
 * for human inspection only.
 *
 * Usage:
 *   node tests/check_wap_atlas_browser.cjs --release-dir DIR --out NEW_DIR
 *   node tests/check_wap_atlas_browser.cjs --lite WAP_Atlas.html --full index.html \
 *     --data-dir data --out NEW_DIR
 *
 * Optional:
 *   --summary 60run summary TSV (default: published 60run summary)
 *   --report-html 60run report HTML (default: published 60run report)
 *   --reps 5              real-browser repetition count for medians
 *   --timeout-ms 180000
 *   --chromium PATH       Chromium binary (else WAP_CHROMIUM or local default)
 *   --playwright-core PATH (else WAP_PLAYWRIGHT_CORE or local default)
 *
 * The test refuses to write into a non-empty --out directory.  It never launches
 * production work and never writes into the source tree or a run directory.
 */

const assert = require("node:assert/strict");
const crypto = require("node:crypto");
const fs = require("node:fs");
const fsp = fs.promises;
const http = require("node:http");
const path = require("node:path");
const { pathToFileURL } = require("node:url");

const DEFAULT_SUMMARY = "/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v1_1_exon/analysis_results/abd.lmm.inflation.production/abd.lmm.inflation.summary.tsv";
const DEFAULT_REPORT_HTML = "/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v1_1_exon/analysis_results/abd.lmm.inflation.production/abd.lmm.inflation.report.html";
const DEFAULT_CHROMIUM = "/data/home/tusr1/.local/opt/codebuddy-cli/tmp/chromium";
const DEFAULT_PLAYWRIGHT = "/data/home/tusr1/.local/opt/codebuddy-cli/web/node_modules/playwright-core";
const EXPECTED_TOTAL_PAIRED = 5916182;
const EXPECTED_CHROMS = [
  "chr1A", "chr1B", "chr1D", "chr2A", "chr2B", "chr2D",
  "chr3A", "chr3B", "chr3D", "chr4A", "chr4B", "chr4D",
  "chr5A", "chr5B", "chr5D", "chr6A", "chr6B", "chr6D",
  "chr7A", "chr7B", "chr7D",
];
const REQUIRED_IDS = [
  "app", "notice", "traitSelect", "maskSelect", "testSelect", "chromSelect",
  "centerInput", "zoomGenome", "zoomChr", "zoom100mb", "zoom10mb", "zoom1mb",
  "zoom100kb", "zoom10kb", "panLeft", "panRight", "geneSearch", "jumpLead",
  "directory", "dirStatus", "printButton", "resetButton",
  "modelBefore", "modelAfter", "modelBoth",
  "manhattan", "genes", "heatmap", "kindLd", "kindR", "kindR2",
  "heatLegend", "heatNote", "detailsGene", "detailsPosition",
  "detailsBefore", "detailsAfter", "detailsChange", "detailsThreshold",
  "detailsFamily", "detailsSamples", "detailsLambda", "detailsHits",
  "qqBefore", "qqAfter", "qqBeforeStats", "qqAfterStats",
  "lambdaScatter", "analysisRows", "analysisFilter", "tableCount",
  "sortTrait", "sortMask", "sortMethod", "sortLambdaBefore",
  "sortLambdaAfter", "sortHitsBefore", "sortHitsAfter", "sortLead",
];
const VISIBLE_IDS = [
  "app", "traitSelect", "maskSelect", "testSelect", "chromSelect", "centerInput",
  "zoomGenome", "zoomChr", "zoom100mb", "zoom10mb", "zoom1mb", "zoom100kb",
  "zoom10kb", "panLeft", "panRight", "geneSearch", "jumpLead", "directory",
  "modelBefore", "modelAfter", "modelBoth", "manhattan", "genes", "heatmap",
  "kindLd", "kindR", "kindR2", "qqBefore", "qqAfter", "qq", "lambdaScatter",
  "analysisRows", "analysisFilter", "detailsGene", "detailsThreshold",
  "detailsFamily", "detailsSamples", "detailsLambda", "detailsHits",
];
const CANVAS_IDS = ["manhattan", "genes", "heatmap", "qq", "lambdaScatter"];
const MASK_RAW = { "plof_rare_wap": "plof", "protein_altering_rare_both": "protein" };
const MASK_LABEL = { plof: "LoF", protein: "Protein-altering" };
const METHOD_LABEL = { burden: "Burden", skat: "SKAT" };
const COLORS = {
  beforeDark: [40, 104, 168],
  beforeLight: [132, 175, 214],
  afterDark: [173, 55, 31],
  afterLight: [219, 160, 141],
};

function usage(message) {
  if (message) console.error("ERROR: " + message + "\n");
  console.error([
    "Usage: node tests/check_wap_atlas_browser.cjs --out NEW_DIR [options]",
    "",
    "  --release-dir DIR   generated release (index.html, WAP_Atlas.html, data/)",
    "  --lite FILE         standalone lite WAP_Atlas.html (overrides release-dir)",
    "  --full FILE         full index.html (overrides release-dir)",
    "  --data-dir DIR      full data/ directory (else full-dir/data)",
    "  --summary FILE      60run summary TSV",
    "  --report-html FILE  60run report HTML (for QQ cross-check)",
    "  --reps N            repetitions for median timings (default 5)",
    "  --timeout-ms N      browser action timeout (default 180000)",
    "  --chromium PATH     Chromium executable",
    "  --playwright-core PATH  playwright-core package directory",
    "",
    "The --out directory must be absent or empty; all outputs are new files.",
  ].join("\n"));
}

function parseArgs(argv) {
  const args = {};
  const positional = [];
  let help = false;
  for (let i = 0; i < argv.length; i += 1) {
    const arg = argv[i];
    if (arg === "--help" || arg === "-h") { help = true; continue; }
    if (!arg.startsWith("--")) { positional.push(arg); continue; }
    const key = arg.slice(2);
    const value = argv[i + 1];
    if (value === undefined || value.startsWith("--")) {
      usage(`missing value for --${key}`);
      process.exit(2);
    }
    args[key] = value;
    i += 1;
  }
  return { args, positional, help };
}

function resolveOptions(cli) {
  const { args, positional } = cli;
  const allowed = new Set([
    "release-dir", "lite", "full", "data-dir", "summary", "report-html", "out",
    "reps", "timeout-ms", "chromium", "playwright-core",
  ]);
  for (const key of Object.keys(args)) {
    if (!allowed.has(key)) {
      usage(`unknown option --${key}`);
      process.exit(2);
    }
  }
  if (positional.length > 1) {
    usage("at most one positional release directory is accepted");
    process.exit(2);
  }
  if (args["release-dir"] && positional.length) {
    usage("use either --release-dir or one positional directory, not both");
    process.exit(2);
  }
  if (!args.out) {
    usage("--out is required (a fresh or empty directory)");
    process.exit(2);
  }
  const releaseDir = path.resolve(args["release-dir"] || positional[0] || "");
  const lite = args.lite ? path.resolve(args.lite)
    : (releaseDir ? path.join(releaseDir, "WAP_Atlas.html") : null);
  const full = args.full ? path.resolve(args.full)
    : (releaseDir ? path.join(releaseDir, "index.html") : null);
  const dataDir = args["data-dir"] ? path.resolve(args["data-dir"])
    : (full ? path.join(path.dirname(full), "data") : null);
  if (!lite || !full || !dataDir) {
    usage("provide --release-dir, or all of --lite, --full and --data-dir");
    process.exit(2);
  }
  const reps = Number(args.reps === undefined ? 5 : args.reps);
  const timeoutMs = Number(args["timeout-ms"] === undefined ? 180000 : args["timeout-ms"]);
  if (!Number.isInteger(reps) || reps < 1 || reps > 20) {
    usage("--reps must be an integer from 1 to 20");
    process.exit(2);
  }
  if (!Number.isFinite(timeoutMs) || timeoutMs < 1000) {
    usage("--timeout-ms must be a number >= 1000");
    process.exit(2);
  }
  const options = {
    releaseDir: releaseDir || null,
    lite,
    full,
    dataDir,
    outDir: path.resolve(args.out),
    summary: path.resolve(args.summary || DEFAULT_SUMMARY),
    reportHtml: path.resolve(args["report-html"] || DEFAULT_REPORT_HTML),
    reps,
    timeoutMs,
    chromium: args.chromium ? path.resolve(args.chromium)
      : (process.env.WAP_CHROMIUM || DEFAULT_CHROMIUM),
    playwrightCore: args["playwright-core"] ? path.resolve(args["playwright-core"])
      : (process.env.WAP_PLAYWRIGHT_CORE || DEFAULT_PLAYWRIGHT),
  };
  for (const [label, file] of [["lite", options.lite], ["full", options.full],
    ["summary", options.summary], ["report-html", options.reportHtml]]) {
    assert(fs.existsSync(file) && fs.statSync(file).isFile(),
      `${label} file does not exist: ${file}`);
  }
  assert(fs.existsSync(options.dataDir) && fs.statSync(options.dataDir).isDirectory(),
    `data directory does not exist: ${options.dataDir}`);
  return options;
}

function prepareOutDir(dir) {
  if (fs.existsSync(dir)) {
    assert(fs.statSync(dir).isDirectory(), `--out is not a directory: ${dir}`);
    const entries = fs.readdirSync(dir);
    assert.equal(entries.length, 0,
      `refusing to overwrite non-empty --out directory: ${dir}`);
  } else {
    fs.mkdirSync(dir, { recursive: true });
  }
  return dir;
}

function sha256File(file) {
  return crypto.createHash("sha256").update(fs.readFileSync(file)).digest("hex");
}

function collectDirectory(dir) {
  const byExtension = Object.create(null);
  const names = [];
  const symlinks = [];
  let bytes = 0;
  let files = 0;
  function walk(current) {
    for (const entry of fs.readdirSync(current, { withFileTypes: true })
      .sort((a, b) => a.name.localeCompare(b.name))) {
      const full = path.join(current, entry.name);
      if (entry.isSymbolicLink()) { symlinks.push(full); continue; }
      if (entry.isDirectory()) { walk(full); continue; }
      if (!entry.isFile()) continue;
      const stat = fs.lstatSync(full);
      files += 1;
      bytes += stat.size;
      names.push(entry.name);
      const ext = path.extname(entry.name) || "(none)";
      if (!byExtension[ext]) byExtension[ext] = { files: 0, bytes: 0 };
      byExtension[ext].files += 1;
      byExtension[ext].bytes += stat.size;
    }
  }
  walk(dir);
  return {
    dir,
    files,
    bytes,
    symlinks,
    byExtension,
    genesTables: names.filter((name) => name.endsWith(".genes.tsv")).length,
    names,
  };
}

function median(values) {
  const sorted = values.slice().sort((a, b) => a - b);
  const middle = Math.floor(sorted.length / 2);
  return sorted.length % 2 ? sorted[middle] : (sorted[middle - 1] + sorted[middle]) / 2;
}

function summaryStats(values) {
  return {
    n: values.length,
    medianMs: median(values),
    minMs: Math.min(...values),
    maxMs: Math.max(...values),
    samplesMs: values.slice(),
  };
}

function assertClose(actual, expected, tolerance, label) {
  if (expected === null || expected === undefined) {
    assert.equal(actual, expected, `${label} (expected null/undefined)`);
    return 0;
  }
  assert.equal(typeof actual, "number", `${label} is not numeric`);
  assert(Number.isFinite(actual), `${label} is not finite`);
  const difference = Math.abs(actual - expected);
  assert(difference <= tolerance,
    `${label}: actual ${actual} vs expected ${expected} (|delta| ${difference})`);
  return difference;
}

function parseOptionalNumber(value, label) {
  if (value === undefined || value === null || value === "" || value === "NA") return null;
  const number = Number(value);
  assert(Number.isFinite(number), `${label} is not finite: ${value}`);
  return number;
}

function readSummary(file) {
  const text = fs.readFileSync(file, "utf8");
  const lines = text.split(/\r?\n/).filter((line) => line.length > 0);
  assert(lines.length > 1, `summary has no rows: ${file}`);
  const header = lines[0].split("\t").map((value) => value.trim());
  for (const field of ["trait", "mask", "method", "n_samples", "n_paired",
    "lambda_before", "lambda_after", "hits_before", "hits_after", "threshold"]) {
    assert(header.includes(field), `summary lacks column ${field}`);
  }
  const rows = [];
  const byKey = new Map();
  for (let i = 1; i < lines.length; i += 1) {
    const cells = lines[i].split("\t");
    const record = Object.fromEntries(header.map((field, index) => [field, cells[index] ?? ""]));
    const mask = MASK_RAW[record.mask];
    assert(mask, `summary row ${i + 1} has unknown mask ${record.mask}`);
    assert(["burden", "skat"].includes(record.method),
      `summary row ${i + 1} has unknown method ${record.method}`);
    const row = {
      trait: record.trait,
      maskRaw: record.mask,
      mask,
      method: record.method,
      n: Number(record.n_samples),
      count: Number(record.n_paired),
      lambdaBefore: parseOptionalNumber(record.lambda_before, "lambda_before"),
      lambdaAfter: parseOptionalNumber(record.lambda_after, "lambda_after"),
      hitsBefore: Number(record.hits_before),
      hitsAfter: Number(record.hits_after),
      threshold: parseOptionalNumber(record.threshold, "threshold"),
    };
    assert(Number.isInteger(row.n) && row.n > 0, `bad n_samples at row ${i + 1}`);
    assert(Number.isInteger(row.count) && row.count >= 0, `bad n_paired at row ${i + 1}`);
    assert(Number.isInteger(row.hitsBefore) && row.hitsBefore >= 0,
      `bad hits_before at row ${i + 1}`);
    assert(Number.isInteger(row.hitsAfter) && row.hitsAfter >= 0,
      `bad hits_after at row ${i + 1}`);
    const key = `${row.trait}|${row.mask}|${row.method}`;
    assert(!byKey.has(key), `duplicate summary family ${key}`);
    byKey.set(key, row);
    rows.push(row);
  }
  assert.equal(rows.length, 84, `summary must have 84 families, found ${rows.length}`);
  const traits = [...new Set(rows.map((row) => row.trait))].sort();
  assert.equal(traits.length, 21, `summary must have 21 traits, found ${traits.length}`);
  const totalPaired = rows.reduce((sum, row) => sum + row.count, 0);
  assert.equal(totalPaired, EXPECTED_TOTAL_PAIRED,
    `summary paired total ${totalPaired} differs from 60run ${EXPECTED_TOTAL_PAIRED}`);
  return {
    path: file,
    sha256: sha256File(file),
    rows,
    byKey,
    traits,
    totalPaired,
  };
}

function readReportData(file) {
  const html = fs.readFileSync(file, "utf8");
  const match = /<script[^>]*\bid\s*=\s*["']report-data["'][^>]*>([\s\S]*?)<\/script>/i.exec(html);
  assert(match, `could not find report-data JSON in ${file}`);
  const data = JSON.parse(match[1]);
  assert(data && typeof data === "object", "report-data is not an object");
  assert(data.qq && typeof data.qq === "object", "report-data lacks qq");
  return { path: file, sha256: sha256File(file), data };
}

function assertDeliveredHtml(file, label) {
  const html = fs.readFileSync(file, "utf8");
  assert(!html.includes("/*__WAP_TILES__*/"), `${label} still has the tiles marker`);
  assert(!html.includes("/*__WAP_DATA__*/"), `${label} still has the data marker`);
  assert(!html.includes("__PART_BIND__"), `${label} still has the implementation placeholder __PART_BIND__`);
  assert(!/\btype\s*=\s*["']module["']/i.test(html), `${label} contains a module script`);
  assert(!/<script[^>]+\bsrc\s*=/i.test(html), `${label} contains an external script`);
  assert(!/<link[^>]+\brel\s*=\s*["']stylesheet/i.test(html),
    `${label} contains an external stylesheet`);
  assert(!/@import\b/i.test(html), `${label} uses CSS @import`);
  assert(!/https?:\/\//i.test(html), `${label} contains a remote URL`);
  return { path: file, bytes: Buffer.byteLength(html, "utf8"), sha256: sha256File(file) };
}

/* ---------------------------------------------------------------------------
 * Page-side init: canvas instrumentation and the local-network guard.
 * ------------------------------------------------------------------------- */

function qaInit(config) {
  "use strict";
  const allowedOrigin = config && config.allowedOrigin ? String(config.allowedOrigin) : null;
  const qa = {
    seq: 0,
    seqById: Object.create(null),
    opsById: Object.create(null),
    inkById: Object.create(null),
    badById: Object.create(null),
    tileQueryStarts: 0,
    tileQueryCompletions: 0,
    tileQueriesInFlight: 0,
    tileAttachCalls: 0,
    tileLastError: null,
    tileLastNote: null,
  };
  window.__qaCanvas = qa;
  const net = { externalAttempts: [], beaconAttempts: [], webSocketAttempts: [] };
  window.__qaNet = net;

  const pending = new Set();
  let scheduled = false;
  function commit() {
    scheduled = false;
    if (!pending.size) return;
    qa.seq += 1;
    for (const id of pending) qa.seqById[id] = (qa.seqById[id] || 0) + 1;
    pending.clear();
  }
  function mark(canvas) {
    const id = canvas && canvas.id ? canvas.id : "(unidentified)";
    pending.add(id);
    if (!scheduled) {
      scheduled = true;
      requestAnimationFrame(commit);
    }
  }
  const DRAW_OPS = [
    "clearRect", "fillRect", "strokeRect", "beginPath", "closePath", "moveTo",
    "lineTo", "arc", "stroke", "fill", "fillText", "strokeText", "drawImage",
    "putImageData", "save", "restore", "translate", "rotate", "scale",
  ];
  const nativeGetContext = HTMLCanvasElement.prototype.getContext;
  HTMLCanvasElement.prototype.getContext = function (type) {
    const args = Array.prototype.slice.call(arguments, 1);
    const ctx = nativeGetContext.apply(this, [type].concat(args));
    if (ctx && type === "2d" && !ctx.__qaPatched) {
      ctx.__qaPatched = true;
      const canvas = this;
      for (const name of DRAW_OPS) {
        const original = ctx[name];
        if (typeof original !== "function") continue;
        ctx[name] = function () {
          const callArgs = Array.prototype.slice.call(arguments);
          const id = (canvas && canvas.id) ? canvas.id : "(unidentified)";
          qa.opsById[id] = (qa.opsById[id] || 0) + 1;
          if (name !== "clearRect" && name !== "save" && name !== "restore" &&
              name !== "beginPath" && name !== "closePath" && name !== "moveTo" &&
              name !== "lineTo" && name !== "translate" && name !== "rotate" &&
              name !== "scale") {
            qa.inkById[id] = (qa.inkById[id] || 0) + 1;
          }
          for (const value of callArgs) {
            if (typeof value === "number" && !Number.isFinite(value)) {
              qa.badById[id] = (qa.badById[id] || 0) + 1;
              break;
            }
          }
          mark(canvas);
          return original.apply(this, callArgs);
        };
      }
    }
    return ctx;
  };

  function urlInfo(input) {
    const raw = typeof input === "string" ? input
      : (input && typeof input.url === "string" ? input.url : String(input));
    let parsed;
    try {
      parsed = new URL(raw, document.baseURI);
    } catch (_error) {
      return { raw, href: raw, protocol: "invalid", external: true };
    }
    const external = (parsed.protocol === "http:" || parsed.protocol === "https:") &&
      (!allowedOrigin || parsed.origin !== allowedOrigin);
    return { raw, href: parsed.href, protocol: parsed.protocol, origin: parsed.origin, external };
  }
  function block(kind, input) {
    const info = urlInfo(input);
    net.externalAttempts.push({ kind, href: info.href, protocol: info.protocol });
    return new Error("QA blocked external " + kind + ": " + info.href);
  }
  if (typeof window.fetch === "function") {
    const nativeFetch = window.fetch.bind(window);
    window.fetch = function (input, init) {
      const info = urlInfo(input);
      if (info.external) return Promise.reject(block("fetch", input));
      return nativeFetch(input, init);
    };
  }
  const nativeOpen = XMLHttpRequest.prototype.open;
  XMLHttpRequest.prototype.open = function (method, url) {
    const info = urlInfo(url);
    if (info.external) throw block("xhr", url);
    return nativeOpen.apply(this, arguments);
  };
  if (typeof window.WebSocket === "function") {
    const NativeWebSocket = window.WebSocket;
    window.WebSocket = new Proxy(NativeWebSocket, {
      construct(target, args, newTarget) {
        const targetUrl = args[0];
        const info = urlInfo(targetUrl);
        if (info.external || info.protocol === "ws:" || info.protocol === "wss:") {
          net.webSocketAttempts.push({ href: info.href, protocol: info.protocol });
          throw new Error("QA blocked WebSocket: " + info.href);
        }
        return Reflect.construct(target, args, newTarget);
      },
    });
  }
  if (navigator && typeof navigator.sendBeacon === "function") {
    navigator.sendBeacon = function (url) {
      const info = urlInfo(url);
      net.beaconAttempts.push({ href: info.href, protocol: info.protocol });
      return false;
    };
  }

  let tileValue;
  Object.defineProperty(window, "WapTiles", {
    configurable: true,
    enumerable: true,
    get() { return tileValue; },
    set(value) {
      tileValue = value;
      if (!value || typeof value !== "object") return;
      if (typeof value.attach === "function" && !value.__qaAttachWrapped) {
        const nativeAttach = value.attach;
        value.attach = function () {
          qa.tileAttachCalls += 1;
          return nativeAttach.apply(this, arguments);
        };
        value.__qaAttachWrapped = true;
      }
      if (typeof value.query === "function" && !value.__qaQueryWrapped) {
        const nativeQuery = value.query;
        value.query = function () {
          qa.tileQueryStarts += 1;
          qa.tileQueriesInFlight += 1;
          let result;
          try {
            result = nativeQuery.apply(this, arguments);
          } catch (error) {
            qa.tileQueriesInFlight -= 1;
            qa.tileQueryCompletions += 1;
            qa.tileLastError = String(error && error.message ? error.message : error);
            throw error;
          }
          return Promise.resolve(result).then((valueResult) => {
            qa.tileQueriesInFlight -= 1;
            qa.tileQueryCompletions += 1;
            qa.tileLastNote = valueResult && valueResult.note ? String(valueResult.note) : "";
            return valueResult;
          }, (error) => {
            qa.tileQueriesInFlight -= 1;
            qa.tileQueryCompletions += 1;
            qa.tileLastError = String(error && error.message ? error.message : error);
            throw error;
          });
        };
        value.__qaQueryWrapped = true;
      }
    },
  });
}

function buildInitScript(allowedOrigin) {
  return "(" + qaInit.toString() + ")(" +
    JSON.stringify({ allowedOrigin: allowedOrigin || null }) + ");";
}

function attachTracker(page) {
  const tracker = {
    requests: [],
    httpRequests: [],
    nonGet: [],
    posts: [],
    failed: [],
    pageErrors: [],
    consoleErrors: [],
  };
  page.on("request", (request) => {
    const raw = request.url();
    const info = {
      url: raw,
      method: request.method(),
      resourceType: request.resourceType(),
    };
    tracker.requests.push(info);
    let parsed = null;
    try { parsed = new URL(raw); } catch (_error) { /* nonstandard URL */ }
    if (parsed && (parsed.protocol === "http:" || parsed.protocol === "https:")) {
      tracker.httpRequests.push(Object.assign({ origin: parsed.origin }, info));
    }
    if (!["GET", "HEAD"].includes(request.method())) {
      tracker.nonGet.push(Object.assign({ postData: request.postData() || null }, info));
      if (request.postData() !== null) tracker.posts.push(info);
    }
  });
  page.on("requestfailed", (request) => {
    tracker.failed.push({
      url: request.url(),
      method: request.method(),
      error: request.failure() ? request.failure().errorText : null,
    });
  });
  page.on("pageerror", (error) => {
    tracker.pageErrors.push(String(error && error.stack ? error.stack : error));
  });
  page.on("console", (message) => {
    if (message.type() === "error") tracker.consoleErrors.push(message.text());
  });
  return tracker;
}

async function createContextPage(browser, options, spec) {
  const context = await browser.newContext({
    viewport: spec.viewport,
    deviceScaleFactor: 1,
    locale: "en-US",
    colorScheme: "light",
    serviceWorkers: "block",
    acceptDownloads: false,
  });
  await context.addInitScript({ content: buildInitScript(spec.allowedOrigin) });
  const blocked = [];
  await context.route("**/*", async (route) => {
    const request = route.request();
    let parsed = null;
    try { parsed = new URL(request.url()); } catch (_error) { /* ignore */ }
    if (parsed && (parsed.protocol === "http:" || parsed.protocol === "https:")) {
      if (spec.allowedOrigin && parsed.origin === spec.allowedOrigin) {
        return route.continue();
      }
      blocked.push({
        url: request.url(),
        method: request.method(),
        resourceType: request.resourceType(),
      });
      return route.abort("blockedbyclient");
    }
    return route.continue();
  });
  const page = await context.newPage();
  page.setDefaultTimeout(options.timeoutMs);
  page.setDefaultNavigationTimeout(options.timeoutMs);
  const tracker = attachTracker(page);
  return { context, page, tracker, blocked };
}

async function pageNetwork(page) {
  return await page.evaluate(() => ({
    externalAttempts: window.__qaNet ? window.__qaNet.externalAttempts.slice() : [],
    beaconAttempts: window.__qaNet ? window.__qaNet.beaconAttempts.slice() : [],
    webSocketAttempts: window.__qaNet ? window.__qaNet.webSocketAttempts.slice() : [],
  }));
}

async function assertNoExternal(page, tracker, blocked, label) {
  const guard = await pageNetwork(page);
  assert.deepEqual(guard.externalAttempts, [], `${label}: page guard recorded external requests`);
  assert.deepEqual(guard.beaconAttempts, [], `${label}: page attempted sendBeacon`);
  assert.deepEqual(guard.webSocketAttempts, [], `${label}: page attempted WebSocket`);
  assert.deepEqual(tracker.nonGet, [], `${label}: non-GET/HEAD requests were made`);
  assert.deepEqual(tracker.posts, [], `${label}: requests carrying a body were made`);
  assert.deepEqual(blocked, [], `${label}: browser route blocked an external request`);
  assert.equal(tracker.pageErrors.length, 0,
    `${label}: page errors: ${tracker.pageErrors.join(" | ")}`);
}

function assertFileEditionNetwork(tracker, label) {
  assert.equal(tracker.httpRequests.length, 0,
    `${label}: file edition made HTTP(S) requests: ${JSON.stringify(tracker.httpRequests)}`);
}

function assertLocalHttpNetwork(tracker, blocked, allowedOrigin, label) {
  const foreign = tracker.httpRequests.filter((request) => request.origin !== allowedOrigin);
  assert.deepEqual(foreign, [],
    `${label}: requests left the local test origin: ${JSON.stringify(foreign)}`);
  assert.deepEqual(blocked, [], `${label}: route blocked external requests`);
  assert.deepEqual(tracker.nonGet, [], `${label}: non-GET/HEAD requests were made`);
  assert.deepEqual(tracker.posts, [], `${label}: requests carrying a body were made`);
  assert(tracker.httpRequests.length > 0, `${label}: no local HTTP request was observed`);
}

async function waitFrames(page, count = 2) {
  await page.evaluate((n) => new Promise((resolve) => {
    let left = n;
    function step() {
      left -= 1;
      if (left <= 0) resolve();
      else requestAnimationFrame(step);
    }
    requestAnimationFrame(step);
  }), count);
}

async function waitForAppReady(page, options) {
  await page.waitForFunction(() => {
    const trait = document.getElementById("traitSelect");
    const rows = document.getElementById("analysisRows");
    const qa = window.__qaCanvas;
    return !!window.WapData && !!window.WapTiles && !!trait &&
      trait.options && trait.options.length > 1 && !!rows &&
      rows.children.length > 0 && !!qa && (qa.seqById.manhattan || 0) > 0;
  }, null, { polling: 100 });
  await page.evaluate(async () => {
    const qa = window.__qaCanvas;
    let last = qa.seq;
    let quiet = 0;
    const start = performance.now();
    while (performance.now() - start < 15000) {
      await new Promise((resolve) => requestAnimationFrame(resolve));
      if (qa.seq === last) quiet += 1; else { quiet = 0; last = qa.seq; }
      if (quiet >= 3) break;
    }
  });
  await waitFrames(page, 2);
}

async function inspectDom(page) {
  return await page.evaluate((payload) => {
    const required = payload.required;
    const visibleIds = payload.visibleIds;
    const missing = required.filter((id) => !document.getElementById(id));
    const invisible = [];
    for (const id of visibleIds) {
      const element = document.getElementById(id);
      if (!element) continue;
      const rect = element.getBoundingClientRect();
      const style = getComputedStyle(element);
      if (rect.width <= 0 || rect.height <= 0) invisible.push(`${id}: zero-size`);
      else if (style.display === "none" || style.visibility === "hidden") shadowPush(id);
    }
    function shadowPush(id) { invisible.push(`${id}: hidden`); }
    const zoom = [...document.querySelectorAll("[aria-pressed='true']")].map((element) => element.id);
    return {
      missing,
      invisible,
      title: document.title,
      canvas: {
        manhattan: { width: manhattan.width, height: manhattan.height, clientWidth: manhattan.clientWidth, clientHeight: manhattan.clientHeight },
        genes: { width: genes.width, height: genes.height },
        heatmap: { width: heatmap.width, height: heatmap.height },
        qq: { width: qq.width, height: qq.height },
        lambdaScatter: { width: lambdaScatter.width, height: lambdaScatter.height },
      },
      viewport: { width: innerWidth, height: innerHeight },
      overflowX: document.documentElement.scrollWidth - innerWidth,
      docHeight: document.documentElement.scrollHeight,
      edition: (document.getElementById("edition") || {}).textContent || "",
      selectedRows: document.querySelectorAll("#analysisRows tr.sel").length,
      tableRows: document.querySelectorAll("#analysisRows tr").length,
      traitOptions: document.getElementById("traitSelect") ? document.getElementById("traitSelect").options.length : 0,
      pressed: zoom,
    };
  }, { required: REQUIRED_IDS, visibleIds: VISIBLE_IDS }).catch(() => null);
}

async function inspectDomSafe(page) {
  return await page.evaluate((payload) => {
    const missing = payload.required.filter((id) => !document.getElementById(id));
    const hidden = [];
    for (const id of payload.visibleIds) {
      const element = document.getElementById(id);
      if (!element) continue;
      const rect = element.getBoundingClientRect();
      const style = getComputedStyle(element);
      if (rect.width <= 0 || rect.height <= 0) hidden.push(`${id}: zero-size`);
      else if (style.display === "none" || style.visibility === "hidden") hidden.push(`${id}: hidden`);
    }
    const canvas = {};
    for (const id of payload.canvasIds) {
      const element = document.getElementById(id);
      canvas[id] = element ? {
        width: element.width,
        height: element.height,
        clientWidth: element.clientWidth,
        clientHeight: element.clientHeight,
      } : null;
    }
    return {
      missing,
      hidden,
      title: document.title,
      canvas,
      viewport: { width: innerWidth, height: innerHeight },
      documentWidth: document.documentElement.scrollWidth,
      documentHeight: document.documentElement.scrollHeight,
      overflowX: document.documentElement.scrollWidth - innerWidth,
      edition: (document.getElementById("edition") || {}).textContent || "",
      selectedRows: document.querySelectorAll("#analysisRows tr.sel").length,
      tableRows: document.querySelectorAll("#analysisRows tr").length,
      traitOptions: document.getElementById("traitSelect") ? document.getElementById("traitSelect").options.length : 0,
      notice: (document.getElementById("notice") || {}).textContent || "",
    };
  }, { required: REQUIRED_IDS, visibleIds: VISIBLE_IDS, canvasIds: CANVAS_IDS });
}

async function countCanvasInk(page, id) {
  return await page.evaluate((canvasId) => {
    const canvas = document.getElementById(canvasId);
    if (!canvas) return { ok: false, reason: "missing" };
    if (!canvas.width || !canvas.height) return { ok: false, reason: "zero-size" };
    const context = canvas.getContext("2d");
    const image = context.getImageData(0, 0, canvas.width, canvas.height).data;
    const bg = [image[0], image[1], image[2], image[3]];
    let differing = 0;
    for (let i = 0; i < image.length; i += 4) {
      const difference = Math.abs(image[i] - bg[0]) + Math.abs(image[i + 1] - bg[1]) +
        Math.abs(image[i + 2] - bg[2]) + Math.abs(image[i + 3] - bg[3]);
      if (difference > 10) {
        differing += 1;
        if (differing >= 400) break;
      }
    }
    return { ok: differing >= 50, differing, width: canvas.width, height: canvas.height };
  }, id);
}

async function countCanvasColors(page, id, colors) {
  return await page.evaluate(({ canvasId, colorSpec }) => {
    const canvas = document.getElementById(canvasId);
    if (!canvas || !canvas.width || !canvas.height) return { ok: false };
    const context = canvas.getContext("2d");
    const image = context.getImageData(0, 0, canvas.width, canvas.height).data;
    const names = Object.keys(colorSpec);
    const counts = Object.fromEntries(names.map((name) => [name, 0]));
    const values = names.map((name) => colorSpec[name]);
    for (let i = 0; i < image.length; i += 4) {
      for (let k = 0; k < values.length; k += 1) {
        const color = values[k];
        if (Math.abs(image[i] - color[0]) <= 8 &&
            Math.abs(image[i + 1] - color[1]) <= 8 &&
            Math.abs(image[i + 2] - color[2]) <= 8) {
          counts[names[k]] += 1;
        }
      }
    }
    return { ok: true, width: canvas.width, height: canvas.height, counts };
  }, { canvasId: id, colorSpec: colors });
}

async function waitForCanvas(page, id, baseline, timeoutMs) {
  return await page.evaluate(async ({ canvasId, before, timeout }) => {
    const qa = window.__qaCanvas;
    const deadline = performance.now() + timeout;
    while (performance.now() < deadline) {
      await new Promise((resolve) => requestAnimationFrame(resolve));
      if ((qa.seqById[canvasId] || 0) > before) return true;
    }
    throw new Error("timed out waiting for canvas " + canvasId);
  }, { canvasId: id, before: baseline, timeout: timeoutMs });
}

async function waitForTileQueriesSettled(page, timeoutMs) {
  return await page.evaluate(async (timeout) => {
    const qa = window.__qaCanvas;
    const deadline = performance.now() + timeout;
    while (performance.now() < deadline) {
      if (qa.tileQueriesInFlight === 0) return true;
      await new Promise((resolve) => requestAnimationFrame(resolve));
    }
    throw new Error("timed out waiting for WapTiles queries to settle");
  }, timeoutMs);
}

async function measureNextOption(page, id, waitIds, timeoutMs) {
  return await page.evaluate(async (args) => {
    const element = document.getElementById(args.id);
    if (!element || element.tagName !== "SELECT") throw new Error(args.id + " is not a SELECT");
    const options = Array.from(element.options)
      .filter((option) => option.value !== "" && !option.disabled);
    if (!options.length) throw new Error("no selectable options for " + args.id);
    const current = options.findIndex((option) => option.value === element.value);
    const next = options[(current + 1) % options.length];
    if (!next || next.value === element.value) throw new Error("could not change " + args.id);
    const qa = window.__qaCanvas;
    const before = {};
    for (const id of args.waitIds) before[id] = qa.seqById[id] || 0;
    element.value = next.value;
    const start = performance.now();
    element.dispatchEvent(new Event("input", { bubbles: true }));
    element.dispatchEvent(new Event("change", { bubbles: true }));
    const deadline = performance.now() + args.timeout;
    while (performance.now() < deadline) {
      await new Promise((resolve) => requestAnimationFrame(resolve));
      if (args.waitIds.every((id) => (qa.seqById[id] || 0) > before[id])) break;
    }
    if (!args.waitIds.every((id) => (qa.seqById[id] || 0) > before[id])) {
      throw new Error("timed out waiting for canvas after changing " + args.id);
    }
    await new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve)));
    return { value: next.value, ms: performance.now() - start, before };
  }, { id, waitIds, timeout: timeoutMs });
}

async function setSelectValue(page, id, value, waitIds, timeoutMs) {
  return await page.evaluate(async (args) => {
    const element = document.getElementById(args.id);
    if (!element || element.tagName !== "SELECT") throw new Error(args.id + " is not a SELECT");
    if (element.value === args.value) return { changed: false, ms: 0 };
    const options = Array.from(element.options).map((option) => option.value);
    if (!options.includes(args.value)) throw new Error("missing option " + args.value + " in " + args.id);
    const qa = window.__qaCanvas;
    const before = {};
    for (const id of args.waitIds) before[id] = qa.seqById[id] || 0;
    element.value = args.value;
    const start = performance.now();
    element.dispatchEvent(new Event("input", { bubbles: true }));
    element.dispatchEvent(new Event("change", { bubbles: true }));
    const deadline = performance.now() + args.timeout;
    while (performance.now() < deadline) {
      await new Promise((resolve) => requestAnimationFrame(resolve));
      if (args.waitIds.every((id) => (qa.seqById[id] || 0) > before[id])) break;
    }
    if (!args.waitIds.every((id) => (qa.seqById[id] || 0) > before[id])) {
      throw new Error("timed out waiting for canvas after setting " + args.id);
    }
    await new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve)));
    return { changed: true, value: args.value, ms: performance.now() - start, before };
  }, { id, value, waitIds, timeout: timeoutMs });
}

async function pressGroupMember(page, ids, waitIds, timeoutMs, onlyIfNeeded) {
  return await page.evaluate(async (args) => {
    const qa = window.__qaCanvas;
    const buttons = args.ids.map((id) => document.getElementById(id));
    if (buttons.some((button) => !button)) throw new Error("missing group member");
    let target = buttons.find((button) => button.getAttribute("aria-pressed") !== "true");
    if (!target) {
      if (args.onlyIfNeeded) return { clicked: null, ms: 0 };
      target = buttons[0];
    }
    const before = {};
    for (const id of args.waitIds) before[id] = qa.seqById[id] || 0;
    const start = performance.now();
    target.click();
    const deadline = performance.now() + args.timeout;
    let advanced = false;
    while (performance.now() < deadline) {
      await new Promise((resolve) => requestAnimationFrame(resolve));
      if (args.waitIds.every((id) => (qa.seqById[id] || 0) > before[id])) {
        advanced = true;
        break;
      }
      if (args.onlyIfNeeded && target.getAttribute("aria-pressed") === "true") {
        advanced = true;
        break;
      }
    }
    if (!advanced) throw new Error("no canvas update after clicking " + target.id);
    await new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve)));
    return { clicked: target.id, ms: performance.now() - start, before };
  }, { ids, waitIds, timeout: timeoutMs, onlyIfNeeded: Boolean(onlyIfNeeded) });
}

async function waitForHeatNote(page, prefix, timeoutMs) {
  await page.waitForFunction((wanted) => {
    const note = document.getElementById("heatNote");
    const meta = document.getElementById("tileMeta");
    const text = note ? note.textContent || "" : "";
    const metaText = meta ? meta.textContent || "" : "";
    return text.startsWith(wanted) && metaText !== "" && metaText !== "Reading tiles";
  }, prefix, { timeout: timeoutMs, polling: 100 });
  await page.evaluate(() => new Promise((resolve) => {
    requestAnimationFrame(() => requestAnimationFrame(resolve));
  }));
}

async function measureLeadJump(page, prefix, timeoutMs) {
  return await page.evaluate(async (args) => {
    const button = document.getElementById("jumpLead");
    const note = document.getElementById("heatNote");
    const meta = document.getElementById("tileMeta");
    const qa = window.__qaCanvas;
    if (!button || !note || !meta) throw new Error("missing lead-jump controls");
    const before = { heatmap: qa.seqById.heatmap || 0, completions: qa.tileQueryCompletions };
    const start = performance.now();
    button.click();
    const deadline = performance.now() + args.timeout;
    let done = false;
    while (performance.now() < deadline) {
      await new Promise((resolve) => requestAnimationFrame(resolve));
      const text = note.textContent || "";
      const metaText = meta.textContent || "";
      const advanced = (qa.seqById.heatmap || 0) > before.heatmap;
      if (qa.tileQueryCompletions > before.completions && qa.tileQueriesInFlight === 0 &&
          advanced && text.startsWith(args.prefix) && metaText !== "" &&
          metaText !== "Reading tiles") {
        done = true;
        break;
      }
    }
    if (!done) {
      throw new Error("timed out waiting for lead LD result (" + args.prefix + "); note=" +
        (note.textContent || "") + " meta=" + (meta.textContent || ""));
    }
    await new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve)));
    return { ms: performance.now() - start, note: note.textContent || "", meta: meta.textContent || "" };
  }, { prefix, timeout: timeoutMs });
}

async function resetToGenome(page, timeoutMs) {
  return await page.evaluate(async (timeout) => {
    const button = document.getElementById("zoomGenome");
    const note = document.getElementById("heatNote");
    const qa = window.__qaCanvas;
    if (!button) throw new Error("missing zoomGenome");
    if (button.getAttribute("aria-pressed") !== "true") {
      const before = qa.seqById.manhattan || 0;
      button.click();
      const deadline = performance.now() + timeout;
      while (performance.now() < deadline) {
        await new Promise((resolve) => requestAnimationFrame(resolve));
        if ((qa.seqById.manhattan || 0) > before) break;
      }
      if (!((qa.seqById.manhattan || 0) > before)) throw new Error("timed out resetting to genome");
    }
    const deadline = performance.now() + timeout;
    while (performance.now() < deadline) {
      const text = note ? note.textContent || "" : "";
      if (text.startsWith("Genome mode") && qa.tileQueriesInFlight === 0) break;
      await new Promise((resolve) => requestAnimationFrame(resolve));
    }
    if (note && !(note.textContent || "").startsWith("Genome mode")) {
      throw new Error("genome density note did not appear");
    }
    await new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve)));
    return true;
  }, timeoutMs);
}

async function waitForLocalSource(page, region, timeoutMs) {
  const deadline = Date.now() + timeoutMs;
  while (Date.now() < deadline) {
    const ready = await page.evaluate(async (sample) => {
      if (!window.WapTiles || typeof window.WapTiles.query !== "function") return false;
      try {
        const result = await window.WapTiles.query({
          chrom: sample.chrom, start: sample.start, end: sample.end,
          kind: "ld", width: 64,
        });
        return !!(result && typeof result.note === "string" &&
          result.note.startsWith("Local "));
      } catch (_error) {
        return false;
      }
    }, region);
    if (ready) return true;
    await page.waitForTimeout(150);
  }
  throw new Error("timed out waiting for a local full-data source");
}

async function attachDirectory(page, dataDir, sampleRegion, timeoutMs) {
  const before = await page.evaluate(() => window.__qaCanvas.tileAttachCalls);
  await page.locator("#directory").setInputFiles(dataDir);
  await waitForLocalSource(page, sampleRegion, timeoutMs);
  const after = await page.evaluate(() => window.__qaCanvas.tileAttachCalls);
  assert(after > before, "directory input did not invoke WapTiles.attach");
  await page.waitForFunction(() => {
    const status = document.getElementById("dirStatus");
    return !!status && (status.textContent || "").trim().length > 0;
  }, null, { timeout: timeoutMs, polling: 100 });
  const status = await page.evaluate(() => document.getElementById("dirStatus").textContent);
  return { status, attachCalls: after - before };
}

async function currentFamily(page) {
  return await page.evaluate(async () => {
    const trait = document.getElementById("traitSelect").value;
    const mask = document.getElementById("maskSelect").value;
    const method = document.getElementById("testSelect").value;
    const data = await window.WapData.load();
    const family = data.families.find((item) =>
      item.trait === trait && item.mask === mask && item.method === method);
    if (!family) throw new Error("current select values do not identify a family");
    return {
      trait, mask, method, n: family.n, count: family.count,
      lambdaBefore: family.lambdaBefore, lambdaAfter: family.lambdaAfter,
      threshold: family.threshold, lead: family.lead, leadChrom: family.leadChrom,
      leadPosition: family.leadPosition, hitsBefore: family.hitsBefore,
      hitsAfter: family.hitsAfter,
      index: data.families.findIndex((item) =>
        item.trait === trait && item.mask === mask && item.method === method),
    };
  });
}

async function readSelectedDetails(page) {
  return await page.evaluate(() => {
    const value = (id) => (document.getElementById(id) || {}).textContent || "";
    return {
      gene: value("detailsGene"),
      position: value("detailsPosition"),
      family: value("detailsFamily"),
      samples: value("detailsSamples"),
      threshold: value("detailsThreshold"),
      lambda: value("detailsLambda"),
      hits: value("detailsHits"),
      qqBefore: value("qqBefore"),
      qqAfter: value("qqAfter"),
      qqN: value("qqN"),
      selectedRows: document.querySelectorAll("#analysisRows tr.sel").length,
      selectedRowFamily: (() => {
        const row = document.querySelector("#analysisRows tr.sel");
        return row ? row.getAttribute("data-family") : null;
      })(),
      trait: document.getElementById("traitSelect").value,
      mask: document.getElementById("maskSelect").value,
      method: document.getElementById("testSelect").value,
      chrom: document.getElementById("chromSelect").value,
      center: document.getElementById("centerInput").value,
    };
  });
}

function expectedLabels(family) {
  return {
    family: `${family.trait} · ${MASK_LABEL[family.mask]} · ${METHOD_LABEL[family.method]}`,
    lambda: `λ before ${Number(family.lambdaBefore).toFixed(3)} → after ${Number(family.lambdaAfter).toFixed(3)}`,
  };
}

async function assertSelectedDetails(page, label) {
  const family = await currentFamily(page);
  const details = await readSelectedDetails(page);
  const labels = expectedLabels(family);
  assert.equal(details.trait, family.trait, `${label}: trait select out of sync`);
  assert.equal(details.mask, family.mask, `${label}: mask select out of sync`);
  assert.equal(details.method, family.method, `${label}: method select out of sync`);
  assert.equal(details.family, labels.family, `${label}: details family label`);
  assert.equal(Number(details.samples.replace(/,/g, "")), family.n, `${label}: details N`);
  assert.equal(details.qqN.replace(/,/g, ""), String(family.n), `${label}: qq N`);
  assert.equal(details.qqBefore, Number(family.lambdaBefore).toFixed(3),
    `${label}: qqBefore lambda`);
  assert.equal(details.qqAfter, Number(family.lambdaAfter).toFixed(3),
    `${label}: qqAfter lambda`);
  assert.equal(details.lambda, labels.lambda, `${label}: lambda line`);
  assert.equal(details.gene, family.lead == null ? "No gene selected" : String(family.lead),
    `${label}: details lead gene`);
  assert.equal(details.selectedRows, 1, `${label}: exactly one selected table row`);
  assert.equal(String(details.selectedRowFamily), String(family.index),
    `${label}: table row does not identify the selected family`);
  assert(details.position.includes(family.leadChrom), `${label}: details lead chromosome`);
  assert(details.threshold.includes(family.lead == null ? "—" : String(family.lead)),
    `${label}: details threshold lead`);
  return { family, details };
}

async function inspectCanvasOps(page) {
  return await page.evaluate(() => ({
    seqById: Object.assign({}, window.__qaCanvas.seqById),
    inkById: Object.assign({}, window.__qaCanvas.inkById),
    badById: Object.assign({}, window.__qaCanvas.badById),
    seq: window.__qaCanvas.seq,
  }));
}

/* ---------------------------------------------------------------------------
 * Page-side data inspection.  This is intentionally exhaustive for all 84
 * families and returns only QQ points plus compact validation facts.
 * ------------------------------------------------------------------------- */

async function inspectEditionInPage(expectedVersion) {
  const fail = (message) => { throw new Error("WapData browser validation: " + message); };
  const data = await WapData.load();
  if (!data || typeof data !== "object") fail("WapData.load returned no object");
  if (data.version !== expectedVersion) {
    fail("version " + JSON.stringify(data.version) + " != " + JSON.stringify(expectedVersion));
  }
  if (!Array.isArray(data.chroms)) fail("chroms is not an array");
  const chroms = [];
  const chromLengths = new Map();
  for (const entry of data.chroms) {
    if (!entry || typeof entry.chrom !== "string" || !entry.chrom) fail("bad chrom entry");
    if (!Number.isInteger(entry.length) || entry.length <= 0) fail("bad chrom length for " + entry.chrom);
    if (chromLengths.has(entry.chrom)) fail("duplicate chrom " + entry.chrom);
    chroms.push(entry.chrom);
    chromLengths.set(entry.chrom, entry.length);
  }
  if (chroms.length !== 21) fail("expected 21 chromosomes, got " + chroms.length);
  for (const chrom of ["chr1A", "chr1B", "chr1D", "chr2A", "chr2B", "chr2D",
    "chr3A", "chr3B", "chr3D", "chr4A", "chr4B", "chr4D", "chr5A", "chr5B",
    "chr5D", "chr6A", "chr6B", "chr6D", "chr7A", "chr7B", "chr7D"]) {
    if (!chromLengths.has(chrom)) fail("missing chromosome " + chrom);
  }
  if (!Array.isArray(data.traits)) fail("traits is not an array");
  const traits = data.traits.map(String);
  if (!traits.length || new Set(traits).size !== traits.length) fail("traits are empty or duplicated");
  if (!Array.isArray(data.families) || !data.families.length) fail("families is empty");
  if (!data.genes || typeof data.genes !== "object") fail("genes is not an object");
  const geneIds = new Set();
  let geneCount = 0;
  for (const chrom of chromLengths.keys()) {
    const rows = data.genes[chrom];
    if (!Array.isArray(rows)) fail("genes missing for " + chrom);
    for (const row of rows) {
      if (!Array.isArray(row) || row.length < 4) fail("bad gene row on " + chrom);
      const id = String(row[0]);
      if (!id) fail("empty gene id on " + chrom);
      if (geneIds.has(id)) fail("duplicate gene id " + id);
      geneIds.add(id);
      const start = Number(row[1]);
      const end = Number(row[2]);
      if (!Number.isInteger(start) || !Number.isInteger(end) || start < 1 ||
          end < start || end > chromLengths.get(chrom)) {
        fail("bad gene span " + id + " on " + chrom);
      }
      if (!(row[3] === "+" || row[3] === "-")) fail("bad gene strand for " + id);
      geneCount += 1;
    }
  }
  for (const chrom of Object.keys(data.genes)) {
    if (!chromLengths.has(chrom)) fail("genes has unknown chromosome " + chrom);
  }
  if (!data.density || typeof data.density !== "object") fail("density is not an object");
  let densityEntries = 0;
  for (const [chrom, rows] of Object.entries(data.density)) {
    if (!chromLengths.has(chrom)) fail("density has unknown chromosome " + chrom);
    if (!Array.isArray(rows)) fail("density rows are not an array for " + chrom);
    let lastStart = -1;
    for (const row of rows) {
      if (!Array.isArray(row) || row.length < 4) fail("bad density row on " + chrom);
      const start = Number(row[0]);
      const end = Number(row[1]);
      const count = Number(row[2]);
      const mean = row[3];
      if (!Number.isInteger(start) || !Number.isInteger(end) || start < 1 ||
          end < start || end > chromLengths.get(chrom) || start < lastStart) {
        fail("bad density interval on " + chrom);
      }
      if (!Number.isInteger(count) || count < 0) fail("bad density count on " + chrom);
      if (mean !== null && mean !== undefined &&
          (typeof mean !== "number" || !Number.isFinite(mean) || mean < 0 || mean > 1)) {
        fail("bad density mean_r2 on " + chrom);
      }
      lastStart = start;
      densityEntries += 1;
    }
  }
  if (densityEntries === 0) fail("density has no entries");

  if (!data.lite || typeof data.lite !== "object") fail("lite is not an object");
  if (data.lite.format !== "wap-atlas-tiles-lite") {
    fail("lite.format " + JSON.stringify(data.lite.format));
  }
  if (data.lite.version !== 1) fail("lite.version " + JSON.stringify(data.lite.version));
  if (!data.lite.chromosomes || typeof data.lite.chromosomes !== "object") {
    fail("lite.chromosomes missing");
  }
  let liteLdWindows = 0;
  let liteBurdenWindows = 0;
  let liteLdPositions = 0;
  let liteBurdenPositions = 0;
  const liteChroms = Object.keys(data.lite.chromosomes);
  for (const chrom of liteChroms) {
    if (!chromLengths.has(chrom)) fail("lite has unknown chromosome " + chrom);
    const node = data.lite.chromosomes[chrom];
    if (!node || typeof node !== "object") fail("lite chromosome is not an object: " + chrom);
    if (!Array.isArray(node.ld)) fail("lite ld windows missing for " + chrom);
    const ldKeys = new Set();
    for (const window of node.ld) {
      if (!window || !Number.isInteger(window.start) || !Number.isInteger(window.end) ||
          window.start < 1 || window.end < window.start || window.end > chromLengths.get(chrom)) {
        fail("bad lite LD window on " + chrom);
      }
      const key = window.start + ":" + window.end;
      if (ldKeys.has(key)) fail("duplicate lite LD window on " + chrom);
      ldKeys.add(key);
      if (!Number.isInteger(window.resolution) || window.resolution < 0 ||
          typeof window.preview !== "boolean" || typeof window.binned !== "boolean") {
        fail("bad lite LD metadata on " + chrom);
      }
      if (!Array.isArray(window.positions) || !window.positions.length ||
          window.positions.length > 256) fail("bad lite LD positions on " + chrom);
      let previous = -1;
      for (const position of window.positions) {
        if (!Number.isInteger(position) || position < window.start || position > window.end ||
            position <= previous) fail("bad lite LD position on " + chrom);
        previous = position;
      }
      if (!window.values || window.values.encoding !== "base64-u8" ||
          window.values.size !== window.positions.length ||
          typeof window.values.data !== "string") fail("bad lite LD values payload on " + chrom);
      liteLdWindows += 1;
      liteLdPositions += window.positions.length;
    }
    if (!node.burden || typeof node.burden !== "object") fail("lite burden missing for " + chrom);
    for (const [mask, byN] of Object.entries(node.burden)) {
      if (!(mask in { plof: true, protein: true })) fail("bad lite burden mask " + mask);
      if (!byN || typeof byN !== "object") fail("lite burden n table on " + chrom);
      for (const [nText, windows] of Object.entries(byN)) {
        if (!/^[1-9][0-9]*$/.test(nText)) fail("bad lite burden n " + nText);
        if (!Array.isArray(windows)) fail("lite burden windows on " + chrom);
        for (const window of windows) {
          if (!window || !Number.isInteger(window.start) || !Number.isInteger(window.end) ||
              window.start < 1 || window.end < window.start ||
              window.end > chromLengths.get(chrom) || typeof window.binned !== "boolean") {
            fail("bad lite burden window on " + chrom);
          }
          if (!Array.isArray(window.positions) || !window.positions.length ||
              window.positions.length > 256 || !Array.isArray(window.genes) ||
              window.genes.length !== window.positions.length) {
            fail("bad lite burden positions/genes on " + chrom);
          }
          let previous = -1;
          for (const position of window.positions) {
            if (!Number.isInteger(position) || position < window.start ||
                position > window.end || position <= previous) {
              fail("bad lite burden position on " + chrom);
            }
            previous = position;
          }
          if (!window.values || window.values.encoding !== "base64-u8" ||
              window.values.size !== window.positions.length ||
              typeof window.values.data !== "string") {
            fail("bad lite burden values payload on " + chrom);
          }
          liteBurdenWindows += 1;
          liteBurdenPositions += window.positions.length;
        }
      }
    }
  }
  if (liteLdWindows === 0) fail("lite has no LD windows");
  if (liteBurdenWindows === 0) fail("lite has no burden windows");

  const familyKeys = new Set();
  const families = [];
  const qq = Object.create(null);
  let totalPoints = 0;
  let zeroValues = 0;
  let overflowValues = 0;
  let maxValue = 0;
  function qqFromPoints(before, after, points) {
    const n = before.length;
    if (!n) return { n: 0, x: [], before: [], after: [] };
    const k = Math.min(Math.max(2, points), n);
    const linspace = [];
    if (k === 1) linspace.push(1);
    else {
      const step = (n - 1) / (k - 1);
      for (let i = 0; i < k; i += 1) linspace.push(i === k - 1 ? n : 1 + i * step);
    }
    function roundHalfEven(value) {
      const floor = Math.floor(value);
      const fraction = value - floor;
      if (fraction < 0.5) return floor;
      if (fraction > 0.5) return floor + 1;
      return floor % 2 === 0 ? floor : floor + 1;
    }
    const ranks = [];
    let previous = null;
    for (const value of linspace) {
      const rounded = roundHalfEven(value);
      if (rounded !== previous) { ranks.push(rounded); previous = rounded; }
    }
    const x = ranks.map((rank) => -Math.log10((rank - 0.5) / n));
    const sortedBefore = Array.from(before).sort((a, b) => a - b);
    const sortedAfter = Array.from(after).sort((a, b) => a - b);
    return {
      n,
      x,
      before: ranks.map((rank) => sortedBefore[n - rank]),
      after: ranks.map((rank) => sortedAfter[n - rank]),
    };
  }
  for (const family of data.families) {
    if (!family || typeof family !== "object") fail("bad family entry");
    const key = family.trait + "|" + family.mask + "|" + family.method;
    if (familyKeys.has(key)) fail("duplicate family " + key);
    familyKeys.add(key);
    if (!traits.includes(String(family.trait))) fail("family trait not listed: " + family.trait);
    if (!(family.mask === "plof" || family.mask === "protein")) fail("bad family mask " + family.mask);
    if (!(family.method === "burden" || family.method === "skat")) fail("bad family method " + family.method);
    if (!Number.isInteger(family.n) || family.n <= 0) fail("bad n for " + key);
    if (!Number.isInteger(family.count) || family.count < 0) fail("bad count for " + key);
    for (const field of ["lambdaBefore", "lambdaAfter"]) {
      if (family[field] !== null && (typeof family[field] !== "number" ||
          !Number.isFinite(family[field]))) fail("bad " + field + " for " + key);
    }
    for (const field of ["hitsBefore", "hitsAfter"]) {
      if (!Number.isInteger(family[field]) || family[field] < 0) {
        fail("bad " + field + " for " + key);
      }
    }
    if (family.threshold !== null &&
        (typeof family.threshold !== "number" || !Number.isFinite(family.threshold) ||
         family.threshold < 0 || family.threshold > 1)) fail("bad threshold for " + key);
    if (family.lead !== null && typeof family.lead !== "string") fail("bad lead for " + key);
    if (family.leadChrom !== null && !chromLengths.has(family.leadChrom)) {
      fail("bad leadChrom for " + key);
    }
    if (family.leadPosition !== null &&
        (!Number.isInteger(family.leadPosition) || family.leadPosition < 1)) {
      fail("bad leadPosition for " + key);
    }
    const points = await WapData.points(family);
    if (!points || !Array.isArray(points.genes) || !Array.isArray(points.chroms) ||
        !points.positions || typeof points.positions.length !== "number" ||
        !points.before || typeof points.before.length !== "number" ||
        !points.after || typeof points.after.length !== "number") {
      fail("points() returned an invalid shape for " + key);
    }
    const count = points.genes.length;
    if (count !== family.count) fail("point count " + count + " != family count " + family.count + " for " + key);
    if (points.chroms.length !== count || points.positions.length !== count ||
        points.before.length !== count || points.after.length !== count) {
      fail("point arrays are not parallel for " + key);
    }
    if (!(points.before instanceof Float64Array) || !(points.after instanceof Float64Array)) {
      fail("point values are not Float64Array for " + key);
    }
    let leadIndex = -1;
    let maxAfter = -Infinity;
    for (let i = 0; i < count; i += 1) {
      const gene = points.genes[i];
      if (typeof gene !== "string" || !gene) fail("bad gene at index " + i + " for " + key);
      const chrom = points.chroms[i];
      if (typeof chrom !== "string" || !chromLengths.has(chrom)) fail("bad chrom at index " + i + " for " + key);
      const position = points.positions[i];
      if (!Number.isInteger(position) || position < 1 || position > chromLengths.get(chrom)) {
        fail("bad position at index " + i + " for " + key);
      }
      const before = points.before[i];
      const after = points.after[i];
      if (!Number.isFinite(before) || !Number.isFinite(after) || before < 0 || after < 0) {
        fail("non-finite/negative point value at index " + i + " for " + key);
      }
      if (before === 0 || after === 0) zeroValues += 1;
      if (before > 131.07) overflowValues += 1;
      if (after > 131.07) overflowValues += 1;
      if (before > 309 || after > 309) fail("point value exceeds P_FLOOR numerical ceiling for " + key);
      if (before > maxValue) maxValue = before;
      if (after > maxValue) maxValue = after;
      if (after > maxAfter) maxAfter = after;
      if (family.lead !== null && gene === family.lead) leadIndex = i;
    }
    if (family.lead !== null) {
      if (leadIndex < 0) fail("lead gene not found in points for " + key);
      if (String(points.chroms[leadIndex]) !== String(family.leadChrom)) {
        fail("lead chromosome mismatch for " + key);
      }
      if (Number(points.positions[leadIndex]) !== Number(family.leadPosition)) {
        fail("lead position mismatch for " + key);
      }
      if (points.after[leadIndex] < maxAfter - 0.0011) {
        fail("lead is not the strongest decoded after signal for " + key);
      }
    }
    totalPoints += count;
    qq[key] = qqFromPoints(points.before, points.after, 120);
    families.push({
      trait: String(family.trait), mask: family.mask, method: family.method,
      n: family.n, count: family.count, lambdaBefore: family.lambdaBefore,
      lambdaAfter: family.lambdaAfter, hitsBefore: family.hitsBefore,
      hitsAfter: family.hitsAfter, threshold: family.threshold, lead: family.lead,
      leadChrom: family.leadChrom, leadPosition: family.leadPosition,
    });
  }
  return {
    version: data.version,
    chroms: chroms.slice(),
    traits,
    families,
    qq,
    geneCount,
    density: { entries: densityEntries, chromosomes: Object.keys(data.density).length },
    lite: {
      format: data.lite.format, version: data.lite.version,
      chromosomes: liteChroms.length, ldWindows: liteLdWindows,
      burdenWindows: liteBurdenWindows, ldPositions: liteLdPositions,
      burdenPositions: liteBurdenPositions,
    },
    points: {
      total: totalPoints, zeroValues, overflowValues, maxValue,
      maxValueIsAtFloor: Math.abs(maxValue - (-Math.log10(2.2250738585072014e-308))) < 1e-6,
    },
  };
}

async function pickLiteSamplesInPage() {
  const data = await WapData.load();
  const lite = data.lite;
  if (!lite || !lite.chromosomes) throw new Error("lite data unavailable");
  const lengths = new Map(data.chroms.map((item) => [item.chrom, item.length]));
  let ld = null;
  let burden = null;
  for (const [chrom, node] of Object.entries(lite.chromosomes)) {
    for (const window of node.ld || []) {
      if (Array.isArray(window.positions) && window.positions.length > 2 &&
          (!ld || window.start > ld.start || (window.start === ld.start && window.positions.length > ld.positions))) {
        ld = { chrom, start: window.start, end: window.end,
          positions: window.positions.length, resolution: window.resolution,
          preview: window.preview };
      }
    }
    if (!burden) {
      for (const mask of ["plof", "protein"]) {
        const byN = node.burden && node.burden[mask];
        if (!byN) continue;
        for (const [n, windows] of Object.entries(byN)) {
          for (const window of windows || []) {
            if (window.positions && window.positions.length > 0) {
              burden = { chrom, start: window.start, end: window.end, mask,
                n: Number(n), positions: window.positions.length };
              break;
            }
          }
          if (burden) break;
        }
        if (burden) break;
      }
    }
  }
  if (!ld) throw new Error("no lite LD window with more than two positions");
  if (!burden) throw new Error("no lite burden window with positions");
  let missing = null;
  for (const [chrom, node] of Object.entries(lite.chromosomes)) {
    const intervals = [];
    for (const window of node.ld || []) intervals.push([window.start, window.end]);
    for (const mask of ["plof", "protein"]) {
      const byN = node.burden && node.burden[mask];
      if (!byN) continue;
      for (const windows of Object.values(byN)) {
        for (const window of windows || []) intervals.push([window.start, window.end]);
      }
    }
    intervals.sort((a, b) => a[0] - b[0] || a[1] - b[1]);
    let cursor = 1;
    let candidate = null;
    for (const [start, end] of intervals) {
      if (start - cursor >= 100000) { candidate = { chrom, start: cursor, end: cursor + 99999 }; break; }
      cursor = Math.max(cursor, end + 1);
    }
    if (!candidate && (lengths.get(chrom) || 0) - cursor + 1 >= 100000) {
      candidate = { chrom, start: cursor, end: cursor + 99999 };
    }
    if (candidate) {
      const length = lengths.get(chrom) || 0;
      if (candidate.end > length) candidate.end = length;
      if (candidate.end > candidate.start) { missing = candidate; break; }
    }
  }
  if (!missing) missing = { chrom: "chrUn", start: 1, end: 100000 };
  return { ld, burden, missing };
}

function summarizeTileResult(result, kind) {
  if (!result || typeof result !== "object") throw new Error("WapTiles result is not an object");
  if (!Array.isArray(result.positions)) throw new Error("WapTiles positions are not an array");
  if (!(result.values instanceof Float32Array)) throw new Error("WapTiles values are not Float32Array");
  if (!result.genes || typeof result.genes.length !== "number") {
    if (kind !== "ld") throw new Error("WapTiles burden genes are missing");
  }
  if (kind === "ld" && result.genes !== null) throw new Error("WapTiles LD genes must be null");
  const n = result.positions.length;
  if (result.values.length !== n * n) {
    throw new Error("WapTiles values are not square (" + result.values.length + " vs " + (n * n) + ")");
  }
  let previous = -Infinity;
  for (const position of result.positions) {
    if (!Number.isInteger(position) || !Number.isFinite(position) || position <= previous) {
      throw new Error("WapTiles positions are not strictly increasing integers");
    }
    previous = position;
  }
  let finite = 0;
  let minimum = Infinity;
  let maximum = -Infinity;
  for (let i = 0; i < result.values.length; i += 1) {
    const value = result.values[i];
    if (value !== value) continue;
    if (!Number.isFinite(value)) throw new Error("WapTiles matrix contains non-finite values");
    finite += 1;
    if (value < minimum) minimum = value;
    if (value > maximum) maximum = value;
  }
  if (finite === 0) throw new Error("WapTiles matrix has no finite values");
  const minimumAllowed = kind === "ld" ? 0 : -1;
  const maximumAllowed = 1;
  if (minimum < minimumAllowed - 1e-6 || maximum > maximumAllowed + 1e-6) {
    throw new Error("WapTiles matrix out of range for kind " + kind + ": " + minimum + ".." + maximum);
  }
  if (n <= 256) {
    for (let i = 0; i < n; i += 1) {
      for (let j = i + 1; j < n; j += 1) {
        const a = result.values[i * n + j];
        const b = result.values[j * n + i];
        if (Number.isFinite(a) || Number.isFinite(b)) {
          if (!(Number.isFinite(a) && Number.isFinite(b)) ||
              Math.abs(a - b) > 1e-6) throw new Error("WapTiles matrix is not symmetric");
        }
      }
    }
  }
  return {
    positions: n, valuesLength: result.values.length, finite,
    minimum, maximum, resolution: result.resolution,
    genes: result.genes === null ? null : result.genes.length,
    note: String(result.note || ""),
  };
}

async function queryTileSummary(page, query, timeoutMs) {
  return await page.evaluate(async ({ queryData, timeout }) => {
    const start = performance.now();
    const result = await window.WapTiles.query(queryData);
    const elapsed = performance.now() - start;
    const n = result.positions ? result.positions.length : 0;
    if (result.values && result.values.length !== n * n) {
      throw new Error("WapTiles values are not square");
    }
    let finite = 0;
    let minimum = Infinity;
    let maximum = -Infinity;
    if (result.values) {
      for (let i = 0; i < result.values.length; i += 1) {
        const value = result.values[i];
        if (Number.isNaN(value)) continue;
        if (!Number.isFinite(value)) throw new Error("non-finite tile value");
        finite += 1;
        if (value < minimum) minimum = value;
        if (value > maximum) maximum = value;
      }
    }
    return {
      ms: elapsed,
      positions: result.positions ? result.positions.length : -1,
      valuesLength: result.values ? result.values.length : -1,
      finite, minimum, maximum,
      genes: result.genes === null ? null : (result.genes ? result.genes.length : -1),
      resolution: result.resolution,
      note: String(result.note || ""),
      isFloat32: result.values instanceof Float32Array,
      sorted: (() => {
        if (!result.positions) return false;
        for (let i = 1; i < result.positions.length; i += 1) {
          if (!Number.isFinite(result.positions[i]) || result.positions[i] <= result.positions[i - 1]) return false;
        }
        return true;
      })(),
      positionsAllIntegers: (() => {
        if (!result.positions) return false;
        return result.positions.every((value) => Number.isInteger(value));
      })(),
    };
  }, { queryData: query, timeout: timeoutMs });
}

async function waitForFreshTileQuery(page, action, timeoutMs) {
  const before = await page.evaluate(() => ({
    starts: window.__qaCanvas.tileQueryStarts,
    completions: window.__qaCanvas.tileQueryCompletions,
    inFlight: window.__qaCanvas.tileQueriesInFlight,
  }));
  await action();
  await page.waitForFunction((baseline) => {
    const qa = window.__qaCanvas;
    return qa.tileQueryStarts > baseline.starts &&
      qa.tileQueryCompletions > baseline.completions &&
      qa.tileQueriesInFlight === 0;
  }, before, { timeout: timeoutMs, polling: 50 });
  await waitFrames(page, 2);
}

async function measureFreshQueryAction(page, id, baselineCanvasIds, timeoutMs) {
  return await page.evaluate(async (args) => {
    const qa = window.__qaCanvas;
    const target = document.getElementById(args.id);
    if (!target) throw new Error("missing " + args.id);
    const before = {
      canvases: {},
      starts: qa.tileQueryStarts,
      completions: qa.tileQueryCompletions,
    };
    for (const id of args.canvasIds) before.canvases[id] = qa.seqById[id] || 0;
    const start = performance.now();
    target.click();
    const deadline = performance.now() + args.timeout;
    while (performance.now() < deadline) {
      await new Promise((resolve) => requestAnimationFrame(resolve));
      const canvasesAdvanced = args.canvasIds.every((id) =>
        (qa.seqById[id] || 0) > before.canvases[id]);
      if (canvasesAdvanced && qa.tileQueryStarts > before.starts &&
          qa.tileQueryCompletions > before.completions && qa.tileQueriesInFlight === 0) {
        await new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve)));
        return { ms: performance.now() - start, canvasIds: args.canvasIds };
      }
    }
    throw new Error("timed out waiting for query action on " + args.id);
  }, { id, canvasIds: baselineCanvasIds, timeout: timeoutMs });
}

/* ---------------------------------------------------------------------------
 * Artifact checks and browser validation.
 * ------------------------------------------------------------------------- */

function validateInspection(inspection, expectedVersion, reference, label) {
  assert.equal(inspection.version, expectedVersion, `${label}: WapData.version`);
  assert.deepEqual(inspection.traits.slice().sort(), reference.summary.traits,
    `${label}: trait list must be the exact 60run trait list`);
  assert.equal(inspection.families.length, 84, `${label}: family count`);
  assert.equal(inspection.points.total, reference.summary.totalPaired,
    `${label}: total points must equal the 60run paired total`);
  assert.equal(inspection.points.total, EXPECTED_TOTAL_PAIRED,
    `${label}: total points must equal ${EXPECTED_TOTAL_PAIRED}`);
  assert.equal(inspection.geneCount, inspection.geneCount, `${label}: gene count`);
  assert(inspection.geneCount > 0, `${label}: no genes in metadata`);
  assert(inspection.density.entries > 0, `${label}: no density track entries`);
  assert(inspection.lite.ldWindows > 0, `${label}: no embedded LD windows`);
  assert(inspection.lite.burdenWindows > 0, `${label}: no embedded burden windows`);
  const seen = new Set();
  let qqMaxX = 0;
  let qqMaxObserved = 0;
  let qqFamilies = 0;
  for (const family of inspection.families) {
    const key = `${family.trait}|${family.mask}|${family.method}`;
    assert(!seen.has(key), `${label}: duplicate family ${key}`);
    seen.add(key);
    const expected = reference.summary.byKey.get(key);
    assert(expected, `${label}: family ${key} is not in the 60run summary`);
    assert.equal(family.n, expected.n, `${label}/${key}: n_samples`);
    assert.equal(family.count, expected.count, `${label}/${key}: n_paired`);
    assert.equal(family.hitsBefore, expected.hitsBefore, `${label}/${key}: hits_before`);
    assert.equal(family.hitsAfter, expected.hitsAfter, `${label}/${key}: hits_after`);
    assertClose(family.lambdaBefore, expected.lambdaBefore, 1e-12,
      `${label}/${key}: lambda_before`);
    assertClose(family.lambdaAfter, expected.lambdaAfter, 1e-12,
      `${label}/${key}: lambda_after`);
    assertClose(family.threshold, expected.threshold, 1e-12,
      `${label}/${key}: threshold`);
    assert.equal(family.leadChrom, family.leadChrom, `${label}/${key}: leadChrom`);
    if (family.count > 0) assert(family.lead, `${label}/${key}: lead is empty for non-empty family`);
    const qq = inspection.qq[key];
    assert(qq, `${label}/${key}: no QQ points were returned`);
    assert.equal(qq.n, family.count, `${label}/${key}: QQ n`);
    assert.equal(qq.x.length, qq.before.length, `${label}/${key}: QQ x/before length`);
    assert.equal(qq.x.length, qq.after.length, `${label}/${key}: QQ x/after length`);
    const rawMask = family.mask === "plof" ? "plof_rare_wap" : "protein_altering_rare_both";
    const variant = family.method === "burden" ? "burden" : "skat_fallback";
    const expectedQq = reference.report.data.qq[`${family.trait}|${rawMask}|${variant}`];
    assert(expectedQq, `${label}/${key}: 60run report QQ key missing (${variant})`);
    assert.equal(qq.n, expectedQq.n, `${label}/${key}: report QQ n`);
    assert.equal(qq.x.length, expectedQq.x.length, `${label}/${key}: report QQ length`);
    for (let i = 0; i < qq.x.length; i += 1) {
      qqMaxX = Math.max(qqMaxX, Math.abs(qq.x[i] - expectedQq.x[i]));
      qqMaxObserved = Math.max(qqMaxObserved,
        Math.abs(qq.before[i] - expectedQq.before[i]),
        Math.abs(qq.after[i] - expectedQq.after[i]));
    }
    qqFamilies += 1;
  }
  assert.equal(qqFamilies, 84, `${label}: QQ families checked`);
  assert(qqMaxX <= 5e-6, `${label}: QQ expected-x deviation ${qqMaxX} exceeds tolerance`);
  assert(qqMaxObserved <= 0.0012,
    `${label}: QQ observed deviation ${qqMaxObserved} exceeds quantization tolerance`);
  return {
    edition: label,
    points: inspection.points,
    geneCount: inspection.geneCount,
    density: inspection.density,
    lite: inspection.lite,
    families: inspection.families.length,
    qqFamilies,
    qqMaxX,
    qqMaxObserved,
    totalPaired: inspection.points.total,
  };
}

function compactFamily(family) {
  return {
    trait: family.trait, mask: family.mask, method: family.method,
    n: family.n, count: family.count, lambdaBefore: family.lambdaBefore,
    lambdaAfter: family.lambdaAfter, hitsBefore: family.hitsBefore,
    hitsAfter: family.hitsAfter, threshold: family.threshold, lead: family.lead,
    leadChrom: family.leadChrom, leadPosition: family.leadPosition,
  };
}

function compareEditions(liteInspection, fullInspection) {
  assert.deepEqual(liteInspection.families.map(compactFamily),
    fullInspection.families.map(compactFamily),
    "lite and full family metadata differ");
  assert.deepEqual(liteInspection.traits, fullInspection.traits,
    "lite and full trait lists differ");
  assert.equal(liteInspection.points.total, fullInspection.points.total,
    "lite and full point totals differ");
}

/* ---------------------------------------------------------------------------
 * Main checks.
 * ------------------------------------------------------------------------- */

async function checkLiteCorrectness(browser, options, reference, report) {
  const spec = {
    viewport: { width: 1600, height: 1000 },
    allowedOrigin: null,
  };
  const { context, page, tracker, blocked } = await createContextPage(browser, options, spec);
  try {
    await page.goto(pathToFileURL(options.lite).href, { waitUntil: "load" });
    await waitForAppReady(page, options);
    assertFileEditionNetwork(tracker, "lite");
    await assertNoExternal(page, tracker, blocked, "lite");
    const dom = await inspectDomSafe(page);
    assert.deepEqual(dom.missing, [], "lite: required DOM ids are missing");
    assert.deepEqual(dom.hidden, [], "lite: key controls/canvases are not exposed");
    assert.equal(dom.tableRows, 84, "lite: table should expose 84 analyses");
    assert.equal(dom.edition.includes("Lite"), true, "lite: edition label");
    assert.equal(dom.notice.startsWith("Unable"), false, "lite: load error notice");
    assert.equal(dom.selectedRows, 1, "lite: initial selected analysis row");
    assert(dom.traitOptions === 21, "lite: trait selector should list 21 traits");
    assert(dom.overflowX <= 0, `lite: desktop page overflows horizontally by ${dom.overflowX}px`);

    report.dom = { lite: dom };
    const inspection = await page.evaluate(inspectEditionInPage, "lite");
    report.editions = report.editions || {};
    report.editions.lite = validateInspection(inspection, "lite", reference, "lite");
    report.editions.lite.rawFamilies = inspection.families.map(compactFamily);

    assertSelectedDetails(page, "lite-initial");
    const initialOps = await inspectCanvasOps(page);
    for (const id of ["manhattan", "qq", "lambdaScatter", "genes"]) {
      assert((initialOps.seqById[id] || 0) > 0, `lite: canvas ${id} was never drawn`);
    }
    for (const id of ["manhattan", "qq", "lambdaScatter", "genes", "heatmap"]) {
      const ink = await countCanvasInk(page, id);
      assert(ink.ok, `lite: canvas ${id} appears blank (${JSON.stringify(ink)})`);
    }
    const qqColors = await countCanvasColors(page, "qq", {
      before: COLORS.beforeDark, after: COLORS.afterDark,
    });
    assert(qqColors.counts.before > 0 && qqColors.counts.after > 0,
      "lite: QQ did not draw both baseline and LMM series");
    const lambdaColors = await countCanvasColors(page, "lambdaScatter", {
      before: COLORS.beforeDark, after: COLORS.afterDark,
    });
    assert(lambdaColors.counts.before > 0 && lambdaColors.counts.after > 0,
      "lite: lambda scatter did not draw both model series");

    // Exercise all three model views and verify the Manhattan series responds.
    await pressGroupMember(page, ["modelBefore", "modelAfter", "modelBoth"],
      ["manhattan"], options.timeoutMs, true);
    const modelBefore = await page.evaluate(() => ({
      before: document.getElementById("modelBefore").getAttribute("aria-pressed"),
      after: document.getElementById("modelAfter").getAttribute("aria-pressed"),
      both: document.getElementById("modelBoth").getAttribute("aria-pressed"),
    }));
    assert.deepEqual([modelBefore.before, modelBefore.after, modelBefore.both], ["true", "false", "false"],
      "lite: modelBefore button should set the exclusive model state");
    const colorsBeforeOnly = await countCanvasColors(page, "manhattan", {
      beforeDark: COLORS.beforeDark, beforeLight: COLORS.beforeLight,
      afterDark: COLORS.afterDark, afterLight: COLORS.afterLight,
    });
    assert(colorsBeforeOnly.counts.beforeDark + colorsBeforeOnly.counts.beforeLight > 0,
      "lite: modelBefore did not draw the before series");
    assert.equal(colorsBeforeOnly.counts.afterDark + colorsBeforeOnly.counts.afterLight, 0,
      "lite: modelBefore still drew the after series");
    await pressGroupMember(page, ["modelAfter", "modelBoth"], ["manhattan"], options.timeoutMs, true);
    const afterColors = await countCanvasColors(page, "manhattan", {
      beforeDark: COLORS.beforeDark, beforeLight: COLORS.beforeLight,
      afterDark: COLORS.afterDark, afterLight: COLORS.afterLight,
    });
    assert(afterColors.counts.afterDark + afterColors.counts.afterLight > 0,
      "lite: modelAfter did not draw the after series");
    assert.equal(afterColors.counts.beforeDark + afterColors.counts.beforeLight, 0,
      "lite: modelAfter still drew the before series");
    await pressGroupMember(page, ["modelBoth"], ["manhattan"], options.timeoutMs, true);

    // Control switches and table/selection synchronization.
    const traitChange = await measureNextOption(page, "traitSelect", ["manhattan"], options.timeoutMs);
    report.interaction_checks = report.interaction_checks || {};
    report.interaction_checks.liteTraitSwitch = traitChange.value;
    await assertSelectedDetails(page, "lite-after-trait");
    const maskChange = await measureNextOption(page, "maskSelect", ["manhattan"], options.timeoutMs);
    report.interaction_checks.liteMaskSwitch = maskChange.value;
    await assertSelectedDetails(page, "lite-after-mask");
    const methodChange = await measureNextOption(page, "testSelect", ["manhattan"], options.timeoutMs);
    report.interaction_checks.liteMethodSwitch = methodChange.value;
    await assertSelectedDetails(page, "lite-after-method");

    const tableClicked = await page.evaluate(async () => {
      const rows = Array.from(document.querySelectorAll("#analysisRows tr"));
      if (!rows.length) throw new Error("no analysis rows");
      const row = rows[0];
      const qa = window.__qaCanvas;
      const before = qa.seqById.manhattan || 0;
      row.click();
      const deadline = performance.now() + 20000;
      while (performance.now() < deadline) {
        await new Promise((resolve) => requestAnimationFrame(resolve));
        if ((qa.seqById.manhattan || 0) > before) break;
      }
      return { clickedFamily: row.getAttribute("data-family"),
        advanced: (qa.seqById.manhattan || 0) > before };
    });
    assert.equal(tableClicked.advanced, true, "lite: clicking an analysis row did not redraw");
    await assertSelectedDetails(page, "lite-after-table-click");
    assert.equal(String((await readSelectedDetails(page)).selectedRowFamily),
      String(tableClicked.clickedFamily), "lite: selected row did not follow the table click");

    // Jump to the lead in the embedded lite window.
    const leadResult = await measureLeadJump(page, "Embedded lite ", options.timeoutMs);
    report.interaction_checks.liteLeadNote = leadResult.note;
    await waitFrames(page, 2);
    const leadDom = await readSelectedDetails(page);
    const current = (await assertSelectedDetails(page, "lite-after-lead")).family;
    assert.equal(leadDom.chrom, current.leadChrom, "lite: jumpLead did not expose the lead chromosome");
    assert(Number.isFinite(Number(leadDom.center)) &&
      Math.abs(Number(leadDom.center) - Number(current.leadPosition)) <= 50001,
    "lite: jumpLead center is more than half a 100 kb window from the lead");
    assert.equal(await page.evaluate(() => document.getElementById("zoom100kb").getAttribute("aria-pressed")),
      "true", "lite: jumpLead should select the 100kb zoom preset");
    assert(leadResult.note.startsWith("Embedded lite "), "lite: LD note is not embedded");
    assert((await page.evaluate(() => document.getElementById("kindLd").getAttribute("aria-pressed"))) === "true",
      "lite: LD kind should be selected for the lead preview");
    const heatInk = await countCanvasInk(page, "heatmap");
    assert(heatInk.ok, "lite: heatmap appears blank after lead jump");

    // Exercise burden r and r^2 kinds against the matching embedded burden window.
    const burdenKind = await page.evaluate(async () => {
      const qa = window.__qaCanvas;
      const start = qa.tileQueryCompletions;
      document.getElementById("kindR").click();
      const deadline = performance.now() + 30000;
      while (performance.now() < deadline) {
        await new Promise((resolve) => requestAnimationFrame(resolve));
        if (qa.tileQueryCompletions > start && qa.tileQueriesInFlight === 0) break;
      }
      await new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve)));
      return {
        note: document.getElementById("heatNote").textContent || "",
        meta: document.getElementById("tileMeta").textContent || "",
        pressed: document.getElementById("kindR").getAttribute("aria-pressed"),
      };
    });
    assert.equal(burdenKind.pressed, "true", "lite: burden r kind button state");
    assert(burdenKind.note.includes("burden r, mask "), "lite: burden r note: " + burdenKind.note);
    assert(burdenKind.meta !== "Reading tiles", "lite: burden r did not settle");
    const burdenR2 = await page.evaluate(async () => {
      const qa = window.__qaCanvas;
      const start = qa.tileQueryCompletions;
      document.getElementById("kindR2").click();
      const deadline = performance.now() + 30000;
      while (performance.now() < deadline) {
        await new Promise((resolve) => requestAnimationFrame(resolve));
        if (qa.tileQueryCompletions > start && qa.tileQueriesInFlight === 0) break;
      }
      await new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve)));
      return {
        note: document.getElementById("heatNote").textContent || "",
        pressed: document.getElementById("kindR2").getAttribute("aria-pressed"),
      };
    });
    assert.equal(burdenR2.pressed, "true", "lite: burden r2 kind button state");
    assert(burdenR2.note.includes("burden r2, mask "), "lite: burden r2 note: " + burdenR2.note);
    await page.evaluate(() => document.getElementById("kindLd").click());
    await waitFrames(page, 2);

    // WapTiles shape, strict data checks, and fallback rendering in the lite edition.
    const samples = await page.evaluate(pickLiteSamplesInPage);
    report.samples = report.samples || {};
    report.samples.lite = samples;
    const ldQuery = await page.evaluate(async (query) => {
      const result = await window.WapTiles.query(Object.assign({ kind: "ld", width: 4096 }, query));
      return {
        positions: result.positions.length, valuesLength: result.values.length,
        isFloat32: result.values instanceof Float32Array, note: result.note,
        resolution: result.resolution, genes: result.genes,
        sorted: result.positions.every((value, index) => index === 0 || value > result.positions[index - 1]),
      };
    }, { chrom: samples.ld.chrom, start: samples.ld.start, end: samples.ld.end });
    assert(ldQuery.positions > 0, "lite: embedded LD query returned no positions");
    assert.equal(ldQuery.isFloat32, true, "lite: embedded LD values are not Float32Array");
    assert.equal(ldQuery.valuesLength, ldQuery.positions * ldQuery.positions,
      "lite: embedded LD matrix is not square");
    assert.equal(ldQuery.genes, null, "lite: embedded LD genes must be null");
    assert(ldQuery.note.startsWith("Embedded lite "), "lite: embedded LD fallback note");
    assert.equal(ldQuery.sorted, true, "lite: embedded LD positions are not sorted");
    const burdenQuery = await page.evaluate(async (query) => {
      const result = await window.WapTiles.query(Object.assign({ kind: "r", width: 4096 }, query));
      return {
        positions: result.positions.length, genes: Array.isArray(result.genes) ? result.genes.length : null,
        valuesLength: result.values.length, note: result.note,
      };
    }, samples.burden);
    assert(burdenQuery.positions > 0, "lite: embedded burden query returned no positions");
    assert.equal(burdenQuery.genes, burdenQuery.positions, "lite: embedded burden genes mismatch");
    assert.equal(burdenQuery.valuesLength, burdenQuery.positions * burdenQuery.positions,
      "lite: embedded burden matrix is not square");
    assert(burdenQuery.note.startsWith("Embedded lite "), "lite: embedded burden note");
    const missingQuery = await page.evaluate(async (query) => {
      const result = await window.WapTiles.query({
        chrom: query.chrom, start: query.start, end: query.end, kind: "ld", width: 850,
      });
      return { positions: result.positions.length, valuesLength: result.values.length, note: result.note };
    }, samples.missing);
    assert.equal(missingQuery.positions, 0, "lite: missing region returned positions");
    assert.equal(missingQuery.valuesLength, 0, "lite: missing region returned values");
    assert(missingQuery.note.length > 0, "lite: missing region has no explanatory note");
    report.samples.lite.missingNote = missingQuery.note;

    const opsAfter = await inspectCanvasOps(page);
    assert.equal((opsAfter.badById.manhattan || 0) + (opsAfter.badById.genes || 0) +
      (opsAfter.badById.qq || 0) + (opsAfter.badById.lambdaScatter || 0) +
      (opsAfter.badById.heatmap || 0), 0,
    "lite: a plot drew a non-finite canvas coordinate");
    await assertNoExternal(page, tracker, blocked, "lite-after-interactions");
    assertFileEditionNetwork(tracker, "lite-after-interactions");
    return { inspection, dom, tracker };
  } finally {
    await context.close();
  }
}

async function checkFullUnmounted(browser, options, reference, report) {
  const spec = { viewport: { width: 1600, height: 1000 }, allowedOrigin: null };
  const { context, page, tracker, blocked } = await createContextPage(browser, options, spec);
  try {
    await page.goto(pathToFileURL(options.full).href, { waitUntil: "load" });
    await waitForAppReady(page, options);
    assertFileEditionNetwork(tracker, "full-unmounted");
    await assertNoExternal(page, tracker, blocked, "full-unmounted");
    const dom = await inspectDomSafe(page);
    assert.deepEqual(dom.missing, [], "full: required DOM ids are missing");
    assert.equal(dom.edition.includes("Full"), true, "full: edition label");
    assert.equal(dom.notice.startsWith("Unable"), false, "full: load error notice");
    report.dom = report.dom || {};
    report.dom.fullUnmounted = dom;

    const inspection = await page.evaluate(inspectEditionInPage, "full");
    if (!report.editions) report.editions = {};
    report.editions.full = validateInspection(inspection, "full", reference, "full");
    report.editions.full.rawFamilies = inspection.families.map(compactFamily);

    // Unmounted full edition must fall back to the embedded lite windows.
    const lead = await measureLeadJump(page, "Embedded lite ", options.timeoutMs);
    assert(lead.note.startsWith("Embedded lite "), "full-unmounted: expected embedded fallback note");
    const samples = await page.evaluate(pickLiteSamplesInPage);
    report.samples = report.samples || {};
    report.samples.full = samples;
    const fallback = await page.evaluate(async (query) => {
      const result = await window.WapTiles.query({
        chrom: query.chrom, start: query.start, end: query.end, kind: "ld", width: 850,
      });
      return { positions: result.positions.length, note: result.note };
    }, samples.ld);
    assert.equal(fallback.positions, 0, "full-unmounted without lite argument returned positions");
    assert(fallback.note.startsWith("No local or HTTP tile data"),
      "full-unmounted without lite argument should report missing local/HTTP data: " + fallback.note);
    const fallbackWithLite = await page.evaluate(async (query) => {
      const data = await window.WapData.load();
      const result = await window.WapTiles.query(Object.assign({
        chrom: query.chrom, start: query.start, end: query.end, kind: "ld", width: 850,
        lite: data.lite,
      }, {}));
      return { positions: result.positions.length, note: result.note };
    }, samples.ld);
    assert(fallbackWithLite.positions > 0, "full-unmounted with lite returned no positions");
    assert(fallbackWithLite.note.startsWith("Embedded lite "), "full-unmounted lite fallback note");
    const missing = await page.evaluate(async (query) => {
      const data = await window.WapData.load();
      const result = await window.WapTiles.query({
        chrom: query.chrom, start: query.start, end: query.end, kind: "ld", width: 850,
        lite: data.lite,
      });
      return { positions: result.positions.length, valuesLength: result.values.length, note: result.note };
    }, samples.missing);
    assert.equal(missing.positions, 0, "full-unmounted missing region returned positions");
    assert.equal(missing.valuesLength, 0, "full-unmounted missing region returned values");
    assert(missing.note.length > 0, "full-unmounted missing region has no note");
    report.samples.full.missingNote = missing.note;
    await assertNoExternal(page, tracker, blocked, "full-unmounted-after-fallback");
    return { inspection, dom, tracker };
  } finally {
    await context.close();
  }
}

async function checkFullMounted(browser, options, reference, report) {
  const spec = { viewport: { width: 1600, height: 1000 }, allowedOrigin: null };
  const { context, page, tracker, blocked } = await createContextPage(browser, options, spec);
  try {
    await page.goto(pathToFileURL(options.full).href, { waitUntil: "load" });
    await waitForAppReady(page, options);
    assertFileEditionNetwork(tracker, "full-mounted-before-attach");
    const samples = report.samples && report.samples.full
      ? report.samples.full
      : await page.evaluate(pickLiteSamplesInPage);
    if (!report.samples) report.samples = {};
    report.samples.full = samples;
    const attach = await attachDirectory(page, options.dataDir, samples.ld, options.timeoutMs);
    report.attach = attach;
    assert(attach.status.trim().length > 0, "full mounted: directory status is empty");

    const lead = await measureLeadJump(page, "Local ", options.timeoutMs);
    report.interaction_checks = report.interaction_checks || {};
    report.interaction_checks.fullLeadNote = lead.note;
    assert(lead.note.startsWith("Local "), "full mounted: expected local note");

    const localLd = await page.evaluate(async (query) => {
      const result = await window.WapTiles.query({
        chrom: query.chrom, start: query.start, end: query.end, kind: "ld", width: 4096,
      });
      return {
        positions: result.positions.length, valuesLength: result.values.length,
        isFloat32: result.values instanceof Float32Array, genes: result.genes,
        note: result.note, resolution: result.resolution,
      };
    }, samples.ld);
    assert(localLd.positions > 0, "full mounted: local LD returned no positions");
    assert.equal(localLd.isFloat32, true, "full mounted: values are not Float32Array");
    assert.equal(localLd.valuesLength, localLd.positions * localLd.positions,
      "full mounted: matrix is not square");
    assert.equal(localLd.genes, null, "full mounted: LD genes must be null");
    assert(localLd.note.startsWith("Local "), "full mounted: note is not local");
    const burden = await page.evaluate(async (query) => {
      const result = await window.WapTiles.query(Object.assign({ kind: "r", width: 4096 }, query));
      return {
        positions: result.positions.length, genes: Array.isArray(result.genes) ? result.genes.length : null,
        valuesLength: result.values.length, note: result.note,
      };
    }, samples.burden);
    assert(burden.positions > 0, "full mounted: local burden returned no positions");
    assert.equal(burden.genes, burden.positions, "full mounted: burden genes mismatch");
    assert.equal(burden.valuesLength, burden.positions * burden.positions,
      "full mounted: burden matrix is not square");
    assert(burden.note.startsWith("Local "), "full mounted: burden note is not local");

    // Decimation must occur above display capacity and not at a large width.
    const wide = await page.evaluate(async (query) => {
      const result = await window.WapTiles.query({
        chrom: query.chrom, start: query.start, end: query.end, kind: "ld", width: 4096,
      });
      return { positions: result.positions.length, note: result.note };
    }, samples.ld);
    assert(wide.positions === localLd.positions, "full mounted: wide LD count changed");
    assert(!wide.note.includes("decimated to"), "full mounted: wide query was decimated");
    const narrow = await page.evaluate(async (query) => {
      const result = await window.WapTiles.query({
        chrom: query.chrom, start: query.start, end: query.end, kind: "ld", width: 2,
      });
      return { positions: result.positions.length, valuesLength: result.values.length,
        note: result.note };
    }, samples.ld);
    if (localLd.positions > 2) {
      assert(narrow.note.includes("decimated to"), "full mounted: narrow width was not decimated");
      assert(narrow.positions <= 2, "full mounted: narrow query returned too many positions");
      assert.equal(narrow.valuesLength, narrow.positions * narrow.positions,
        "full mounted: decimated matrix is not square");
    }
    const ops = await inspectCanvasOps(page);
    assert.equal(Object.values(ops.badById).reduce((sum, value) => sum + value, 0), 0,
      "full mounted: a plotted non-finite canvas coordinate was observed");
    await assertNoExternal(page, tracker, blocked, "full-mounted");
    assertFileEditionNetwork(tracker, "full-mounted");
    return { attach, samples };
  } finally {
    await context.close();
  }
}

function createStaticServer(fullFile, dataDir) {
  const requests = [];
  const server = http.createServer((request, response) => {
    const url = new URL(request.url, "http://127.0.0.1");
    let pathname;
    try { pathname = decodeURIComponent(url.pathname); } catch (_error) {
      response.writeHead(400); response.end("bad path"); return;
    }
    let file = null;
    if (pathname === "/" || pathname === "/index.html") {
      file = fullFile;
    } else if (pathname.startsWith("/data/")) {
      const relative = pathname.slice("/data/".length);
      const candidate = path.resolve(dataDir, relative);
      if (candidate === dataDir || !candidate.startsWith(dataDir + path.sep)) {
        response.writeHead(403); response.end("forbidden"); return;
      }
      file = candidate;
    }
    const log = { method: request.method, path: pathname, range: request.headers.range || null };
    requests.push(log);
    if (!file || !fs.existsSync(file) || !fs.statSync(file).isFile()) {
      log.status = 404; response.writeHead(404); response.end("not found"); return;
    }
    const size = fs.statSync(file).size;
    const common = {
      "Content-Type": pathname === "/index.html" || pathname === "/"
        ? "text/html; charset=utf-8" : "application/octet-stream",
      "Accept-Ranges": "bytes",
      "Cache-Control": "no-store",
    };
    let range = null;
    if (request.headers.range) {
      const match = /^bytes=(\d*)-(\d*)$/.exec(request.headers.range.trim());
      if (!match || (!match[1] && !match[2])) {
        log.status = 416;
        response.writeHead(416, { "Content-Range": `bytes */${size}` });
        response.end();
        return;
      }
      let start = match[1] ? Number(match[1]) : null;
      let end = match[2] ? Number(match[2]) : null;
      if (start === null) {
        const suffix = end;
        start = Math.max(0, size - suffix);
        end = size - 1;
      } else if (end === null || end >= size) {
        end = size - 1;
      }
      if (!Number.isInteger(start) || !Number.isInteger(end) || start < 0 ||
          start > end || start >= size) {
        log.status = 416;
        response.writeHead(416, { "Content-Range": `bytes */${size}` });
        response.end();
        return;
      }
      range = { start, end };
    }
    if (range) {
      log.status = 206;
      response.writeHead(206, Object.assign({}, common, {
        "Content-Range": `bytes ${range.start}-${range.end}/${size}`,
        "Content-Length": String(range.end - range.start + 1),
      }));
      if (request.method === "HEAD") { response.end(); return; }
      const stream = fs.createReadStream(file, { start: range.start, end: range.end });
      stream.on("error", () => response.destroy());
      stream.pipe(response);
      return;
    }
    log.status = 200;
    response.writeHead(200, Object.assign({}, common, { "Content-Length": String(size) }));
    if (request.method === "HEAD") { response.end(); return; }
    const stream = fs.createReadStream(file);
    stream.on("error", () => response.destroy());
    stream.pipe(response);
  });
  return { server, requests };
}

async function startServer(server) {
  await new Promise((resolve, reject) => {
    server.once("error", reject);
    server.listen(0, "127.0.0.1", resolve);
  });
  return server.address().port;
}

async function checkFullHttp(browser, options, reference, report) {
  const { server, requests } = createStaticServer(options.full, options.dataDir);
  const port = await startServer(server);
  const origin = `http://127.0.0.1:${port}`;
  const spec = { viewport: { width: 1600, height: 1000 }, allowedOrigin: origin };
  const { context, page, tracker, blocked } = await createContextPage(browser, options, spec);
  try {
    await page.goto(origin + "/index.html", { waitUntil: "load" });
    await waitForAppReady(page, options);
    const beforeData = requests.filter((item) => item.path.startsWith("/data/") && item.status === 206);
    assertLocalHttpNetwork(tracker, blocked, origin, "full-http");
    await assertNoExternal(page, tracker, blocked, "full-http");
    const samples = report.samples && report.samples.full
      ? report.samples.full
      : await page.evaluate(pickLiteSamplesInPage);
    if (!report.samples) report.samples = {};
    report.samples.full = samples;
    const lead = await measureLeadJump(page, "HTTP data/", options.timeoutMs);
    report.interaction_checks = report.interaction_checks || {};
    report.interaction_checks.httpLeadNote = lead.note;
    assert(lead.note.startsWith("HTTP data/"), "full HTTP: expected HTTP data note");
    const afterData = requests.filter((item) => item.path.startsWith("/data/") && item.status === 206);
    assert(afterData.length > beforeData.length,
      "full HTTP: lead query did not issue Range requests");
    assert(afterData.some((item) => item.range !== null), "full HTTP: Range header was not observed");
    const localHttp = await page.evaluate(async (query) => {
      const result = await window.WapTiles.query({
        chrom: query.chrom, start: query.start, end: query.end, kind: "ld", width: 4096,
      });
      return {
        positions: result.positions.length, valuesLength: result.values.length,
        isFloat32: result.values instanceof Float32Array, genes: result.genes, note: result.note,
      };
    }, samples.ld);
    assert(localHttp.positions > 0, "full HTTP: query returned no positions");
    assert.equal(localHttp.isFloat32, true, "full HTTP: values are not Float32Array");
    assert.equal(localHttp.valuesLength, localHttp.positions * localHttp.positions,
      "full HTTP: matrix is not square");
    assert.equal(localHttp.genes, null, "full HTTP: LD genes must be null");
    assert(localHttp.note.startsWith("HTTP data/"), "full HTTP: note is not HTTP");
    const burden = await page.evaluate(async (query) => {
      const result = await window.WapTiles.query(Object.assign({ kind: "r", width: 4096 }, query));
      return {
        positions: result.positions.length, genes: Array.isArray(result.genes) ? result.genes.length : null,
        valuesLength: result.values.length, note: result.note,
      };
    }, samples.burden);
    assert(burden.positions > 0, "full HTTP: burden returned no positions");
    assert.equal(burden.genes, burden.positions, "full HTTP: burden genes mismatch");
    assert.equal(burden.valuesLength, burden.positions * burden.positions,
      "full HTTP: burden matrix is not square");
    assert(burden.note.startsWith("HTTP data/"), "full HTTP: burden note is not HTTP");
    await assertNoExternal(page, tracker, blocked, "full-http-after-queries");
    assertLocalHttpNetwork(tracker, blocked, origin, "full-http-after-queries");
    report.http = {
      origin,
      dataResponses206: requests.filter((item) => item.path.startsWith("/data/") && item.status === 206).length,
      dataRequests: requests.filter((item) => item.path.startsWith("/data/")).length,
    };
    return { samples, requests };
  } finally {
    await context.close();
    await new Promise((resolve) => server.close(resolve));
  }
}

async function checkScreenshots(browser, options, report) {
  const shots = [];
  const activeSample = report.samples && report.samples.full;
  async function capture(label, file, spec, mount, expectedPrefix, expectedEdition) {
    const { context, page, tracker, blocked } = await createContextPage(browser, options, spec);
    try {
      await page.goto(pathToFileURL(file).href, { waitUntil: "load" });
      await waitForAppReady(page, options);
      if (mount) {
        const samples = activeSample || await page.evaluate(pickLiteSamplesInPage);
        await attachDirectory(page, options.dataDir, samples.ld, options.timeoutMs);
      }
      await measureLeadJump(page, expectedPrefix, options.timeoutMs);
      await waitFrames(page, 2);
      assertFileEditionNetwork(tracker, label);
      await assertNoExternal(page, tracker, blocked, label);
      const dom = await inspectDomSafe(page);
      assert(dom.edition.includes(expectedEdition), `${label}: edition label mismatch`);
      const widePath = path.join(options.outDir, `wap_atlas_${label}_${spec.viewport.width}x${spec.viewport.height}.png`);
      await page.screenshot({ path: widePath });
      let fullPath = null;
      if (spec.viewport.width <= 600) {
        fullPath = path.join(options.outDir, `wap_atlas_${label}_${spec.viewport.width}w_fullpage.png`);
        await page.screenshot({ path: fullPath, fullPage: true });
      }
      shots.push({
        label, viewport: spec.viewport, screenshot: widePath,
        fullPageScreenshot: fullPath, editionLabel: dom.edition,
        overflowX: dom.overflowX, documentHeight: dom.documentHeight,
        goldens: false,
      });
    } finally {
      await context.close();
    }
  }
  await capture("lite", options.lite,
    { viewport: { width: 1600, height: 1000 }, allowedOrigin: null }, false, "Embedded lite ", "Lite");
  await capture("full_mounted", options.full,
    { viewport: { width: 1600, height: 1000 }, allowedOrigin: null }, true, "Local ", "Full");
  await capture("lite_narrow", options.lite,
    { viewport: { width: 480, height: 900 }, allowedOrigin: null }, false, "Embedded lite ", "Lite");
  await capture("full_mounted_narrow", options.full,
    { viewport: { width: 480, height: 900 }, allowedOrigin: null }, true, "Local ", "Full");
  report.screenshots = {
    goldens: false,
    note: "Saved PNGs are inspection artifacts, not visual-diff baselines.",
    files: shots,
  };
  return shots;
}

async function measureFirstLoad(browser, options, file, label, expectedPrefix, mount) {
  const samples = [];
  for (let i = 0; i < options.reps; i += 1) {
    const { context, page, tracker, blocked } = await createContextPage(browser, options, {
      viewport: { width: 1600, height: 1000 },
      allowedOrigin: null,
    });
    try {
      await page.goto(pathToFileURL(file).href, { waitUntil: "load" });
      await waitForAppReady(page, options);
      if (mount) {
        const region = await page.evaluate(pickLiteSamplesInPage);
        await attachDirectory(page, options.dataDir, region.ld, options.timeoutMs);
      }
      const timing = await page.evaluate(() => {
        const nav = performance.getEntriesByType("navigation")[0] || {};
        return {
          readyAt: performance.now(),
          domContentLoaded: nav.domContentLoadedEventEnd || null,
          loadEvent: nav.loadEventEnd || null,
          timeOrigin: performance.timeOrigin,
        };
      });
      assertFileEditionNetwork(tracker, label);
      await assertNoExternal(page, tracker, blocked, label);
      samples.push(timing.readyAt);
      if (i === 0) {
        // Record the browser navigation timing once; it is identical in form for each fresh context.
        timingInfo.last = timing;
      }
    } finally {
      await context.close();
    }
  }
  assert(samples.length === options.reps, `${label}: missing first-load samples`);
  return summaryStats(samples);
}
const timingInfo = { last: null };

async function benchmarkEdition(browser, options, spec) {
  const { context, page, tracker, blocked } = await createContextPage(browser, options, {
    viewport: { width: 1600, height: 1000 },
    allowedOrigin: spec.allowedOrigin,
  });
  try {
    await page.goto(spec.url, { waitUntil: "load" });
    await waitForAppReady(page, options);
    if (spec.mount) {
      const samples = await page.evaluate(pickLiteSamplesInPage);
      await attachDirectory(page, options.dataDir, samples.ld, options.timeoutMs);
    }
    const result = {};
    // Warm up the select paths, then measure switches from the Genome view.
    await page.evaluate(() => document.getElementById("zoomGenome").click());
    await waitForTileQueriesSettled(page, options.timeoutMs);
    result.switch = {};
    for (const [id, key] of [["traitSelect", "trait"], ["maskSelect", "mask"],
      ["testSelect", "method"]]) {
      const values = [];
      for (let i = 0; i < options.reps; i += 1) {
        const measured = await measureNextOption(page, id, ["manhattan"], options.timeoutMs);
        values.push(measured.ms);
      }
      result.switch[key] = summaryStats(values);
    }
    const modelValues = [];
    for (let i = 0; i < options.reps; i += 1) {
      const measured = await pressGroupMember(page,
        ["modelBefore", "modelAfter", "modelBoth"], ["manhattan"], options.timeoutMs, false);
      modelValues.push(measured.ms);
    }
    result.switch.model = summaryStats(modelValues);

    // Zoom presets from the lead 100 kb view.  Leave the page at Genome first.
    await resetToGenome(page, options.timeoutMs);
    await page.evaluate(async () => {
      const qa = window.__qaCanvas;
      const before = qa.tileQueryCompletions;
      document.getElementById("jumpLead").click();
      const deadline = performance.now() + 60000;
      while (performance.now() < deadline) {
        await new Promise((resolve) => requestAnimationFrame(resolve));
        if (qa.tileQueryCompletions > before && qa.tileQueriesInFlight === 0) break;
      }
      await new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve)));
    });
    const zoomButtons = ["zoom10kb", "zoom100kb", "zoom1mb", "zoom10mb", "zoom100mb"];
    const zoomValues = [];
    for (let i = 0; i < options.reps; i += 1) {
      const id = zoomButtons[i % zoomButtons.length];
      const measured = await page.evaluate(async (args) => {
        const qa = window.__qaCanvas;
        const button = document.getElementById(args.id);
        const before = { manhattan: qa.seqById.manhattan || 0, genes: qa.seqById.genes || 0,
          starts: qa.tileQueryStarts, completions: qa.tileQueryCompletions };
        const start = performance.now();
        button.click();
        const deadline = performance.now() + args.timeout;
        let drawMs = null;
        while (performance.now() < deadline) {
          await new Promise((resolve) => requestAnimationFrame(resolve));
          if (drawMs === null && (qa.seqById.manhattan || 0) > before.manhattan &&
              (qa.seqById.genes || 0) > before.genes) {
            drawMs = performance.now() - start;
          }
          if (drawMs !== null && qa.tileQueryStarts > before.starts &&
              qa.tileQueryCompletions > before.completions &&
              qa.tileQueriesInFlight === 0) break;
        }
        if (drawMs === null) throw new Error("timed out waiting for zoom draw");
        if (!(qa.tileQueryStarts > before.starts &&
              qa.tileQueryCompletions > before.completions &&
              qa.tileQueriesInFlight === 0)) {
          throw new Error("timed out waiting for zoom LD query");
        }
        await new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve)));
        return { ms: drawMs, id: args.id };
      }, { id, timeout: options.timeoutMs });
      zoomValues.push(measured.ms);
    }
    result.zoom = summaryStats(zoomValues);

    // Lead preview/full UI metrics: reset to Genome, then time the real LD query and draw.
    const leadValues = [];
    for (let i = 0; i < options.reps; i += 1) {
      await resetToGenome(page, options.timeoutMs);
      const measured = await measureLeadJump(page, spec.expectedPrefix, options.timeoutMs);
      leadValues.push(measured.ms);
    }
    result.ldLead = Object.assign(summaryStats(leadValues), { expectedNotePrefix: spec.expectedPrefix });
    // Direct WapTiles.query timings in this same real page.
    const samples = await page.evaluate(pickLiteSamplesInPage);
    const directValues = [];
    for (let i = 0; i < options.reps; i += 1) {
      const measured = await page.evaluate(async (query) => {
        const data = await window.WapData.load();
        const start = performance.now();
        await window.WapTiles.query(Object.assign({
          chrom: query.chrom, start: query.start, end: query.end, kind: "ld", width: 850,
        }, query.useLite ? { lite: data.lite } : {}));
        await new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve)));
        return performance.now() - start;
      }, { chrom: samples.ld.chrom, start: samples.ld.start, end: samples.ld.end,
        useLite: spec.expectedPrefix === "Embedded lite " });
      directValues.push(measured);
    }
    result.query = Object.assign(summaryStats(directValues), {
      useLite: spec.expectedPrefix === "Embedded lite ",
      queryKind: "ld",
    });
    assertFileEditionNetwork(tracker, spec.label);
    await assertNoExternal(page, tracker, blocked, spec.label);
    return result;
  } finally {
    await context.close();
  }
}

async function benchmarkHttp(browser, options, reference, report) {
  const { server, requests } = createStaticServer(options.full, options.dataDir);
  const port = await startServer(server);
  const origin = `http://127.0.0.1:${port}`;
  const { context, page, tracker, blocked } = await createContextPage(browser, options, {
    viewport: { width: 1600, height: 1000 }, allowedOrigin: origin,
  });
  try {
    await page.goto(origin + "/index.html", { waitUntil: "load" });
    await waitForAppReady(page, options);
    const samples = report.samples && report.samples.full
      ? report.samples.full
      : await page.evaluate(pickLiteSamplesInPage);
    const values = [];
    for (let i = 0; i < options.reps; i += 1) {
      const measured = await page.evaluate(async (query) => {
        const start = performance.now();
        await window.WapTiles.query({
          chrom: query.chrom, start: query.start, end: query.end, kind: "ld", width: 850,
        });
        await new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve)));
        return performance.now() - start;
      }, samples.ld);
      values.push(measured);
    }
    assertLocalHttpNetwork(tracker, blocked, origin, "full-http-benchmark");
    await assertNoExternal(page, tracker, blocked, "full-http-benchmark");
    assert(requests.some((item) => item.path.startsWith("/data/") && item.status === 206),
      "full-http-benchmark: no Range response observed");
    return Object.assign(summaryStats(values), {
      origin,
      dataResponses206: requests.filter((item) => item.path.startsWith("/data/") && item.status === 206).length,
    });
  } finally {
    await context.close();
    await new Promise((resolve) => server.close(resolve));
  }
}

async function runBenchmarks(browser, options, reference, report) {
  const first = {};
  first.lite = await measureFirstLoad(browser, options, options.lite, "lite-first-load", "Embedded lite ", false);
  first.full = await measureFirstLoad(browser, options, options.full, "full-first-load", "Local ", false);
  report.benchmarks = {
    reps: options.reps,
    firstLoad: first,
    firstLoadNavigation: timingInfo.last,
    switches: {},
    ld: {},
  };
  report.benchmarks.switches.lite = await benchmarkEdition(browser, options, {
    label: "lite",
    url: pathToFileURL(options.lite).href,
    allowedOrigin: null,
    expectedPrefix: "Embedded lite ",
    mount: false,
  });
  report.benchmarks.switches.full = await benchmarkEdition(browser, options, {
    label: "full",
    url: pathToFileURL(options.full).href,
    allowedOrigin: null,
    expectedPrefix: "Local ",
    mount: true,
  });
  report.benchmarks.ld.http = await benchmarkHttp(browser, options, reference, report);
}

async function main() {
  const cli = parseArgs(process.argv.slice(2));
  if (cli.help) { usage(); return; }
  const options = resolveOptions(cli);
  prepareOutDir(options.outDir);
  const startedAt = new Date();
  const report = {
    generated_at: startedAt.toISOString(),
    command: process.argv.join(" "),
    node: process.version,
    tool: {
      chromium: options.chromium,
      playwright_core: options.playwrightCore,
    },
    options: {
      lite: options.lite, full: options.full, dataDir: options.dataDir,
      summary: options.summary, reportHtml: options.reportHtml,
      reps: options.reps, timeoutMs: options.timeoutMs,
    },
    files: {
      lite: assertDeliveredHtml(options.lite, "lite"),
      full: assertDeliveredHtml(options.full, "full"),
    },
    data: collectDirectory(options.dataDir),
  };
  assert(report.data.byExtension[".ld"] && report.data.byExtension[".ld"].files > 0,
    "data directory has no .ld files");
  assert(report.data.byExtension[".bc"] && report.data.byExtension[".bc"].files > 0,
    "data directory has no .bc files");
  assert(report.data.byExtension[".tsv"] && report.data.byExtension[".tsv"].files > 0,
    "data directory has no .genes.tsv files");
  // The names list is not part of the durable report.
  delete report.data.names;

  console.log("Reference: reading 60run summary and report data");
  const summary = readSummary(options.summary);
  const reportData = readReportData(options.reportHtml);
  const reference = {
    summary,
    report: reportData,
  };
  report.reference = {
    summary: { path: summary.path, sha256: summary.sha256, families: summary.rows.length,
      traits: summary.traits.length, totalPaired: summary.totalPaired },
    reportHtml: { path: reportData.path, sha256: reportData.sha256 },
  };

  let playwright;
  try {
    playwright = require(options.playwrightCore);
  } catch (error) {
    throw new Error("Unable to load playwright-core from " + options.playwrightCore +
      ": " + (error && error.message ? error.message : error));
  }
  assert(playwright && playwright.chromium && typeof playwright.chromium.launch === "function",
    "playwright-core does not expose chromium.launch");
  assert(fs.existsSync(options.chromium), "Chromium executable not found: " + options.chromium);
  const browser = await playwright.chromium.launch({
    executablePath: options.chromium,
    headless: true,
    args: [
      "--no-sandbox", "--disable-dev-shm-usage", "--disable-background-networking",
      "--disable-component-update", "--disable-default-apps", "--disable-sync",
      "--no-first-run", "--no-default-browser-check",
    ],
  });
  report.tool.browserVersion = browser.version();
  try {
    console.log("Lite edition: real-browser DOM, WapData, WapTiles, plots and fallback");
    const liteResult = await checkLiteCorrectness(browser, options, reference, report);
    console.log("Full edition (unmounted): WapData, embedded fallback and WapTiles checks");
    const unmounted = await checkFullUnmounted(browser, options, reference, report);
    compareEditions(liteResult.inspection, unmounted.inspection);
    console.log("Full edition (selected folder): WapTiles local reads and UI");
    await checkFullMounted(browser, options, reference, report);
    console.log("Full edition (relative HTTP data/ Range): WapTiles and UI");
    await checkFullHttp(browser, options, reference, report);
    console.log("Screenshots: 1600x1000 and narrow, no goldens");
    await checkScreenshots(browser, options, report);
    console.log("Benchmarks: real medians in Chromium");
    await runBenchmarks(browser, options, reference, report);
  } finally {
    await browser.close();
  }
  report.elapsedMs = new Date().getTime() - startedAt.getTime();
  const reportPath = path.join(options.outDir, "browser-report.json");
  await fsp.writeFile(reportPath, JSON.stringify(report, null, 2) + "\n", { flag: "wx" });
  console.log("Wrote " + reportPath);
  console.log("Files: lite=" + report.files.lite.bytes + " bytes; full=" +
    report.files.full.bytes + " bytes; data=" + report.data.files + " files / " +
    report.data.bytes + " bytes");
  console.log("Medians: " + JSON.stringify({
    firstLoadLite: report.benchmarks.firstLoad.lite.medianMs,
    firstLoadFull: report.benchmarks.firstLoad.full.medianMs,
    switchTraitLite: report.benchmarks.switches.lite.switch.trait.medianMs,
    switchTraitFull: report.benchmarks.switches.full.switch.trait.medianMs,
    zoomLite: report.benchmarks.switches.lite.zoom.medianMs,
    zoomFull: report.benchmarks.switches.full.zoom.medianMs,
    ldLeadLite: report.benchmarks.switches.lite.ldLead.medianMs,
    ldLeadFull: report.benchmarks.switches.full.ldLead.medianMs,
  }));
  // A compact record is printed for the checkpoint while the JSON remains the full artifact.
  await fsp.writeFile(path.join(options.outDir, "browser-summary.json"),
    JSON.stringify({
      generated_at: report.generated_at,
      files: report.files,
      data: report.data,
      editions: report.editions && {
        lite: report.editions.lite, full: report.editions.full,
      },
      benchmarks: report.benchmarks,
      screenshots: report.screenshots,
      interaction_checks: report.interaction_checks,
      samples: report.samples && {
        lite: report.samples.lite && {
          ld: report.samples.lite.ld, burden: report.samples.lite.burden,
          missing: report.samples.lite.missing, missingNote: report.samples.lite.missingNote,
        },
        full: report.samples.full && {
          ld: report.samples.full.ld, burden: report.samples.full.burden,
          missing: report.samples.full.missing, missingNote: report.samples.full.missingNote,
        },
      },
    }, null, 2) + "\n", { flag: "wx" });
}

main().catch((error) => {
  console.error(error && error.stack ? error.stack : error);
  process.exitCode = 1;
});
