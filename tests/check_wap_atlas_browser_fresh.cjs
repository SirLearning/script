#!/usr/bin/env node
"use strict";

/*
 * QA fresh-page smoke for the current WAP Atlas pilot HTML.
 *
 * Opens one real Chromium page from file://, records the first-frame layout,
 * checks the recovered UI event bindings, and captures wide/narrow screenshots.
 * This deliberately does not rerun the full pilot or final regression suites.
 */

const crypto = require("crypto");
const fs = require("fs");
const path = require("path");
const { pathToFileURL } = require("url");

const DEFAULTS = {
  chromium: "/data/home/tusr1/.local/opt/codebuddy-cli/tmp/chromium",
  playwrightCore: "/data/home/tusr1/.local/opt/codebuddy-cli/web/node_modules/playwright-core",
  timeoutMs: 60000,
};

function parseArgs(argv) {
  const options = {};
  for (let i = 0; i < argv.length; i += 1) {
    const key = argv[i];
    const value = argv[i + 1];
    if (key === "--html") { options.html = value; i += 1; }
    else if (key === "--out") { options.out = value; i += 1; }
    else if (key === "--data-dir") { options.dataDir = value; i += 1; }
    else if (key === "--chromium") { options.chromium = value; i += 1; }
    else if (key === "--playwright-core") { options.playwrightCore = value; i += 1; }
    else if (key === "--timeout-ms") { options.timeoutMs = Number(value); i += 1; }
    else throw new Error(`unknown argument: ${key}`);
  }
  if (!options.html || !options.out) throw new Error("--html and --out are required");
  options.chromium = options.chromium || DEFAULTS.chromium;
  options.playwrightCore = options.playwrightCore || DEFAULTS.playwrightCore;
  options.timeoutMs = options.timeoutMs || DEFAULTS.timeoutMs;
  return options;
}

function sha256(buf) {
  return crypto.createHash("sha256").update(buf).digest("hex");
}

function pngInfo(file) {
  const buf = fs.readFileSync(file);
  if (buf.toString("hex", 0, 8) !== "89504e470d0a1a0a") throw new Error(`not a PNG: ${file}`);
  return {
    width: buf.readUInt32BE(16), height: buf.readUInt32BE(20),
    bytes: buf.length, sha256: sha256(buf),
  };
}

function waitFrames(page) {
  return page.evaluate(() => new Promise((resolve) => {
    requestAnimationFrame(() => requestAnimationFrame(resolve));
  }));
}

async function readState(page) {
  return page.evaluate(() => {
    const text = (id) => {
      const node = document.getElementById(id);
      return node ? node.textContent.trim() : null;
    };
    const pressed = (ids) => ids.map((id) => document.getElementById(id).getAttribute("aria-pressed"));
    return {
      edition: text("edition"),
      trait: document.getElementById("traitSelect").value,
      mask: document.getElementById("maskSelect").value,
      method: document.getElementById("testSelect").value,
      rows: document.querySelectorAll("#analysisRows tr").length,
      chrom: document.getElementById("chromSelect").value,
      center: document.getElementById("centerInput").value,
      model: pressed(["modelBefore", "modelAfter", "modelBoth"]),
      kind: pressed(["kindLd", "kindR", "kindR2"]),
      zoom: pressed(["zoomGenome", "zoomChr", "zoom100mb", "zoom10mb", "zoom1mb", "zoom100kb", "zoom10kb"]),
      detailsGene: text("detailsGene"),
      detailsPosition: text("detailsPosition"),
      heatNote: text("heatNote"),
      tileMeta: text("tileMeta"),
      dirStatus: text("dirStatus"),
      notice: text("notice"),
      tableCount: text("tableCount"),
      sortGenesAria: document.getElementById("sortGenes").getAttribute("aria-sort"),
    };
  });
}

async function inspectLayout(page) {
  return page.evaluate(() => {
    const doc = document.documentElement;
    const boxes = {};
    for (const id of ["panelA", "panelB", "panelC", "panelD", "panelE", "panelF", "manhattan", "genes", "heatmap", "qq", "lambdaScatter", "analysisRows", "topbar", "controls"]) {
      const node = document.getElementById(id);
      if (!node) continue;
      const rect = node.getBoundingClientRect();
      boxes[id] = {
        left: Math.round(rect.left * 10) / 10, right: Math.round(rect.right * 10) / 10,
        width: Math.round(rect.width * 10) / 10, height: Math.round(rect.height * 10) / 10,
      };
    }
    const offenders = [...document.querySelectorAll("body *")].map((node) => {
      const rect = node.getBoundingClientRect();
      const style = getComputedStyle(node);
      return {
        tag: node.tagName.toLowerCase(), id: node.id,
        class: typeof node.className === "string" ? node.className : "",
        left: Math.round(rect.left * 10) / 10, right: Math.round(rect.right * 10) / 10,
        width: Math.round(rect.width * 10) / 10, position: style.position,
        overflowX: style.overflowX, text: node.textContent.trim().replace(/\s+/g, " ").slice(0, 80),
      };
    }).filter((item) => item.right > window.innerWidth + 1 || item.left < -1 || item.width > window.innerWidth + 1)
      .slice(0, 12);
    return {
      viewport: { width: window.innerWidth, height: window.innerHeight },
      document: {
        scrollWidth: doc.scrollWidth, clientWidth: doc.clientWidth,
        scrollHeight: doc.scrollHeight,
      },
      overflowX: Math.max(0, doc.scrollWidth - doc.clientWidth),
      boxes, offenders,
    };
  });
}

async function addShot(page, shots, out, name, viewport, fullPage) {
  const file = path.join(out, name);
  await page.screenshot({ path: file, fullPage: Boolean(fullPage) });
  shots.push({ label: name.replace(/\.png$/, ""), path: file, viewport, fullPage: Boolean(fullPage), png: pngInfo(file) });
}

async function main() {
  const options = parseArgs(process.argv.slice(2));
  const { chromium } = require(options.playwrightCore);
  if (fs.existsSync(options.out)) {
    if (fs.readdirSync(options.out).length > 0) throw new Error(`output directory is not empty: ${options.out}`);
  } else {
    fs.mkdirSync(options.out, { recursive: true });
  }

  const html = fs.readFileSync(options.html);
  const info = { blocked: [], errors: [], console: [] };
  const shots = [];
  const browser = await chromium.launch({
    executablePath: options.chromium, headless: true,
    args: ["--no-sandbox", "--disable-dev-shm-usage", "--disable-background-networking"],
  });
  const context = await browser.newContext({ viewport: { width: 1600, height: 1000 }, deviceScaleFactor: 1 });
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
    const url = route.request().url();
    if (url.startsWith("http://") || url.startsWith("https://")) {
      info.blocked.push(url);
      await route.abort();
      return;
    }
    await route.continue();
  });
  const page = await context.newPage();
  page.setDefaultTimeout(options.timeoutMs);
  page.on("pageerror", (error) => info.errors.push(String(error)));
  page.on("console", (message) => {
    if (message.type() === "error" || message.type() === "warning") info.console.push(`${message.type()}: ${message.text()}`);
  });

  const started = globalThis.performance.now();
  await page.goto(pathToFileURL(options.html).href, { waitUntil: "load" });
  await page.waitForFunction(() => Boolean(window.WapData && window.WapTiles)
    && document.querySelectorAll("#analysisRows tr").length > 0
    && document.getElementById("notice").textContent.trim() === ""
    && !["", "—", "No gene selected"].includes(document.getElementById("detailsGene").textContent.trim()));
  await waitFrames(page);
  const readyMs = globalThis.performance.now() - started;

  const report = {
    generatedAt: new Date().toISOString(), browser: { version: browser.version(), executablePath: options.chromium },
    files: {
      html: { path: options.html, bytes: html.length, sha256: sha256(html), bindEvents: (html.toString("utf8").match(/function bindEvents\(/g) || []).length, bindPlaceholder: html.includes("__PART_BIND__") },
    },
    freshPageReadyMs: readyMs, local: null, screenshots: shots, info,
  };
  const initial = await readState(page);
  const data = await page.evaluate(async () => {
    const loaded = await WapData.load();
    return {
      version: loaded.version, traits: loaded.traits.length,
      families: loaded.families.length, genes: loaded.genes.length,
      densityEntries: Object.keys(loaded.density || {}).length,
      liteEntries: Object.keys(loaded.lite || {}).length,
    };
  });
  const initialCanvasNaNs = await page.evaluate(() => window.__wapCanvasNaNs || []);
  report.initial = { state: initial, data, canvasNaNLabels: initialCanvasNaNs };
  report.layout = { initialWide: await inspectLayout(page) };
  await addShot(page, shots, options.out, "fresh_initial_1600x1000.png", { width: 1600, height: 1000 }, false);

  await page.setViewportSize({ width: 480, height: 900 });
  await page.waitForTimeout(250);
  await waitFrames(page);
  report.layout.narrow = await inspectLayout(page);
  await addShot(page, shots, options.out, "fresh_initial_480x900.png", { width: 480, height: 900 }, false);
  await addShot(page, shots, options.out, "fresh_initial_480w_fullpage.png", { width: 480, height: 900 }, true);
  await page.setViewportSize({ width: 1600, height: 1000 });
  await page.waitForTimeout(150);
  await waitFrames(page);

  report.interactions = {};
  await page.evaluate(() => document.getElementById("modelBefore").click());
  await waitFrames(page);
  report.interactions.modelBefore = await readState(page);

  await page.evaluate(() => document.getElementById("jumpLead").click());
  await page.waitForFunction(() => document.getElementById("chromSelect").value === "chr1B");
  await page.waitForTimeout(250);
  await waitFrames(page);
  report.interactions.jumpLead = await readState(page);
  report.interactions.jumpLead.canvasNaNLabels = await page.evaluate(() => window.__wapCanvasNaNs || []);
  await addShot(page, shots, options.out, "fresh_zoom_1600x1000.png", { width: 1600, height: 1000 }, false);

  if (options.dataDir) {
    await page.setInputFiles("#directory", options.dataDir);
    await page.waitForFunction(() => /local tile files loaded/.test(document.getElementById("dirStatus").textContent));
    report.interactions.attach = await readState(page);
    await page.evaluate(() => document.getElementById("kindR").click());
    await page.waitForFunction(() => /^Local /.test(document.getElementById("heatNote").textContent));
    await page.waitForTimeout(250);
    await waitFrames(page);
    report.interactions.kindR = await readState(page);
    await page.evaluate(() => document.getElementById("zoom1mb").click());
    await page.waitForTimeout(350);
    await waitFrames(page);
    report.interactions.zoom1mb = await readState(page);
    report.interactions.zoom1mb.directQuery = await page.evaluate(async () => {
      const result = await WapTiles.query({ chrom: "chr1B", start: 625308910, end: 626308910, kind: "r", mask: "protein", n: 1981, width: 1137, lite: {} });
      const values = result && result.values ? Array.from(result.values) : [];
      const finite = values.filter((value) => Number.isFinite(value));
      return {
        note: result && result.note ? result.note : "",
        positions: result && result.positions ? result.positions.length : 0,
        valuesLength: values.length, finite: finite.length,
        min: finite.length ? Math.min(...finite) : null, max: finite.length ? Math.max(...finite) : null,
        resolution: result && result.resolution,
      };
    });
    report.interactions.zoom1mb.canvasNaNLabels = await page.evaluate(() => window.__wapCanvasNaNs || []);
    await addShot(page, shots, options.out, "fresh_local_1600x1000.png", { width: 1600, height: 1000 }, false);
  }

  await page.selectOption("#testSelect", "burden");
  await page.waitForTimeout(150);
  report.interactions.testSelect = await readState(page);
  await page.evaluate(() => document.getElementById("sortGenes").click());
  await waitFrames(page);
  report.interactions.sortGenes = await readState(page);
  await page.evaluate(() => document.getElementById("resetButton").click());
  await page.waitForTimeout(200);
  await waitFrames(page);
  report.interactions.reset = await readState(page);

  const allNaNs = await page.evaluate(() => window.__wapCanvasNaNs || []);
  const manhattanNaNs = allNaNs.filter((entry) => entry.canvas === "manhattan");
  report.canvasNaNLabels = { all: allNaNs, manhattanCount: manhattanNaNs.length };
  report.blockers = [];
  if (initialCanvasNaNs.length > 0) report.blockers.push("initial UI draws NaN canvas text");
  if (manhattanNaNs.length > 0) report.blockers.push("zoomed Manhattan x-axis labels are drawn as NaN text");
  if (report.layout.initialWide.overflowX > 0) report.blockers.push("1600 px view has horizontal overflow");
  if (report.layout.narrow.overflowX > 0) report.blockers.push("480 px view has horizontal overflow (" + report.layout.narrow.overflowX + " px)");
  if (info.errors.length > 0) report.blockers.push("page errors: " + info.errors.length);
  if (info.blocked.length > 0) report.blockers.push("external network requests attempted: " + info.blocked.length);
  if (options.dataDir && !/^Local /.test(report.interactions.kindR.heatNote || "")) report.blockers.push("local burden tile did not load");
  report.dataGaps = [];
  if (data.densityEntries === 0) report.dataGaps.push("WapData density entries are empty");
  if (data.liteEntries === 0) report.dataGaps.push("WapData embedded lite windows are empty");
  if (options.dataDir && !fs.readdirSync(options.dataDir).some((name) => name.endsWith(".ld"))) report.dataGaps.push("local data directory has no .ld tiles");

  await browser.close();
  const reportPath = path.join(options.out, "fresh_page_report.json");
  fs.writeFileSync(reportPath, JSON.stringify(report, null, 2) + "\n", { flag: "wx" });
  console.log(JSON.stringify({
    report: reportPath, htmlSha256: report.files.html.sha256, bindEvents: report.files.html.bindEvents,
    readyMs, initialRows: initial.rows, data, blockers: report.blockers, dataGaps: report.dataGaps,
    screenshots: shots.map((shot) => ({ label: shot.label, png: shot.png })),
    interactions: {
      jumpChrom: report.interactions.jumpLead.chrom,
      jumpCenter: report.interactions.jumpLead.center,
      localHeatNote: report.interactions.kindR ? report.interactions.kindR.heatNote : null,
      localQuery: report.interactions.zoom1mb ? report.interactions.zoom1mb.directQuery : null,
      resetChrom: report.interactions.reset.chrom,
    },
  }, null, 2));
}

main().catch((error) => {
  console.error(error && error.stack ? error.stack : String(error));
  process.exit(1);
});
