#!/usr/bin/env node
"use strict";

/*
 * Focused check of the latest interim full page: embedded BC matrix by default,
 * or local chr6D LD tiles at 100 kb/1 Mb/10 Mb with --mode ld.
 */

const crypto = require("crypto");
const fs = require("fs");
const path = require("path");
const { pathToFileURL } = require("url");

function args(argv) {
  const o = {};
  for (let i = 0; i < argv.length; i += 1) {
    const key = argv[i], value = argv[i + 1];
    if (key === "--html") { o.html = value; i += 1; }
    else if (key === "--out") { o.out = value; i += 1; }
    else if (key === "--gene") { o.gene = value; i += 1; }
    else if (key === "--center") { o.center = value; i += 1; }
    else if (key === "--zoom") { o.zoom = value; i += 1; }
    else if (key === "--chrom") { o.chrom = value; i += 1; }
    else if (key === "--data-dir") { o.dataDir = value; i += 1; }
    else if (key === "--mode") { o.mode = value; i += 1; }
    else if (key === "--auto-center") { o.autoCenter = true; }
    else if (key === "--chromium") { o.chromium = value; i += 1; }
    else if (key === "--playwright-core") { o.playwrightCore = value; i += 1; }
    else throw new Error(`unknown argument: ${key}`);
  }
  if (!o.html || !o.out) throw new Error("--html and --out are required");
  o.mode = o.mode || "matrix";
  if (o.mode !== "matrix" && o.mode !== "ld") throw new Error("--mode must be matrix or ld");
  if (o.mode === "ld" && !o.dataDir) throw new Error("--mode ld requires --data-dir");
  o.chrom = o.chrom || "chr6D";
  if (o.mode === "ld" && !o.center && !o.autoCenter) o.center = "1500000";
  o.chromium = o.chromium || "/data/home/tusr1/.local/opt/codebuddy-cli/tmp/chromium";
  o.playwrightCore = o.playwrightCore || "/data/home/tusr1/.local/opt/codebuddy-cli/web/node_modules/playwright-core";
  return o;
}
const sha = (b) => crypto.createHash("sha256").update(b).digest("hex");
const png = (file) => {
  const b = fs.readFileSync(file);
  return { width: b.readUInt32BE(16), height: b.readUInt32BE(20), bytes: b.length, sha256: sha(b) };
};

(async () => {
  const o = args(process.argv.slice(2));
  if (fs.existsSync(o.out) && fs.readdirSync(o.out).length) throw new Error(`output directory is not empty: ${o.out}`);
  if (!fs.existsSync(o.out)) fs.mkdirSync(o.out, { recursive: true });
  const { chromium } = require(o.playwrightCore);
  const browser = await chromium.launch({
    executablePath: o.chromium, headless: true,
    args: ["--no-sandbox", "--disable-dev-shm-usage", "--disable-background-networking"],
  });
  const context = await browser.newContext({ viewport: { width: 1600, height: 1000 }, deviceScaleFactor: 1 });
  const errors = [], blocked = [];
  await context.route("**/*", async (route) => {
    const u = route.request().url();
    if (u.startsWith("http://") || u.startsWith("https://")) { blocked.push(u); await route.abort(); }
    else await route.continue();
  });
  const page = await context.newPage();
  page.setDefaultTimeout(60000);
  page.on("pageerror", (e) => errors.push(String(e)));
  await page.goto(pathToFileURL(o.html).href, { waitUntil: "load" });
  await page.waitForFunction(() => Boolean(window.WapData && window.WapTiles)
    && document.querySelectorAll("#analysisRows tr").length === 84
    && document.getElementById("notice").textContent.trim() === "");
  if (o.mode === "ld") {
    page.setDefaultTimeout(180000);
    const expected = [
      `${o.chrom}.0.ld`, `${o.chrom}.1000.ld`, `${o.chrom}.5000.ld`,
      `${o.chrom}.50000.ld`, `${o.chrom}.100000.ld`, `${o.chrom}.density.tsv`,
    ].sort();
    const names = fs.readdirSync(o.dataDir)
      .filter((name) => fs.statSync(path.join(o.dataDir, name)).isFile()).sort();
    if (JSON.stringify(names) !== JSON.stringify(expected)) {
      throw new Error(`expected exactly ${expected.join(", ")}; found ${names.join(", ")}`);
    }
    await page.locator("#directory").setInputFiles(o.dataDir);
    await page.waitForFunction(() =>
      /local tile files loaded/.test(document.getElementById("dirStatus").textContent));
    const directoryStatus = await page.evaluate(() =>
      document.getElementById("dirStatus").textContent.trim());
    const loaded = directoryStatus.match(/(\d+)\s+local tile files loaded/);
    const expectedTileCount = expected.filter((name) => name.endsWith(".ld")).length;
    if (!loaded || Number(loaded[1]) !== expectedTileCount) {
      throw new Error(`expected ${expectedTileCount} LD tile files recognized; got: ${directoryStatus}`);
    }
    await page.selectOption("#chromSelect", o.chrom);
    await page.waitForFunction((chrom) =>
      document.getElementById("chromSelect").value === chrom
      && document.getElementById("centerInput").disabled === false, o.chrom);
    let autoCenterAtChrom = null;
    if (o.autoCenter) {
      autoCenterAtChrom = await page.evaluate(() =>
        document.getElementById("centerInput").value);
    } else {
      /* Whole-chromosome width ignores a center override; establish a smaller span first. */
      await page.evaluate(() => document.getElementById("zoom100kb").click());
      await page.waitForFunction(() =>
        document.getElementById("zoom100kb").getAttribute("aria-pressed") === "true");
      await page.evaluate((center) => {
        const input = document.getElementById("centerInput");
        input.value = String(center);
        input.dispatchEvent(new Event("change", { bubbles: true }));
      }, o.center);
      await page.waitForFunction((center) =>
        document.getElementById("centerInput").value === String(center), o.center);
    }
    await page.waitForTimeout(300);
    await page.evaluate(() => document.getElementById("kindLd").click());
    const viewDefs = [["100kb", "zoom100kb"], ["1mb", "zoom1mb"], ["10mb", "zoom10mb"]];
    const views = [];
    let expectedCenter = o.autoCenter ? null : String(o.center);
    for (const [label, zoomId] of viewDefs) {
      const prevNote = views.length ? views[views.length - 1].heatNote : null;
      await page.evaluate((id) => document.getElementById(id).click(), zoomId);
      await page.waitForFunction(({ zoomId, prevNote }) => {
        const note = document.getElementById("heatNote").textContent.trim();
        return document.getElementById(zoomId).getAttribute("aria-pressed") === "true"
          && document.getElementById("notice").textContent.trim() === ""
          && note.startsWith("Local ")
          && (prevNote === null || note !== prevNote);
      }, { zoomId, prevNote });
      await page.waitForTimeout(900);
      const state = await page.evaluate(() => {
        const zoomIds = ["zoomGenome", "zoomChr", "zoom100mb", "zoom10mb", "zoom1mb", "zoom100kb", "zoom10kb"];
        const canvas = document.getElementById("heatmap");
        const meta = document.getElementById("tileMeta");
        return {
          zoomPressed: zoomIds.filter((id) => document.getElementById(id).getAttribute("aria-pressed") === "true"),
          kindLdPressed: document.getElementById("kindLd").getAttribute("aria-pressed"),
          trait: document.getElementById("traitSelect").value,
          chrom: document.getElementById("chromSelect").value,
          center: document.getElementById("centerInput").value,
          heatNote: document.getElementById("heatNote").textContent.trim(),
          tileMeta: meta ? (meta.innerText || meta.textContent || "").trim() : "",
          matrixCanvas: canvas ? { width: canvas.width, height: canvas.height } : null,
          matrixText: (document.getElementById("panelD").innerText || "").trim(),
        };
      });
      if (expectedCenter === null) expectedCenter = state.center;
      if (Math.round(Number(state.center)) !== Math.round(Number(expectedCenter))) {
        throw new Error(`${label} center changed to ${state.center}; expected ${expectedCenter}`);
      }
      const shot = path.join(o.out, `full_ld_${o.chrom}_${label}_1600x1000.png`);
      await page.screenshot({ path: shot });
      views.push({ label, zoomId, ...state, screenshot: shot });
    }
    const files = expected.map((name) => {
      const bytes = fs.readFileSync(path.join(o.dataDir, name));
      return { name, bytes: bytes.length, sha256: sha(bytes) };
    });
    const reportPath = path.join(o.out, "full_ld_probe.json");
    const report = {
      generatedAt: new Date().toISOString(),
      html: { path: o.html, bytes: fs.statSync(o.html).size, sha256: sha(fs.readFileSync(o.html)) },
      browser: browser.version(),
      mode: "ld",
      dataDir: { path: o.dataDir, fileCount: files.length, files },
      directoryStatus,
      inputFileCount: files.length,
      localTileCount: Number(loaded[1]),
      unrecognizedByTileReader: files.map((file) => file.name)
        .filter((name) => !name.endsWith(".ld")),
      chrom: o.chrom,
      autoCenter: Boolean(o.autoCenter),
      autoCenterAtChrom,
      requestedCenter: o.autoCenter ? null : o.center,
      views,
      screenshots: views.map((view) => ({ view: view.label, path: view.screenshot, png: png(view.screenshot) })),
      pageErrors: errors,
      blockedRequests: blocked,
      note: "Focused local-tile browser check; LD source must be Local at all three views. The input folder has six files; the tile reader recognizes only the five LD .ld files (density.tsv is not a local tile input). In auto-center mode no center override is sent; the center is the page default after chromosome selection. Timing is in full_timing_report.json.",
    };
    await browser.close();
    fs.writeFileSync(reportPath, JSON.stringify(report, null, 2) + "\n", { flag: "wx" });
    console.log(JSON.stringify({
      report: reportPath, browser: report.browser, directoryStatus,
      inputFileCount: report.inputFileCount, localTileCount: report.localTileCount,
      views: views.map((view) => ({
        label: view.label, zoomPressed: view.zoomPressed, heatNote: view.heatNote,
        matrixCanvas: view.matrixCanvas, screenshot: view.screenshot,
      })),
      pageErrors: errors, blocked: blocked,
    }, null, 2));
    return;
  }
  if (o.gene) {
    await page.fill("#geneSearch", o.gene);
    await page.press("#geneSearch", "Enter");
    await page.waitForFunction((gene) => document.getElementById("detailsGene").textContent.trim() === gene, o.gene);
  } else {
    await page.evaluate(() => document.getElementById("jumpLead").click());
    await page.waitForFunction(() => document.getElementById("chromSelect").value !== "");
  }
  if (o.center) {
    await page.evaluate((center) => {
      const input = document.getElementById("centerInput");
      input.value = String(center);
      input.dispatchEvent(new Event("change", { bubbles: true }));
    }, o.center);
    await page.waitForTimeout(300);
  }
  await page.waitForTimeout(400);
  const before = await page.evaluate(() => ({
    kindLdPressed: document.getElementById("kindLd").getAttribute("aria-pressed"),
    heatNote: document.getElementById("heatNote").textContent.trim(),
    trait: document.getElementById("traitSelect").value,
    chrom: document.getElementById("chromSelect").value,
    center: document.getElementById("centerInput").value,
  }));
  await page.evaluate(() => document.getElementById("kindR").click());
  await page.waitForTimeout(1200);
  await page.evaluate((id) => document.getElementById(id).click(), o.zoom || (o.gene ? "zoom10kb" : "zoom1mb"));
  await page.waitForTimeout(1000);
  const after = await page.evaluate(() => ({
    kindRPressed: document.getElementById("kindR").getAttribute("aria-pressed"),
    heatNote: document.getElementById("heatNote").textContent.trim(),
    trait: document.getElementById("traitSelect").value,
    chrom: document.getElementById("chromSelect").value,
    center: document.getElementById("centerInput").value,
    matrixCanvas: (() => { const c = document.getElementById("heatmap"); return c ? { width: c.width, height: c.height } : null; })(),
    matrixText: (document.getElementById("panelD").innerText || "").trim(),
  }));
  const shot = path.join(o.out, o.gene ? "full_matrix_kindR_gene_1600x1000.png" : "full_matrix_kindR_1mb_1600x1000.png");
  await page.screenshot({ path: shot });
  await browser.close();
  const report = {
    generatedAt: new Date().toISOString(),
    html: { path: o.html, bytes: fs.statSync(o.html).size, sha256: sha(fs.readFileSync(o.html)) },
    browser: browser.version(),
    searchGene: o.gene || null,
    before, after,
    screenshots: [{ path: shot, png: png(shot) }],
    pageErrors: errors, blockedRequests: blocked,
    note: "Focused check only; timing benchmark is in full_timing_report.json.",
  };
  fs.writeFileSync(path.join(o.out, "full_matrix_probe.json"), JSON.stringify(report, null, 2) + "\n", { flag: "wx" });
  console.log(JSON.stringify({ report: path.join(o.out, "full_matrix_probe.json"), before, after, pageErrors: errors, blocked: blocked, screenshot: shot }, null, 2));
})().catch((e) => { console.error(e && e.stack ? e.stack : String(e)); process.exit(1); });
