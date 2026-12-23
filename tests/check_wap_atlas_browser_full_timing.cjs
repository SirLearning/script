#!/usr/bin/env node
"use strict";

/*
 * QA timing check for the real 21-trait / 84-family interim full page.
 * Measures fresh-page readiness and cold/warm single-control family switches.
 * One browser, three fresh contexts; no pre-existing suite is rerun.
 */

const crypto = require("crypto");
const fs = require("fs");
const path = require("path");
const { pathToFileURL } = require("url");

function parseArgs(argv) {
  const o = { reps: 3, timeoutMs: 60000 };
  for (let i = 0; i < argv.length; i += 1) {
    const key = argv[i];
    const value = argv[i + 1];
    if (key === "--html") { o.html = value; i += 1; }
    else if (key === "--out") { o.out = value; i += 1; }
    else if (key === "--reps") { o.reps = Number(value); i += 1; }
    else if (key === "--chromium") { o.chromium = value; i += 1; }
    else if (key === "--playwright-core") { o.playwrightCore = value; i += 1; }
    else if (key === "--timeout-ms") { o.timeoutMs = Number(value); i += 1; }
    else throw new Error(`unknown argument: ${key}`);
  }
  if (!o.html || !o.out) throw new Error("--html and --out are required");
  o.chromium = o.chromium || "/data/home/tusr1/.local/opt/codebuddy-cli/tmp/chromium";
  o.playwrightCore = o.playwrightCore || "/data/home/tusr1/.local/opt/codebuddy-cli/web/node_modules/playwright-core";
  if (!Number.isInteger(o.reps) || o.reps < 1) throw new Error("--reps must be a positive integer");
  return o;
}

const sha256 = (buf) => crypto.createHash("sha256").update(buf).digest("hex");
function pngInfo(file) {
  const b = fs.readFileSync(file);
  if (b.toString("hex", 0, 8) !== "89504e470d0a1a0a") throw new Error(`not PNG: ${file}`);
  return { width: b.readUInt32BE(16), height: b.readUInt32BE(20), bytes: b.length, sha256: sha256(b) };
}
const frames = (page) => page.evaluate(() => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve))));
function stats(values) {
  const s = values.slice().sort((a, b) => a - b);
  const n = s.length;
  const q = (p) => s[Math.min(n - 1, Math.max(0, Math.ceil(p * n) - 1))];
  return {
    n, min: s[0], median: n % 2 ? s[(n - 1) / 2] : (s[n / 2 - 1] + s[n / 2]) / 2,
    mean: s.reduce((a, b) => a + b, 0) / n, p95: q(0.95), max: s[n - 1],
  };
}
const round = (x) => Math.round(x * 10) / 10;

async function layout(page) {
  return page.evaluate(() => {
    const d = document.documentElement;
    const f = document.getElementById("panelF").getBoundingClientRect();
    return {
      viewport: { width: innerWidth, height: innerHeight },
      scrollWidth: d.scrollWidth, clientWidth: d.clientWidth, scrollHeight: d.scrollHeight,
      overflowX: Math.max(0, d.scrollWidth - d.clientWidth), panelFWidth: f.width,
    };
  });
}

async function main() {
  const o = parseArgs(process.argv.slice(2));
  if (fs.existsSync(o.out) && fs.readdirSync(o.out).length) throw new Error(`output directory is not empty: ${o.out}`);
  if (!fs.existsSync(o.out)) fs.mkdirSync(o.out, { recursive: true });
  const { chromium } = require(o.playwrightCore);
  const html = fs.readFileSync(o.html);
  const browser = await chromium.launch({
    executablePath: o.chromium, headless: true,
    args: ["--no-sandbox", "--disable-dev-shm-usage", "--disable-background-networking"],
  });

  const pageErrors = [];
  const blocked = [];
  const loadSamples = [];
  let last = null;
  const initScript = () => {
    window.__wapCanvasNaNs = [];
    const orig = CanvasRenderingContext2D.prototype.fillText;
    CanvasRenderingContext2D.prototype.fillText = function (text, x, y, w) {
      if (String(text).includes("NaN")) window.__wapCanvasNaNs.push({ text: String(text), canvas: this.canvas ? this.canvas.id : "" });
      return orig.call(this, text, x, y, w);
    };
  };

  for (let rep = 0; rep < o.reps; rep += 1) {
    const context = await browser.newContext({ viewport: { width: 1600, height: 1000 }, deviceScaleFactor: 1 });
    await context.addInitScript(initScript);
    await context.route("**/*", async (route) => {
      const u = route.request().url();
      if (u.startsWith("http://") || u.startsWith("https://")) { blocked.push(u); await route.abort(); }
      else await route.continue();
    });
    const page = await context.newPage();
    page.setDefaultTimeout(o.timeoutMs);
    page.on("pageerror", (e) => pageErrors.push({ rep, error: String(e) }));
    const t0 = globalThis.performance.now();
    await page.goto(pathToFileURL(o.html).href, { waitUntil: "load" });
    await page.waitForFunction(() => Boolean(window.WapData && window.WapTiles)
      && document.querySelectorAll("#analysisRows tr").length === 84
      && document.getElementById("notice").textContent.trim() === ""
      && document.getElementById("manMeta").textContent.trim() !== "");
    await frames(page);
    loadSamples.push(globalThis.performance.now() - t0);
    if (rep < o.reps - 1) await context.close();
    else last = { context, page };
  }
  const page = last.page;

  const data = await page.evaluate(async () => {
    const d = await WapData.load();
    const options = (id) => [...document.querySelectorAll(`#${id} option`)].map((x) => x.value);
    return {
      pageDataVersion: d.version, traits: d.traits.length, families: d.families.length,
      chroms: d.chroms.length, densityEntries: Object.keys(d.density || {}).length,
      liteEntries: Object.keys(d.lite || {}).length,
      domRows: document.querySelectorAll("#analysisRows tr").length,
      traitOptions: options("traitSelect"), maskOptions: options("maskSelect"), testOptions: options("testSelect"),
      initialState: {
        trait: document.getElementById("traitSelect").value,
        mask: document.getElementById("maskSelect").value,
        test: document.getElementById("testSelect").value,
      },
    };
  });
  const shots = [];
  async function shot(name, fullPage = false) {
    const file = path.join(o.out, name);
    await page.screenshot({ path: file, fullPage });
    shots.push({ name, path: file, fullPage, png: pngInfo(file) });
  }

  const initialLayout = await layout(page);
  await shot("full_timing_initial_1600x1000.png");

  const switchResult = await page.evaluate(async () => {
    const opts = (id) => [...document.querySelectorAll(`#${id} option`)].map((x) => x.value);
    const traits = opts("traitSelect"), masks = opts("maskSelect"), tests = opts("testSelect");
    const notice = document.getElementById("notice");
    const raf = () => new Promise((resolve) => requestAnimationFrame(resolve));
    const now = () => performance.now();
    const current = () => ({
      trait: document.getElementById("traitSelect").value,
      mask: document.getElementById("maskSelect").value,
      test: document.getElementById("testSelect").value,
    });
    if (masks.length !== 2 || tests.length !== 2) throw new Error(`expected 2 masks and 2 tests, got ${masks.length}/${tests.length}`);
    async function change(field, value, target) {
      const element = document.getElementById(field);
      const t0 = now();
      element.value = value;
      element.dispatchEvent(new Event("change", { bubbles: true }));
      let polls = 0;
      while (notice.textContent.trim() !== "") {
        if (now() - t0 > 30000) throw new Error(`switch timeout ${field}=${value}`);
        await raf();
        polls += 1;
      }
      const dataMs = now() - t0;
      await raf();
      await raf();
      return {
        field, value, target, dataMs, totalMs: now() - t0,
        switchedAt: new Date().toISOString(),
      };
    }
    async function pass(passName) {
      const start = current();
      const samples = [];
      let cur = { ...start };
      const order = [start.trait, ...traits.filter((x) => x !== start.trait)];
      for (let ti = 0; ti < order.length; ti += 1) {
        const trait = order[ti];
        if (ti > 0) {
          cur.trait = trait;
          samples.push(await change("traitSelect", trait, { ...cur }));
        }
        const m0 = cur.mask, t0 = cur.test;
        const m1 = masks.find((x) => x !== m0), t1 = tests.find((x) => x !== t0);
        for (const [field, value] of [["testSelect", t1], ["maskSelect", m1], ["testSelect", t0]]) {
          if (field === "testSelect") cur.test = value; else cur.mask = value;
          samples.push(await change(field, value, { ...cur }));
        }
      }
      const covered = new Set([`${start.trait}|${start.mask}|${start.test}`]);
      for (const s of samples) covered.add(`${s.target.trait}|${s.target.mask}|${s.target.test}`);
      return { passName, start, samples, coverage: covered.size };
    }
    const cold = await pass("cold");
    const warm = await pass("warm");
    return {
      traits, masks, tests, cold, warm,
      finalState: current(),
      finalNotice: notice.textContent.trim(),
      canvasNaNLabels: window.__wapCanvasNaNs || [],
    };
  });

  const cold = switchResult.cold.samples;
  const warm = switchResult.warm.samples;
  const summarize = (arr) => ({
    total: stats(arr.map((x) => x.totalMs)),
    dataReady: stats(arr.map((x) => x.dataMs)),
  });
  const byField = (arr) => Object.fromEntries(["traitSelect", "maskSelect", "testSelect"].map((f) => {
    const v = arr.filter((x) => x.field === f);
    return [f, { n: v.length, ...summarize(v) }];
  }));

  const scanNaNs = () => page.evaluate(() => window.__wapCanvasNaNs || []);
  const initialNaNs = switchResult.canvasNaNLabels || [];
  await page.evaluate(() => document.getElementById("jumpLead").click());
  await page.waitForFunction(() => document.getElementById("chromSelect").value !== "");
  await page.waitForTimeout(300);
  await frames(page);
  const zoomState = await page.evaluate(() => ({
    trait: document.getElementById("traitSelect").value,
    chrom: document.getElementById("chromSelect").value,
    center: document.getElementById("centerInput").value,
    heatNote: document.getElementById("heatNote").textContent.trim(),
    canvasNaNLabels: window.__wapCanvasNaNs || [],
  }));
  await shot("full_timing_zoom_1600x1000.png");

  const narrow = await (async () => {
    await page.setViewportSize({ width: 480, height: 900 });
    await page.waitForTimeout(250);
    await frames(page);
    const result = await layout(page);
    await shot("full_timing_480x900.png");
    await page.setViewportSize({ width: 1600, height: 1000 });
    return result;
  })();

  const diagnostics = {
    allPageErrors: pageErrors, blockedRequests: blocked,
    finalPageErrors: await page.evaluate(() => window.__wapErrors || null),
    browserVersion: browser.version(),
  };
  const blockers = [];
  if (pageErrors.length) blockers.push(`page errors: ${pageErrors.length}`);
  if (blocked.length) blockers.push(`external network attempts: ${blocked.length}`);
  if (cold.length !== 83 || warm.length !== 83) blockers.push(`switch sample count ${cold.length}/${warm.length}, expected 83/83`);
  if (switchResult.cold.coverage !== 84 || switchResult.warm.coverage !== 84) blockers.push(`family coverage ${switchResult.cold.coverage}/${switchResult.warm.coverage}, expected 84/84`);
  if (initialLayout.overflowX > 0) blockers.push(`1600 layout overflow ${initialLayout.overflowX}`);
  if (narrow.overflowX > 0) blockers.push(`480 layout overflow ${narrow.overflowX} (panelF ${round(narrow.panelFWidth)}px)`);
  if (initialNaNs.length || zoomState.canvasNaNLabels.length) blockers.push("canvas NaN labels present");
  if (switchResult.finalNotice !== "") blockers.push(`notice not cleared: ${switchResult.finalNotice}`);

  const report = {
    generatedAt: new Date().toISOString(),
    files: { html: { path: o.html, bytes: html.length, sha256: sha256(html) } },
    browser: { version: browser.version(), executablePath: o.chromium },
    load: { reps: o.reps, samplesMs: loadSamples.map(round), summaryMs: stats(loadSamples) },
    data,
    initialLayout, narrowLayout: narrow, blockers,
    initialCanvasNaNs: initialNaNs, zoomState,
    switches: {
      cold: { summary: summarize(cold), byField: byField(cold), start: switchResult.cold.start, coverage: switchResult.cold.coverage },
      warm: { summary: summarize(warm), byField: byField(warm), start: switchResult.warm.start, coverage: switchResult.warm.coverage },
      samples: { cold, warm },
    },
    screenshots: shots,
    diagnostics,
    notes: "Timings are Chromium performance.now() from control change dispatch through notice clear and two animation frames; cold/warm family switches cover all 84 families (initial family already loaded).",
  };
  await browser.close();
  const rp = path.join(o.out, "full_timing_report.json");
  fs.writeFileSync(rp, JSON.stringify(report, null, 2) + "\n", { flag: "wx" });
  console.log(JSON.stringify({
    report: rp, htmlSha256: report.files.html.sha256, browser: report.browser.version,
    load: report.load.summaryMs, loadSamples: report.load.samplesMs,
    data: { version: data.pageDataVersion, traits: data.traits, families: data.families, rows: data.domRows },
    cold: { n: cold.length, coverage: switchResult.cold.coverage, totalMs: stats(cold.map((x) => x.totalMs)), dataMs: stats(cold.map((x) => x.dataMs)) },
    warm: { n: warm.length, coverage: switchResult.warm.coverage, totalMs: stats(warm.map((x) => x.totalMs)), dataMs: stats(warm.map((x) => x.dataMs)) },
    byField: { cold: byField(cold), warm: byField(warm) },
    initialLayout, narrowLayout: narrow, blockers, screenshots: shots.map((s) => s.png),
  }, null, 2));
}

main().catch((e) => { console.error(e && e.stack ? e.stack : String(e)); process.exit(1); });
