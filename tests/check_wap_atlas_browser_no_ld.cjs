#!/usr/bin/env node
"use strict";

/*
 * Fast no-Common-LD release check for the expected WAP Atlas lite page.
 *
 * Run:
 *   node tests/check_wap_atlas_browser_no_ld.cjs --page <no-LD page> --out <fresh dir>
 *
 * The check expects the no-LD edition: embedded burden (BC) only, panels A-F,
 * no embedded LD windows, the LD kind hidden/disabled, and the burden kind
 * active.  It selects every one of the 84 analyses through the analysis table,
 * checks the family lead and plots, times the switches, then exercises a
 * multi-gene lead burden window with r and r2, the QQ/lambda panel, a zoom
 * transition, figure export, and desktop/narrow screenshots.  It never opens
 * local LD files and leaves the template, tile reader, and data untouched.
 */

const crypto = require("crypto");
const fs = require("fs");
const path = require("path");
const { pathToFileURL } = require("url");

const DEFAULT_CHROMIUM = "/data/home/tusr1/.local/opt/codebuddy-cli/tmp/chromium";
const DEFAULT_PLAYWRIGHT_CORE = "/data/home/tusr1/.local/opt/codebuddy-cli/web/node_modules/playwright-core";
const EXPECTED_FAMILIES = 84;
const MASK_LABEL = { plof: "LoF", protein: "Protein-altering" };
const METHOD_LABEL = { burden: "Burden", skat: "SKAT" };

function parseArgs(argv) {
  const o = { timeoutMs: 60000 };
  for (let i = 0; i < argv.length; i += 1) {
    const key = argv[i];
    const value = argv[i + 1];
    if (key === "--page") { o.page = value; i += 1; }
    else if (key === "--out") { o.out = value; i += 1; }
    else if (key === "--timeout-ms") { o.timeoutMs = Number(value); i += 1; }
    else if (key === "--chromium") { o.chromium = value; i += 1; }
    else if (key === "--playwright-core") { o.playwrightCore = value; i += 1; }
    else throw new Error(`unknown argument: ${key}`);
  }
  if (!o.page || !o.out) throw new Error("--page and --out are required");
  if (!Number.isFinite(o.timeoutMs) || o.timeoutMs < 1000) throw new Error("--timeout-ms must be >= 1000");
  o.chromium = o.chromium || DEFAULT_CHROMIUM;
  o.playwrightCore = o.playwrightCore || DEFAULT_PLAYWRIGHT_CORE;
  return o;
}

const sha256 = (bytes) => crypto.createHash("sha256").update(bytes).digest("hex");
function fileInfo(file) {
  const bytes = fs.readFileSync(file);
  return { path: path.resolve(file), bytes: bytes.length, sha256: sha256(bytes) };
}
function pngInfo(file) {
  const bytes = fs.readFileSync(file);
  if (bytes.toString("hex", 0, 8) !== "89504e470d0a1a0a") throw new Error(`not a PNG: ${file}`);
  return {
    path: file, bytes: bytes.length, sha256: sha256(bytes),
    width: bytes.readUInt32BE(16), height: bytes.readUInt32BE(20),
  };
}
function stats(values) {
  const numbers = values.filter((value) => Number.isFinite(value)).sort((a, b) => a - b);
  if (!numbers.length) return { n: 0 };
  const mean = numbers.reduce((sum, value) => sum + value, 0) / numbers.length;
  const median = numbers.length % 2
    ? numbers[(numbers.length - 1) / 2]
    : (numbers[numbers.length / 2 - 1] + numbers[numbers.length / 2]) / 2;
  const rank = Math.min(numbers.length - 1, Math.ceil(0.95 * numbers.length) - 1);
  return {
    n: numbers.length, min: numbers[0], median, mean,
    p95: numbers[rank], max: numbers[numbers.length - 1],
    total: numbers.reduce((sum, value) => sum + value, 0),
  };
}
function frames(page) {
  return page.evaluate(() => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve))));
}
function roundMs(value) {
  return Math.round(value * 10) / 10;
}
function labelOf(family) {
  return `${family.trait} · ${MASK_LABEL[family.mask] || family.mask} · ${METHOD_LABEL[family.method] || family.method}`;
}
function familyPrefix(family) {
  return `${labelOf(family)} · ${Number(family.n).toLocaleString("en-US")} samples`;
}

function initCanvasAudit() {
  window.__qaCanvasNaNs = [];
  if (typeof CanvasRenderingContext2D !== "undefined") {
    const original = CanvasRenderingContext2D.prototype.fillText;
    CanvasRenderingContext2D.prototype.fillText = function (text, x, y, width) {
      if (String(text).includes("NaN")) {
        window.__qaCanvasNaNs.push({ text: String(text), canvas: this.canvas ? this.canvas.id : "" });
      }
      return original.call(this, text, x, y, width);
    };
  }
}

async function setupPage(browser, pageErrors, blocked, o) {
  const context = await browser.newContext({ viewport: { width: 1600, height: 1000 }, deviceScaleFactor: 1 });
  await context.addInitScript(initCanvasAudit);
  await context.route("**/*", async (route) => {
    const url = route.request().url();
    if (url.startsWith("http://") || url.startsWith("https://")) {
      blocked.push(url);
      await route.abort();
    } else {
      await route.continue();
    }
  });
  const page = await context.newPage();
  page.setDefaultTimeout(Math.max(o.timeoutMs, 120000));
  page.on("pageerror", (error) => pageErrors.push(String(error)));
  return { context, page };
}

async function waitReady(page) {
  await page.waitForFunction(() => Boolean(window.WapData && window.WapTiles)
    && document.querySelectorAll("#analysisRows tr[data-family]").length === 84
    && document.getElementById("notice").textContent.trim() === ""
    && document.getElementById("manMeta").textContent.trim() !== ""
    && document.getElementById("qqBefore").textContent.trim() !== "—");
  await frames(page);
}

async function readInitial(page) {
  return page.evaluate(async () => {
    const d = await WapData.load();
    const rowEls = [...document.querySelectorAll("#analysisRows tr[data-family]")];
    const rowIndices = rowEls.map((row) => Number(row.dataset.family));
    const rowSet = new Set(rowIndices);
    const geneIds = new Set();
    for (const rows of Object.values(d.genes || {})) {
      for (const row of rows || []) if (Array.isArray(row)) geneIds.add(String(row[0]));
    }

    const lite = d.lite || {};
    let ldWindows = 0;
    let burdenWindows = 0;
    if (Array.isArray(lite.ld)) ldWindows += lite.ld.length;
    for (const info of Object.values(lite.chromosomes || {})) {
      ldWindows += (info && Array.isArray(info.ld) ? info.ld.length : 0);
      if (info && info.burden && typeof info.burden === "object") {
        for (const byN of Object.values(info.burden)) {
          for (const windows of Object.values(byN || {})) burdenWindows += (windows || []).length;
        }
      }
    }

    function leadWindow(family) {
      const info = lite.chromosomes && lite.chromosomes[family.leadChrom];
      if (!info) return null;
      const windows = [];
      if (Array.isArray(info.ld)) for (const window of info.ld) windows.push(window);
      const byMask = info.burden && info.burden[family.mask];
      const list = byMask && byMask[String(family.n)];
      if (Array.isArray(list)) for (const window of list) windows.push(window);
      const position = Number(family.leadPosition);
      return windows.filter((window) => {
        const start = Number(window.start);
        const end = Number(window.end);
        return Number.isFinite(start) && Number.isFinite(end) && start <= position && end >= position
          && Math.abs((end - start) - 100000) <= 1;
      }).sort((a, b) => (b.end - b.start) - (a.end - a.start) || a.start - b.start)[0] || null;
    }

    let leadBurdenCoverage = 0;
    const positionCounts = { zero: 0, one: 0, twoOrMore: 0 };
    const candidates = [];
    for (let index = 0; index < d.families.length; index += 1) {
      const family = d.families[index];
      const window = leadWindow(family);
      if (!window) continue;
      leadBurdenCoverage += 1;
      const count = Array.isArray(window.positions) ? window.positions.length : 0;
      if (count === 0) positionCounts.zero += 1;
      else if (count === 1) positionCounts.one += 1;
      else positionCounts.twoOrMore += 1;
      if (count > 0) {
        const start = Number(window.start);
        const end = Number(window.end);
        candidates.push({
          index, trait: family.trait, mask: family.mask, method: family.method,
          n: family.n, lead: family.lead, chrom: family.leadChrom, position: Number(family.leadPosition),
          start, end, centerInput: Math.round((start + end) / 2), positions: count,
          lambdaBefore: family.lambdaBefore, lambdaAfter: family.lambdaAfter,
        });
      }
    }
    candidates.sort((a, b) => b.positions - a.positions || a.index - b.index);

    const panelIds = ["panelA", "panelB", "panelC", "panelD", "panelE", "panelF"];
    const panels = panelIds.map((id) => {
      const panel = document.getElementById(id);
      return {
        id, exists: Boolean(panel),
        heading: panel && panel.querySelector("h2") ? panel.querySelector("h2").textContent.trim() : "",
      };
    });
    const canvasIds = ["manhattan", "qq", "genes", "heatmap", "lambdaScatter"];
    const canvases = canvasIds.map((id) => {
      const canvas = document.getElementById(id);
      return { id, width: canvas ? canvas.width : 0, height: canvas ? canvas.height : 0 };
    });

    const kindLd = document.getElementById("kindLd");
    const kindR = document.getElementById("kindR");
    const kindR2 = document.getElementById("kindR2");
    const edition = document.getElementById("edition");
    const panelD = document.getElementById("panelD");
    const panelDTitle = document.getElementById("panelDTitle")
      || (panelD && panelD.querySelector("h2")) || null;
    const directoryInput = document.getElementById("directory");
    const directoryLabel = document.getElementById("directoryLabel");
    const directoryLabelText = document.getElementById("directoryLabelText")
      || directoryLabel || null;
    const heat = document.getElementById("heatmap");
    const familiesOut = d.families.map((family, index) => ({
      index, trait: family.trait, mask: family.mask, method: family.method,
      n: family.n, lead: family.lead, leadChrom: family.leadChrom,
      leadPosition: family.leadPosition,
    }));
    return {
      version: d.version,
      families: d.families.length,
      familiesOut,
      rows: rowEls.length,
      rowUnique: new Set(rowIndices).size,
      rowsForFamilies: d.families.every((family, index) => rowSet.has(index)),
      tableCount: (document.getElementById("tableCount") || {}).textContent || "",
      leadsValid: d.families.filter((family) => family.lead != null && geneIds.has(String(family.lead))).length,
      chroms: (d.chroms || []).length,
      densityEntries: Object.keys(d.density || {}).length,
      ldWindows,
      burdenWindows,
      leadBurdenCoverage,
      positionCounts,
      target: candidates[0] || null,
      panels,
      canvases,
      noLd: {
        edition: edition ? edition.textContent.trim() : "",
        panelDTitle: panelDTitle ? panelDTitle.textContent.trim() : "",
        directoryLabelText: directoryLabelText ? directoryLabelText.textContent.trim() : "",
        directoryAria: directoryInput ? directoryInput.getAttribute("aria-label") || "" : "",
        heatAria: heat ? heat.getAttribute("aria-label") || "" : "",
        kindLdPresent: Boolean(kindLd),
        kindLdUsable: Boolean(kindLd && !kindLd.hidden && !kindLd.disabled),
        kindLdText: kindLd ? kindLd.textContent.trim() : "",
        kindRPresent: Boolean(kindR),
        kindRVisible: Boolean(kindR && !kindR.hidden),
        kindREnabled: Boolean(kindR && !kindR.disabled),
        kindRPressed: kindR ? kindR.getAttribute("aria-pressed") === "true" : false,
        kindR2Present: Boolean(kindR2),
        kindR2Visible: Boolean(kindR2 && !kindR2.hidden),
        kindR2Enabled: Boolean(kindR2 && !kindR2.disabled),
      },
      initialQQ: {
        before: (document.getElementById("qqBefore") || {}).textContent || "",
        after: (document.getElementById("qqAfter") || {}).textContent || "",
        note: (document.getElementById("qqNote") || {}).textContent || "",
      },
    };
  });
}

async function canvasInk(page) {
  return page.evaluate(() => {
    const ids = ["manhattan", "qq", "genes", "heatmap", "lambdaScatter"];
    return ids.map((id) => {
      const canvas = document.getElementById(id);
      if (!canvas) return { id, present: false, ink: 0, samples: 0 };
      const context = canvas.getContext("2d");
      const image = context.getImageData(0, 0, canvas.width, canvas.height);
      let ink = 0;
      let samples = 0;
      for (let i = 0; i < image.data.length; i += 16) {
        samples += 1;
        const alpha = image.data[i + 3];
        if (alpha > 0 && !(image.data[i] === 255 && image.data[i + 1] === 255 && image.data[i + 2] === 255)) ink += 1;
      }
      return { id, present: true, width: canvas.width, height: canvas.height, ink, samples };
    });
  });
}

async function layout(page) {
  return page.evaluate(() => {
    const root = document.documentElement;
    return {
      viewport: { width: innerWidth, height: innerHeight },
      scrollWidth: root.scrollWidth, clientWidth: root.clientWidth,
      scrollHeight: root.scrollHeight,
      overflowX: Math.max(0, root.scrollWidth - root.clientWidth),
    };
  });
}

async function shot(page, file, fullPage) {
  await page.screenshot({ path: file, fullPage: Boolean(fullPage) });
  return { name: path.basename(file), path: file, fullPage: Boolean(fullPage), png: pngInfo(file) };
}

async function ensureKind(page, id, timeout) {
  await page.evaluate((kindId) => document.getElementById(kindId).click(), id);
  await page.waitForFunction((kindId) => {
    const button = document.getElementById(kindId);
    return button && button.getAttribute("aria-pressed") === "true";
  }, id, { timeout });
}

async function run(o, browser, pageErrors, blocked) {
  const { context, page } = await setupPage(browser, pageErrors, blocked, o);
  const issues = [];
  const started = Date.now();
  await page.goto(pathToFileURL(o.page).href, { waitUntil: "load" });
  await waitReady(page);
  await frames(page);
  const pageLoadMs = Date.now() - started;

  const initial = await readInitial(page);
  const inkInitial = await canvasInk(page);
  const initialLayout = await layout(page);
  const screenshots = [];
  screenshots.push(await shot(page, path.join(o.out, "no_ld_initial_desktop_1600x1000.png"), false));
  screenshots.push(await shot(page, path.join(o.out, "no_ld_initial_desktop_1600x1000_fullpage.png"), true));

  const check = (condition, message) => { if (!condition) issues.push(message); };

  check(initial.version === "lite", `expected data version lite, got ${initial.version}`);
  check(initial.families === EXPECTED_FAMILIES, `expected ${EXPECTED_FAMILIES} families, got ${initial.families}`);
  check(initial.rows === EXPECTED_FAMILIES, `expected ${EXPECTED_FAMILIES} analysis rows, got ${initial.rows}`);
  check(initial.rowUnique === EXPECTED_FAMILIES, `analysis row indexes are not unique (${initial.rowUnique})`);
  check(initial.rowsForFamilies, "not every family has an analysis row");
  check(initial.leadsValid === EXPECTED_FAMILIES, `expected 84 valid lead genes, got ${initial.leadsValid}`);
  check(initial.leadBurdenCoverage === EXPECTED_FAMILIES,
    `expected 84 families with a 100 kb burden window at the lead, got ${initial.leadBurdenCoverage}`);
  check(initial.ldWindows === 0, `expected 0 embedded LD windows, got ${initial.ldWindows}`);
  check(initial.burdenWindows > 0, "expected embedded burden windows");
  check(initial.noLd.kindLdUsable === false, "Common LD kind is still usable in the no-LD page");
  check(initial.noLd.kindLdPresent === false || initial.noLd.kindLdText === "",
    `hidden LD kind still has text: ${initial.noLd.kindLdText}`);
  check(/Lite edition/.test(initial.noLd.edition) && /embedded gene burden/i.test(initial.noLd.edition),
    `edition is not the embedded gene-burden lite edition: ${initial.noLd.edition}`);
  check(/^D$/.test(initial.noLd.panelDTitle) && /gene[- ]burden/i.test(initial.noLd.heatAria)
    && !/Linked LD/.test(initial.noLd.heatAria),
    `panel D visible letter or accessible heatmap burden description is wrong: ${initial.noLd.panelDTitle} / ${initial.noLd.heatAria}`);
  check(/burden\s+\.bc\s+folder/i.test(initial.noLd.directoryLabelText),
    `directory label is not the burden-only label: ${initial.noLd.directoryLabelText}`);
  check(initial.noLd.kindRVisible && initial.noLd.kindREnabled && initial.noLd.kindRPresent,
    "Gene burden r is not available");
  check(initial.noLd.kindR2Visible && initial.noLd.kindR2Enabled && initial.noLd.kindR2Present,
    "Gene burden r2 is not available");
  check(initial.noLd.kindRPressed, "the no-LD page did not start on Gene burden r");

  for (const panel of initial.panels) {
    const letter = panel.id.slice(-1);
    check(panel.exists, `missing panel ${panel.id}`);
    check(new RegExp(`^${letter}\\b`).test(panel.heading), `panel ${panel.id} heading does not start with ${letter}: ${panel.heading}`);
  }
  for (const canvas of initial.canvases) {
    check(canvas.width > 0 && canvas.height > 0, `canvas ${canvas.id} has no size`);
  }
  const initialInkById = Object.fromEntries(inkInitial.map((item) => [item.id, item]));
  for (const id of ["manhattan", "qq", "genes", "heatmap", "lambdaScatter"]) {
    check(initialInkById[id] && initialInkById[id].ink > 50, `canvas ${id} was not drawn (ink=${initialInkById[id] ? initialInkById[id].ink : 0})`);
  }
  check(initialLayout.overflowX === 0, `desktop layout overflow ${initialLayout.overflowX}px`);

  const reachStart = Date.now();
  const reachability = await page.evaluate(async (families) => {
    const notice = document.getElementById("notice");
    const maskLabel = { plof: "LoF", protein: "Protein-altering" };
    const methodLabel = { burden: "Burden", skat: "SKAT" };
    const raf = () => new Promise((resolve) => requestAnimationFrame(resolve));
    const selected = () => document.querySelector("#analysisRows tr.sel");
    const previousSelected = selected();
    let previous = previousSelected ? Number(previousSelected.dataset.family) : -1;
    const results = [];
    for (const family of families) {
      const label = `${family.trait} · ${maskLabel[family.mask] || family.mask} · ${methodLabel[family.method] || family.method}`;
      const prefix = `${label} · ${Number(family.n).toLocaleString("en-US")} samples`;
      const expectedGene = family.lead == null ? "No gene selected" : String(family.lead);
      const start = performance.now();
      let error = null;
      let ok = false;
      try {
        const row = document.querySelector(`#analysisRows tr[data-family="${family.index}"]`);
        if (!row) throw new Error("analysis row missing");
        row.click();
        for (;;) {
          const current = selected();
          const details = document.getElementById("detailsGene").textContent.trim();
          const manMeta = document.getElementById("manMeta").textContent.trim();
          const controls = document.getElementById("traitSelect").value === family.trait
            && document.getElementById("maskSelect").value === family.mask
            && document.getElementById("testSelect").value === family.method;
          if (current && Number(current.dataset.family) === family.index
            && controls && notice.textContent.trim() === ""
            && details === expectedGene && manMeta.startsWith(prefix)) {
            ok = true;
            break;
          }
          if (performance.now() - start > 30000) throw new Error("family load timeout");
          await raf();
        }
        await raf();
        await raf();
      } catch (errorObject) {
        error = String(errorObject);
      }
      results.push({ index: family.index, label, loaded: family.index !== previous, ok, totalMs: Math.round((performance.now() - start) * 10) / 10, error });
      previous = family.index;
    }
    return results;
  }, initial.familiesOut);
  const reachElapsedMs = Date.now() - reachStart;

  const reachable = reachability.filter((item) => item.ok).length;
  for (const item of reachability.filter((entry) => !entry.ok)) {
    issues.push(`family ${item.index} (${item.label}) was not reachable: ${item.error}`);
  }
  check(reachable === EXPECTED_FAMILIES, `reachable families ${reachable}/${EXPECTED_FAMILIES}`);
  const reachTiming = stats(reachability.map((item) => item.totalMs));

  const target = initial.target;
  check(Boolean(target), "no burden lead window with a usable gene position was found");
  let targetRowMs = null;
  let qq = null;
  let jumpUi = null;
  let rUi = null;
  let r2Ui = null;
  let zoom1mb = null;
  let zoom100kb = null;
  let exportInfo = null;
  let targetPrefix = null;
  let targetLabel = null;
  let jumpMs = null;
  let rMs = null;
  let r2Ms = null;
  let zoom1Ms = null;
  let zoom100Ms = null;
  let narrow = null;
  let canvasNaNs = [];
  if (target) {
    targetLabel = labelOf(target);
    targetPrefix = familyPrefix(target);
    const targetExpectedGene = target.lead == null ? "No gene selected" : String(target.lead);
    const targetStart = Date.now();
    await page.evaluate((family) => {
      const row = document.querySelector(`#analysisRows tr[data-family="${family.index}"]`);
      if (!row) throw new Error("target analysis row missing");
      row.click();
    }, target);
    await page.waitForFunction((family) => {
      const row = document.querySelector("#analysisRows tr.sel");
      const details = document.getElementById("detailsGene").textContent.trim();
      const manMeta = document.getElementById("manMeta").textContent.trim();
      return row && Number(row.dataset.family) === family.index
        && document.getElementById("traitSelect").value === family.trait
        && document.getElementById("maskSelect").value === family.mask
        && document.getElementById("testSelect").value === family.method
        && document.getElementById("notice").textContent.trim() === ""
        && details === (family.lead == null ? "No gene selected" : String(family.lead))
        && manMeta.startsWith(family.prefix);
    }, { index: target.index, trait: target.trait, mask: target.mask, method: target.method, lead: target.lead, prefix: targetPrefix }, { timeout: o.timeoutMs });
    await frames(page);
    targetRowMs = Date.now() - targetStart;

    const targetQQ = await page.evaluate(() => ({
      before: document.getElementById("qqBefore").textContent.trim(),
      after: document.getElementById("qqAfter").textContent.trim(),
      note: document.getElementById("qqNote").textContent.trim(),
    }));
    const targetInk = await canvasInk(page);
    const qqInk = targetInk.find((item) => item.id === "qq");
    const lambdaInk = targetInk.find((item) => item.id === "lambdaScatter");
    qq = {
      ...targetQQ,
      expectedBefore: Number(target.lambdaBefore).toFixed(3),
      expectedAfter: Number(target.lambdaAfter).toFixed(3),
      qqInk: qqInk ? qqInk.ink : 0,
      lambdaInk: lambdaInk ? lambdaInk.ink : 0,
    };
    check(qq.before === qq.expectedBefore, `QQ lambda before is ${qq.before}, expected ${qq.expectedBefore}`);
    check(qq.after === qq.expectedAfter, `QQ lambda after is ${qq.after}, expected ${qq.expectedAfter}`);
    check(qq.note.startsWith(`${Number(target.n).toLocaleString("en-US")} samples`), `QQ note does not match the target sample count: ${qq.note}`);
    check(qq.qqInk > 50, `QQ canvas was not drawn (ink=${qq.qqInk})`);
    check(qq.lambdaInk > 50, `lambda calibration canvas was not drawn (ink=${qq.lambdaInk})`);

    const uiTimeout = Math.min(o.timeoutMs, 30000);
    await ensureKind(page, "kindR", uiTimeout);
    const jumpStart = Date.now();
    await page.evaluate(() => document.getElementById("jumpLead").click());
    await page.waitForFunction((family) => {
      const note = document.getElementById("heatNote").textContent.trim();
      const meta = document.getElementById("tileMeta").textContent.trim();
      const pressed = document.getElementById("zoom100kb").getAttribute("aria-pressed") === "true";
      const details = document.getElementById("detailsGene").textContent.trim();
      const center = document.getElementById("centerInput").value;
      const expectedMeta = family.positions >= 2 ? "Gene burden r" : "Missing";
      return note.startsWith("Embedded lite ")
        && note.includes(`[${family.start},${family.end}]`)
        && note.includes(`burden r, mask ${family.mask}, n ${family.n}`)
        && meta.includes(expectedMeta) && meta !== "Reading tiles"
        && pressed && details === (family.lead == null ? "No gene selected" : String(family.lead))
        && center === String(family.centerInput)
        && document.getElementById("chromSelect").value === family.chrom
        && document.getElementById("notice").textContent.trim() === "";
    }, { start: target.start, end: target.end, mask: target.mask, n: target.n, positions: target.positions,
      lead: target.lead, centerInput: target.centerInput, chrom: target.chrom }, { timeout: uiTimeout });
    await page.waitForTimeout(40);
    jumpMs = Date.now() - jumpStart;
    const jumpInk = await canvasInk(page);
    jumpUi = await page.evaluate(() => ({
      note: document.getElementById("heatNote").textContent.trim(),
      meta: document.getElementById("tileMeta").textContent.trim(),
      center: document.getElementById("centerInput").value,
      chrom: document.getElementById("chromSelect").value,
      zoom100kb: document.getElementById("zoom100kb").getAttribute("aria-pressed"),
      detailsGene: document.getElementById("detailsGene").textContent.trim(),
      kindRPressed: document.getElementById("kindR").getAttribute("aria-pressed"),
      notice: document.getElementById("notice").textContent.trim(),
      heatInk: 0,
    }));
    jumpUi.heatInk = (jumpInk.find((item) => item.id === "heatmap") || {}).ink || 0;
    check(jumpUi.note.startsWith("Embedded lite "), `lead jump note is not embedded lite: ${jumpUi.note}`);
    check(jumpUi.note.includes(`[${target.start},${target.end}]`), `lead jump note window mismatch: ${jumpUi.note}`);
    check(jumpUi.note.includes(`burden r, mask ${target.mask}, n ${target.n}`), `lead jump is not the target mask/n burden r: ${jumpUi.note}`);
    check(jumpUi.meta.includes(target.positions >= 2 ? "Gene burden r" : "Missing"), `lead jump metadata: ${jumpUi.meta}`);
    check(jumpUi.center === String(target.centerInput), `lead jump center is ${jumpUi.center}, expected ${target.centerInput}`);
    check(jumpUi.chrom === target.chrom, `lead jump chromosome is ${jumpUi.chrom}, expected ${target.chrom}`);
    check(jumpUi.zoom100kb === "true", "lead jump did not select 100 kb zoom");
    check(jumpUi.kindRPressed === "true", "lead jump did not keep Gene burden r active");
    check(jumpUi.detailsGene === (target.lead == null ? "No gene selected" : String(target.lead)),
      `lead jump selected ${jumpUi.detailsGene}, expected ${target.lead}`);
    check(jumpUi.notice === "", `lead jump left a notice: ${jumpUi.notice}`);
    check(jumpUi.heatInk > 50, `lead burden heatmap was not drawn (ink=${jumpUi.heatInk})`);

    const r2Start = Date.now();
    await page.evaluate(() => document.getElementById("kindR2").click());
    await page.waitForFunction((family) => {
      const note = document.getElementById("heatNote").textContent.trim();
      const meta = document.getElementById("tileMeta").textContent.trim();
      return note.includes("burden r2, mask " + family.mask + ", n " + family.n)
        && meta.includes(family.positions >= 2 ? "Gene burden r²" : "Missing")
        && document.getElementById("kindR2").getAttribute("aria-pressed") === "true"
        && document.getElementById("centerInput").value === String(family.centerInput)
        && document.getElementById("notice").textContent.trim() === "";
    }, { mask: target.mask, n: target.n, positions: target.positions, centerInput: target.centerInput }, { timeout: uiTimeout });
    await page.waitForTimeout(40);
    r2Ms = Date.now() - r2Start;
    const r2Ink = await canvasInk(page);
    r2Ui = await page.evaluate(() => ({
      note: document.getElementById("heatNote").textContent.trim(),
      meta: document.getElementById("tileMeta").textContent.trim(),
      center: document.getElementById("centerInput").value,
      chrom: document.getElementById("chromSelect").value,
      zoom100kb: document.getElementById("zoom100kb").getAttribute("aria-pressed"),
      kindR2Pressed: document.getElementById("kindR2").getAttribute("aria-pressed"),
      detailsGene: document.getElementById("detailsGene").textContent.trim(),
      notice: document.getElementById("notice").textContent.trim(),
      heatInk: 0,
    }));
    r2Ui.heatInk = (r2Ink.find((item) => item.id === "heatmap") || {}).ink || 0;
    check(r2Ui.note.includes(`burden r2, mask ${target.mask}, n ${target.n}`), `r2 note mismatch: ${r2Ui.note}`);
    check(r2Ui.meta.includes(target.positions >= 2 ? "Gene burden r²" : "Missing"), `r2 metadata: ${r2Ui.meta}`);
    check(r2Ui.kindR2Pressed === "true", "r2 did not become the active matrix kind");
    check(r2Ui.center === String(target.centerInput), `r2 center is ${r2Ui.center}`);
    check(r2Ui.chrom === target.chrom, `r2 chromosome is ${r2Ui.chrom}`);
    check(r2Ui.zoom100kb === "true", "r2 did not keep the 100 kb zoom");
    check(r2Ui.detailsGene === (target.lead == null ? "No gene selected" : String(target.lead)), `r2 gene is ${r2Ui.detailsGene}`);
    check(r2Ui.notice === "", `r2 left a notice: ${r2Ui.notice}`);
    check(r2Ui.heatInk > 50, `r2 burden heatmap was not drawn (ink=${r2Ui.heatInk})`);

    const rStart = Date.now();
    await page.evaluate(() => document.getElementById("kindR").click());
    await page.waitForFunction((family) => {
      const note = document.getElementById("heatNote").textContent.trim();
      const meta = document.getElementById("tileMeta").textContent.trim();
      return note.includes("burden r, mask " + family.mask + ", n " + family.n)
        && meta.includes(family.positions >= 2 ? "Gene burden r" : "Missing")
        && document.getElementById("kindR").getAttribute("aria-pressed") === "true";
    }, { mask: target.mask, n: target.n, positions: target.positions }, { timeout: uiTimeout });
    await page.waitForTimeout(40);
    rMs = Date.now() - rStart;
    rUi = await page.evaluate(() => ({
      note: document.getElementById("heatNote").textContent.trim(),
      meta: document.getElementById("tileMeta").textContent.trim(),
      kindRPressed: document.getElementById("kindR").getAttribute("aria-pressed"),
      notice: document.getElementById("notice").textContent.trim(),
    }));
    check(rUi.note.includes(`burden r, mask ${target.mask}, n ${target.n}`), `r note mismatch: ${rUi.note}`);
    check(rUi.meta.includes(target.positions >= 2 ? "Gene burden r" : "Missing"), `r metadata: ${rUi.meta}`);
    check(rUi.kindRPressed === "true", "r did not become the active matrix kind");

    await page.evaluate(() => document.getElementById("kindR2").click());
    await page.waitForFunction((family) => document.getElementById("kindR2").getAttribute("aria-pressed") === "true"
      && document.getElementById("heatNote").textContent.includes("burden r2, mask " + family.mask + ", n " + family.n),
    { mask: target.mask, n: target.n }, { timeout: uiTimeout });
    await page.waitForTimeout(40);

    const zoom1Start = Date.now();
    await page.evaluate(() => document.getElementById("zoom1mb").click());
    await page.waitForFunction((family) => {
      const meta = document.getElementById("tileMeta").textContent.trim();
      return document.getElementById("zoom1mb").getAttribute("aria-pressed") === "true"
        && document.getElementById("centerInput").value === String(family.centerInput)
        && document.getElementById("chromSelect").value === family.chrom
        && document.getElementById("detailsGene").textContent.trim() === (family.lead == null ? "No gene selected" : String(family.lead))
        && meta !== "Reading tiles";
    }, { centerInput: target.centerInput, chrom: target.chrom, lead: target.lead }, { timeout: uiTimeout });
    await page.waitForTimeout(40);
    zoom1Ms = Date.now() - zoom1Start;
    zoom1mb = await page.evaluate(() => ({
      note: document.getElementById("heatNote").textContent.trim(),
      meta: document.getElementById("tileMeta").textContent.trim(),
      center: document.getElementById("centerInput").value,
      chrom: document.getElementById("chromSelect").value,
      zoom1mb: document.getElementById("zoom1mb").getAttribute("aria-pressed"),
      kindR2: document.getElementById("kindR2").getAttribute("aria-pressed"),
      notice: document.getElementById("notice").textContent.trim(),
    }));
    check(zoom1mb.zoom1mb === "true", "zoom1mb did not become active");
    check(zoom1mb.center === String(target.centerInput), `zoom1mb center is ${zoom1mb.center}`);
    check(zoom1mb.chrom === target.chrom, `zoom1mb chromosome is ${zoom1mb.chrom}`);
    check(zoom1mb.kindR2 === "true", "zoom1mb did not keep Gene burden r2 active");
    check(zoom1mb.note !== jumpUi.note, "zoom1mb did not change the displayed burden window");
    screenshots.push(await shot(page, path.join(o.out, "no_ld_lead_bc_r2_zoom1mb_1600x1000.png"), false));

    const zoom100Start = Date.now();
    await page.evaluate(() => document.getElementById("zoom100kb").click());
    await page.waitForFunction((family) => {
      const note = document.getElementById("heatNote").textContent.trim();
      const meta = document.getElementById("tileMeta").textContent.trim();
      return document.getElementById("zoom100kb").getAttribute("aria-pressed") === "true"
        && note.includes(`[${family.start},${family.end}]`)
        && note.includes("burden r2, mask " + family.mask + ", n " + family.n)
        && meta.includes(family.positions >= 2 ? "Gene burden r²" : "Missing")
        && document.getElementById("centerInput").value === String(family.centerInput)
        && document.getElementById("notice").textContent.trim() === "";
    }, { start: target.start, end: target.end, mask: target.mask, n: target.n, positions: target.positions, centerInput: target.centerInput }, { timeout: uiTimeout });
    await page.waitForTimeout(40);
    zoom100Ms = Date.now() - zoom100Start;
    zoom100kb = await page.evaluate(() => ({
      note: document.getElementById("heatNote").textContent.trim(),
      meta: document.getElementById("tileMeta").textContent.trim(),
      center: document.getElementById("centerInput").value,
      chrom: document.getElementById("chromSelect").value,
      zoom100kb: document.getElementById("zoom100kb").getAttribute("aria-pressed"),
      kindR2: document.getElementById("kindR2").getAttribute("aria-pressed"),
      notice: document.getElementById("notice").textContent.trim(),
    }));
    check(zoom100kb.zoom100kb === "true", "zoom100kb did not become active");
    check(zoom100kb.note === r2Ui.note, "zoom100kb did not return to the lead burden r2 window");
    check(zoom100kb.center === String(target.centerInput), `zoom100kb center is ${zoom100kb.center}`);
    check(zoom100kb.chrom === target.chrom, `zoom100kb chromosome is ${zoom100kb.chrom}`);
    check(zoom100kb.kindR2 === "true", "zoom100kb did not keep Gene burden r2 active");

    screenshots.push(await shot(page, path.join(o.out, "no_ld_lead_bc_r2_100kb_desktop_1600x1000.png"), false));
    screenshots.push(await shot(page, path.join(o.out, "no_ld_lead_bc_r2_100kb_desktop_1600x1000_fullpage.png"), true));

    const exportStart = Date.now();
    const downloadPromise = page.waitForEvent("download", { timeout: 15000 });
    try {
      await page.evaluate(() => document.getElementById("exportButton").click());
      await page.waitForTimeout(250);
      const earlyNotice = await page.evaluate(() => document.getElementById("notice").textContent.trim());
      if (/Figure export|Unable to/.test(earlyNotice)) {
        downloadPromise.catch(() => {});
        throw new Error(earlyNotice);
      }
      const download = await downloadPromise;
      const exportFile = path.join(o.out, "no_ld_export_figure.png");
      await download.saveAs(exportFile);
      const exportMs = Date.now() - exportStart;
      exportInfo = {
        suggestedFilename: download.suggestedFilename(), file: pngInfo(exportFile), elapsedMs: exportMs,
        notice: await page.evaluate(() => document.getElementById("notice").textContent.trim()),
      };
      check(download.suggestedFilename() === "wap_atlas_figure.png", `export filename: ${download.suggestedFilename()}`);
      check(exportInfo.file.bytes > 20000, `exported PNG is too small: ${exportInfo.file.bytes} bytes`);
      check(exportInfo.file.width === 1800, `exported PNG width is ${exportInfo.file.width}, expected 1800`);
      check(exportInfo.notice === "", `export left a notice: ${exportInfo.notice}`);
    } catch (error) {
      downloadPromise.catch(() => {});
      issues.push(`figure export failed: ${String(error)}`);
      exportInfo = { error: String(error), elapsedMs: Date.now() - exportStart };
    }

    narrow = await (async () => {
      await page.setViewportSize({ width: 480, height: 900 });
      await page.waitForTimeout(250);
      await frames(page);
      const result = await layout(page);
      screenshots.push(await shot(page, path.join(o.out, "no_ld_lead_bc_r2_100kb_narrow_480x900.png"), false));
      screenshots.push(await shot(page, path.join(o.out, "no_ld_lead_bc_r2_100kb_narrow_480x900_fullpage.png"), true));
      await page.setViewportSize({ width: 1600, height: 1000 });
      await page.waitForTimeout(200);
      await frames(page);
      return result;
    })();
    check(narrow.overflowX === 0, `narrow layout overflow ${narrow.overflowX}px`);

  }

  canvasNaNs = await page.evaluate(() => window.__qaCanvasNaNs || []);
  check(canvasNaNs.length === 0, `canvas NaN labels: ${JSON.stringify(canvasNaNs.slice(0, 5))}`);
  const timings = {
    pageLoadMs,
    reachability: { totalMs: reachElapsedMs, rows: reachTiming },
    targetRowMs,
    jumpMs,
    rMs,
    r2Ms,
    zoom1mbMs: zoom1Ms,
    zoom100kbMs: zoom100Ms,
    exportMs: exportInfo ? exportInfo.elapsedMs : null,
  };
  const pass = issues.length === 0 && pageErrors.length === 0 && blocked.length === 0;
  const report = {
    generatedAt: new Date().toISOString(),
    mode: "no_ld",
    page: fileInfo(o.page),
    browser: browser.version(),
    viewport: { width: 1600, height: 1000 },
    pageLoadMs,
    data: {
      version: initial.version, families: initial.families, chroms: initial.chroms,
      rows: initial.rows, rowUnique: initial.rowUnique, leadsValid: initial.leadsValid,
      ldWindows: initial.ldWindows, burdenWindows: initial.burdenWindows,
      densityEntries: initial.densityEntries, leadBurdenCoverage: initial.leadBurdenCoverage,
      positionCounts: initial.positionCounts,
    },
    noLd: initial.noLd,
    panels: initial.panels,
    canvases: initial.canvases,
    initialInk: inkInitial,
    initialLayout,
    initialQQ: initial.initialQQ,
    target,
    targetLabel,
    reachability: {
      attempted: reachability.length, passed: reachable, failed: reachability.length - reachable,
      rows: reachability, timings: reachTiming,
    },
    targetRowMs,
    qq,
    targetUi: {
      jump: jumpUi, r: rUi, r2: r2Ui, zoom1mb, zoom100kb,
    },
    narrowLayout: narrow,
    export: exportInfo,
    screenshots,
    timings,
    canvasNaNs,
    issues,
    pageErrors, blockedRequests: blocked,
    pass,
    note: "Browser-only check. It intentionally does not attach local LD data or run the full LD release test. The all-84 reachability loop selects every analysis-table row and requires its lead gene, sample count, controls, and empty notice; it does not require an LD window.",
  };
  await context.close();
  return report;
}

(async () => {
  const o = parseArgs(process.argv.slice(2));
  if (fs.existsSync(o.out) && fs.readdirSync(o.out).length) throw new Error(`output directory is not empty: ${o.out}`);
  if (!fs.existsSync(o.out)) fs.mkdirSync(o.out, { recursive: true });
  const { chromium } = require(o.playwrightCore);
  const browser = await chromium.launch({
    executablePath: o.chromium, headless: true,
    args: ["--no-sandbox", "--disable-dev-shm-usage", "--disable-background-networking"],
  });
  const pageErrors = [];
  const blocked = [];
  let report;
  try {
    report = await run(o, browser, pageErrors, blocked);
  } catch (error) {
    report = {
      generatedAt: new Date().toISOString(), mode: "no_ld", pass: false,
      error: String(error && error.stack ? error.stack : error), issues: [String(error)],
      pageErrors: [...pageErrors], blockedRequests: [...blocked],
      page: {}

    };
    try { report.page = fileInfo(o.page); } catch (errorObject) { report.page = { error: String(errorObject) }; }
  } finally {
    await browser.close();
  }
  const reportPath = path.join(o.out, "no_ld_report.json");
  fs.writeFileSync(reportPath, JSON.stringify(report, null, 2) + "\n", { flag: "wx" });
  console.log(JSON.stringify({
    report: reportPath, mode: report.mode, pass: report.pass,
    page: report.page, browser: report.browser, pageLoadMs: report.pageLoadMs,
    data: report.data, noLd: report.noLd,
    reachability: report.reachability && {
      attempted: report.reachability.attempted, passed: report.reachability.passed,
      failed: report.reachability.failed, timings: report.reachability.timings,
    },
    target: report.target, targetRowMs: report.targetRowMs,
    qq: report.qq, targetUi: report.targetUi, export: report.export,
    screenshots: (report.screenshots || []).map((item) => ({
      name: item.name, width: item.png.width, height: item.png.height, bytes: item.png.bytes,
    })),
    timings: report.timings, issues: report.issues,
    pageErrors: report.pageErrors, blockedRequests: report.blockedRequests,
  }, null, 2));
  if (!report.pass) process.exitCode = 1;
})().catch((error) => {
  console.error(error && error.stack ? error.stack : error);
  process.exit(1);
});
