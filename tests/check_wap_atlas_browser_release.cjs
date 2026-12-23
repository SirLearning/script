#!/usr/bin/env node
"use strict";

/*
 * Final-release focused checks for the WAP Atlas browser editions.
 *
 * --mode leads --page <final lite or full page>
 *   Opens the page with no local data and checks every one of the 84 family
 *   leads in the embedded lite payload: the Lead-gene jump, the embedded LD
 *   window (100 kb all-position), and the matching mask/N burden r and r2
 *   windows.  Empty-pair windows are accepted as embedded windows; zero
 *   pair values and missing pair values are counted separately.  Per-lead
 *   UI timings are recorded.
 *
 * --mode local --full <final full page> --data-dir <full/data>
 *   Selects full/data through the browser directory input (FileList; no raw
 *   tile bytes are read in Node), checks the published file inventory by
 *   browser filename, then exercises representative 10 Mb, 1 Mb and 100 kb
 *   local LD views on different chromosomes, an off-lead 100 kb gene view,
 *   and local burden r/r2 at a lead with the matching mask/N.  Load, attach
 *   and per-view timings are recorded.
 *
 * This test only uses WapData/WapTiles and the page DOM.  It never modifies
 * the template, tile reader, or data files.
 */

const crypto = require("crypto");
const fs = require("fs");
const path = require("path");
const { pathToFileURL } = require("url");

const DEFAULT_CHROMIUM = "/data/home/tusr1/.local/opt/codebuddy-cli/tmp/chromium";
const DEFAULT_PLAYWRIGHT_CORE = "/data/home/tusr1/.local/opt/codebuddy-cli/web/node_modules/playwright-core";
const EXPECTED_FAMILIES = 84;
const EXPECTED_FULL_FILES = { ld: 105, density: 21, burdenBc: 126, burdenGenes: 126 };

function parseArgs(argv) {
  const o = { timeoutMs: 60000 };
  for (let i = 0; i < argv.length; i += 1) {
    const key = argv[i];
    const value = argv[i + 1];
    if (key === "--mode") { o.mode = value; i += 1; }
    else if (key === "--page") { o.page = value; i += 1; }
    else if (key === "--full") { o.full = value; i += 1; }
    else if (key === "--data-dir") { o.dataDir = value; i += 1; }
    else if (key === "--out") { o.out = value; i += 1; }
    else if (key === "--timeout-ms") { o.timeoutMs = Number(value); i += 1; }
    else if (key === "--chromium") { o.chromium = value; i += 1; }
    else if (key === "--playwright-core") { o.playwrightCore = value; i += 1; }
    else throw new Error(`unknown argument: ${key}`);
  }
  if (!o.mode || !["leads", "local"].includes(o.mode)) {
    throw new Error("--mode is required and must be leads or local");
  }
  if (!o.out) throw new Error("--out is required");
  if (!Number.isFinite(o.timeoutMs) || o.timeoutMs < 1000) throw new Error("--timeout-ms must be >= 1000");
  if (o.mode === "leads" && !o.page) throw new Error("--mode leads requires --page");
  if (o.mode === "local" && (!o.full || !o.dataDir)) {
    throw new Error("--mode local requires --full and --data-dir");
  }
  o.chromium = o.chromium || DEFAULT_CHROMIUM;
  o.playwrightCore = o.playwrightCore || DEFAULT_PLAYWRIGHT_CORE;
  return o;
}

const sha = (bytes) => crypto.createHash("sha256").update(bytes).digest("hex");
function fileInfo(file) {
  const bytes = fs.readFileSync(file);
  return { path: path.resolve(file), bytes: bytes.length, sha256: sha(bytes) };
}
function pngInfo(file) {
  const bytes = fs.readFileSync(file);
  return {
    path: file, bytes: bytes.length, sha256: sha(bytes),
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
function clamp(value, low, high) {
  return Math.min(Math.max(value, low), high);
}
function centeredWindow(length, span, center) {
  const width = Math.min(Math.max(1, Number(span) || 100000), length);
  const anchor = clamp(Number.isFinite(Number(center)) ? Number(center) : length / 2, 1, length);
  let start = anchor - width / 2;
  start = clamp(start, 1, Math.max(1, length - width));
  let end = Math.min(length, start + width);
  if (end - start < width) start = Math.max(1, end - width);
  let from = clamp(Number(start) || 1, 1, Math.max(1, length - 1));
  let to = clamp(Number(end) || from + 1, from + 1, length);
  if (to <= from) to = Math.min(length, from + 1);
  return {
    start: from, end: to, center: (from + to) / 2,
    centerInput: Math.round((from + to) / 2),
  };
}
function queryInterval(view, length) {
  const span = Number(view.end) - Number(view.start);
  const start = clamp(Math.floor(view.start), 1, length);
  if (Number.isFinite(span) && span >= 1 && Math.abs(span - Math.round(span)) < 1e-9) {
    return { start, end: clamp(start + Math.round(span), start, length) };
  }
  return { start, end: clamp(Math.ceil(view.end), start, length) };
}

function pageInitHelpers() {
  window.__qaRelease = {
    summarizeTileResult(result) {
      const positions = result && result.positions ? Array.from(result.positions).map(Number) : [];
      const n = positions.length;
      const values = result && result.values;
      const note = String((result && result.note) || "");
      let finitePairs = 0;
      let zeroPairs = 0;
      let missingPairs = 0;
      if (values && typeof values.length === "number" && n >= 2) {
        for (let i = 0; i < n; i += 1) {
          for (let j = i + 1; j < n; j += 1) {
            const value = values[i * n + j];
            if (Number.isFinite(value)) {
              finitePairs += 1;
              if (value === 0) zeroPairs += 1;
            } else {
              missingPairs += 1;
            }
          }
        }
      }
      const pairSlots = n * (n - 1) / 2;
      return {
        positions: n,
        valuesLength: values && typeof values.length === "number" ? values.length : null,
        hasSquareMatrix: Boolean(values && typeof values.length === "number" && values.length >= n * n),
        pairSlots,
        finitePairs,
        zeroPairs,
        nonzeroPairs: finitePairs - zeroPairs,
        missingPairs,
        emptyPair: n < 2 || finitePairs === 0,
        noPositions: n === 0,
        onePosition: n === 1,
        note,
        resolution: Number((result && result.resolution) || 0),
        preview: /1 kb preview/.test(note),
      };
    },
  };
}

function describeError(error) {
  return error && error.stack ? String(error.stack).split("\n").slice(0, 6).join(" | ") : String(error);
}

async function setupPage(browser, pageErrors, blocked, viewport) {
  const context = await browser.newContext({ viewport: viewport || { width: 1600, height: 1000 }, deviceScaleFactor: 1 });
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
  page.setDefaultTimeout(120000);
  page.setDefaultNavigationTimeout(120000);
  page.on("pageerror", (error) => pageErrors.push(String(error)));
  await page.addInitScript(pageInitHelpers);
  return { context, page };
}

async function waitReady(page) {
  await page.waitForFunction(() => Boolean(window.WapData && window.WapTiles)
    && document.querySelectorAll("#analysisRows tr").length === 84
    && document.getElementById("notice").textContent.trim() === "");
}

async function runLeads(o, browser, pageErrors, blocked) {
  const { context, page } = await setupPage(browser, pageErrors, blocked);
  const started = Date.now();
  await page.goto(pathToFileURL(o.page).href, { waitUntil: "load" });
  await waitReady(page);
  const loadMs = Date.now() - started;

  const pre = await page.evaluate(async () => {
    const data = await WapData.load();
    const lite = data.lite || null;
    const rawFamilies = Array.isArray(data.families) ? data.families : [];
    const chroms = Array.isArray(data.chroms) ? data.chroms.map((item) => ({
      chrom: String(item.chrom), length: Number(item.length),
    })) : [];
    const chromLength = new Map(chroms.map((item) => [item.chrom, item.length]));
    const geneIds = new Set();
    if (data.genes && typeof data.genes === "object") {
      for (const rows of Object.values(data.genes)) {
        for (const row of rows || []) geneIds.add(String(row[0]));
      }
    }

    function windowNumber(window, key) {
      return Number(window && window[key]);
    }
    function findLeadJump(family) {
      const info = lite && lite.chromosomes ? lite.chromosomes[family.leadChrom] : null;
      if (!info) return null;
      const windows = [];
      for (const window of info.ld || []) windows.push(window);
      const burden = info.burden && info.burden[family.mask];
      const list = burden && burden[String(family.n)];
      if (Array.isArray(list)) for (const window of list) windows.push(window);
      const covering = windows.filter((window) => {
        const start = windowNumber(window, "start");
        const end = windowNumber(window, "end");
        return Number.isFinite(start) && Number.isFinite(end)
          && start <= family.leadPosition && end >= family.leadPosition
          && Math.abs((end - start) - 100000) <= 1;
      });
      covering.sort((a, b) => ((windowNumber(b, "end") - windowNumber(b, "start"))
        - (windowNumber(a, "end") - windowNumber(a, "start"))) || windowNumber(a, "start") - windowNumber(b, "start"));
      return covering[0] || null;
    }
    function bestCovering(windows, start, end) {
      const covering = (windows || []).filter((window) =>
        windowNumber(window, "start") <= start && windowNumber(window, "end") >= end);
      if (!covering.length) return null;
      covering.sort((a, b) => {
        const preview = (a.preview ? 1 : 0) - (b.preview ? 1 : 0);
        if (preview) return preview;
        const resolution = (Number(a.resolution) || 0) - (Number(b.resolution) || 0);
        if (resolution) return resolution;
        return windowNumber(a, "start") - windowNumber(b, "start");
      });
      return covering[0];
    }
    function windowMeta(window) {
      if (!window) return null;
      return {
        start: windowNumber(window, "start"), end: windowNumber(window, "end"),
        resolution: Number(window.resolution) || 0, preview: Boolean(window.preview),
        binned: Boolean(window.binned),
      };
    }
    async function querySafe(request) {
      try {
        const result = await WapTiles.query(request);
        return window.__qaRelease.summarizeTileResult(result);
      } catch (error) {
        return {
          ok: false, error: String(error), positions: 0, pairSlots: 0, finitePairs: 0,
          zeroPairs: 0, missingPairs: 0, emptyPair: true, noPositions: true, onePosition: false,
          note: "", resolution: 0, preview: false,
        };
      }
    }

    const records = [];
    for (let index = 0; index < rawFamilies.length; index += 1) {
      const raw = rawFamilies[index] || {};
      const family = {
        index,
        trait: String(raw.trait || ""), mask: String(raw.mask || ""), method: String(raw.method || ""),
        n: Number(raw.n), lead: raw.lead == null ? null : String(raw.lead),
        leadChrom: String(raw.leadChrom || ""),
        leadPosition: Number(raw.leadPosition),
      };
      const problems = [];
      if (!family.trait) problems.push("missing trait");
      if (!family.mask) problems.push("missing mask");
      if (!family.method) problems.push("missing method");
      if (!Number.isFinite(family.n) || family.n <= 0) problems.push("missing valid n");
      if (!family.lead) problems.push("missing lead gene id");
      if (!family.leadChrom) problems.push("missing lead chromosome");
      if (!Number.isFinite(family.leadPosition)) problems.push("missing lead position");
      if (family.lead && !geneIds.has(family.lead)) problems.push("lead gene is absent from the gene dictionary");
      const length = chromLength.get(family.leadChrom);
      if (!Number.isFinite(length)) problems.push("lead chromosome has no length");
      const info = lite && lite.chromosomes ? lite.chromosomes[family.leadChrom] : null;
      if (!lite) problems.push("data has no embedded lite payload");
      if (lite && !info) problems.push("embedded lite payload has no chromosome for lead");

      let jump = null;
      let ldWindow = null;
      let burdenWindow = null;
      let ld = null;
      let burdenR = null;
      let burdenR2 = null;
      if (Number.isFinite(family.leadPosition) && family.leadChrom && family.mask && Number.isFinite(family.n)) {
        jump = findLeadJump(family);
        if (!jump) {
          problems.push("no 100 kb lite window covers the lead");
        } else {
          const jumpStart = windowNumber(jump, "start");
          const jumpEnd = windowNumber(jump, "end");
          ldWindow = bestCovering(info.ld || [], jumpStart, jumpEnd);
          const burdenWindows = info.burden && info.burden[family.mask]
            && info.burden[family.mask][String(family.n)];
          burdenWindow = bestCovering(Array.isArray(burdenWindows) ? burdenWindows : [], jumpStart, jumpEnd);
          if (!ldWindow) {
            problems.push("no embedded LD window covers the lead jump");
          } else if (Math.abs((windowNumber(ldWindow, "end") - windowNumber(ldWindow, "start")) - 100000) > 1) {
            problems.push("embedded LD lead window is not 100 kb wide");
          } else if (Boolean(ldWindow.preview) && Number(ldWindow.resolution || 0) !== 1000) {
            problems.push("embedded LD lead window is a preview without 1 kb resolution");
          } else if (!ldWindow.preview && Number(ldWindow.resolution || 0) !== 0) {
            problems.push("embedded LD lead window is not all-position or a 1 kb preview");
          }
          if (!burdenWindow) {
            problems.push(`no embedded burden window for mask=${family.mask} n=${family.n}`);
          } else if (Math.abs((windowNumber(burdenWindow, "end") - windowNumber(burdenWindow, "start")) - 100000) > 1) {
            problems.push(`embedded burden window for mask=${family.mask} n=${family.n} is not 100 kb wide`);
          }
          ld = await querySafe({
            chrom: family.leadChrom, start: jumpStart, end: jumpEnd, kind: "ld",
            lite: data.lite, width: 4096,
          });
          burdenR = await querySafe({
            chrom: family.leadChrom, start: jumpStart, end: jumpEnd, kind: "r",
            mask: family.mask, n: family.n, lite: data.lite, width: 4096,
          });
          burdenR2 = await querySafe({
            chrom: family.leadChrom, start: jumpStart, end: jumpEnd, kind: "r2",
            mask: family.mask, n: family.n, lite: data.lite, width: 4096,
          });
          for (const [label, summary, kind] of [["LD", ld, "ld"], ["burden r", burdenR, "r"], ["burden r2", burdenR2, "r2"]]) {
            if (!summary) continue;
            const source = summary.note.startsWith("Embedded lite ");
            const windowMatch = summary.note.includes(`[${jumpStart},${jumpEnd}]`);
            if (!source) problems.push(`${label} query did not use an embedded lite window`);
            if (!windowMatch) problems.push(`${label} query window does not match the lead jump window`);
            if (kind === "ld") {
              if (summary.positions > 0) {
                if (summary.preview && !summary.note.includes("1 kb preview")) {
                  problems.push("LD query note does not identify the 1 kb preview");
                }
                if (!summary.preview && summary.note.includes("1 kb preview")) {
                  problems.push("LD query note says preview without a preview window");
                }
              }
            } else if (summary.positions > 0
              && !summary.note.includes(`burden ${kind}, mask ${family.mask}, n ${family.n}`)) {
              problems.push(`${label} query note does not match mask=${family.mask} n=${family.n}`);
            }
          }
        }
      }
      records.push({
        ...family,
        jump: jump ? { start: windowNumber(jump, "start"), end: windowNumber(jump, "end") } : null,
        ldWindow: windowMeta(ldWindow), burdenWindow: windowMeta(burdenWindow),
        ld, burdenR, burdenR2, problems, precheckOk: problems.length === 0,
      });
    }
    const counts = {
      families: records.length,
      leads: records.filter((record) => record.lead && record.leadChrom && Number.isFinite(record.leadPosition)).length,
      ldPreviewFamilies: records.filter((record) => record.ld && record.ld.preview).length,
      precheckOk: records.filter((record) => record.precheckOk).length,
      precheckFailed: records.filter((record) => !record.precheckOk).length,
    };
    const aggregate = (list, pick) => {
      const items = list.map(pick).filter(Boolean);
      return {
        queries: items.length,
        source: items.filter((item) => item.note.startsWith("Embedded lite ")).length,
        emptyPair: items.filter((item) => item.emptyPair).length,
        noPositions: items.filter((item) => item.noPositions).length,
        onePosition: items.filter((item) => item.onePosition).length,
        withZero: items.filter((item) => item.zeroPairs > 0).length,
        withMissing: items.filter((item) => item.missingPairs > 0).length,
        zeroPairs: items.reduce((sum, item) => sum + item.zeroPairs, 0),
        missingPairs: items.reduce((sum, item) => sum + item.missingPairs, 0),
        preview: items.filter((item) => item.preview).length,
        maxPositions: items.reduce((maximum, item) => Math.max(maximum, item.positions), 0),
      };
    };
    let liteLd = 0;
    let liteBurden = 0;
    if (lite && lite.chromosomes) {
      for (const node of Object.values(lite.chromosomes)) {
        liteLd += (node.ld || []).length;
        if (node.burden && typeof node.burden === "object") {
          for (const byN of Object.values(node.burden)) {
            for (const windows of Object.values(byN || {})) liteBurden += (windows || []).length;
          }
        }
      }
    }
    return {
      version: data.version, families: records, counts, litePresent: Boolean(lite),
      liteChromosomes: lite && lite.chromosomes ? Object.keys(lite.chromosomes).length : 0,
      liteLdWindows: liteLd, liteBurdenWindows: liteBurden,
      zeroMissing: {
        ld: aggregate(records, (record) => record.ld),
        burdenR: aggregate(records, (record) => record.burdenR),
        burdenR2: aggregate(records, (record) => record.burdenR2),
      },
    };
  });

  const pageState = await page.evaluate(() => {
    const button = document.getElementById("kindLd");
    const canvas = document.getElementById("heatmap");
    return {
      edition: (document.getElementById("edition") || {}).textContent || "",
      title: document.title,
      kindLdEnabled: Boolean(button && !button.disabled && !button.hidden),
      kindLdPressed: Boolean(button && button.getAttribute("aria-pressed") === "true"),
      canvas: canvas ? { width: canvas.width, height: canvas.height } : null,
    };
  });

  const failures = [];
  for (const record of pre.families.filter((item) => !item.precheckOk)) {
    failures.push({ index: record.index, stage: "precheck", problems: record.problems });
  }
  if (pre.families.length !== EXPECTED_FAMILIES) {
    failures.push({ stage: "precheck", problems: [`expected ${EXPECTED_FAMILIES} families; got ${pre.families.length}`] });
  }
  if (!pageState.kindLdEnabled) {
    failures.push({ stage: "precheck", problems: ["Common LD kind is unavailable"] });
  }

  const ui = { attempted: 0, passed: 0, failed: 0, skipped: 0, families: [], timings: [] };
  const uiTimeout = Math.min(o.timeoutMs, 30000);
  const runnable = pageState.kindLdEnabled ? pre.families.filter((record) => record.precheckOk) : [];
  ui.skipped = pre.families.length - runnable.length;

  async function waitFamilySelected(record) {
    await page.waitForFunction((a) => {
      const selected = document.querySelector("#analysisRows tr.sel");
      if (!selected || selected.getAttribute("data-family") !== String(a.index)) return false;
      if (document.getElementById("traitSelect").value !== a.trait) return false;
      if (document.getElementById("maskSelect").value !== a.mask) return false;
      if (document.getElementById("testSelect").value !== a.method) return false;
      if (document.getElementById("detailsGene").textContent.trim() !== a.lead) return false;
      if (document.getElementById("notice").textContent.trim() !== "") return false;
      return true;
    }, { index: record.index, trait: record.trait, mask: record.mask, method: record.method, lead: record.lead },
    { timeout: uiTimeout });
  }

  async function ensureKind(kindId) {
    const pressed = await page.evaluate((id) => document.getElementById(id).getAttribute("aria-pressed") === "true", kindId);
    if (!pressed) await page.evaluate((id) => document.getElementById(id).click(), kindId);
    await page.waitForFunction((id) => document.getElementById(id).getAttribute("aria-pressed") === "true",
      kindId, { timeout: uiTimeout });
  }

  async function waitKindResult(record, kind, summary, jump) {
    const kindId = kind === "ld" ? "kindLd" : kind === "r" ? "kindR" : "kindR2";
    await page.waitForFunction((a) => {
      const note = document.getElementById("heatNote").textContent.trim();
      const meta = document.getElementById("tileMeta").textContent.trim();
      if (!note.startsWith("Embedded lite ") || !note.includes(`[${a.start},${a.end}]`)) return false;
      if (document.getElementById(a.kindId).getAttribute("aria-pressed") !== "true") return false;
      if (meta === "Reading tiles") return false;
      if (document.getElementById("detailsGene").textContent.trim() !== a.lead) return false;
      if (a.kind === "ld") {
        if (a.positions === 0) {
          if (!note.includes("has no LD positions")) return false;
        } else if (!note.includes("LD r2")
          || (a.preview && !note.includes("1 kb preview"))
          || (!a.preview && note.includes("1 kb preview"))) {
          return false;
        }
      } else if (a.positions === 0) {
        if (!note.includes("has no burden genes")) return false;
      } else if (!note.includes(`burden ${a.kind}, mask ${a.mask}, n ${a.n}`)) {
        return false;
      }
      return true;
    }, {
      kind: kind, kindId: kindId, start: jump.start, end: jump.end, lead: record.lead,
      positions: summary.positions, preview: Boolean(summary.preview), mask: record.mask, n: record.n,
    }, { timeout: uiTimeout });
  }

  async function readUi() {
    return await page.evaluate(() => {
      const canvas = document.getElementById("heatmap");
      return {
        selected: document.querySelector("#analysisRows tr.sel") ? document.querySelector("#analysisRows tr.sel").getAttribute("data-family") : null,
        trait: document.getElementById("traitSelect").value,
        mask: document.getElementById("maskSelect").value,
        method: document.getElementById("testSelect").value,
        kindLd: document.getElementById("kindLd").getAttribute("aria-pressed"),
        kindR: document.getElementById("kindR").getAttribute("aria-pressed"),
        kindR2: document.getElementById("kindR2").getAttribute("aria-pressed"),
        zoom100kb: document.getElementById("zoom100kb").getAttribute("aria-pressed"),
        chrom: document.getElementById("chromSelect").value,
        center: document.getElementById("centerInput").value,
        heatNote: document.getElementById("heatNote").textContent.trim(),
        tileMeta: document.getElementById("tileMeta").textContent.trim(),
        detailsGene: document.getElementById("detailsGene").textContent.trim(),
        notice: document.getElementById("notice").textContent.trim(),
        canvas: canvas ? { width: canvas.width, height: canvas.height } : null,
      };
    });
  }

  function checkKindUi(uiState, record, kind, summary, jump) {
    const issues = [];
    const label = kind === "ld" ? "LD" : kind === "r" ? "burden r" : "burden r2";
    const kindKey = kind === "ld" ? "kindLd" : kind === "r" ? "kindR" : "kindR2";
    if (uiState.selected !== String(record.index)) issues.push("selected table row changed");
    if (uiState[kindKey] !== "true") issues.push(`${label} kind is not pressed`);
    if (uiState.chrom !== record.leadChrom) issues.push(`${label} view chromosome changed to ${uiState.chrom}`);
    if (uiState.zoom100kb !== "true") issues.push(`${label} lead view is not 100 kb`);
    if (!uiState.heatNote.startsWith("Embedded lite ")) issues.push(`${label} note is not embedded lite`);
    if (!uiState.heatNote.includes(`[${jump.start},${jump.end}]`)) issues.push(`${label} note does not show the lead window`);
    if (uiState.detailsGene !== record.lead) issues.push(`${label} view changed the selected lead gene`);
    const expectedCenter = Math.round((jump.start + jump.end) / 2);
    if (Math.round(Number(uiState.center)) !== expectedCenter) {
      issues.push(`${label} center ${uiState.center} != lead-window midpoint ${expectedCenter}`);
    }
    if (summary.positions === 0) {
      const needed = kind === "ld" ? "has no LD positions" : "has no burden genes";
      if (!uiState.heatNote.includes(needed)) issues.push(`${label} empty window lacks the empty-window explanation`);
      if (uiState.tileMeta !== "Missing") issues.push(`${label} empty window is not marked Missing (${uiState.tileMeta})`);
    } else if (kind === "ld") {
      if (summary.preview && !uiState.heatNote.includes("1 kb preview")) issues.push("LD preview lacks the 1 kb preview label");
      if (!summary.preview && uiState.heatNote.includes("1 kb preview")) issues.push("LD exact window is labeled preview");
      if (summary.preview) {
        if (!uiState.tileMeta.includes("1,000 bp bins")) issues.push(`LD preview metadata lacks 1,000 bp bins (${uiState.tileMeta})`);
        if (summary.positions >= 2 && !uiState.tileMeta.includes("Common LD r²")) {
          issues.push(`LD preview metadata lacks Common LD r² (${uiState.tileMeta})`);
        }
      } else if (summary.positions < 2) {
        if (uiState.tileMeta !== "Missing") issues.push("one-position LD window is not marked Missing");
      } else if (!uiState.tileMeta.includes("Common LD r²")) {
        issues.push(`LD metadata lacks Common LD r² (${uiState.tileMeta})`);
      }
    } else {
      if (summary.positions > 0 && !uiState.heatNote.includes(`burden ${kind}, mask ${record.mask}, n ${record.n}`)) {
        issues.push(`${label} note does not show mask=${record.mask} n=${record.n}`);
      }
      if (summary.positions < 2) {
        if (uiState.tileMeta !== "Missing") issues.push("empty-pair burden window is not marked Missing");
      } else {
        const wanted = kind === "r" ? "Gene burden r" : "Gene burden r²";
        if (!uiState.tileMeta.includes(wanted)) issues.push(`${label} metadata lacks ${wanted} (${uiState.tileMeta})`);
      }
    }
    if (!uiState.canvas || uiState.canvas.width <= 0 || uiState.canvas.height <= 0) issues.push("heatmap canvas has no size");
    return issues;
  }

  for (const record of runnable) {
    ui.attempted += 1;
    const result = {
      index: record.index, label: `${record.trait}/${record.mask}/${record.method}`,
      lead: record.lead, leadChrom: record.leadChrom, leadPosition: record.leadPosition,
      jump: record.jump, ld: record.ld, burdenR: record.burdenR, burdenR2: record.burdenR2,
      issues: [], timing: {},
    };
    try {
      const rowStart = Date.now();
      await page.evaluate((index) => {
        const row = document.querySelector(`#analysisRows tr[data-family="${index}"]`);
        if (!row) throw new Error(`analysis row not found for family ${index}`);
        row.click();
      }, record.index);
      await waitFamilySelected(record);
      result.timing.rowMs = Date.now() - rowStart;
      await ensureKind("kindLd");
      const jumpStart = Date.now();
      await page.evaluate(() => document.getElementById("jumpLead").click());
      await waitKindResult(record, "ld", record.ld, record.jump);
      await page.waitForTimeout(40);
      result.timing.jumpMs = Date.now() - jumpStart;
      const ldUi = await readUi();
      result.ldUi = ldUi;
      result.issues.push(...checkKindUi(ldUi, record, "ld", record.ld, record.jump));

      await ensureKind("kindR");
      const rStart = Date.now();
      await waitKindResult(record, "r", record.burdenR, record.jump);
      await page.waitForTimeout(40);
      result.timing.rMs = Date.now() - rStart;
      const rUi = await readUi();
      result.burdenRUi = rUi;
      result.issues.push(...checkKindUi(rUi, record, "r", record.burdenR, record.jump));

      await ensureKind("kindR2");
      const r2Start = Date.now();
      await waitKindResult(record, "r2", record.burdenR2, record.jump);
      await page.waitForTimeout(40);
      result.timing.r2Ms = Date.now() - r2Start;
      const r2Ui = await readUi();
      result.burdenR2Ui = r2Ui;
      result.issues.push(...checkKindUi(r2Ui, record, "r2", record.burdenR2, record.jump));
      result.timing.totalMs = Date.now() - rowStart;
    } catch (error) {
      result.issues.push(describeError(error));
      result.error = String(error);
    }
    if (result.issues.length) ui.failed += 1; else ui.passed += 1;
    ui.families.push(result);
    if (ui.families.length % 10 === 0) console.log(`leads progress ${ui.families.length}/${runnable.length}`);
  }

  const timingRows = ui.families.filter((item) => item.timing.totalMs);
  const timing = {
    loadMs,
    rowMs: stats(timingRows.map((item) => item.timing.rowMs)),
    jumpMs: stats(timingRows.map((item) => item.timing.jumpMs)),
    burdenRMs: stats(timingRows.map((item) => item.timing.rMs)),
    burdenR2Ms: stats(timingRows.map((item) => item.timing.r2Ms)),
    totalMs: stats(timingRows.map((item) => item.timing.totalMs)),
  };

  const pass = pre.families.length === EXPECTED_FAMILIES
    && failures.length === 0
    && pageState.kindLdEnabled
    && ui.attempted === EXPECTED_FAMILIES
    && ui.passed === EXPECTED_FAMILIES
    && ui.failed === 0
    && ui.skipped === 0
    && pageErrors.length === 0
    && blocked.length === 0;
  const report = {
    generatedAt: new Date().toISOString(),
    mode: "leads",
    page: fileInfo(o.page),
    browser: browser.version(),
    viewport: { width: 1600, height: 1000 },
    edition: pageState.edition,
    dataVersion: pre.version,
    pageLoadMs: loadMs,
    lite: {
      present: pre.litePresent, chromosomes: pre.liteChromosomes,
      ldWindows: pre.liteLdWindows, burdenWindows: pre.liteBurdenWindows,
    },
    counts: {
      families: pre.families.length, expectedFamilies: EXPECTED_FAMILIES,
      kindLdEnabled: pageState.kindLdEnabled,
      ldPreviewFamilies: pre.counts.ldPreviewFamilies,
      precheckPassed: pre.counts.precheckOk, precheckFailed: pre.counts.precheckFailed,
      uiAttempted: ui.attempted, uiPassed: ui.passed, uiFailed: ui.failed, uiSkipped: ui.skipped,
    },
    zeroMissing: pre.zeroMissing,
    precheckFailures: failures,
    uiFailures: ui.families.filter((item) => item.issues.length)
      .map((item) => ({ index: item.index, label: item.label, issues: item.issues })),
    timings: timing,
    families: ui.families,
    pageErrors, blockedRequests: blocked, pass,
    note: "No local directory was selected. All 84 leads were checked against the embedded lite payload; empty pair windows are accepted when the embedded 100 kb window exists, and finite zero pairs are counted separately from missing (NaN) pairs. Zero pairs in an empty window are not reported by the browser reader because no pair slots exist. Dense 100 kb windows may use the tile builder's 1 kb preview; preview counts and labels are recorded.",
  };
  await context.close();
  return report;
}

async function runLocal(o, browser, pageErrors, blocked) {
  const { context, page } = await setupPage(browser, pageErrors, blocked);
  page.setDefaultTimeout(Math.max(o.timeoutMs, 180000));
  const started = Date.now();
  await page.goto(pathToFileURL(o.full).href, { waitUntil: "load" });
  await waitReady(page);
  const loadMs = Date.now() - started;

  const attachStart = Date.now();
  await page.locator("#directory").setInputFiles(o.dataDir);
  await page.waitForFunction(() => /^[\d,]+\s+local (tile|burden) files loaded/.test(
    document.getElementById("dirStatus").textContent.trim()));
  const attachMs = Date.now() - attachStart;

  const directory = await page.evaluate(() => {
    const input = document.getElementById("directory");
    const names = Array.from(input && input.files ? input.files : []).map((file) => file.name);
    const patterns = {
      ld: /^chr[^./\\]+\.(?:0|1000|5000|50000|100000)\.ld$/,
      density: /^chr[^./\\]+\.density\.tsv$/,
      burdenBc: /^chr[^./\\]+\.(?:plof|protein)\.\d+\.bc$/,
      burdenGenes: /^chr[^./\\]+\.(?:plof|protein)\.\d+\.genes\.tsv$/,
    };
    const counts = {};
    for (const [key, pattern] of Object.entries(patterns)) {
      counts[key] = names.filter((name) => pattern.test(name)).length;
    }
    const recognized = names.filter((name) =>
      patterns.ld.test(name) || patterns.burdenBc.test(name) || patterns.burdenGenes.test(name)).length;
    return {
      status: document.getElementById("dirStatus").textContent.trim(),
      inputFileCount: names.length, recognized,
      counts, names,
      statusCount: Number((document.getElementById("dirStatus").textContent.trim().match(/^([\d,]+)/) || [])[1]?.replace(/,/g, "") || NaN),
    };
  });

  const inventory = [];
  for (const [key, expected] of Object.entries(EXPECTED_FULL_FILES)) {
    if (directory.counts[key] !== expected) {
      inventory.push(`${key}: expected ${expected}, found ${directory.counts[key]}`);
    }
  }
  if (directory.recognized !== directory.statusCount) {
    inventory.push(`directory status ${directory.statusCount} != browser-recognized ${directory.recognized}`);
  }
  const expectedRecognized = EXPECTED_FULL_FILES.ld + EXPECTED_FULL_FILES.burdenBc + EXPECTED_FULL_FILES.burdenGenes;
  if (directory.recognized !== expectedRecognized) {
    inventory.push(`recognized tile files: expected ${expectedRecognized}, found ${directory.recognized}`);
  }

  const full = await page.evaluate(async () => {
    const data = await WapData.load();
    const chroms = (data.chroms || []).map((item) => ({ chrom: String(item.chrom), length: Number(item.length) }));
    const length = new Map(chroms.map((item) => [item.chrom, item.length]));
    const families = (data.families || []).map((family, index) => ({
      index, trait: String(family.trait), mask: String(family.mask), method: String(family.method),
      n: Number(family.n), lead: family.lead == null ? null : String(family.lead),
      leadChrom: String(family.leadChrom || ""), leadPosition: Number(family.leadPosition),
    }));
    const leadIds = new Set(families.map((family) => family.lead).filter(Boolean));
    const leadChroms = [...new Set(families.map((family) => family.leadChrom).filter(Boolean))];
    const preferred = ["chr4B", "chr6D", "chr5A"];
    const chosenChroms = [];
    for (const chrom of preferred) if (leadChroms.includes(chrom) && !chosenChroms.includes(chrom)) chosenChroms.push(chrom);
    for (const chrom of leadChroms) if (chosenChroms.length < 3 && !chosenChroms.includes(chrom)) chosenChroms.push(chrom);
    const targetLeads = chosenChroms.slice(0, 3).map((chrom, index) => {
      const family = families.find((item) => item.leadChrom === chrom) || null;
      return family ? {
        label: ["10Mb", "1Mb", "100kb"][index], zoomId: ["zoom10mb", "zoom1mb", "zoom100kb"][index],
        span: [10000000, 1000000, 100000][index], family, chrom, chromLength: length.get(chrom),
      } : null;
    }).filter(Boolean);
    const offLeadChroms = chroms.map((item) => item.chrom).filter((chrom) => !chosenChroms.includes(chrom));
    const noLeadChroms = chroms.map((item) => item.chrom).filter((chrom) => !leadChroms.includes(chrom));
    const findOffLead = (chromList) => {
      let best = null;
      let bestDistance = Infinity;
      for (const chrom of chromList) {
        const chromLength = length.get(chrom);
        const rows = (data.genes && data.genes[chrom]) || [];
        for (const row of rows) {
          const id = String(row[0]);
          if (leadIds.has(id)) continue;
          const start = Number(row[1]);
          const end = Number(row[2]);
          const distance = Math.abs((start + end) / 2 - chromLength / 2);
          if (distance < bestDistance) {
            bestDistance = distance;
            best = { id, chrom, start, end };
          }
        }
      }
      return best;
    };
    // Prefer a chromosome with no family lead and a gene near its midpoint, away
    // from chromosome edges where local tiles may have no usable LD window.
    let offLeadGene = findOffLead(noLeadChroms) || findOffLead(offLeadChroms)
      || findOffLead(chroms.map((item) => item.chrom));
    return { version: data.version, chroms, families, targetLeads, offLeadGene, leadChroms };
  });

  const issues = [];
  if (inventory.length) issues.push(...inventory);
  if (full.families.length !== EXPECTED_FAMILIES) issues.push(`expected ${EXPECTED_FAMILIES} families; found ${full.families.length}`);
  if (full.targetLeads.length !== 3) issues.push(`could not select three lead chromosomes; found ${full.targetLeads.length}`);
  if (!full.offLeadGene) issues.push("could not select an off-lead gene");
  if (full.offLeadGene && full.families.some((family) => family.lead === full.offLeadGene.id)) {
    issues.push("selected off-lead gene is a family lead");
  }

  const views = [];
  const timings = {};
  async function waitLocalLdView(target, layerText, file, expectedCenter) {
    await page.evaluate((id) => document.getElementById(id).click(), target.zoomId);
    await page.waitForFunction(({ id }) => document.getElementById(id).getAttribute("aria-pressed") === "true"
      && !document.getElementById("centerInput").disabled, { id: target.zoomId }, { timeout: o.timeoutMs });
    if (target.family) {
      await page.evaluate(({ center }) => {
        const input = document.getElementById("centerInput");
        input.value = String(center);
        input.dispatchEvent(new Event("change", { bubbles: true }));
      }, { center: target.family.leadPosition });
    }
    await page.waitForFunction((a) => {
      const note = document.getElementById("heatNote").textContent.trim();
      const meta = document.getElementById("tileMeta").textContent.trim();
      return Number(document.getElementById("centerInput").value) === a.center
        && document.getElementById("kindLd").getAttribute("aria-pressed") === "true"
        && document.getElementById("chromSelect").value === a.chrom
        && note.startsWith("Local ") && note.includes(a.file) && note.includes(a.layerText);
    }, { chrom: target.chrom, center: expectedCenter, file, layerText }, { timeout: o.timeoutMs });
  }
  async function waitLocalBurdenView(kind, record, target, file, expectedCenter) {
    const kindId = kind === "r" ? "kindR" : "kindR2";
    await page.evaluate((id) => document.getElementById(id).click(), kindId);
    await page.waitForFunction((a) => {
      const note = document.getElementById("heatNote").textContent.trim();
      const meta = document.getElementById("tileMeta").textContent.trim();
      return document.getElementById(a.kindId).getAttribute("aria-pressed") === "true"
        && Number(document.getElementById("centerInput").value) === a.center
        && document.getElementById("chromSelect").value === a.chrom
        && document.getElementById("detailsGene").textContent.trim() === a.lead
        && note.startsWith("Local ") && note.includes(a.file)
        && note.includes(`burden ${a.kind}, mask ${a.mask}, n ${a.n}`);
    }, {
      kind, kindId, chrom: target.chrom, center: expectedCenter, file, mask: record.mask, n: record.n, lead: record.lead,
    }, { timeout: o.timeoutMs });
  }
  function readViewUi() {
    return page.evaluate(() => {
      const canvas = document.getElementById("heatmap");
      return {
        chrom: document.getElementById("chromSelect").value,
        center: document.getElementById("centerInput").value,
        zoomPressed: ["zoomGenome", "zoomChr", "zoom100mb", "zoom10mb", "zoom1mb", "zoom100kb", "zoom10kb"]
          .filter((id) => document.getElementById(id).getAttribute("aria-pressed") === "true"),
        kindLd: document.getElementById("kindLd").getAttribute("aria-pressed"),
        kindR: document.getElementById("kindR").getAttribute("aria-pressed"),
        kindR2: document.getElementById("kindR2").getAttribute("aria-pressed"),
        detailsGene: document.getElementById("detailsGene").textContent.trim(),
        heatNote: document.getElementById("heatNote").textContent.trim(),
        tileMeta: document.getElementById("tileMeta").textContent.trim(),
        notice: document.getElementById("notice").textContent.trim(),
        canvas: canvas ? { width: canvas.width, height: canvas.height } : null,
      };
    });
  }
  async function directLd(target, view, file, layerText) {
    const summary = await page.evaluate(async (a) => {
      const result = await WapTiles.query({
        chrom: a.chrom, start: a.start, end: a.end, kind: "ld", width: 4096,
      });
      return window.__qaRelease.summarizeTileResult(result);
    }, { chrom: target.chrom, start: view.start, end: view.end });
    summary.localSource = summary.note.startsWith("Local ");
    summary.expectedFile = summary.note.includes(file);
    summary.expectedLayer = summary.note.includes(layerText);
    return summary;
  }
  async function openLeadTarget(target) {
    const record = target.family;
    const window = centeredWindow(target.chromLength, target.span, record.leadPosition);
    const view = queryInterval(window, target.chromLength);
    const file = `${target.chrom}.${{ "10Mb": "50000", "1Mb": "5000", "100kb": "0" }[target.label]}.ld`;
    const layerText = target.label === "10Mb" ? "50000 bp layer"
      : target.label === "1Mb" ? "5000 bp layer" : "all-position layer";
    const start = Date.now();
    await page.evaluate((index) => {
      const row = document.querySelector(`#analysisRows tr[data-family="${index}"]`);
      if (!row) throw new Error(`analysis row not found for family ${index}`);
      row.click();
    }, record.index);
    await page.waitForFunction((a) => {
      const selected = document.querySelector("#analysisRows tr.sel");
      if (!selected || selected.getAttribute("data-family") !== String(a.index)) return false;
      if (document.getElementById("detailsGene").textContent.trim() !== a.lead) return false;
      if (document.getElementById("notice").textContent.trim() !== "") return false;
      return true;
    }, { index: record.index, lead: record.lead }, { timeout: o.timeoutMs });
    const rowMs = Date.now() - start;
    if (await page.evaluate(() => document.getElementById("kindLd").getAttribute("aria-pressed") !== "true")) {
      await page.evaluate(() => document.getElementById("kindLd").click());
      await page.waitForFunction(() => document.getElementById("kindLd").getAttribute("aria-pressed") === "true");
    }
    const viewStart = Date.now();
    await waitLocalLdView(target, layerText, file, window.centerInput);
    await page.waitForTimeout(200);
    const ui = await readViewUi();
    const elapsed = Date.now() - viewStart;
    const direct = await directLd(target, view, file, layerText);
    const problems = [];
    if (ui.chrom !== target.chrom) problems.push(`chrom changed to ${ui.chrom}`);
    if (!ui.zoomPressed.includes(target.zoomId)) problems.push(`zoom is ${ui.zoomPressed.join(",") || "none"}`);
    if (ui.detailsGene !== record.lead) problems.push(`lead gene changed to ${ui.detailsGene}`);
    if (Math.round(Number(ui.center)) !== window.centerInput) problems.push(`center ${ui.center} != ${window.centerInput}`);
    if (!ui.heatNote.startsWith("Local ") || !ui.heatNote.includes(file)) problems.push("LD note is not local expected file");
    if (!ui.heatNote.includes(layerText)) problems.push("LD note lacks expected layer");
    if (!direct.localSource || !direct.expectedFile || !direct.expectedLayer) problems.push("direct local LD query did not use the expected file/layer");
    if (direct.positions < 2) {
      if (ui.tileMeta !== "Missing") problems.push("empty-pair local LD window is not marked Missing");
    } else if (!ui.tileMeta.includes("Common LD r²")) {
      problems.push("LD metadata lacks Common LD r²");
    }
    if (ui.notice !== "") problems.push(`notice is not empty: ${ui.notice}`);
    const shot = path.join(o.out, `local_${target.label.toLowerCase()}_${target.chrom}_${window.centerInput}_1600x1000.png`);
    await page.screenshot({ path: shot });
    return {
      label: target.label, kind: "ld", familyIndex: record.index, familyLabel: `${record.trait}/${record.mask}/${record.method}`,
      lead: record.lead, chrom: target.chrom, centerRequested: record.leadPosition,
      viewWindow: window, queryInterval: view, file, layerText,
      rowMs, viewMs: elapsed, elapsedMs: elapsed, direct, ui, problems, screenshot: pngInfo(shot),
    };
  }
  async function directBurden(kind, record, target, view, file) {
    const summary = await page.evaluate(async (a) => {
      const result = await WapTiles.query({
        chrom: a.chrom, start: a.start, end: a.end, kind: a.kind, mask: a.mask, n: a.n, width: 4096,
      });
      return window.__qaRelease.summarizeTileResult(result);
    }, {
      chrom: target.chrom, start: view.start, end: view.end, kind, mask: record.mask, n: record.n,
    });
    summary.localSource = summary.note.startsWith("Local ");
    summary.expectedFile = summary.note.includes(file);
    summary.maskNVisible = summary.note.includes(`burden ${kind}, mask ${record.mask}, n ${record.n}`);
    return summary;
  }

  if (!issues.length) {
    const firstStart = Date.now();
    views.push(await openLeadTarget(full.targetLeads[0]));
    const firstMs = Date.now() - firstStart;
    const secondStart = Date.now();
    views.push(await openLeadTarget(full.targetLeads[1]));
    const secondMs = Date.now() - secondStart;
    const thirdStart = Date.now();
    const target100 = full.targetLeads[2];
    views.push(await openLeadTarget(target100));
    const thirdMs = Date.now() - thirdStart;

    const record = target100.family;
    const targetWindow = centeredWindow(target100.chromLength, target100.span, record.leadPosition);
    const targetView = queryInterval(targetWindow, target100.chromLength);
    const burdenFile = `${target100.chrom}.${record.mask}.${record.n}.bc`;
    const rStart = Date.now();
    await waitLocalBurdenView("r", record, target100, burdenFile, targetWindow.centerInput);
    await page.waitForTimeout(200);
    const rMs = Date.now() - rStart;
    const rUi = await readViewUi();
    const rDirect = await directBurden("r", record, target100, targetView, burdenFile);
    const rIssues = [];
    if (!rUi.heatNote.startsWith("Local ") || !rUi.heatNote.includes(burdenFile)) rIssues.push("local burden r note lacks expected file");
    if (!rUi.heatNote.includes(`burden r, mask ${record.mask}, n ${record.n}`)) rIssues.push("local burden r note lacks mask/N");
    if (!rDirect.localSource || !rDirect.expectedFile || !rDirect.maskNVisible) rIssues.push("direct burden r query did not use the expected local file/key");
    if (rDirect.positions < 2) {
      if (rUi.tileMeta !== "Missing") rIssues.push("empty-pair burden r window is not marked Missing");
    } else if (!rUi.tileMeta.includes("Gene burden r")) {
      rIssues.push("local burden r metadata lacks Gene burden r");
    }
    if (rUi.notice !== "") rIssues.push(`notice is not empty: ${rUi.notice}`);
    const rShot = path.join(o.out, `local_100kb_burden_r_${target100.chrom}_${targetWindow.centerInput}_1600x1000.png`);
    await page.screenshot({ path: rShot });
    views.push({
      label: "burden r", kind: "r", familyIndex: record.index, familyLabel: `${record.trait}/${record.mask}/${record.method}`,
      lead: record.lead, chrom: target100.chrom, centerRequested: record.leadPosition, viewWindow: targetWindow,
      queryInterval: targetView, file: burdenFile, ui: rUi, direct: rDirect, elapsedMs: rMs,
      problems: rIssues, screenshot: pngInfo(rShot),
    });

    const r2Start = Date.now();
    await waitLocalBurdenView("r2", record, target100, burdenFile, targetWindow.centerInput);
    await page.waitForTimeout(200);
    const r2Ms = Date.now() - r2Start;
    const r2Ui = await readViewUi();
    const r2Direct = await directBurden("r2", record, target100, targetView, burdenFile);
    const r2Issues = [];
    if (!r2Ui.heatNote.startsWith("Local ") || !r2Ui.heatNote.includes(burdenFile)) r2Issues.push("local burden r2 note lacks expected file");
    if (!r2Ui.heatNote.includes(`burden r2, mask ${record.mask}, n ${record.n}`)) r2Issues.push("local burden r2 note lacks mask/N");
    if (!r2Direct.localSource || !r2Direct.expectedFile || !r2Direct.maskNVisible) r2Issues.push("direct burden r2 query did not use the expected local file/key");
    if (r2Direct.positions < 2) {
      if (r2Ui.tileMeta !== "Missing") r2Issues.push("empty-pair burden r2 window is not marked Missing");
    } else if (!r2Ui.tileMeta.includes("Gene burden r²")) {
      r2Issues.push("local burden r2 metadata lacks Gene burden r²");
    }
    if (r2Ui.notice !== "") r2Issues.push(`notice is not empty: ${r2Ui.notice}`);
    const r2Shot = path.join(o.out, `local_100kb_burden_r2_${target100.chrom}_${targetWindow.centerInput}_1600x1000.png`);
    await page.screenshot({ path: r2Shot });
    views.push({
      label: "burden r2", kind: "r2", familyIndex: record.index, familyLabel: `${record.trait}/${record.mask}/${record.method}`,
      lead: record.lead, chrom: target100.chrom, centerRequested: record.leadPosition, viewWindow: targetWindow,
      queryInterval: targetView, file: burdenFile, ui: r2Ui, direct: r2Direct, elapsedMs: r2Ms,
      problems: r2Issues, screenshot: pngInfo(r2Shot),
    });

    // Off-lead: search a real non-lead gene on a chromosome without a family lead.
    if (await page.evaluate(() => document.getElementById("kindLd").getAttribute("aria-pressed") !== "true")) {
      await page.evaluate(() => document.getElementById("kindLd").click());
      await page.waitForFunction(() => document.getElementById("kindLd").getAttribute("aria-pressed") === "true");
    }
    const gene = full.offLeadGene;
    const chromLength = full.chroms.find((item) => item.chrom === gene.chrom).length;
    const geneCenter = (gene.start + gene.end) / 2;
    const offWindow = centeredWindow(chromLength, 100000, geneCenter);
    const offFile = `${gene.chrom}.0.ld`;
    const offStart = Date.now();
    await page.fill("#geneSearch", gene.id);
    await page.press("#geneSearch", "Enter");
    await page.waitForFunction((a) => {
      const note = document.getElementById("heatNote").textContent.trim();
      const meta = document.getElementById("tileMeta").textContent.trim();
      return document.getElementById("detailsGene").textContent.trim() === a.id
        && document.getElementById("chromSelect").value === a.chrom
        && document.getElementById("zoom100kb").getAttribute("aria-pressed") === "true"
        && document.getElementById("kindLd").getAttribute("aria-pressed") === "true"
        && Number(document.getElementById("centerInput").value) === a.center
        && note.startsWith("Local ") && note.includes(a.file) && note.includes("all-position layer");
    }, { id: gene.id, chrom: gene.chrom, center: offWindow.centerInput, file: offFile }, { timeout: o.timeoutMs });
    await page.waitForTimeout(200);
    const offUi = await readViewUi();
    const offMs = Date.now() - offStart;
    const offView = queryInterval(offWindow, chromLength);
    const offDirect = await directLd({ chrom: gene.chrom }, offView, offFile, "all-position layer");
    const offIssues = [];
    if (offUi.chrom !== gene.chrom) offIssues.push(`off-lead chrom changed to ${offUi.chrom}`);
    if (offUi.detailsGene !== gene.id) offIssues.push(`off-lead gene changed to ${offUi.detailsGene}`);
    if (Math.round(Number(offUi.center)) !== offWindow.centerInput) offIssues.push(`off-lead center ${offUi.center} != ${offWindow.centerInput}`);
    if (!offUi.zoomPressed.includes("zoom100kb")) offIssues.push("off-lead view is not 100 kb");
    if (!offUi.heatNote.startsWith("Local ") || !offUi.heatNote.includes(offFile)) offIssues.push("off-lead LD note lacks local .0.ld file");
    if (!offUi.heatNote.includes("all-position layer")) offIssues.push("off-lead LD note is not all-position");
    if (!offDirect.localSource || !offDirect.expectedFile || !offDirect.expectedLayer) offIssues.push("off-lead direct LD query did not use the expected file/layer");
    if (offDirect.positions < 2) {
      if (offUi.tileMeta !== "Missing") offIssues.push("empty-pair off-lead LD window is not marked Missing");
    } else if (!offUi.tileMeta.includes("Common LD r²")) {
      offIssues.push("off-lead LD metadata lacks Common LD r²");
    }
    if (offUi.notice !== "") offIssues.push(`notice is not empty: ${offUi.notice}`);
    const offShot = path.join(o.out, `local_offlead_chr_${gene.chrom}_${offWindow.centerInput}_1600x1000.png`);
    await page.screenshot({ path: offShot });
    views.push({
      label: "off-lead 100kb", kind: "ld", gene: gene, chrom: gene.chrom,
      centerRequested: geneCenter, viewWindow: offWindow, queryInterval: offView, file: offFile,
      direct: offDirect, ui: offUi, elapsedMs: offMs, problems: offIssues, screenshot: pngInfo(offShot),
    });
    timings.firstThreeViewsMs = { "10Mb": firstMs, "1Mb": secondMs, "100kb": thirdMs };
  }

  for (const view of views) if (view.problems && view.problems.length) issues.push(...view.problems);
  if (views.length !== 6) issues.push(`expected 6 local representative views; found ${views.length}`);
  if (!views.some((view) => view.label === "10Mb")) issues.push("no 10 Mb view");
  if (!views.some((view) => view.label === "1Mb")) issues.push("no 1 Mb view");
  if (!views.some((view) => view.label === "100kb")) issues.push("no 100 kb lead view");
  if (!views.some((view) => view.label === "off-lead 100kb")) issues.push("no off-lead view");
  if (!views.some((view) => view.kind === "r")) issues.push("no local burden r view");
  if (!views.some((view) => view.kind === "r2")) issues.push("no local burden r2 view");

  const pass = directory.counts.ld === EXPECTED_FULL_FILES.ld
    && directory.counts.density === EXPECTED_FULL_FILES.density
    && directory.counts.burdenBc === EXPECTED_FULL_FILES.burdenBc
    && directory.counts.burdenGenes === EXPECTED_FULL_FILES.burdenGenes
    && directory.recognized === expectedRecognized
    && directory.statusCount === expectedRecognized
    && issues.length === 0
    && pageErrors.length === 0
    && blocked.length === 0;
  const report = {
    generatedAt: new Date().toISOString(),
    mode: "local",
    fullPage: fileInfo(o.full),
    browser: browser.version(),
    viewport: { width: 1600, height: 1000 },
    dataDir: path.resolve(o.dataDir),
    pageLoadMs: loadMs,
    directoryAttachMs: attachMs,
    directory: {
      status: directory.status, inputFileCount: directory.inputFileCount,
      recognized: directory.recognized, statusCount: directory.statusCount,
      counts: directory.counts, expected: EXPECTED_FULL_FILES,
    },
    dataVersion: full.version,
    selection: {
      leadChromosomes: full.leadChroms,
      targetLeads: full.targetLeads.map((target) => ({
        label: target.label, chrom: target.chrom, familyIndex: target.family.index,
        family: `${target.family.trait}/${target.family.mask}/${target.family.method}`,
        lead: target.family.lead, leadPosition: target.family.leadPosition,
      })),
      offLeadGene: full.offLeadGene,
      offLeadIsFamilyLead: Boolean(full.offLeadGene && full.families.some((family) => family.lead === full.offLeadGene.id)),
      noFamilyLeadChromosomes: full.chroms.map((item) => item.chrom).filter((chrom) => !full.leadChroms.includes(chrom)),
    },
    views,
    timings: {
      pageLoadMs: loadMs,
      directoryAttachMs: attachMs,
      ...(timings.firstThreeViewsMs || {}),
      viewMs: stats(views.filter((view) => view.elapsedMs).map((view) => view.elapsedMs)),
      burdenRMs: (views.find((view) => view.kind === "r") || {}).elapsedMs || null,
      burdenR2Ms: (views.find((view) => view.kind === "r2") || {}).elapsedMs || null,
    },
    issues,
    pageErrors, blockedRequests: blocked, pass,
    note: "The directory was selected through #directory in the browser. Node read no tile file bytes; it only read page/screenshot metadata and this JSON evidence. Browser FileList names were used for inventory counts. Representative targets were chosen from the page metadata; off-lead is a gene that is not any family's lead.",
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
    try {
      if (o.mode === "leads") report = await runLeads(o, browser, pageErrors, blocked);
      else report = await runLocal(o, browser, pageErrors, blocked);
    } catch (error) {
      report = {
        generatedAt: new Date().toISOString(), mode: o.mode, pass: false,
        error: describeError(error), issues: [String(error)], pageErrors: [...pageErrors],
        blockedRequests: [...blocked],
      };
      if (o.mode === "leads" && o.page) report.page = fileInfo(o.page);
      if (o.mode === "local" && o.full) report.fullPage = fileInfo(o.full);
    }
  } finally {
    await browser.close();
  }
  const reportPath = path.join(o.out, o.mode === "leads" ? "leads_report.json" : "local_report.json");
  fs.writeFileSync(reportPath, JSON.stringify(report, null, 2) + "\n", { flag: "wx" });
  console.log(JSON.stringify({
    report: reportPath, mode: report.mode, pass: report.pass,
    page: report.page, fullPage: report.fullPage, browser: report.browser,
    counts: report.counts, directory: report.directory && {
      status: report.directory.status, inputFileCount: report.directory.inputFileCount,
      recognized: report.directory.recognized, counts: report.directory.counts,
    },
    selection: report.selection,
    timings: report.timings,
    issues: report.issues || report.precheckFailures,
    uiFailures: report.uiFailures,
    pageErrors: report.pageErrors, blockedRequests: report.blockedRequests,
  }, null, 2));
  if (!report.pass) process.exitCode = 1;
})().catch((error) => {
  console.error(error && error.stack ? error.stack : error);
  process.exit(1);
});
