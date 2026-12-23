"use strict";

// Minimal offline browser shim for tests/check_wap_atlas_ui*.cjs.
const fs = require("node:fs");
const path = require("node:path");
const vm = require("node:vm");
const assert = require("node:assert/strict");

const TEMPLATE_PATH = path.join(__dirname, "..", "scripts", "wap_atlas.html");
const SIZES = {
  manhattan: [900, 290], genes: [900, 120], heatmap: [900, 340],
  qq: [430, 290], lambdaScatter: [360, 360],
};

function assertFiniteArgs(name, args) {
  const visit = (value, depth = 0) => {
    if (typeof value === "number") assert(Number.isFinite(value), `${name} got non-finite argument ${value}`);
    else if (Array.isArray(value) && depth < 4) value.forEach(item => visit(item, depth + 1));
  };
  args.forEach(argument => visit(argument));
}

function makeContext() {
  const calls = [];
  const target = { calls };
  const proxy = new Proxy(target, {
    get(object, prop) {
      if (prop in object) return object[prop];
      if (typeof prop === "symbol") return undefined;
      return (...args) => {
        assertFiniteArgs(String(prop), args);
        calls.push({ name: String(prop), args, fillStyle: target.fillStyle, strokeStyle: target.strokeStyle, textAlign: target.textAlign, font: target.font });
        if (prop === "measureText") return { width: String(args[0]).length * 6.5 };
        if (prop === "createLinearGradient" || prop === "createRadialGradient") {
          return { addColorStop() {} };
        }
        if (prop === "getImageData") {
          return { width: 1, height: 1, data: new Uint8ClampedArray(4) };
        }
        if (prop === "createImageData") {
          const w = Number(args[0]) || 1, h = Number(args[1]) || 1;
          return { width: w, height: h, data: new Uint8ClampedArray(w * h * 4) };
        }
        return undefined;
      };
    },
    set(object, prop, value) {
      object[prop] = value;
      return true;
    },
  });
  return proxy;
}

function makeElement(id, html, options) {
  const listeners = new Map();
  const isCanvas = options && options.canvas;
  const size = SIZES[id] || [600, 240];
  const element = {
    id,
    tagName: isCanvas ? "CANVAS" : "DIV",
    textContent: "",
    innerHTML: "",
    value: "",
    hidden: false,
    disabled: false,
    dataset: {},
    style: {},
    width: size[0],
    height: size[1],
    clientWidth: size[0],
    clientHeight: size[1],
    files: null,
    addEventListener(type, fn) {
      if (!listeners.has(type)) listeners.set(type, []);
      listeners.get(type).push(fn);
    },
    removeEventListener(type, fn) {
      const list = listeners.get(type) || [];
      const at = list.indexOf(fn);
      if (at >= 0) list.splice(at, 1);
    },
    dispatch(type, properties) {
      const event = Object.assign({
        type,
        target: element,
        currentTarget: element,
        preventDefault() {},
        stopPropagation() {},
      }, properties || {});
      if (event.target === element && properties && properties.target) event.target = properties.target;
      for (const fn of [...(listeners.get(type) || [])]) fn.call(element, event);
      return event;
    },
    click() {
      return element.dispatch("click");
    },
    getBoundingClientRect() {
      return {
        left: 0, top: 0, width: element.clientWidth, height: element.clientHeight,
        right: element.clientWidth, bottom: element.clientHeight,
      };
    },
    setAttribute(name, value) { element[name] = String(value); },
    getAttribute(name) { return element[name]; },
    focus() {},
    appendChild() {},
    querySelectorAll() { return []; },
  };
  if (isCanvas) {
    let context = makeContext();
    context.canvas = element;
    element.getContext = (kind) => {
      assert.equal(kind, "2d");
      return context;
    };
    element.__context = () => context;
    element.__resetOps = () => { context.calls.length = 0; };
  }
  element.__listeners = listeners;
  return element;
}

function extractUiScript(html) {
  const scripts = [...html.matchAll(/<script>([\s\S]*?)<\/script>/g)].map(match => match[1]);
  const markerIndex = scripts.findIndex(body => body.includes("/*__WAP_DATA__*/"));
  assert(markerIndex >= 0 && scripts.length > markerIndex + 1, "UI script follows data marker");
  const body = scripts[scripts.length - 1];
  assert(body.includes("WapData"), "last inline script is the UI");
  return body;
}

function camel(name) {
  return name.replace(/-([a-z])/g, (_, letter) => letter.toUpperCase());
}

function elementsFromTemplate(html) {
  const elements = {};
  const tagPattern = /<([a-z0-9]+)\b([^>]*\bid="([^"]+)"[^>]*)>/gi;
  for (const match of html.matchAll(tagPattern)) {
    const tag = match[1].toLowerCase();
    const attrs = match[2];
    const id = match[3];
    assert(!elements[id], `duplicate id ${id}`);
    const element = makeElement(id, html, { canvas: tag === "canvas" });
    const dataset = {};
    for (const dataMatch of attrs.matchAll(/\bdata-([a-z-]+)="([^"]*)"/g)) {
      dataset[camel(dataMatch[1])] = dataMatch[2];
    }
    element.dataset = dataset;
    for (const attrMatch of attrs.matchAll(/\b(value|hidden|disabled|title|aria-label)="([^"]*)"/g)) {
      element[attrMatch[1]] = attrMatch[2] === "" ? true : attrMatch[2];
    }
    elements[id] = element;
  }
  return elements;
}

function flush() {
  return new Promise(resolve => setImmediate(resolve));
}

async function bootAtlas(options) {
  const fixture = require("./check_wap_atlas_ui_fixture.cjs");
  const html = fs.readFileSync(options && options.templatePath || TEMPLATE_PATH, "utf8");
  const data = options && options.data || fixture.makeData();
  const tiles = options && options.tiles || fixture.makeTiles(data);
  const elements = elementsFromTemplate(html);
  let loadCalls = 0;
  let createdElements = 0;
  const pointsCalls = [];
  const mockData = {
    async load() {
      loadCalls += 1;
      if (options && options.loadError) throw options.loadError;
      return data;
    },
    async points(family) {
      pointsCalls.push(family);
      return data.pointsFor(family);
    },
  };
  const observers = [];
  const printed = [];
  const created = [];
  const document = {
    getElementById(id) {
      if (!elements[id]) throw new Error(`mock document has no element #${id}`);
      return elements[id];
    },
    querySelectorAll() { return []; },
    createElement() {
      createdElements += 1;
      const element = makeElement("created", html, { canvas: true });
      if (options && options.exportCanvas) {
        element.toBlob = (callback) => callback({});
        created.push(element);
      }
      return element;
    },
  };
  class ResizeObserver {
    constructor(callback) { this.callback = callback; observers.push(this); this.targets = []; }
    observe(target) { this.targets.push(target); }
    disconnect() { this.targets.length = 0; }
    unobserve() {}
  }
  const sandbox = {
    document, console, setTimeout, clearTimeout, setInterval, clearInterval,
    ResizeObserver, devicePixelRatio: 2, print(...args) { printed.push(args); },
    innerWidth: options && Number.isFinite(Number(options.innerWidth)) ? Number(options.innerWidth) : 1024,
    innerHeight: options && Number.isFinite(Number(options.innerHeight)) ? Number(options.innerHeight) : 768,
    requestAnimationFrame(callback) { return setTimeout(() => callback(Date.now()), 0); },
    cancelAnimationFrame(id) { clearTimeout(id); },
    navigator: { userAgent: "mock" },
    URL: { createObjectURL() { return "blob:mock"; }, revokeObjectURL() {} },
    Blob: class Blob {},
    addEventListener() {}, removeEventListener() {},
  };
  if (options && options.location) sandbox.location = options.location;
  sandbox.window = sandbox;
  sandbox.self = sandbox;
  sandbox.globalThis = sandbox;
  vm.createContext(sandbox);
  sandbox.window.WapData = mockData;
  sandbox.window.WapTiles = tiles;
  if (options && options.clones != null) sandbox.window.WapClones = options.clones;
  if (options && options.burdenFiles != null) sandbox.window.WapBurdenFiles = options.burdenFiles;
  let error = null;
  try {
    const script = extractUiScript(html);
    const result = vm.runInContext(script, sandbox, { filename: "wap_atlas_ui_inline.js" });
    await result;
  } catch (caught) {
    error = caught;
  }
  await flush();
  const harness = {
    html, elements, data, tiles, mockData, observers, printed, created, sandbox, error,
    get loadCalls() { return loadCalls; },
    get createdElements() { return createdElements; },
    pointsCalls,
    get(id) { return elements[id]; },
    fire(id, type, properties) { return elements[id].dispatch(type, properties); },
    click(id) { return elements[id].click(); },
    choose(id, value) { elements[id].value = String(value); return elements[id].dispatch("change"); },
    input(id, value) { elements[id].value = String(value); return elements[id].dispatch("input"); },
    ops(id) {
      const element = elements[id];
      assert(element && element.__context, `no canvas #${id}`);
      return element.__context().calls;
    },
    clearOps(id) { elements[id].__resetOps(); },
    flush,
    async tick() { await flush(); await flush(); },
    resize(id, width, height) {
      const element = elements[id];
      element.clientWidth = width;
      element.clientHeight = height;
      for (const observer of observers) observer.callback([{ target: element }]);
    },
    errorText() { return [elements.notice.textContent, elements.heatNote.textContent, elements.manNote.textContent].filter(Boolean).join(" "); },
  };
  return harness;
}

module.exports = {
  TEMPLATE_PATH, SIZES, makeContext, makeElement, extractUiScript,
  elementsFromTemplate, bootAtlas, flush,
};
