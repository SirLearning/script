// Focused browser-reader tests. Run with: node tests/test_wap_atlas_tiles.cjs
const assert = require("node:assert/strict");
const fs = require("node:fs");
const os = require("node:os");
const path = require("node:path");
const vm = require("node:vm");
const zlib = require("node:zlib");

const SCRIPT = path.join(__dirname, "..", "scripts", "wap_atlas_tiles.js");

function loadTiles(fetchImpl, protocol, preview, burdenFiles, decompressor) {
  const window = { TextDecoder, atob };
  if (fetchImpl) window.fetch = fetchImpl;
  if (protocol) window.location = { protocol };
  if (preview !== undefined) window.WapPreviewLD = preview;
  if (burdenFiles !== undefined) window.WapBurdenFiles = burdenFiles;
  if (typeof DecompressionStream === "function") {
    window.DecompressionStream = decompressor || DecompressionStream;
  }
  const sandbox = { window };
  vm.createContext(sandbox);
  vm.runInContext(fs.readFileSync(SCRIPT, "utf8"), sandbox, { filename: SCRIPT });
  assert.ok(window.WapTiles, "window.WapTiles must be installed");
  return window.WapTiles;
}

function matrix(positions, maxDistance, values) {
  const payload = [];
  const offsets = [0];
  for (let i = 0; i < positions.length; i += 1) {
    for (let j = i + 1; j < positions.length; j += 1) {
      if (positions[j] - positions[i] <= maxDistance) {
        const value = typeof values === "number" ? values : values.get(`${i}:${j}`);
        payload.push(value === undefined ? 255 : value);
      }
    }
    offsets.push(payload.length);
  }
  const header = Buffer.alloc(4 + 4 * positions.length + 8 * offsets.length);
  header.writeUInt32LE(positions.length, 0);
  positions.forEach((position, i) => header.writeUInt32LE(position, 4 + 4 * i));
  offsets.forEach((offset, i) => header.writeDoubleLE(offset, 4 + 4 * positions.length + 8 * i));
  return Buffer.concat([header, Buffer.from(payload)]);
}

function genesTable(rows) {
  return Buffer.from(
    "gene\tposition\n" + rows.map(([gene, position]) => `${gene}\t${position}\n`).join(""),
    "utf8",
  );
}

function localFile(name, bytes) {
  const buffer = Buffer.from(bytes);
  return {
    name,
    size: buffer.length,
    webkitRelativePath: `selected/${name}`,
    slice(start, end) {
      const part = buffer.subarray(start, end);
      return {
        async arrayBuffer() {
          return part.buffer.slice(part.byteOffset, part.byteOffset + part.byteLength);
        },
      };
    },
  };
}

function tempDataDirectory(files) {
  const directory = fs.mkdtempSync(path.join(os.tmpdir(), "wapatlas-"));
  for (const [name, bytes] of Object.entries(files)) {
    fs.writeFileSync(path.join(directory, name), bytes);
  }
  return directory;
}

function near(actual, expected) {
  assert.ok(Math.abs(actual - expected) < 1e-6, `${actual} is not near ${expected}`);
}

function assertApiBody(result, kind) {
  assert.deepEqual(Object.keys(result).sort(), [
    "genes", "note", "positions", "resolution", "values",
  ]);
  assert.equal(Object.prototype.toString.call(result.positions), "[object Array]");
  assert.equal(
    Object.prototype.toString.call(result.genes),
    kind === "ld" ? "[object Null]" : "[object Array]",
  );
  assert.equal(Object.prototype.toString.call(result.values), "[object Float32Array]");
  assert.equal(typeof result.resolution, "number");
  assert.equal(typeof result.note, "string");
}

function liteValues(bytes, size) {
  return {
    encoding: "base64-u8",
    size,
    data: Buffer.from(bytes).toString("base64"),
  };
}

function embeddedBurdenFiles(files) {
  const out = {};
  for (const [name, bytes] of Object.entries(files)) {
    out[name] = zlib.gzipSync(bytes).toString("base64");
  }
  return out;
}

function countingDecompressor(calls) {
  return class CountingDecompressionStream extends DecompressionStream {
    constructor(format) {
      super(format);
      calls.push(format);
    }
  };
}

function burdenLite(chrom, mask, n, start, end, positions, genes, bytes) {
  return {
    format: "wap-atlas-tiles-lite",
    version: 1,
    chromosomes: {
      [chrom]: {
        burden: {
          [mask]: {
            [String(n)]: [{
              start,
              end,
              binned: false,
              positions,
              genes,
              values: liteValues(bytes, positions.length),
            }],
          },
        },
      },
    },
  };
}

function previewEntry(bp, span, positions, values) {
  const k = Math.ceil(span / bp);
  const v = Buffer.alloc(positions.length * k, 255);
  for (const [key, value] of values || []) {
    const [i, j] = key.split(":").map(Number);
    assert.ok(i >= 0 && i < j && j < positions.length, `invalid preview pair ${key}`);
    const column = j - i - 1;
    assert.ok(column < k, `preview pair ${key} is outside the fixed row width`);
    v[i * k + column] = value;
  }
  const p = Buffer.alloc(positions.length * 4);
  positions.forEach((position, index) => p.writeUInt32LE(position, 4 * index));
  return {
    bp,
    span,
    p: p.toString("base64"),
    v: v.toString("base64"),
  };
}

function recordingLocalFile(name, bytes, calls) {
  const file = localFile(name, bytes);
  const slice = file.slice.bind(file);
  file.slice = (start, end) => {
    calls.push({ start, end });
    return slice(start, end);
  };
  return file;
}

function makeRangeFetch(files, requests) {
  return async (url, options) => {
    assert.match(url, /^data\//, "tile reads must stay on the relative data/ path");
    const name = decodeURIComponent(url.slice(5));
    const buffer = files[name];
    const range = options && options.headers && options.headers.Range;
    if (!buffer) {
      return {
        status: 404,
        headers: { get: () => null },
        async arrayBuffer() { return new ArrayBuffer(0); },
      };
    }
    assert.match(range, /^bytes=\d+-\d+$/, "every full-data read must use Range");
    const match = /^bytes=(\d+)-(\d+)$/.exec(range);
    const start = Number(match[1]);
    const end = Number(match[2]) + 1;
    if (start >= buffer.length) {
      return {
        status: 416,
        headers: { get: () => null },
        async arrayBuffer() { return new ArrayBuffer(0); },
      };
    }
    const clipped = Math.min(end, buffer.length);
    requests.push({ name, start, end: clipped });
    const part = buffer.subarray(start, clipped);
    return {
      status: 206,
      headers: {
        get(key) {
          return String(key).toLowerCase() === "content-range"
            ? `bytes ${start}-${clipped - 1}/${buffer.length}`
            : null;
        },
      },
      async arrayBuffer() {
        return part.buffer.slice(part.byteOffset, part.byteOffset + part.byteLength);
      },
    };
  };
}

const tests = [];
function test(name, fn) {
  tests.push({ name, fn });
}

test("attach indexes full local input and query reads an LD matrix", async () => {
  const files = {
    "chr2D.0.ld": matrix(
      [100, 250, 400],
      100_000,
      new Map([["0:1", 127], ["0:2", 254], ["1:2", 0]]),
    ),
    "chr2D.1000.ld": matrix([100, 400], 100_000, new Map([["0:1", 127]])),
    "chr2D.plof.1981.bc": matrix(
      [100, 250, 400],
      10_000_000,
      new Map([["0:1", 190], ["0:2", 254], ["1:2", 0]]),
    ),
    "chr2D.plof.1981.genes.tsv": genesTable([
      ["geneA", 100],
      ["geneB", 250],
      ["geneC", 400],
    ]),
  };
  tempDataDirectory(files);
  const tiles = loadTiles();
  const fileList = Object.entries(files).map(([name, bytes]) => localFile(name, bytes));
  fileList.push(localFile("README.txt", Buffer.from("ignored")));

  assert.equal(tiles.attach(fileList), 4);
  const result = await tiles.query({
    chrom: "chr2D", start: 100, end: 400, kind: "ld", width: 850,
  });

  assert.deepEqual(Array.from(result.positions), [100, 250, 400]);
  assert.equal(result.genes, null);
  assert.equal(result.resolution, 0);
  assert.match(result.note, /Local chr2D\.0\.ld/);
  assert.equal(Object.prototype.toString.call(result.values), "[object Float32Array]");
  assert.equal(result.values.length, 9);
  assert.ok(Number.isNaN(result.values[0]));
  assert.equal(result.values[1], 127 / 254);
  assert.equal(result.values[2], 1);
  assert.equal(result.values[3], 127 / 254);
  assert.ok(Number.isNaN(result.values[4]));
  assert.equal(result.values[5], 0);
  assert.equal(result.values[6], 1);
  assert.equal(result.values[7], 0);
  assert.ok(Number.isNaN(result.values[8]));
});

test("burden queries select mask and sample count and square r for r2", async () => {
  const files = {
    "chr1A.plof.1981.bc": matrix(
      [50, 150, 250],
      10_000_000,
      new Map([["0:1", 190], ["0:2", 255], ["1:2", 255]]),
    ),
    "chr1A.plof.1981.genes.tsv": genesTable([
      ["gA", 50],
      ["gB", 150],
      ["gC", 250],
    ]),
    "chr1A.protein.1965.bc": matrix(
      [10, 20],
      10_000_000,
      new Map([["0:1", 254]]),
    ),
    "chr1A.protein.1965.genes.tsv": genesTable([
      ["pA", 10],
      ["pB", 20],
    ]),
  };
  const tiles = loadTiles();
  assert.equal(tiles.attach(Object.entries(files).map(([name, bytes]) => localFile(name, bytes))), 4);

  const r = await tiles.query({
    chrom: "chr1A", start: 50, end: 250, kind: "r", mask: "plof", n: 1981,
  });
  assert.deepEqual(Array.from(r.positions), [50, 150, 250]);
  assert.deepEqual(Array.from(r.genes), ["gA", "gB", "gC"]);
  assert.equal(r.resolution, 0);
  assert.match(r.note, /Local chr1A\.plof\.1981\.bc/);
  assert.match(r.note, /burden r/);
  assert.equal(r.values.length, 9);
  near(r.values[1], 190 / 127 - 1);
  assert.ok(Number.isNaN(r.values[2]));
  assert.ok(Number.isNaN(r.values[5]));
  assert.ok(Number.isNaN(r.values[0]));

  const r2 = await tiles.query({
    chrom: "chr1A", start: 50, end: 250, kind: "r2", mask: "plof", n: 1981,
  });
  near(r2.values[1], (190 / 127 - 1) ** 2);

  const protein = await tiles.query({
    chrom: "chr1A", start: 10, end: 20, kind: "r", mask: "protein", n: 1965,
  });
  assert.deepEqual(Array.from(protein.positions), [10, 20]);
  assert.deepEqual(Array.from(protein.genes), ["pA", "pB"]);
  assert.equal(protein.values[1], 1);
  assert.match(protein.note, /chr1A\.protein\.1965\.bc/);
});

test("query keeps full resolution when positions fit and bins means above width", async () => {
  const allPairs = new Map();
  for (let i = 0; i < 10; i += 1) {
    for (let j = i + 1; j < 10; j += 1) allPairs.set(`${i}:${j}`, 254);
  }
  const files = {
    "chr2D.0.ld": matrix(
      [1, 2, 3, 4, 5, 6, 7, 8, 9, 10],
      100_000,
      allPairs,
    ),
  };
  const tiles = loadTiles();
  tiles.attach(Object.entries(files).map(([name, bytes]) => localFile(name, bytes)));

  const full = await tiles.query({
    chrom: "chr2D", start: 1, end: 10, kind: "ld", width: 10,
  });
  assert.deepEqual(Array.from(full.positions), [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]);
  assert.equal(full.values.length, 100);
  assert.ok(Number.isNaN(full.values[0]));
  assert.equal(full.values[1], 1);
  assert.equal(full.values[9], 1);
  assert.doesNotMatch(full.note, /decimated/);

  const binned = await tiles.query({
    chrom: "chr2D", start: 1, end: 10, kind: "ld", width: 4,
  });
  assert.deepEqual(Array.from(binned.positions), [1, 4, 6, 9]);
  assert.equal(binned.values.length, 16);
  assert.match(binned.note, /decimated to 4 pixel bins \(means\)/);
  assert.ok(Array.from(binned.values).every((value) => value === 1));
});

test("query uses embedded lite LD and burden windows and discloses preview", async () => {
  const lite = {
    format: "wap-atlas-tiles-lite",
    version: 1,
    chromosomes: {
      chr1A: {
        ld: [{
          start: 100,
          end: 400,
          resolution: 1000,
          preview: true,
          binned: false,
          positions: [100, 250, 400],
          values: liteValues([255, 127, 254, 127, 255, 0, 254, 0, 255], 3),
        }],
        burden: {
          plof: {
            1981: [{
              start: 100,
              end: 550,
              binned: false,
              positions: [100, 250, 400, 550],
              genes: ["geneA", "geneB", "geneC", "geneD"],
              values: liteValues([
                255, 190, 254, 255,
                190, 255, 0, 255,
                254, 0, 255, 255,
                255, 255, 255, 255,
              ], 4),
            }],
          },
        },
      },
    },
  };
  const tiles = loadTiles();

  const ld = await tiles.query({
    chrom: "chr1A", start: 100, end: 400, kind: "ld", width: 850, lite,
  });
  assert.deepEqual(Array.from(ld.positions), [100, 250, 400]);
  assert.equal(ld.genes, null);
  assert.equal(ld.resolution, 1000);
  assert.match(ld.note, /Embedded lite/);
  assert.match(ld.note, /1 kb preview/);
  assert.equal(ld.values[1], 127 / 254);
  assert.equal(ld.values[2], 1);
  assert.ok(Number.isNaN(ld.values[0]));
  assert.equal(ld.values[2 * 3 + 0], 1);

  const sub = await tiles.query({
    chrom: "chr1A", start: 100, end: 250, kind: "ld", width: 850, lite,
  });
  assert.deepEqual(Array.from(sub.positions), [100, 250]);
  assert.equal(sub.values.length, 4);
  assert.equal(sub.values[1], 127 / 254);
  assert.ok(Number.isNaN(sub.values[0]));

  const binned = await tiles.query({
    chrom: "chr1A", start: 100, end: 400, kind: "ld", width: 2, lite,
  });
  assert.deepEqual(Array.from(binned.positions), [100, 400]);
  assert.equal(binned.values.length, 4);
  near(binned.values[0], 127 / 254);
  assert.ok(Number.isNaN(binned.values[3]));
  assert.match(binned.note, /decimated to 2 pixel bins/);

  const burden = await tiles.query({
    chrom: "chr1A", start: 100, end: 550, kind: "r", mask: "plof", n: 1981, lite,
  });
  assert.deepEqual(Array.from(burden.positions), [100, 250, 400, 550]);
  assert.deepEqual(Array.from(burden.genes), ["geneA", "geneB", "geneC", "geneD"]);
  near(burden.values[1], 190 / 127 - 1);
  assert.equal(burden.values[2], 1);
  assert.ok(Number.isNaN(burden.values[3]));
  assert.ok(Number.isNaN(burden.values[15]));
  assert.match(burden.note, /burden r, mask plof, n 1981/);

  const burdenR2 = await tiles.query({
    chrom: "chr1A", start: 100, end: 550, kind: "r2", mask: "plof", n: 1981, lite,
  });
  near(burdenR2.values[1], (190 / 127 - 1) ** 2);
  assert.equal(burdenR2.values[2], 1);
});

test("query reads full data over relative HTTP Range and falls back to lite", async () => {
  const files = {
    "chr1A.0.ld": matrix(
      [100, 250, 400],
      100_000,
      new Map([["0:1", 127], ["0:2", 254], ["1:2", 0]]),
    ),
    "chr1A.plof.1981.bc": matrix(
      [100, 250],
      10_000_000,
      new Map([["0:1", 190]]),
    ),
    "chr1A.plof.1981.genes.tsv": genesTable([
      ["gA", 100],
      ["gB", 250],
    ]),
  };
  const requests = [];
  const tiles = loadTiles(makeRangeFetch(files, requests));

  const ld = await tiles.query({
    chrom: "chr1A", start: 100, end: 400, kind: "ld", width: 850,
  });
  assert.deepEqual(Array.from(ld.positions), [100, 250, 400]);
  assert.equal(ld.values[2], 1);
  assert.match(ld.note, /HTTP data\/chr1A\.0\.ld/);
  assert.ok(requests.length > 0);
  assert.ok(requests.every((request) => request.name.startsWith("chr1A")));

  const burden = await tiles.query({
    chrom: "chr1A", start: 100, end: 250, kind: "r", mask: "plof", n: 1981,
  });
  assert.deepEqual(Array.from(burden.positions), [100, 250]);
  assert.deepEqual(Array.from(burden.genes), ["gA", "gB"]);
  near(burden.values[1], 190 / 127 - 1);

  const httpsRequests = [];
  const httpsTiles = loadTiles(makeRangeFetch(files, httpsRequests), "https:");
  const httpsLd = await httpsTiles.query({
    chrom: "chr1A", start: 100, end: 400, kind: "ld", width: 850,
  });
  assert.deepEqual(Array.from(httpsLd.positions), [100, 250, 400]);
  assert.match(httpsLd.note, /HTTP data\/chr1A\.0\.ld/);
  assert.ok(httpsRequests.length > 0);

  const lite = {
    format: "wap-atlas-tiles-lite",
    version: 1,
    chromosomes: {
      chr1A: {
        ld: [{
          start: 100,
          end: 400,
          resolution: 0,
          preview: false,
          binned: false,
          positions: [100, 250, 400],
          values: liteValues([255, 127, 254, 127, 255, 0, 254, 0, 255], 3),
        }],
      },
    },
  };
  const missingFetch = loadTiles(async () => ({
    status: 404,
    headers: { get: () => null },
    async arrayBuffer() { return new ArrayBuffer(0); },
  }));
  const fallback = await missingFetch.query({
    chrom: "chr1A", start: 100, end: 400, kind: "ld", width: 850, lite,
  });
  assert.deepEqual(Array.from(fallback.positions), [100, 250, 400]);
  assert.equal(fallback.values[2], 1);
  assert.match(fallback.note, /Embedded lite/);
});

test("file protocol never fetches data files and keeps full and embedded paths", async () => {
  const fetchCalls = [];
  const fileFetch = async (url) => {
    fetchCalls.push(url);
    throw new Error("file: fetch must not be attempted");
  };
  const lite = {
    format: "wap-atlas-tiles-lite",
    version: 1,
    chromosomes: {
      chr1A: {
        ld: [{
          start: 100,
          end: 400,
          resolution: 1000,
          preview: true,
          binned: false,
          positions: [100, 250, 400],
          values: liteValues([255, 127, 254, 127, 255, 0, 254, 0, 255], 3),
        }],
        burden: burdenLite(
          "chr1A", "plof", 1981, 100, 250, [100, 250], ["gA", "gB"],
          [255, 190, 190, 255],
        ).chromosomes.chr1A.burden,
      },
    },
  };

  const embedded = loadTiles(fileFetch, "file:");
  const ld = await embedded.query({
    chrom: "chr1A", start: 100, end: 400, kind: "ld", lite,
  });
  assert.deepEqual(Array.from(ld.positions), [100, 250, 400]);
  assert.equal(ld.resolution, 1000);
  assert.match(ld.note, /Embedded lite/);
  const burden = await embedded.query({
    chrom: "chr1A", start: 100, end: 250, kind: "r", mask: "plof", n: 1981, lite,
  });
  assert.deepEqual(Array.from(burden.positions), [100, 250]);
  assert.deepEqual(Array.from(burden.genes), ["gA", "gB"]);
  assert.match(burden.note, /Embedded lite/);
  assert.equal(fetchCalls.length, 0);

  const noLiteLd = await embedded.query({
    chrom: "chr1A", start: 100, end: 400, kind: "ld",
  });
  assert.equal(noLiteLd.values.length, 0);
  assert.match(noLiteLd.note, /No local or HTTP tile data/);
  const noLiteBurden = await embedded.query({
    chrom: "chr1A", start: 100, end: 250, kind: "r", mask: "plof", n: 1981,
  });
  assert.equal(noLiteBurden.genes.length, 0);
  assert.match(noLiteBurden.note, /No local or HTTP burden data/);
  assert.equal(fetchCalls.length, 0);

  const files = {
    "chr1A.0.ld": matrix(
      [100, 250, 400],
      100_000,
      new Map([["0:1", 127], ["1:2", 254]]),
    ),
    "chr1A.plof.1981.bc": matrix(
      [100, 250],
      10_000_000,
      new Map([["0:1", 190]]),
    ),
    "chr1A.plof.1981.genes.tsv": genesTable([
      ["gA", 100],
      ["gB", 250],
    ]),
  };
  const full = loadTiles(fileFetch, "file:");
  full.attach(Object.entries(files).map(([name, bytes]) => localFile(name, bytes)));
  const fullLd = await full.query({
    chrom: "chr1A", start: 100, end: 400, kind: "ld", lite,
  });
  assert.deepEqual(Array.from(fullLd.positions), [100, 250, 400]);
  assert.equal(fullLd.resolution, 0);
  assert.match(fullLd.note, /Local chr1A\.0\.ld/);
  assert.doesNotMatch(fullLd.note, /Embedded lite/);
  const fullBurden = await full.query({
    chrom: "chr1A", start: 100, end: 250, kind: "r", mask: "plof", n: 1981, lite,
  });
  assert.deepEqual(Array.from(fullBurden.genes), ["gA", "gB"]);
  assert.match(fullBurden.note, /Local chr1A\.plof\.1981\.bc/);
  assert.equal(fetchCalls.length, 0);
});

test("LD query at a 100 kb span keeps the all-position layer", async () => {
  const files = {
    "chr6A.0.ld": matrix(
      [1, 1000, 100001],
      100_000,
      new Map([["0:1", 127], ["0:2", 254], ["1:2", 0]]),
    ),
  };
  const tiles = loadTiles();
  tiles.attach(Object.entries(files).map(([name, bytes]) => localFile(name, bytes)));
  const result = await tiles.query({
    chrom: "chr6A", start: 1, end: 100001, kind: "ld", width: 850,
  });
  assert.equal(result.resolution, 0);
  assert.match(result.note, /all-position layer/);
  assert.deepEqual(Array.from(result.positions), [1, 1000, 100001]);
});

test("burden query retries embedded lite when the full genes table is missing", async () => {
  const files = {
    "chr1A.plof.1981.bc": matrix(
      [100, 250],
      10_000_000,
      new Map([["0:1", 190]]),
    ),
  };
  const lite = burdenLite(
    "chr1A",
    "plof",
    1981,
    100,
    250,
    [100, 250],
    ["gA", "gB"],
    [255, 190, 190, 255],
  );
  const tiles = loadTiles();
  tiles.attach(Object.entries(files).map(([name, bytes]) => localFile(name, bytes)));

  const fallback = await tiles.query({
    chrom: "chr1A", start: 100, end: 250, kind: "r", mask: "plof", n: 1981, lite,
  });
  assertApiBody(fallback, "r");
  assert.deepEqual(Array.from(fallback.positions), [100, 250]);
  assert.deepEqual(Array.from(fallback.genes), ["gA", "gB"]);
  near(fallback.values[1], 190 / 127 - 1);
  assert.match(fallback.note, /Embedded lite/);
  assert.match(fallback.note, /full burden unavailable/);
  assert.match(fallback.note, /missing its genes table/);

  const noLite = await tiles.query({
    chrom: "chr1A", start: 100, end: 250, kind: "r", mask: "plof", n: 1981,
  });
  assertApiBody(noLite, "r");
  assert.deepEqual(Array.from(noLite.positions), []);
  assert.deepEqual(Array.from(noLite.genes), []);
  assert.equal(noLite.values.length, 0);
  assert.match(noLite.note, /missing its genes table/);
  assert.match(noLite.note, /no embedded lite window covers this interval/);
});

test("burden query retries embedded lite when the full matrix is unreadable", async () => {
  const files = {
    "chr1A.plof.1981.bc": Buffer.from([1, 2, 3]),
  };
  const lite = burdenLite(
    "chr1A",
    "plof",
    1981,
    100,
    250,
    [100, 250],
    ["gA", "gB"],
    [255, 190, 190, 255],
  );
  const tiles = loadTiles();
  tiles.attach(Object.entries(files).map(([name, bytes]) => localFile(name, bytes)));

  const fallback = await tiles.query({
    chrom: "chr1A", start: 100, end: 250, kind: "r2", mask: "plof", n: 1981, lite,
  });
  assertApiBody(fallback, "r2");
  assert.deepEqual(Array.from(fallback.positions), [100, 250]);
  assert.deepEqual(Array.from(fallback.genes), ["gA", "gB"]);
  near(fallback.values[1], (190 / 127 - 1) ** 2);
  assert.match(fallback.note, /Embedded lite/);
  assert.match(fallback.note, /full burden unavailable/);
  assert.match(fallback.note, /Burden tile read failed/);
});

test("embedded full burden serves r and r2 on file:// without fetching", async () => {
  const files = {
    "chr1D.plof.1981.bc": matrix(
      [100, 350, 400],
      10_000_000,
      new Map([["0:1", 190], ["0:2", 254], ["1:2", 0]]),
    ),
    "chr1D.plof.1981.genes.tsv": genesTable([
      ["gA", 100],
      ["gB", 350],
      ["gC", 400],
    ]),
  };
  const fetchCalls = [];
  const tiles = loadTiles(
    async (url) => {
      fetchCalls.push(url);
      throw new Error("embedded burden must not fetch");
    },
    "file:",
    undefined,
    embeddedBurdenFiles(files),
  );
  const r = await tiles.query({
    chrom: "chr1D", start: 100, end: 400, kind: "r", mask: "plof", n: 1981, width: 850,
  });
  assertApiBody(r, "r");
  assert.deepEqual(Array.from(r.positions), [100, 350, 400]);
  assert.deepEqual(Array.from(r.genes), ["gA", "gB", "gC"]);
  assert.equal(r.resolution, 0);
  assert.match(r.note, /^Embedded full chr1D\.plof\.1981\.bc/);
  assert.match(r.note, /burden r/);
  assert.match(r.note, /mask plof/);
  assert.match(r.note, /n 1981/);
  assert.doesNotMatch(r.note, /Local |HTTP data\/|Embedded lite/);
  near(r.values[1], 190 / 127 - 1);
  assert.equal(r.values[2], 1);
  assert.equal(r.values[5], -1);
  assert.ok(Number.isNaN(r.values[0]));

  const r2 = await tiles.query({
    chrom: "chr1D", start: 100, end: 400, kind: "r2", mask: "plof", n: 1981, width: 850,
  });
  near(r2.values[1], (190 / 127 - 1) ** 2);
  assert.match(r2.note, /burden r2/);
  assert.equal(fetchCalls.length, 0);
});

test("working local burden data takes precedence over embedded full burden", async () => {
  const localFiles = {
    "chr1D.plof.1981.bc": matrix(
      [100, 350],
      10_000_000,
      new Map([["0:1", 127]]),
    ),
    "chr1D.plof.1981.genes.tsv": genesTable([
      ["gA", 100],
      ["gB", 350],
    ]),
  };
  const embeddedFiles = {
    "chr1D.plof.1981.bc": matrix(
      [100, 350],
      10_000_000,
      new Map([["0:1", 190]]),
    ),
    "chr1D.plof.1981.genes.tsv": genesTable([
      ["gA", 100],
      ["gB", 350],
    ]),
  };
  const decompressed = [];
  const tiles = loadTiles(
    undefined,
    undefined,
    undefined,
    embeddedBurdenFiles(embeddedFiles),
    countingDecompressor(decompressed),
  );
  tiles.attach(Object.entries(localFiles).map(([name, bytes]) => localFile(name, bytes)));

  const result = await tiles.query({
    chrom: "chr1D", start: 100, end: 350, kind: "r", mask: "plof", n: 1981, width: 850,
  });
  assertApiBody(result, "r");
  assert.match(result.note, /^Local chr1D\.plof\.1981\.bc/);
  assert.doesNotMatch(result.note, /Embedded/);
  assert.equal(result.values[1], 0);
  assert.equal(decompressed.length, 0);
});

test("working HTTP burden data takes precedence over embedded full burden", async () => {
  const httpFiles = {
    "chr1D.plof.1981.bc": matrix(
      [100, 350],
      10_000_000,
      new Map([["0:1", 254]]),
    ),
    "chr1D.plof.1981.genes.tsv": genesTable([
      ["gA", 100],
      ["gB", 350],
    ]),
  };
  const embeddedFiles = {
    "chr1D.plof.1981.bc": matrix(
      [100, 350],
      10_000_000,
      new Map([["0:1", 190]]),
    ),
    "chr1D.plof.1981.genes.tsv": genesTable([
      ["gA", 100],
      ["gB", 350],
    ]),
  };
  const requests = [];
  const decompressed = [];
  const tiles = loadTiles(
    makeRangeFetch(httpFiles, requests),
    undefined,
    undefined,
    embeddedBurdenFiles(embeddedFiles),
    countingDecompressor(decompressed),
  );

  const result = await tiles.query({
    chrom: "chr1D", start: 100, end: 350, kind: "r", mask: "plof", n: 1981, width: 850,
  });
  assertApiBody(result, "r");
  assert.match(result.note, /^HTTP data\/chr1D\.plof\.1981\.bc/);
  assert.doesNotMatch(result.note, /Embedded/);
  assert.equal(result.values[1], 1);
  assert.ok(requests.length > 0);
  assert.equal(decompressed.length, 0);
});

test("embedded burden keys never mix mask, n, or a neighboring genes table", async () => {
  const files = {
    "chr1E.plof.1981.bc": matrix(
      [100, 350],
      10_000_000,
      new Map([["0:1", 190]]),
    ),
    "chr1E.plof.1981.genes.tsv": genesTable([
      ["gA", 100],
      ["gB", 350],
    ]),
    "chr1E.plof.1980.bc": matrix(
      [200, 400],
      10_000_000,
      new Map([["0:1", 254]]),
    ),
    "chr1E.protein.1981.bc": matrix(
      [500, 700],
      10_000_000,
      new Map([["0:1", 127]]),
    ),
    "chr1E.protein.1981.genes.tsv": genesTable([
      ["pA", 500],
      ["pB", 700],
    ]),
  };
  const lite = burdenLite(
    "chr1E",
    "plof",
    1980,
    200,
    400,
    [200, 400],
    ["liteA", "liteB"],
    [255, 190, 190, 255],
  );
  const decompressed = [];
  const tiles = loadTiles(
    undefined,
    undefined,
    undefined,
    embeddedBurdenFiles(files),
    countingDecompressor(decompressed),
  );

  const unpaired = await tiles.query({
    chrom: "chr1E", start: 200, end: 400, kind: "r", mask: "plof", n: 1980, lite,
  });
  assertApiBody(unpaired, "r");
  assert.deepEqual(Array.from(unpaired.genes), ["liteA", "liteB"]);
  assert.match(unpaired.note, /^Embedded lite /);
  assert.doesNotMatch(unpaired.note, /Embedded full/);
  assert.equal(decompressed.length, 0);

  const protein = await tiles.query({
    chrom: "chr1E", start: 500, end: 700, kind: "r2", mask: "protein", n: 1981, width: 850,
  });
  assertApiBody(protein, "r2");
  assert.deepEqual(Array.from(protein.positions), [500, 700]);
  assert.deepEqual(Array.from(protein.genes), ["pA", "pB"]);
  assert.match(protein.note, /^Embedded full chr1E\.protein\.1981\.bc/);
  assert.match(protein.note, /mask protein/);
  assert.match(protein.note, /n 1981/);
  assert.equal(protein.values[1], 0);

  const plof = await tiles.query({
    chrom: "chr1E", start: 100, end: 350, kind: "r", mask: "plof", n: 1981, width: 850,
  });
  assert.deepEqual(Array.from(plof.genes), ["gA", "gB"]);
  assert.match(plof.note, /^Embedded full chr1E\.plof\.1981\.bc/);
  near(plof.values[1], 190 / 127 - 1);
});

test("embedded burden decodes requested pairs lazily and bounds its cache", async () => {
  const chroms = ["chr1A", "chr1B", "chr1C", "chr1D", "chr1E"];
  const files = {};
  for (const chrom of chroms) {
    files[`${chrom}.plof.1981.bc`] = matrix(
      [100, 350],
      10_000_000,
      new Map([["0:1", 190]]),
    );
    files[`${chrom}.plof.1981.genes.tsv`] = genesTable([
      ["gA", 100],
      ["gB", 350],
    ]);
  }
  const decompressed = [];
  const tiles = loadTiles(
    undefined,
    undefined,
    undefined,
    embeddedBurdenFiles(files),
    countingDecompressor(decompressed),
  );
  const queryChrom = (chrom) => tiles.query({
    chrom, start: 100, end: 350, kind: "r", mask: "plof", n: 1981, width: 850,
  });

  const first = await queryChrom(chroms[0]);
  assert.deepEqual(Array.from(first.genes), ["gA", "gB"]);
  assert.equal(decompressed.length, 2);

  const repeated = await queryChrom(chroms[0]);
  assert.deepEqual(Array.from(repeated.genes), ["gA", "gB"]);
  assert.equal(decompressed.length, 2);

  for (const chrom of chroms.slice(1)) {
    const result = await queryChrom(chrom);
    assert.deepEqual(Array.from(result.positions), [100, 350]);
  }
  assert.equal(decompressed.length, 10);

  const evicted = await queryChrom(chroms[0]);
  assert.deepEqual(Array.from(evicted.genes), ["gA", "gB"]);
  assert.equal(decompressed.length, 12);
});

test("embedded full burden replaces a nonworking local full burden", async () => {
  const localFiles = {
    "chr1F.plof.1981.bc": Buffer.from([1, 2, 3]),
  };
  const embeddedFiles = {
    "chr1F.plof.1981.bc": matrix(
      [100, 350],
      10_000_000,
      new Map([["0:1", 190]]),
    ),
    "chr1F.plof.1981.genes.tsv": genesTable([
      ["gA", 100],
      ["gB", 350],
    ]),
  };
  const tiles = loadTiles(
    undefined,
    undefined,
    undefined,
    embeddedBurdenFiles(embeddedFiles),
  );
  tiles.attach(Object.entries(localFiles).map(([name, bytes]) => localFile(name, bytes)));

  const result = await tiles.query({
    chrom: "chr1F", start: 100, end: 350, kind: "r", mask: "plof", n: 1981, width: 850,
  });
  assertApiBody(result, "r");
  assert.deepEqual(Array.from(result.genes), ["gA", "gB"]);
  assert.match(result.note, /^Embedded full chr1F\.plof\.1981\.bc/);
  near(result.values[1], 190 / 127 - 1);
});

test("malformed embedded full burden falls back to lite with a truthful note", async () => {
  const burdenFiles = {
    "chr1G.plof.1981.bc": "not base64!",
    "chr1G.plof.1981.genes.tsv": zlib.gzipSync(genesTable([
      ["gA", 200],
      ["gB", 400],
    ])).toString("base64"),
  };
  const lite = burdenLite(
    "chr1G",
    "plof",
    1981,
    200,
    400,
    [200, 400],
    ["liteA", "liteB"],
    [255, 190, 190, 255],
  );
  const fetchCalls = [];
  const tiles = loadTiles(
    async (url) => {
      fetchCalls.push(url);
      throw new Error("malformed embedded burden must not fetch");
    },
    "file:",
    undefined,
    burdenFiles,
  );

  const result = await tiles.query({
    chrom: "chr1G", start: 200, end: 400, kind: "r", mask: "plof", n: 1981, lite,
  });
  assertApiBody(result, "r");
  assert.deepEqual(Array.from(result.genes), ["liteA", "liteB"]);
  assert.match(result.note, /^Embedded lite /);
  assert.match(result.note, /Embedded full burden open failed/);
  assert.match(result.note, /base64 decode failed/);
  assert.match(result.note, /using embedded lite/);
  assert.equal(fetchCalls.length, 0);
});

test("embedded full burden takes precedence over lite when both cover", async () => {
  const files = {
    "chr1H.plof.1981.bc": matrix(
      [100, 350],
      10_000_000,
      new Map([["0:1", 190]]),
    ),
    "chr1H.plof.1981.genes.tsv": genesTable([
      ["fullA", 100],
      ["fullB", 350],
    ]),
  };
  const lite = burdenLite(
    "chr1H",
    "plof",
    1981,
    100,
    350,
    [100, 350],
    ["liteA", "liteB"],
    [255, 254, 254, 255],
  );
  const tiles = loadTiles(undefined, "file:", undefined, embeddedBurdenFiles(files));

  const result = await tiles.query({
    chrom: "chr1H", start: 100, end: 350, kind: "r", mask: "plof", n: 1981, lite,
  });
  assertApiBody(result, "r");
  assert.deepEqual(Array.from(result.genes), ["fullA", "fullB"]);
  assert.match(result.note, /^Embedded full chr1H\.plof\.1981\.bc/);
  assert.doesNotMatch(result.note, /Embedded lite/);
  near(result.values[1], 190 / 127 - 1);
});

test("query returns empty arrays and a note for missing data", async () => {
  const tiles = loadTiles();
  const ld = await tiles.query({ chrom: "chr7D", start: 1, end: 100, kind: "ld" });
  assert.deepEqual(Array.from(ld.positions), []);
  assert.equal(ld.genes, null);
  assert.equal(ld.values.length, 0);
  assert.equal(ld.resolution, 0);
  assert.match(ld.note, /No local or HTTP tile data/);

  const burden = await tiles.query({ chrom: "chr7D", start: 1, end: 100, kind: "r" });
  assert.deepEqual(Array.from(burden.positions), []);
  assert.deepEqual(Array.from(burden.genes), []);
  assert.equal(burden.values.length, 0);
  assert.match(burden.note, /No local or HTTP burden data/);

  const invalid = await tiles.query({ chrom: "chr7D", start: 200, end: 100, kind: "ld" });
  assert.equal(invalid.values.length, 0);
  assert.match(invalid.note, /Invalid genomic interval/);
});

test("query reads a local tile with bounded byte slices instead of the whole file", async () => {
  const positions = Array.from({ length: 1500 }, (_, index) => index * 1000 + 1);
  const values = new Map();
  for (let i = 0; i < positions.length; i += 1) {
    for (let j = i + 1; j < positions.length; j += 1) {
      if (positions[j] - positions[i] > 100_000) break;
      values.set(`${i}:${j}`, 254);
    }
  }
  const bytes = matrix(positions, 100_000, values);
  const calls = [];
  const tiles = loadTiles();
  tiles.attach([recordingLocalFile("chr3A.0.ld", bytes, calls)]);

  const result = await tiles.query({
    chrom: "chr3A", start: 1, end: 4001, kind: "ld", width: 850,
  });
  assert.deepEqual(Array.from(result.positions), [1, 1001, 2001, 3001, 4001]);
  assert.equal(result.values[1], 1);
  assert.ok(calls.length > 0);
  assert.ok(calls.some((call) => call.start === 0 && call.end === 64 * 1024));
  assert.ok(calls.every((call) => call.end - call.start <= 64 * 1024));
  assert.ok(calls.every((call) => call.end <= 64 * 1024));
  const readBytes = calls.reduce((total, call) => total + call.end - call.start, 0);
  assert.ok(readBytes < bytes.length);
});

test("query handles a 100 kb extended full matrix with the original API body", async () => {
  const positions = Array.from({ length: 1000 }, (_, index) => 100 * (index + 1));
  const bytes = matrix(positions, 100_000, 254);
  const tiles = loadTiles();
  tiles.attach([localFile("chr4A.0.ld", bytes)]);

  const started = Date.now();
  const result = await tiles.query({
    chrom: "chr4A", start: 1, end: 100_000, kind: "ld", width: 850,
  });
  const elapsed = Date.now() - started;
  assertApiBody(result, "ld");
  assert.equal(result.positions.length, 850);
  assert.equal(result.values.length, 850 * 850);
  assert.equal(result.values[850], 1);
  assert.match(result.note, /Local chr4A\.0\.ld/);
  assert.match(result.note, /decimated to 850 pixel bins/);
  assert.ok(elapsed < 5000, `100 kb extended query took ${elapsed} ms`);
});

test("query handles long-spanned burden pairs through the 10 Mb boundary", async () => {
  const files = {
    "chr1D.plof.1981.bc": matrix(
      [1, 5_000_000, 10_000_001],
      10_000_000,
      new Map([["0:1", 190], ["0:2", 254], ["1:2", 0]]),
    ),
    "chr1D.plof.1981.genes.tsv": genesTable([
      ["g1", 1],
      ["g2", 5_000_000],
      ["g3", 10_000_001],
    ]),
  };
  const tiles = loadTiles();
  tiles.attach(Object.entries(files).map(([name, bytes]) => localFile(name, bytes)));

  const result = await tiles.query({
    chrom: "chr1D", start: 1, end: 10_000_001, kind: "r", mask: "plof", n: 1981,
  });
  assert.deepEqual(Array.from(result.positions), [1, 5_000_000, 10_000_001]);
  assert.deepEqual(Array.from(result.genes), ["g1", "g2", "g3"]);
  near(result.values[1], 190 / 127 - 1);
  assert.equal(result.values[2], 1);
  assert.equal(result.values[5], -1);
  assert.ok(Number.isNaN(result.values[0]));
});

test("query falls back to a finer layer and discloses a shorter pair limit", async () => {
  const files = {
    "chr1D.0.ld": matrix(
      [1, 50_000, 150_000],
      100_000,
      new Map([["0:1", 127], ["1:2", 254]]),
    ),
  };
  const tiles = loadTiles();
  tiles.attach(Object.entries(files).map(([name, bytes]) => localFile(name, bytes)));

  const result = await tiles.query({
    chrom: "chr1D", start: 1, end: 150_000, kind: "ld", width: 850,
  });
  assert.deepEqual(Array.from(result.positions), [1, 50_000, 150_000]);
  assert.equal(result.resolution, 0);
  assert.equal(result.values[1], 127 / 254);
  assert.equal(result.values[5], 1);
  assert.ok(Number.isNaN(result.values[2]));
  assert.match(result.note, /pairs limited to 100000 bp/);
});

test("query honors inclusive interval edges and sparse upper-triangle offsets", async () => {
  const files = {
    "chr1B.0.ld": matrix(
      [1, 100_000, 100_002],
      100_000,
      new Map([["0:1", 127], ["1:2", 254]]),
    ),
  };
  const tiles = loadTiles();
  tiles.attach(Object.entries(files).map(([name, bytes]) => localFile(name, bytes)));

  const all = await tiles.query({
    chrom: "chr1B", start: 1, end: 100_002, kind: "ld", width: 850,
  });
  assert.deepEqual(Array.from(all.positions), [1, 100_000, 100_002]);
  assert.equal(all.values[1], 127 / 254);
  assert.equal(all.values[5], 1);
  assert.ok(Number.isNaN(all.values[2]));
  assert.ok(Number.isNaN(all.values[0]));

  const left = await tiles.query({
    chrom: "chr1B", start: 1, end: 100_000, kind: "ld", width: 850,
  });
  assert.deepEqual(Array.from(left.positions), [1, 100_000]);
  assert.equal(left.values.length, 4);
  assert.equal(left.values[1], 127 / 254);

  const right = await tiles.query({
    chrom: "chr1B", start: 100_000, end: 100_002, kind: "ld", width: 850,
  });
  assert.deepEqual(Array.from(right.positions), [100_000, 100_002]);
  assert.equal(right.values[1], 1);
});

test("preview LD selects the finest spanning level with real marker coordinates", async () => {
  const preview = {
    chr1D: [
      previewEntry(2_000_000, 100_000_000, [1, 1000], new Map([["0:1", 200]])),
      previewEntry(80_000, 1_000_000, [1, 1000], new Map([["0:1", 220]])),
      previewEntry(15_000, 100_000, [1, 1000], new Map([["0:1", 240]])),
      previewEntry(400_000, 10_000_000, [1, 1000], new Map([["0:1", 230]])),
    ],
  };
  const tiles = loadTiles(undefined, undefined, preview);
  const cases = [
    [100_000, 15_000, 100_000, 240],
    [100_001, 80_000, 1_000_000, 220],
    [1_000_000, 80_000, 1_000_000, 220],
    [1_000_001, 400_000, 10_000_000, 230],
    [10_000_000, 400_000, 10_000_000, 230],
    [10_000_001, 2_000_000, 100_000_000, 200],
    [100_000_000, 2_000_000, 100_000_000, 200],
  ];
  for (const [span, bp, levelSpan, byte] of cases) {
    const result = await tiles.query({
      chrom: "chr1D", start: 1, end: 1 + span, kind: "ld", width: 850,
    });
    assert.deepEqual(Array.from(result.positions), [1, 1000]);
    assert.equal(result.resolution, bp);
    near(result.values[1], byte / 254);
    assert.ok(Number.isNaN(result.values[0]));
    assert.ok(Number.isNaN(result.values[3]));
    assert.match(result.note, /^Sampled LD preview/);
    assert.match(result.note, new RegExp(`${bp} bp spacing`));
    assert.match(result.note, new RegExp(`pairs limited to ${levelSpan} bp`));
    assert.match(result.note, /load full data for all LD/);
  }

  const none = await tiles.query({
    chrom: "chr1D", start: 1, end: 100_000_002, kind: "ld", width: 850,
  });
  assert.deepEqual(Array.from(none.positions), []);
  assert.equal(none.values.length, 0);
  assert.match(none.note, /Sampled LD preview/);
  assert.match(none.note, /load the full data folder for all LD/);
});

test("preview LD slices fixed rows at actual coordinates and keeps missing pairs NaN", async () => {
  const entry = previewEntry(
    15_000,
    100_000,
    [100, 20_000, 40_000],
    new Map([["0:1", 127], ["0:2", 255], ["1:2", 254]]),
  );
  const tiles = loadTiles(undefined, undefined, { chr1D: [entry] });

  const all = await tiles.query({
    chrom: "chr1D", start: 100, end: 40_000, kind: "ld", width: 850,
  });
  assert.deepEqual(Array.from(all.positions), [100, 20_000, 40_000]);
  assert.equal(all.values.length, 9);
  assert.ok(Number.isNaN(all.values[0]));
  assert.equal(all.values[1], 127 / 254);
  assert.ok(Number.isNaN(all.values[2]));
  assert.equal(all.values[3], 127 / 254);
  assert.ok(Number.isNaN(all.values[4]));
  assert.equal(all.values[5], 1);
  assert.ok(Number.isNaN(all.values[6]));
  assert.equal(all.values[7], 1);
  assert.ok(Number.isNaN(all.values[8]));

  const left = await tiles.query({
    chrom: "chr1D", start: 100, end: 20_000, kind: "ld", width: 850,
  });
  assert.deepEqual(Array.from(left.positions), [100, 20_000]);
  assert.equal(left.values[1], 127 / 254);

  const right = await tiles.query({
    chrom: "chr1D", start: 20_000, end: 40_000, kind: "ld", width: 850,
  });
  assert.deepEqual(Array.from(right.positions), [20_000, 40_000]);
  assert.equal(right.values[1], 1);

  const binned = await tiles.query({
    chrom: "chr1D", start: 100, end: 40_000, kind: "ld", width: 2,
  });
  assert.deepEqual(Array.from(binned.positions), [100, 40_000]);
  assert.equal(binned.values.length, 4);
  near(binned.values[0], 127 / 254);
  assert.equal(binned.values[1], 1);
  assert.equal(binned.values[2], 1);
  assert.ok(Number.isNaN(binned.values[3]));
  assert.match(binned.note, /^Sampled LD preview/);
  assert.match(binned.note, /decimated to 2 pixel bins \(means\)/);
});

test("preview LD keeps the last stored forward column at the level span boundary", async () => {
  const positions = Array.from({ length: 26 }, (_, index) => 1 + index * 400_000);
  const preview = {
    chr1D: [previewEntry(
      400_000, 10_000_000, positions, new Map([["0:25", 254]]),
    )],
  };
  const tiles = loadTiles(undefined, undefined, preview);
  const result = await tiles.query({
    chrom: "chr1D", start: 1, end: 10_000_001, kind: "ld", width: 850,
  });
  assert.deepEqual(Array.from(result.positions), positions);
  assert.equal(result.values.length, 26 * 26);
  assert.equal(result.values[25], 1);
  assert.equal(result.values[26 * 25], 1);
  assert.ok(Number.isNaN(result.values[26 * 0 + 1]));
  assert.match(result.note, /400000 bp spacing/);
  assert.match(result.note, /pairs limited to 10000000 bp/);
});

test("preview LD never replaces real full, embedded lite, or burden results", async () => {
  const preview = {
    chr1D: [previewEntry(
      15_000, 100_000, [100, 20_000], new Map([["0:1", 254]]),
    )],
  };

  const fullFiles = {
    "chr1D.0.ld": matrix(
      [100, 20_000], 100_000, new Map([["0:1", 127]]),
    ),
  };
  const full = loadTiles(undefined, undefined, preview);
  full.attach([localFile("chr1D.0.ld", fullFiles["chr1D.0.ld"])]);
  const real = await full.query({
    chrom: "chr1D", start: 100, end: 20_000, kind: "ld", width: 850,
  });
  assert.deepEqual(Array.from(real.positions), [100, 20_000]);
  assert.equal(real.values[1], 127 / 254);
  assert.match(real.note, /Local chr1D\.0\.ld/);
  assert.doesNotMatch(real.note, /Sampled LD preview/);

  const oneHit = loadTiles(undefined, undefined, preview);
  oneHit.attach([
    localFile("chr1D.0.ld", matrix([100], 100_000, new Map())),
  ]);
  const single = await oneHit.query({
    chrom: "chr1D", start: 100, end: 20_000, kind: "ld", width: 850,
  });
  assert.deepEqual(Array.from(single.positions), [100]);
  assert.match(single.note, /Local chr1D\.0\.ld/);
  assert.doesNotMatch(single.note, /Sampled LD preview/);

  const outside = loadTiles(undefined, undefined, preview);
  outside.attach([
    localFile("chr1D.0.ld", matrix([900_000], 100_000, new Map())),
  ]);
  const noCoveringFull = await outside.query({
    chrom: "chr1D", start: 100, end: 20_000, kind: "ld", width: 850,
  });
  assert.deepEqual(Array.from(noCoveringFull.positions), [100, 20_000]);
  assert.match(noCoveringFull.note, /^Sampled LD preview/);
  assert.doesNotMatch(noCoveringFull.note, /Local chr1D/);

  const lite = {
    format: "wap-atlas-tiles-lite",
    version: 1,
    chromosomes: {
      chr1D: {
        ld: [{
          start: 100,
          end: 40_000,
          resolution: 0,
          preview: false,
          binned: false,
          positions: [100, 20_000, 40_000],
          values: liteValues([255, 127, 254, 127, 255, 0, 254, 0, 255], 3),
        }],
      },
    },
  };
  const embedded = await loadTiles(undefined, undefined, preview).query({
    chrom: "chr1D", start: 100, end: 40_000, kind: "ld", width: 850, lite,
  });
  assert.deepEqual(Array.from(embedded.positions), [100, 20_000, 40_000]);
  assert.match(embedded.note, /Embedded lite/);
  assert.doesNotMatch(embedded.note, /Sampled LD preview/);

  const emptyLite = {
    format: "wap-atlas-tiles-lite",
    version: 1,
    chromosomes: {
      chr1D: {
        ld: [{
          start: 100,
          end: 40_000,
          resolution: 0,
          preview: false,
          binned: false,
          positions: [50_000],
          values: liteValues([255], 1),
        }],
      },
    },
  };
  const emptyWindow = await loadTiles(undefined, undefined, preview).query({
    chrom: "chr1D", start: 100, end: 20_000, kind: "ld", width: 850, lite: emptyLite,
  });
  assert.deepEqual(Array.from(emptyWindow.positions), []);
  assert.match(emptyWindow.note, /Embedded lite chr1D \[100,40000\] has no LD positions/);
  assert.doesNotMatch(emptyWindow.note, /Sampled LD preview/);

  const burden = await loadTiles(undefined, undefined, preview).query({
    chrom: "chr1D", start: 100, end: 20_000, kind: "r", mask: "plof", n: 1981,
  });
  assert.deepEqual(Array.from(burden.positions), []);
  assert.deepEqual(Array.from(burden.genes), []);
  assert.match(burden.note, /No local or HTTP burden data/);
  assert.doesNotMatch(burden.note, /Sampled LD preview/);
});

test("preview LD requests the full folder for uncovered intervals and fewer than two markers", async () => {
  const preview = {
    chr1D: [previewEntry(
      15_000, 100_000, [100, 20_000], new Map([["0:1", 254]]),
    )],
  };
  const tiles = loadTiles(undefined, undefined, preview);
  const cases = [
    ["chr2D", 100, 20_000, /does not cover/],
    ["chr1D", 100, 100, /fewer than 2 markers/],
    ["chr1D", 50, 60, /fewer than 2 markers/],
    ["chr1D", 1, 1_000_000, /does not cover/],
  ];
  for (const [chrom, start, end, reason] of cases) {
    const result = await tiles.query({
      chrom, start, end, kind: "ld", width: 850,
    });
    assert.deepEqual(Array.from(result.positions), []);
    assert.equal(result.genes, null);
    assert.equal(result.values.length, 0);
    assert.equal(result.resolution, 0);
    assert.match(result.note, /^Sampled LD preview/);
    assert.match(result.note, reason);
    assert.match(result.note, /load the full data folder for all LD/);
  }
});

test("preview LD decodes only the requested chromosome and level and does not fetch", async () => {
  const valid = previewEntry(
    15_000, 100_000, [100, 20_000], new Map([["0:1", 254]]),
  );
  const invalid = {
    bp: 80_000,
    span: 1_000_000,
    p: "not base64!",
    v: "not base64!",
  };
  const preview = {
    chr1D: [valid, invalid],
    chr2D: [{ ...invalid, bp: 15_000, span: 100_000 }],
  };
  const fetchCalls = [];
  const fileFetch = async (url) => {
    fetchCalls.push(url);
    throw new Error("preview fallback must not fetch");
  };
  const tiles = loadTiles(fileFetch, "file:", preview);
  const result = await tiles.query({
    chrom: "chr1D", start: 100, end: 20_000, kind: "ld", width: 850,
  });
  assert.deepEqual(Array.from(result.positions), [100, 20_000]);
  assert.equal(result.values[1], 1);
  assert.match(result.note, /^Sampled LD preview/);
  assert.match(result.note, /15000 bp spacing/);
  assert.equal(fetchCalls.length, 0);

  const failed = await tiles.query({
    chrom: "chr2D", start: 100, end: 20_000, kind: "ld", width: 850,
  });
  assert.deepEqual(Array.from(failed.positions), []);
  assert.match(failed.note, /^Sampled LD preview failed/);
  assert.match(failed.note, /load the full data folder for all LD/);
  assert.equal(fetchCalls.length, 0);
});

test("fine LD selects a 50 kb layer at 100 Mb and clips rendered pairs to 10 Mb", async () => {
  const files = {
    "chrFine.50000.ld": matrix(
      [1, 10_000_001, 20_000_001],
      20_000_000,
      new Map([["0:1", 127], ["0:2", 63], ["1:2", 200]]),
    ),
    "chrFine.100000.ld": matrix([1, 2, 3], 100_000_000, new Map([["0:1", 254]])),
  };
  const tiles = loadTiles();
  tiles.attach(Object.entries(files).map(([name, bytes]) => localFile(name, bytes)));

  const result = await tiles.query({
    chrom: "chrFine", start: 1, end: 100_000_001, kind: "ld", width: 850, fineLd: true,
  });
  assert.deepEqual(Array.from(result.positions), [1, 10_000_001, 20_000_001]);
  assert.equal(result.resolution, 50_000);
  assert.equal(result.maxDistance, 10_000_000);
  assert.equal(result.genes, null);
  near(result.values[1], 127 / 254);
  assert.ok(Number.isNaN(result.values[2]));
  near(result.values[5], 200 / 254);
  near(result.values[3], 127 / 254);
  assert.ok(Number.isNaN(result.values[6]));
  assert.ok(Number.isNaN(result.values[0]));
  assert.match(result.note, /Local chrFine\.50000\.ld/);
  assert.match(result.note, /pairs limited to 10000000 bp/);

  const old = await tiles.query({
    chrom: "chrFine", start: 1, end: 100_000_001, kind: "ld", width: 850,
  });
  assertApiBody(old, "ld");
  assert.equal(old.resolution, 100_000);
  assert.equal(Object.prototype.hasOwnProperty.call(old, "maxDistance"), false);
});

test("fine LD targets 10 Mb with 5 kb, 1 Mb with all-position, and 100 kb with all-position", async () => {
  const files = {
    "chrTen.5000.ld": matrix([1, 1_000_001], 1_000_000, 254),
    "chrTen.50000.ld": matrix([1, 2], 10_000_000, 254),
    "chrTen.100000.ld": matrix([1, 2], 100_000_000, 254),
    "chrOne.0.ld": matrix([1, 500_001], 100_000, 254),
    "chrOne.1000.ld": matrix([1, 2], 100_000, 254),
    "chrHundred.0.ld": matrix([1, 50_001], 100_000, 254),
  };
  const tiles = loadTiles();
  tiles.attach(Object.entries(files).map(([name, bytes]) => localFile(name, bytes)));

  const ten = await tiles.query({
    chrom: "chrTen", start: 1, end: 10_000_001, kind: "ld", width: 850, fineLd: true,
  });
  assert.deepEqual(Array.from(ten.positions), [1, 1_000_001]);
  assert.equal(ten.resolution, 5_000);
  assert.equal(ten.maxDistance, 1_000_000);

  const one = await tiles.query({
    chrom: "chrOne", start: 1, end: 1_000_001, kind: "ld", width: 850, fineLd: true,
  });
  assert.deepEqual(Array.from(one.positions), [1, 500_001]);
  assert.equal(one.resolution, 0);
  assert.equal(one.maxDistance, 100_000);

  const hundred = await tiles.query({
    chrom: "chrHundred", start: 1, end: 100_001, kind: "ld", width: 850, fineLd: true,
  });
  assert.deepEqual(Array.from(hundred.positions), [1, 50_001]);
  assert.equal(hundred.resolution, 0);
  assert.equal(hundred.maxDistance, 100_000);
});

test("fine LD skips an oversized all-position layer and safely bins an oversized 50 kb layer", async () => {
  const allPositions = Array.from({ length: 4097 }, (_, index) => 1 + index * 200);
  const wholePositions = Array.from({ length: 4100 }, (_, index) => 1 + index * 50_000);
  const files = {
    "chrAll.0.ld": matrix(allPositions, 100_000, 254),
    "chrAll.1000.ld": matrix([1, 1_000_001], 100_000, 254),
    "chrWhole.50000.ld": matrix(wholePositions, 10_000_000, 254),
  };
  const preview = {
    chrWhole: [previewEntry(
      400_000, 10_000_000, [1, 400_001, 20_000_001], [["0:1", 127]],
    )],
  };
  const tiles = loadTiles(undefined, undefined, preview);
  tiles.attach(Object.entries(files).map(([name, bytes]) => localFile(name, bytes)));

  const one = await tiles.query({
    chrom: "chrAll", start: 1, end: 1_000_001, kind: "ld", width: 850, fineLd: true,
  });
  assert.deepEqual(Array.from(one.positions), [1, 1_000_001]);
  assert.equal(one.resolution, 1_000);
  assert.equal(one.maxDistance, 100_000);
  assert.match(one.note, /Local chrAll\.1000\.ld/);
  assert.match(one.note, /pairs limited to 100000 bp/);

  const whole = await tiles.query({
    chrom: "chrWhole", start: 1, end: 205_000_001, kind: "ld", width: 850, fineLd: true,
  });
  assert.ok(whole.positions.length > 1);
  assert.ok(whole.positions.length <= 850);
  assert.equal(whole.values.length, whole.positions.length ** 2);
  assert.equal(whole.resolution, 50_000);
  assert.equal(whole.maxDistance, 10_000_000);
  assert.match(whole.note, /Local chrWhole\.50000\.ld/);
  assert.match(whole.note, /decimated/);
  assert.match(whole.note, /pairs limited to 10000000 bp/);
  assert.doesNotMatch(whole.note, /Sampled LD preview/);
});

test("fine LD uses a coarser viable full layer before preview and clips to 10 Mb", async () => {
  const files = {
    "chrFallback.100000.ld": matrix(
      [1, 10_000_001, 20_000_001],
      20_000_000,
      new Map([["0:1", 127], ["0:2", 63], ["1:2", 200]]),
    ),
  };
  const preview = {
    chrFallback: [previewEntry(
      400_000, 10_000_000, [1, 400_001, 20_000_001], [["0:1", 127]],
    )],
  };
  const tiles = loadTiles(undefined, undefined, preview);
  tiles.attach(Object.entries(files).map(([name, bytes]) => localFile(name, bytes)));

  const result = await tiles.query({
    chrom: "chrFallback", start: 1, end: 100_000_001, kind: "ld", width: 850, fineLd: true,
  });
  assert.deepEqual(Array.from(result.positions), [1, 10_000_001, 20_000_001]);
  assert.equal(result.resolution, 100_000);
  assert.equal(result.maxDistance, 10_000_000);
  near(result.values[1], 127 / 254);
  assert.ok(Number.isNaN(result.values[2]));
  near(result.values[5], 200 / 254);
  assert.match(result.note, /Local chrFallback\.100000\.ld/);
  assert.match(result.note, /pairs limited to 10000000 bp/);
  assert.doesNotMatch(result.note, /Sampled LD preview/);
});

test("fine LD prefers applicable embedded lite and clips pairs at embedded support", async () => {
  const preview = {
    chrLite: [previewEntry(15_000, 100_000, [1, 50_001], [["0:1", 254]])],
  };
  const lite = {
    format: "wap-atlas-tiles-lite",
    version: 1,
    chromosomes: {
      chrLite: {
        ld: [{
          start: 1,
          end: 1_000_001,
          resolution: 0,
          preview: false,
          binned: false,
          positions: [1, 50_001, 1_000_001],
          values: liteValues([
            255, 127, 63,
            127, 255, 200,
            63, 200, 255,
          ], 3),
        }],
      },
    },
  };
  const tiles = loadTiles(undefined, undefined, preview);

  const result = await tiles.query({
    chrom: "chrLite", start: 1, end: 1_000_001, kind: "ld", width: 850,
    fineLd: true, lite,
  });
  assert.deepEqual(Array.from(result.positions), [1, 50_001, 1_000_001]);
  assert.equal(result.resolution, 0);
  assert.equal(result.maxDistance, 100_000);
  near(result.values[1], 127 / 254);
  assert.ok(Number.isNaN(result.values[2]));
  assert.ok(Number.isNaN(result.values[5]));
  assert.ok(Number.isNaN(result.values[0]));
  assert.match(result.note, /Embedded lite/);
  assert.match(result.note, /pairs limited to 100000 bp/);
  assert.doesNotMatch(result.note, /Sampled LD preview/);
});

test("fine LD skips an embedded lite window that misses the target and uses target-matched preview", async () => {
  const lite = {
    format: "wap-atlas-tiles-lite",
    version: 1,
    chromosomes: {
      chrPreview: {
        ld: [{
          start: 1,
          end: 100_000_001,
          resolution: 0,
          preview: false,
          binned: false,
          positions: [1, 100_000_001],
          values: liteValues([255, 127, 127, 255], 2),
        }],
      },
    },
  };
  const preview = {
    chrPreview: [
      previewEntry(15_000, 100_000, [1, 50_001], [["0:1", 254]]),
      previewEntry(80_000, 1_000_000, [1, 50_001], [["0:1", 254]]),
      previewEntry(
        400_000,
        10_000_000,
        [1, 9_000_001, 20_000_001],
        new Map([["0:1", 127], ["0:2", 63], ["1:2", 200]]),
      ),
      previewEntry(2_000_000, 100_000_000, [1, 2], [["0:1", 254]]),
    ],
    chrTiny: [
      previewEntry(15_000, 100_000, [1, 50_001], [["0:1", 254]]),
      previewEntry(80_000, 1_000_000, [1, 50_001], [["0:1", 254]]),
      previewEntry(400_000, 10_000_000, [1, 50_001], [["0:1", 254]]),
      previewEntry(2_000_000, 100_000_000, [1, 50_001], [["0:1", 254]]),
    ],
  };
  const tiles = loadTiles(undefined, undefined, preview);

  const result = await tiles.query({
    chrom: "chrPreview", start: 1, end: 100_000_001, kind: "ld", width: 850,
    fineLd: true, lite,
  });
  assert.deepEqual(Array.from(result.positions), [1, 9_000_001, 20_000_001]);
  assert.equal(result.resolution, 400_000);
  assert.equal(result.maxDistance, 10_000_000);
  near(result.values[1], 127 / 254);
  assert.ok(Number.isNaN(result.values[2]));
  assert.ok(Number.isNaN(result.values[5]));
  assert.match(result.note, /400000 bp spacing/);
  assert.match(result.note, /pairs limited to 10000000 bp/);
  assert.doesNotMatch(result.note, /Embedded lite/);

  const tiny = await tiles.query({
    chrom: "chrTiny", start: 1, end: 1_000_001, kind: "ld", width: 850, fineLd: true,
  });
  assert.deepEqual(Array.from(tiny.positions), [1, 50_001]);
  assert.equal(tiny.resolution, 15_000);
  assert.equal(tiny.maxDistance, 100_000);
  assert.match(tiny.note, /15000 bp spacing/);
  assert.match(tiny.note, /pairs limited to 100000 bp/);
});

test("fineLd is opt-in for LD only and leaves signed burden results unchanged", async () => {
  const files = {
    "chrSigned.plof.1981.bc": matrix(
      [50, 150, 250],
      10_000_000,
      new Map([["0:1", 63], ["0:2", 190], ["1:2", 255]]),
    ),
    "chrSigned.plof.1981.genes.tsv": genesTable([
      ["gA", 50],
      ["gB", 150],
      ["gC", 250],
    ]),
  };
  const tiles = loadTiles();
  tiles.attach(Object.entries(files).map(([name, bytes]) => localFile(name, bytes)));

  const r = await tiles.query({
    chrom: "chrSigned", start: 50, end: 250, kind: "r", mask: "plof", n: 1981,
    fineLd: true,
  });
  assertApiBody(r, "r");
  assert.ok(r.values[1] < 0);
  near(r.values[1], 63 / 127 - 1);
  near(r.values[2], 190 / 127 - 1);
  assert.equal(Object.prototype.hasOwnProperty.call(r, "maxDistance"), false);

  const r2 = await tiles.query({
    chrom: "chrSigned", start: 50, end: 250, kind: "r2", mask: "plof", n: 1981,
    fineLd: true,
  });
  assertApiBody(r2, "r2");
  near(r2.values[1], (63 / 127 - 1) ** 2);
  assert.equal(Object.prototype.hasOwnProperty.call(r2, "maxDistance"), false);

  const noLd = await tiles.query({
    chrom: "chrSigned", start: 50, end: 250, kind: "ld", fineLd: true,
  });
  assert.deepEqual(Array.from(noLd.positions), []);
  assert.equal(noLd.values.length, 0);
  assert.equal(noLd.maxDistance, 0);
});

test("genomeLd returns coarsest 2 Mb / 100 Mb true pairs, stays bounded, and fails gracefully", () => {
  const positions = [1, 50_000_001, 100_000_001, 200_000_001];
  const many = Array.from({ length: 4200 }, (_, index) => index + 1);
  const preview = {
    chrGenome: [
      previewEntry(400_000, 10_000_000, [1, 2], [["0:1", 254]]),
      previewEntry(
        2_000_000,
        100_000_000,
        positions,
        new Map([
          ["0:1", 127],
          ["0:2", 254],
          ["0:3", 0],
          ["1:2", 200],
          ["1:3", 100],
          ["2:3", 63],
        ]),
      ),
    ],
    chrBounded: [previewEntry(2_000_000, 100_000_000, many, [])],
  };
  const tiles = loadTiles(undefined, undefined, preview);

  const result = tiles.genomeLd("chrGenome");
  assert.equal(typeof result.then, "undefined");
  assert.deepEqual(Object.keys(result).sort(), [
    "genes", "maxDistance", "note", "positions", "resolution", "values",
  ]);
  assert.deepEqual(Array.from(result.positions), positions);
  assert.equal(result.genes, null);
  assert.equal(result.resolution, 2_000_000);
  assert.equal(result.maxDistance, 100_000_000);
  assert.equal(result.values.length, 16);
  near(result.values[1], 127 / 254);
  near(result.values[2], 1);
  assert.ok(Number.isNaN(result.values[3]));
  near(result.values[6], 200 / 254);
  assert.ok(Number.isNaN(result.values[7]));
  near(result.values[11], 63 / 254);
  near(result.values[4], 127 / 254);
  assert.ok(Number.isNaN(result.values[0]));
  assert.ok(Number.isNaN(result.values[5]));
  assert.ok(Number.isNaN(result.values[10]));
  assert.ok(Number.isNaN(result.values[15]));
  assert.match(result.note, /WapPreviewLD/);

  const bounded = tiles.genomeLd("chrBounded");
  assert.ok(bounded.positions.length > 1);
  assert.ok(bounded.positions.length <= 4096);
  assert.equal(bounded.positions[0], 1);
  assert.equal(bounded.positions[bounded.positions.length - 1], 4200);
  assert.equal(bounded.values.length, bounded.positions.length ** 2);
  assert.equal(bounded.resolution, 2_000_000);
  assert.equal(bounded.maxDistance, 100_000_000);
  assert.match(bounded.note, /bounded to 4096 markers/);

  const absent = loadTiles().genomeLd("chrGenome");
  assert.deepEqual(Array.from(absent.positions), []);
  assert.equal(absent.genes, null);
  assert.equal(absent.values.length, 0);
  assert.equal(absent.resolution, 0);
  assert.equal(absent.maxDistance, 0);
  assert.match(absent.note, /WapPreviewLD/);

  const missing = tiles.genomeLd("chrMissing");
  assert.deepEqual(Array.from(missing.positions), []);
  assert.equal(missing.maxDistance, 0);
  assert.match(missing.note, /no 2 Mb \/ 100 Mb level/);
});

async function main() {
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

main();
