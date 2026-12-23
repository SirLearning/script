/* Browser reader for the WAP Atlas LD/burden tile contracts.
 * No module loader is used: this file installs window.WapTiles.
 *
 * attach(files) indexes an unzipped folder; query({chrom, start, end, kind,
 * mask, n, width, lite}) reads bounded byte ranges from the selected folder or
 * relative data/ over HTTP, then falls back to the embedded lite windows and
 * finally the compact WapPreviewLD source when installed. fineLd:true opts LD
 * into the finest bounded layer meeting min(10 Mb, about 10% of the span),
 * clipping pair rendering at 10 Mb. genomeLd(chrom) synchronously returns the
 * coarsest 2 Mb / 100 Mb preview triangle, bounded per chromosome.
 * Burden queries first use working local/HTTP full files, then an exact
 * embedded WapBurdenFiles gzipped .bc/.genes.tsv pair (decoded lazily with a
 * bounded cache), and only then the old embedded lite fallback.
 * Coordinates are 1-based with an inclusive start and end.  Returned values
 * are a row-major Float32Array square with NaN for missing pairs.
 */
(function (root) {
  "use strict";

  const LAYERS = [
    { tag: "0", resolution: 0, maxDistance: 100000 },
    { tag: "1000", resolution: 1000, maxDistance: 100000 },
    { tag: "5000", resolution: 5000, maxDistance: 1000000 },
    { tag: "50000", resolution: 50000, maxDistance: 10000000 },
    { tag: "100000", resolution: 100000, maxDistance: 100000000 },
  ];
  const MAX_LD_POSITIONS = 4096;
  const MAX_FINE_LD_POSITIONS = 65536;
  const MAX_FINE_LD_DISTANCE = 10000000;
  const FINE_LD_TARGET_FRACTION = 0.1;
  const MAX_BURDEN_POSITIONS = 200000;
  const MAX_DISPLAY_BINS = 4096;
  const MAX_PAIR_BYTES = 64 * 1024 * 1024;
  const CHUNK_BYTES = 64 * 1024;
  const MAX_CACHED_CHUNKS = 48;
  const READ_GAP = 8 * 1024;
  const TEXT_CHUNK_BYTES = 1024 * 1024;
  const MAX_EMBEDDED_BURDEN_CACHE = 4;
  const LD_NAME = /^chr[^./\\]+\.(?:0|1000|5000|50000|100000)\.ld$/;
  const BC_NAME = /^chr[^./\\]+\.(?:plof|protein)\.\d+\.bc$/;
  const GENES_NAME = /^chr[^./\\]+\.(?:plof|protein)\.\d+\.genes\.tsv$/;

  const state = {
    files: new Map(),
    hasLocalInput: false,
    localReaders: new Map(),
    httpReaders: new Map(),
    httpMissing: new Set(),
    httpDisabled: false,
    genesParsed: new Map(),
    embeddedBurdenCache: new Map(),
    embeddedBurdenPromises: new Map(),
  };

  function isFileProtocol() {
    return !!(root.location && root.location.protocol === "file:");
  }

  function resetSourceCaches() {
    state.localReaders.clear();
    state.httpReaders.clear();
    state.httpMissing.clear();
    state.httpDisabled = false;
    state.genesParsed.clear();
  }

  function localSource(file) {
    const size = Number(file && file.size);
    return {
      kind: "local",
      name: file.name,
      size: Number.isFinite(size) ? size : 0,
      async read(offset, length) {
        const start = Math.max(0, offset);
        const end = Math.max(start, Math.min(start + length, this.size));
        if (end <= start) return new Uint8Array(0);
        const part = file.slice(start, end);
        return new Uint8Array(await part.arrayBuffer());
      },
    };
  }

  function memorySource(name, bytes, kind) {
    return {
      kind,
      name,
      size: bytes.length,
      async read(offset, length) {
        const start = Math.max(0, offset);
        const end = Math.max(start, Math.min(start + length, this.size));
        if (end <= start) return new Uint8Array(0);
        return bytes.slice(start, end);
      },
    };
  }

  function httpSource(name) {
    const source = {
      kind: "http",
      name,
      size: undefined,
      async read(offset, length) {
        if (state.httpDisabled || isFileProtocol()) {
          throw new Error("HTTP data source is unavailable");
        }
        if (typeof root.fetch !== "function") throw new Error("fetch is unavailable");
        const end = offset + length - 1;
        let response;
        try {
          response = await root.fetch("data/" + encodeURIComponent(name), {
            headers: { Range: "bytes=" + offset + "-" + end },
          });
        } catch (error) {
          state.httpDisabled = true;
          throw error;
        }
        if (!response) throw new Error("Empty HTTP response for " + name);
        if (response.status === 404 || response.status === 416) {
          state.httpMissing.add(name);
          throw new Error("HTTP data file not found: " + name);
        }
        if (response.status === 200) {
          state.httpDisabled = true;
          throw new Error("HTTP server ignored Range for " + name);
        }
        if (response.status !== 206) {
          throw new Error("Unexpected HTTP status " + response.status + " for " + name);
        }
        const contentRange =
          response.headers && typeof response.headers.get === "function"
            ? response.headers.get("Content-Range")
            : null;
        if (contentRange) {
          const match = /\/(\d+)\s*$/.exec(contentRange);
          if (match) source.size = Number(match[1]);
        }
        let bytes = new Uint8Array(await response.arrayBuffer());
        if (source.size === undefined && bytes.length < length) {
          source.size = offset + bytes.length;
        }
        if (bytes.length > length) bytes = bytes.slice(0, length);
        return bytes;
      },
    };
    return source;
  }

  class BinaryReader {
    constructor(source) {
      this.source = source;
      this._n = null;
      this._validated = false;
      this.chunks = new Map();
    }

    async _raw(offset, length) {
      if (!Number.isFinite(offset) || !Number.isFinite(length) || offset < 0 || length < 0) {
        throw new Error(this.source.name + ": invalid byte range");
      }
      if (length === 0) return new Uint8Array(0);
      let take = length;
      if (this.source.size !== undefined) {
        if (offset >= this.source.size) return new Uint8Array(0);
        take = Math.min(length, this.source.size - offset);
      }
      return new Uint8Array(await this.source.read(offset, take));
    }

    async _exact(offset, length) {
      const bytes = await this._raw(offset, length);
      if (bytes.length !== length) {
        throw new Error(
          this.source.name + ": short read at " + offset + " (" + length + " bytes requested)"
        );
      }
      return bytes;
    }

    async chunk(index) {
      const cached = this.chunks.get(index);
      if (cached !== undefined) {
        this.chunks.delete(index);
        this.chunks.set(index, cached);
        return cached;
      }
      const start = index * CHUNK_BYTES;
      const bytes = await this._raw(start, CHUNK_BYTES);
      if (bytes.length === 0) {
        throw new Error(this.source.name + ": metadata chunk beyond end of file");
      }
      this.chunks.set(index, bytes);
      while (this.chunks.size > MAX_CACHED_CHUNKS) {
        this.chunks.delete(this.chunks.keys().next().value);
      }
      return bytes;
    }

    async _bytes(offset, length) {
      if (length === 0) return new Uint8Array(0);
      const out = new Uint8Array(length);
      let written = 0;
      let position = offset;
      while (written < length) {
        const index = Math.floor(position / CHUNK_BYTES);
        const within = position - index * CHUNK_BYTES;
        const data = await this.chunk(index);
        const take = Math.min(data.length - within, length - written);
        if (take <= 0) {
          throw new Error(this.source.name + ": byte range is outside the file");
        }
        out.set(data.subarray(within, within + take), written);
        position += take;
        written += take;
      }
      return out;
    }

    async n() {
      if (this._n !== null) return this._n;
      const bytes = await this._exact(0, 4);
      const view = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
      const n = view.getUint32(0, true);
      if (this.source.size !== undefined) {
        const minimum = 4 + 4 * n + 8 * (n + 1);
        if (minimum > this.source.size) {
          throw new Error(this.source.name + ": truncated positions or offsets");
        }
      }
      this._n = n;
      return n;
    }

    get valueStart() {
      const n = this._n;
      return 4 + 4 * n + 8 * (n + 1);
    }

    async positions(first, count) {
      const n = await this.n();
      if (first < 0 || count < 0 || first + count > n) {
        throw new Error(this.source.name + ": position index outside matrix");
      }
      const bytes = await this._bytes(4 + 4 * first, 4 * count);
      const view = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
      const out = new Array(count);
      for (let i = 0; i < count; i += 1) out[i] = view.getUint32(4 * i, true);
      return out;
    }

    async positionAt(index) {
      const bytes = await this._bytes(4 + 4 * index, 4);
      return new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength).getUint32(0, true);
    }

    async offsets(first, count) {
      const n = await this.n();
      if (first < 0 || count < 0 || first + count > n + 1) {
        throw new Error(this.source.name + ": offset index outside matrix");
      }
      const bytes = await this._bytes(4 + 4 * n + 8 * first, 8 * count);
      const view = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
      const out = new Array(count);
      let previous = null;
      for (let i = 0; i < count; i += 1) {
        const value = view.getFloat64(8 * i, true);
        if (!Number.isFinite(value) || value < 0 || Math.floor(value) !== value) {
          throw new Error(this.source.name + ": invalid cumulative offset");
        }
        if (previous !== null && value < previous) {
          throw new Error(this.source.name + ": offsets are not monotonic");
        }
        out[i] = value;
        previous = value;
      }
      return out;
    }

    async validate() {
      if (this._validated) return;
      const n = await this.n();
      const first = (await this.offsets(0, 1))[0];
      const last = (await this.offsets(n, 1))[0];
      if (first !== 0) throw new Error(this.source.name + ": first offset is not zero");
      if (this.source.size !== undefined && this.valueStart + last > this.source.size) {
        throw new Error(this.source.name + ": value area exceeds file size");
      }
      this._validated = true;
    }

    async values(offset, length) {
      await this.validate();
      if (offset < 0 || length < 0) throw new Error(this.source.name + ": invalid value range");
      return this._bytes(this.valueStart + offset, length);
    }

    async lowerBound(target) {
      const n = await this.n();
      let low = 0;
      let high = n;
      while (low < high) {
        const middle = (low + high) >>> 1;
        if ((await this.positionAt(middle)) < target) low = middle + 1;
        else high = middle;
      }
      return low;
    }

    async upperBound(target) {
      const n = await this.n();
      let low = 0;
      let high = n;
      while (low < high) {
        const middle = (low + high) >>> 1;
        if ((await this.positionAt(middle)) <= target) low = middle + 1;
        else high = middle;
      }
      return low;
    }
  }

  function getLocalReader(name) {
    const cached = state.localReaders.get(name);
    if (cached) return cached;
    const file = state.files.get(name);
    if (!file) return null;
    const reader = new BinaryReader(localSource(file));
    state.localReaders.set(name, reader);
    return reader;
  }

  async function getHttpReader(name) {
    if (state.httpDisabled || state.httpMissing.has(name) || isFileProtocol()) return null;
    const cached = state.httpReaders.get(name);
    if (cached) return cached;
    if (typeof root.fetch !== "function") return null;
    const reader = new BinaryReader(httpSource(name));
    try {
      await reader.n();
      await reader.validate();
    } catch (_error) {
      return null;
    }
    state.httpReaders.set(name, reader);
    return reader;
  }

  async function openReader(name) {
    if (state.hasLocalInput) {
      return getLocalReader(name);
    }
    return getHttpReader(name);
  }

  function getTextSource(name) {
    if (state.hasLocalInput) {
      const file = state.files.get(name);
      return file ? localSource(file) : null;
    }
    if (state.httpDisabled || state.httpMissing.has(name) || isFileProtocol()) return null;
    if (typeof root.fetch !== "function") return null;
    return httpSource(name);
  }

  async function readAllBytes(source) {
    const parts = [];
    let offset = 0;
    while (true) {
      if (source.size !== undefined && offset >= source.size) break;
      const want =
        source.size !== undefined
          ? Math.min(TEXT_CHUNK_BYTES, source.size - offset)
          : TEXT_CHUNK_BYTES;
      let data;
      try {
        data = new Uint8Array(await source.read(offset, want));
      } catch (error) {
        if (offset === 0) throw error;
        break;
      }
      if (data.length === 0) break;
      parts.push(data);
      offset += data.length;
      if (data.length < want) break;
      if (source.size !== undefined && offset >= source.size) break;
    }
    let total = 0;
    for (const part of parts) total += part.length;
    const out = new Uint8Array(total);
    let written = 0;
    for (const part of parts) {
      out.set(part, written);
      written += part.length;
    }
    return out;
  }

  function decodeText(bytes) {
    if (typeof root.TextDecoder === "function") {
      return new root.TextDecoder("utf-8").decode(bytes);
    }
    let text = "";
    for (let i = 0; i < bytes.length; i += 1) text += String.fromCharCode(bytes[i]);
    return text;
  }

  function parseGeneTable(name, text, expectedCount) {
    const lines = text.split(/\r?\n/);
    if (lines.length && lines[lines.length - 1] === "") lines.pop();
    if (!lines.length) throw new Error(name + ": missing gene header");
    const header = lines[0].trim().split(/\s+/);
    if (header.length !== 2 || header[0] !== "gene" || header[1] !== "position") {
      throw new Error(name + ": expected 'gene position' header");
    }
    const genes = [];
    const positions = [];
    for (let i = 1; i < lines.length; i += 1) {
      const parts = lines[i].trim().split(/\s+/);
      if (parts.length !== 2) throw new Error(name + ": row " + (i + 1) + " is not two columns");
      const position = Number(parts[1]);
      if (!Number.isInteger(position)) {
        throw new Error(name + ": row " + (i + 1) + " has an invalid position");
      }
      genes.push(parts[0]);
      positions.push(position);
    }
    if (genes.length !== expectedCount) {
      throw new Error(name + ": " + genes.length + " genes for " + expectedCount + " rows");
    }
    return { genes, positions };
  }

  async function loadGenes(name, expectedCount) {
    const cached = state.genesParsed.get(name);
    if (cached) return cached;
    const source = getTextSource(name);
    if (!source) return null;
    let bytes;
    try {
      bytes = await readAllBytes(source);
    } catch (_error) {
      return null;
    }
    const parsed = parseGeneTable(name, decodeText(bytes), expectedCount);
    state.genesParsed.set(name, parsed);
    return parsed;
  }

  function layerCandidates(span) {
    const ordered = LAYERS.slice().sort((a, b) => a.resolution - b.resolution);
    const covering = ordered.filter((layer) => layer.maxDistance >= span);
    const nonCovering = ordered.filter((layer) => layer.maxDistance < span);
    const first = covering.length ? covering[0] : ordered[ordered.length - 1];
    const result = [];
    const add = (layer) => {
      if (!result.some((entry) => entry.tag === layer.tag)) result.push(layer);
    };
    add(first);
    for (const layer of covering) add(layer);
    for (const layer of nonCovering) add(layer);
    return result;
  }

  function fineTargetDistance(span) {
    return Math.max(
      1,
      Math.min(MAX_FINE_LD_DISTANCE, Math.ceil(span * FINE_LD_TARGET_FRACTION))
    );
  }

  function fineLayerCandidates(span) {
    const target = fineTargetDistance(span);
    const ordered = LAYERS.slice().sort(
      (a, b) => a.resolution - b.resolution || a.maxDistance - b.maxDistance
    );
    const covering = ordered.filter((layer) => layer.maxDistance >= target);
    const shorter = ordered
      .filter((layer) => layer.maxDistance < target)
      .sort(
        (a, b) => b.maxDistance - a.maxDistance || a.resolution - b.resolution
      );
    return covering.concat(shorter);
  }

  function resolutionMaxDistance(resolution) {
    let limit = LAYERS[0].maxDistance;
    for (const layer of LAYERS) {
      if (Number(resolution) >= layer.resolution) limit = layer.maxDistance;
    }
    return limit;
  }

  function liteWindowSupport(window) {
    const explicit = Number(window && window.maxDistance);
    if (Number.isFinite(explicit) && explicit > 0) return explicit;
    return resolutionMaxDistance(Number(window && window.resolution) || 0);
  }

  function forwardLimitsForPositions(positions, maxDistance) {
    const limits = new Array(positions.length);
    for (let row = 0; row < positions.length; row += 1) {
      limits[row] = Math.max(
        0,
        arrayUpperBound(positions, positions[row] + maxDistance) - row - 1
      );
    }
    return limits;
  }

  function withMaxDistance(result, maxDistance) {
    if (result) {
      const number = Number(maxDistance);
      result.maxDistance = Number.isFinite(number) ? number : 0;
    }
    return result;
  }

  function emptyResult(kind, note) {
    return {
      positions: [],
      genes: kind === "ld" ? null : [],
      values: new Float32Array(0),
      resolution: 0,
      note,
    };
  }

  function annotateLiteFallback(result, failure) {
    result.note +=
      "; full burden unavailable (" + failure + "); using embedded lite";
    return result;
  }

  function decodeValue(byte, kind) {
    if (kind === "ld") return byte / 254;
    const r = byte / 127 - 1;
    return kind === "r2" ? r * r : r;
  }

  function pairSpecs(offsets, count, forwardLimits) {
    const specs = [];
    let totalNeed = 0;
    for (let row = 0; row < count; row += 1) {
      const rowLength = offsets[row + 1] - offsets[row];
      if (rowLength < 0) throw new Error("Negative LD row length");
      let need = Math.min(rowLength, count - 1 - row);
      if (forwardLimits) {
        need = Math.min(need, Number(forwardLimits[row]) || 0);
      }
      if (need > 0) {
        specs.push({ row, start: offsets[row], length: need });
        totalNeed += need;
      }
    }
    return { specs, totalNeed };
  }

  async function readPairBytes(reader, offsets, count, specs, totalNeed) {
    const rows = new Array(count).fill(null);
    if (!specs.length) return rows;
    if (totalNeed > MAX_PAIR_BYTES) {
      throw new Error("Pair block exceeds the bounded read limit");
    }
    const blockStart = offsets[0];
    const blockSize = offsets[count] - blockStart;
    if (blockSize <= totalNeed * 4 + 65536 && blockSize <= MAX_PAIR_BYTES) {
      const data = await reader.values(blockStart, blockSize);
      for (const spec of specs) {
        const start = spec.start - blockStart;
        rows[spec.row] = data.slice(start, start + spec.length);
      }
      return rows;
    }
    const merged = [];
    for (const spec of specs) {
      const last = merged[merged.length - 1];
      if (last && spec.start <= last.end + READ_GAP) {
        last.end = Math.max(last.end, spec.start + spec.length);
      } else {
        merged.push({ start: spec.start, end: spec.start + spec.length });
      }
    }
    const chunks = [];
    for (const range of merged) {
      const data = await reader.values(range.start, range.end - range.start);
      chunks.push({ start: range.start, data });
    }
    for (const spec of specs) {
      const chunk = chunks.find(
        (entry) => spec.start >= entry.start && spec.start + spec.length <= entry.start + entry.data.length
      );
      if (!chunk) throw new Error("Pair range was not read");
      const start = spec.start - chunk.start;
      rows[spec.row] = chunk.data.slice(start, start + spec.length);
    }
    return rows;
  }

  function makeMatrix(positions, rowBytes, genes, kind, start, end, width) {
    // The binary contract excludes diagonal entries; leave them missing
    // instead of inventing self-correlation values.
    const count = positions.length;
    for (let i = 1; i < count; i += 1) {
      if (positions[i] < positions[i - 1]) throw new Error("Positions are not sorted");
    }
    if (count <= width) {
      const values = new Float32Array(count * count);
      values.fill(NaN);
      for (let row = 0; row < count; row += 1) {
        const bytes = rowBytes[row];
        if (!bytes) continue;
        for (let offset = 0; offset < bytes.length; offset += 1) {
          const byte = bytes[offset];
          if (byte === 255) continue;
          const column = row + 1 + offset;
          const value = decodeValue(byte, kind);
          values[row * count + column] = value;
          values[column * count + row] = value;
        }
      }
      return {
        positions: positions.slice(),
        genes: genes ? genes.slice() : null,
        values,
        decimated: false,
        bins: count,
      };
    }

    const span = end - start + 1;
    const binOf = new Int32Array(count);
    const binPositions = [];
    const binGenes = genes ? [] : null;
    let lastRaw = -1;
    let compact = -1;
    for (let index = 0; index < count; index += 1) {
      const position = positions[index];
      const raw = Math.min(width - 1, Math.max(0, Math.floor(((position - start) * width) / span)));
      if (raw !== lastRaw) {
        lastRaw = raw;
        compact = binPositions.length;
        binPositions.push(position);
        if (binGenes) binGenes.push(genes[index]);
      }
      binOf[index] = compact;
    }
    const bins = binPositions.length;
    const sums = new Float64Array(bins * bins);
    const counts = new Uint32Array(bins * bins);
    for (let row = 0; row < count; row += 1) {
      const bytes = rowBytes[row];
      if (!bytes) continue;
      const rowBin = binOf[row];
      for (let offset = 0; offset < bytes.length; offset += 1) {
        const byte = bytes[offset];
        if (byte === 255) continue;
        const columnBin = binOf[row + 1 + offset];
        const cell = rowBin * bins + columnBin;
        sums[cell] += decodeValue(byte, kind);
        counts[cell] += 1;
      }
    }
    const values = new Float32Array(bins * bins);
    values.fill(NaN);
    for (let row = 0; row < bins; row += 1) {
      for (let column = row; column < bins; column += 1) {
        const cell = row * bins + column;
        if (!counts[cell]) continue;
        const value = sums[cell] / counts[cell];
        values[cell] = value;
        values[column * bins + row] = value;
      }
    }
    return {
      positions: binPositions,
      genes: binGenes,
      values,
      decimated: true,
      bins,
    };
  }

  function fullNote(reader, name, kind, resolution, layer, options) {
    const prefix =
      reader.source.kind === "local"
        ? "Local "
        : reader.source.kind === "embedded"
          ? "Embedded full "
          : "HTTP data/";
    let note = prefix + name + ": ";
    if (kind === "ld") {
      note += "LD r2, " + (resolution === 0 ? "all-position" : resolution + " bp") + " layer";
      const pairLimit = options && Number.isFinite(Number(options.maxDistance))
        ? Number(options.maxDistance)
        : layer
          ? Number(layer.maxDistance)
          : NaN;
      if (Number.isFinite(pairLimit) && pairLimit < options.span) {
        note += ", pairs limited to " + pairLimit + " bp";
      }
    } else {
      note += "burden " + kind + ", mask " + options.mask + ", n " + options.n;
    }
    if (options.decimated) {
      note += ", decimated to " + options.bins + " pixel bins (means)";
    }
    if (options.genesBinned) {
      note += ", gene labels are the first gene per bin";
    }
    return note;
  }

  function liteNote(chrom, window, kind, options) {
    let note = "Embedded lite " + chrom + " [" + window.start + "," + window.end + "]: ";
    if (kind === "ld") {
      note += "LD r2";
      if (window.preview) note += ", 1 kb preview";
      else note += ", " + ((window.resolution || 0) === 0 ? "all-position" : (window.resolution || 0) + " bp") + " layer";
    } else {
      note += "burden " + kind + ", mask " + options.mask + ", n " + options.n;
    }
    if (window.binned) note += ", embedded data binned";
    if (
      kind === "ld" &&
      options &&
      Number.isFinite(Number(options.maxDistance)) &&
      Number(options.maxDistance) < Number(options.span)
    ) {
      note += ", pairs limited to " + Number(options.maxDistance) + " bp";
    }
    if (options.decimated) note += ", decimated to " + options.bins + " pixel bins (means)";
    if (options.genesBinned) note += ", gene labels are the first gene per bin";
    return note;
  }

  function findLiteWindow(windows, start, end, minSupport) {
    if (!Array.isArray(windows)) return null;
    const covering = windows.filter(
      (window) =>
        window &&
        Number(window.start) <= start &&
        Number(window.end) >= end &&
        (minSupport === undefined || liteWindowSupport(window) >= minSupport)
    );
    if (!covering.length) return null;
    covering.sort((a, b) => {
      const previewDifference = (a.preview ? 1 : 0) - (b.preview ? 1 : 0);
      if (previewDifference) return previewDifference;
      const resolutionDifference = (Number(a.resolution) || 0) - (Number(b.resolution) || 0);
      if (resolutionDifference) return resolutionDifference;
      return Number(a.start) - Number(b.start);
    });
    return covering[0];
  }

  function arrayLowerBound(values, target) {
    let low = 0;
    let high = values.length;
    while (low < high) {
      const middle = (low + high) >>> 1;
      if (Number(values[middle]) < target) low = middle + 1;
      else high = middle;
    }
    return low;
  }

  function arrayUpperBound(values, target) {
    let low = 0;
    let high = values.length;
    while (low < high) {
      const middle = (low + high) >>> 1;
      if (Number(values[middle]) <= target) low = middle + 1;
      else high = middle;
    }
    return low;
  }

  const BASE64 = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";

  function base64ToBytes(text) {
    const clean = String(text || "").replace(/[\r\n\s]/g, "");
    if (typeof root.atob === "function") {
      const binary = root.atob(clean);
      const out = new Uint8Array(binary.length);
      for (let i = 0; i < binary.length; i += 1) out[i] = binary.charCodeAt(i);
      return out;
    }
    const trimmed = clean.replace(/=+$/, "");
    const out = new Uint8Array((trimmed.length * 6) >> 3);
    let value = 0;
    let bits = 0;
    let index = 0;
    for (let i = 0; i < trimmed.length; i += 1) {
      const digit = BASE64.indexOf(trimmed[i]);
      if (digit < 0) throw new Error("Invalid base64 tile payload");
      value = (value << 6) | digit;
      bits += 6;
      while (bits >= 8) {
        bits -= 8;
        out[index] = (value >> bits) & 255;
        index += 1;
        value &= bits === 0 ? 0 : (1 << bits) - 1;
      }
    }
    return out.subarray(0, index);
  }

  async function gunzipBase64(text, name) {
    const Decompress =
      typeof root.DecompressionStream === "function"
        ? root.DecompressionStream
        : typeof DecompressionStream === "function"
          ? DecompressionStream
          : null;
    if (typeof Decompress !== "function") {
      throw new Error("Embedded burden requires browser DecompressionStream for " + name);
    }
    let packed;
    try {
      packed = base64ToBytes(text);
    } catch (error) {
      throw new Error(
        "Embedded burden base64 decode failed for " + name + ": " +
        (error && error.message ? error.message : String(error))
      );
    }
    let decoder;
    try {
      decoder = new Decompress("gzip");
    } catch (error) {
      throw new Error(
        "Embedded burden gzip decoder setup failed for " + name + ": " +
        (error && error.message ? error.message : String(error))
      );
    }
    const writer = decoder.writable.getWriter();
    const reader = decoder.readable.getReader();
    const write = (async () => {
      await writer.write(packed);
      await writer.close();
    })();
    const read = (async () => {
      const parts = [];
      let total = 0;
      while (true) {
        const { done, value } = await reader.read();
        if (done) break;
        if (!value) continue;
        const chunk = value instanceof Uint8Array ? value : new Uint8Array(value);
        parts.push(chunk);
        total += chunk.length;
      }
      const out = new Uint8Array(total);
      let offset = 0;
      for (const part of parts) {
        out.set(part, offset);
        offset += part.length;
      }
      return out;
    })();
    try {
      const [, out] = await Promise.all([write, read]);
      return out;
    } catch (error) {
      try {
        await writer.abort(error);
      } catch (_abortError) {
        // The writer may already be closed after a decoder error.
      }
      throw new Error(
        "Embedded burden gzip decode failed for " + name + ": " +
        (error && error.message ? error.message : String(error))
      );
    }
  }

  function touchEmbeddedBurden(base) {
    const cached = state.embeddedBurdenCache.get(base);
    if (!cached) return null;
    state.embeddedBurdenCache.delete(base);
    state.embeddedBurdenCache.set(base, cached);
    return cached;
  }

  async function loadEmbeddedBurdenPair(base) {
    const files = root.WapBurdenFiles;
    if (!files || typeof files !== "object") return null;
    const bcName = base + ".bc";
    const genesName = base + ".genes.tsv";
    const bcText = files[bcName];
    const genesText = files[genesName];
    if (typeof bcText !== "string" || typeof genesText !== "string") return null;
    const cached = touchEmbeddedBurden(base);
    if (cached) return cached;
    const pending = state.embeddedBurdenPromises.get(base);
    if (pending) return pending;
    const promise = (async () => {
      const pairBytes = await Promise.all([
        gunzipBase64(bcText, bcName),
        gunzipBase64(genesText, genesName),
      ]);
      const pair = {
        bcName,
        bcBytes: pairBytes[0],
        genesName,
        genesText: decodeText(pairBytes[1]),
        genes: null,
      };
      state.embeddedBurdenCache.delete(base);
      state.embeddedBurdenCache.set(base, pair);
      while (state.embeddedBurdenCache.size > MAX_EMBEDDED_BURDEN_CACHE) {
        const oldest = state.embeddedBurdenCache.keys().next().value;
        state.embeddedBurdenCache.delete(oldest);
      }
      return pair;
    })();
    state.embeddedBurdenPromises.set(base, promise);
    try {
      return await promise;
    } finally {
      state.embeddedBurdenPromises.delete(base);
    }
  }

  function embeddedGenes(pair, totalGenes) {
    if (!pair.genes) {
      pair.genes = parseGeneTable(pair.genesName, pair.genesText, totalGenes);
      pair.genesText = "";
    }
    return pair.genes;
  }

  function decodeLiteValues(payload, dimension) {
    if (!payload || typeof payload !== "object") throw new Error("Missing embedded tile values");
    const size = Number(payload.size);
    if (!Number.isInteger(size) || size !== dimension) {
      throw new Error("Embedded tile value size does not match positions");
    }
    let bytes;
    if (payload.encoding === "base64-u8") {
      bytes = base64ToBytes(payload.data);
    } else if (Array.isArray(payload.data)) {
      bytes = Uint8Array.from(payload.data);
    } else {
      throw new Error("Unsupported embedded tile encoding");
    }
    if (bytes.length !== size * size) {
      throw new Error("Embedded tile value payload has the wrong length");
    }
    return { size, bytes };
  }

  function liteRowBytes(bytes, dimension, lo, hi, forwardLimits) {
    const count = hi - lo;
    const rows = new Array(count);
    for (let t = 0; t < count; t += 1) {
      const absoluteRow = lo + t;
      const rowBytes = new Uint8Array(count - 1 - t);
      if (forwardLimits) rowBytes.fill(255);
      const limit = forwardLimits
        ? Math.max(0, Math.min(rowBytes.length, Number(forwardLimits[t]) || 0))
        : rowBytes.length;
      for (let offset = 0; offset < limit; offset += 1) {
        rowBytes[offset] = bytes[absoluteRow * dimension + absoluteRow + 1 + offset];
      }
      rows[t] = rowBytes;
    }
    return rows;
  }

  function extractLiteLd(window, chrom, start, end, width, options) {
    const opts = options || {};
    const fineLd = !!opts.fineLd;
    const pairLimit = fineLd ? Number(opts.maxDistance) || 0 : null;
    const positions = Array.isArray(window.positions) ? window.positions.map(Number) : [];
    const decoded = decodeLiteValues(window.values, positions.length);
    const lo = arrayLowerBound(positions, start);
    const hi = arrayUpperBound(positions, end);
    const count = hi - lo;
    if (count <= 0) {
      const result = emptyResult(
        "ld",
        "Embedded lite " + chrom + " [" + window.start + "," + window.end + "] has no LD positions in [" + start + "," + end + "]."
      );
      return fineLd ? withMaxDistance(result, pairLimit) : result;
    }
    const positionsSlice = positions.slice(lo, hi);
    const forwardLimits = fineLd
      ? forwardLimitsForPositions(positionsSlice, pairLimit)
      : null;
    const rows = liteRowBytes(decoded.bytes, decoded.size, lo, hi, forwardLimits);
    const matrix = makeMatrix(positionsSlice, rows, null, "ld", start, end, width);
    const result = {
      positions: matrix.positions,
      genes: null,
      values: matrix.values,
      resolution: Number(window.resolution) || 0,
      note: liteNote(chrom, window, "ld", {
        decimated: matrix.decimated,
        bins: matrix.bins,
        span: fineLd ? end - start : undefined,
        maxDistance: fineLd ? pairLimit : undefined,
      }),
    };
    return fineLd ? withMaxDistance(result, pairLimit) : result;
  }

  function extractLiteBurden(window, chrom, kind, mask, n, start, end, width) {
    const positions = Array.isArray(window.positions) ? window.positions.map(Number) : [];
    const genes = Array.isArray(window.genes) ? window.genes : [];
    if (genes.length !== positions.length) {
      throw new Error("Embedded burden genes do not match positions");
    }
    const decoded = decodeLiteValues(window.values, positions.length);
    const lo = arrayLowerBound(positions, start);
    const hi = arrayUpperBound(positions, end);
    const count = hi - lo;
    if (count <= 0) {
      return emptyResult(kind, "Embedded lite " + chrom + " [" + window.start + "," + window.end + "] has no burden genes in [" + start + "," + end + "].");
    }
    const positionsSlice = positions.slice(lo, hi);
    const genesSlice = genes.slice(lo, hi);
    const rows = liteRowBytes(decoded.bytes, decoded.size, lo, hi);
    const matrix = makeMatrix(positionsSlice, rows, genesSlice, kind, start, end, width);
    return {
      positions: matrix.positions,
      genes: matrix.genes,
      values: matrix.values,
      resolution: 0,
      note: liteNote(chrom, window, kind, {
        mask,
        n,
        decimated: matrix.decimated,
        bins: matrix.bins,
        genesBinned: matrix.decimated && matrix.genes !== null,
      }),
    };
  }

  function queryLiteLd(lite, chrom, start, end, width, options) {
    const opts = options || {};
    if (!lite || typeof lite !== "object" || !lite.chromosomes) return null;
    const chromosome = lite.chromosomes[chrom];
    if (!chromosome || !Array.isArray(chromosome.ld)) return null;
    if (opts.fineLd) {
      const target = fineTargetDistance(end - start);
      const window = findLiteWindow(chromosome.ld, start, end, target);
      if (!window) return null;
      const maxDistance = Math.min(MAX_FINE_LD_DISTANCE, liteWindowSupport(window));
      return extractLiteLd(window, chrom, start, end, width, {
        fineLd: true,
        maxDistance,
      });
    }
    const window = findLiteWindow(chromosome.ld, start, end);
    if (!window) return null;
    return extractLiteLd(window, chrom, start, end, width);
  }

  function queryLiteBurden(lite, chrom, kind, mask, n, start, end, width) {
    if (!lite || typeof lite !== "object" || !lite.chromosomes) return null;
    const chromosome = lite.chromosomes[chrom];
    const burden = chromosome && chromosome.burden;
    if (!burden || typeof burden !== "object") return null;
    const byMask = burden[mask];
    if (!byMask || typeof byMask !== "object") return null;
    const windows = byMask[String(n)];
    if (!Array.isArray(windows)) return null;
    const window = findLiteWindow(windows, start, end);
    if (!window) return null;
    return extractLiteBurden(window, chrom, kind, mask, n, start, end, width);
  }

  // Compact preview levels are whole-chromosome marker arrays.  Each marker's
  // row stores the next k = ceil(span / bp) forward markers, so a view no
  // wider than span is complete without expanding the whole-chromosome
  // matrix.  Decode only the selected level for the current chromosome.
  function previewRequestNote(chrom, start, end, reason) {
    return (
      "Sampled LD preview " + reason + " for " + chrom + " [" + start + "," + end +
      "]; load the full data folder for all LD."
    );
  }

  function previewNote(entry, chrom, start, end, options) {
    const pairLimit = options && Number.isFinite(Number(options.maxDistance))
      ? Number(options.maxDistance)
      : Number(entry.span);
    let note =
      "Sampled LD preview " + chrom + " [" + start + "," + end + "]: " +
      Number(entry.bp) + " bp spacing, pairs limited to " + pairLimit + " bp";
    if (options.decimated) {
      note += ", decimated to " + options.bins + " pixel bins (means)";
    }
    return note + "; load full data for all LD.";
  }

  function decodePreviewPositions(text) {
    const bytes = base64ToBytes(text);
    if (bytes.length % 4 !== 0) throw new Error("Preview positions are not uint32-aligned");
    const count = bytes.length / 4;
    const view = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);
    const positions = new Array(count);
    for (let i = 0; i < count; i += 1) positions[i] = view.getUint32(4 * i, true);
    for (let i = 1; i < count; i += 1) {
      if (positions[i] < positions[i - 1]) throw new Error("Preview positions are not sorted");
    }
    return positions;
  }

  function previewRowBytes(bytes, width, lo, hi, forwardLimits) {
    const count = hi - lo;
    const rows = new Array(count);
    for (let row = 0; row < count; row += 1) {
      const rowBytes = new Uint8Array(count - 1 - row);
      rowBytes.fill(255);
      const copy = forwardLimits
        ? Math.max(0, Math.min(rowBytes.length, width, Number(forwardLimits[row]) || 0))
        : Math.min(rowBytes.length, width);
      if (copy > 0) {
        const start = (lo + row) * width;
        rowBytes.set(bytes.subarray(start, start + copy));
      }
      rows[row] = rowBytes;
    }
    return rows;
  }

  function queryPreviewLd(preview, chrom, start, end, width, options) {
    const opts = options || {};
    const fineLd = !!opts.fineLd;
    if (!preview || typeof preview !== "object") return null;
    const entries = preview[chrom];
    const span = end - start;
    const target = fineLd ? fineTargetDistance(span) : span;
    const empty = (note) => {
      const result = emptyResult("ld", note);
      return fineLd ? withMaxDistance(result, 0) : result;
    };
    if (!Array.isArray(entries) || !entries.length) {
      return empty(previewRequestNote(chrom, start, end, "does not cover this interval"));
    }
    const covering = entries
      .filter((entry) => {
        if (!entry || typeof entry !== "object") return false;
        const bp = Number(entry.bp);
        const levelSpan = Number(entry.span);
        return (
          Number.isInteger(bp) && bp > 0 &&
          Number.isInteger(levelSpan) && levelSpan > 0 &&
          levelSpan >= target
        );
      })
      .sort((a, b) => Number(a.bp) - Number(b.bp) || Number(a.span) - Number(b.span));
    if (!covering.length) {
      return empty(previewRequestNote(chrom, start, end, "does not cover this interval"));
    }
    const entry = covering[0];
    try {
      const positions = decodePreviewPositions(entry.p);
      const lo = arrayLowerBound(positions, start);
      const hi = arrayUpperBound(positions, end);
      const count = hi - lo;
      if (count < 2) {
        return empty(
          previewRequestNote(chrom, start, end, "has fewer than 2 markers")
        );
      }
      const bp = Number(entry.bp);
      const levelSpan = Number(entry.span);
      const k = Math.ceil(levelSpan / bp);
      if (!Number.isInteger(k) || k <= 0) {
        throw new Error("Preview level width is invalid");
      }
      const bytes = base64ToBytes(entry.v);
      if (bytes.length !== positions.length * k) {
        throw new Error("Preview value payload has the wrong length");
      }
      const pairLimit = fineLd
        ? Math.min(MAX_FINE_LD_DISTANCE, levelSpan)
        : levelSpan;
      const positionsSlice = positions.slice(lo, hi);
      const forwardLimits = fineLd
        ? forwardLimitsForPositions(positionsSlice, pairLimit)
        : null;
      const rows = previewRowBytes(bytes, k, lo, hi, forwardLimits);
      const matrix = makeMatrix(
        positionsSlice, rows, null, "ld", start, end, width
      );
      const result = {
        positions: matrix.positions,
        genes: null,
        values: matrix.values,
        resolution: bp,
        note: previewNote(entry, chrom, start, end, {
          decimated: matrix.decimated,
          bins: matrix.bins,
          maxDistance: fineLd ? pairLimit : undefined,
        }),
      };
      return fineLd ? withMaxDistance(result, pairLimit) : result;
    } catch (error) {
      return empty(
        "Sampled LD preview failed (" + error.message +
        "); load the full data folder for all LD."
      );
    }
  }

  async function queryFullLd(chrom, start, end, width, options) {
    const opts = options || {};
    const fineLd = !!opts.fineLd;
    const span = end - start;
    let sawFile = false;
    let failed = false;
    const candidates = fineLd ? fineLayerCandidates(span) : layerCandidates(span);
    for (const layer of candidates) {
      const name = chrom + "." + layer.tag + ".ld";
      let reader = null;
      try {
        reader = await openReader(name);
      } catch (_error) {
        failed = true;
      }
      if (!reader) continue;
      sawFile = true;
      try {
        await reader.validate();
        const lo = await reader.lowerBound(start);
        const hi = await reader.upperBound(end);
        const count = hi - lo;
        if (count <= 0) continue;
        const positionLimit = fineLd
          ? layer.resolution === 0
            ? MAX_LD_POSITIONS
            : MAX_FINE_LD_POSITIONS
          : MAX_LD_POSITIONS;
        if (count > positionLimit) continue;
        const positions = await reader.positions(lo, count);
        const offsets = await reader.offsets(lo, count + 1);
        let forwardLimits = null;
        let maxDistance = null;
        if (fineLd) {
          maxDistance = Math.min(
            MAX_FINE_LD_DISTANCE,
            Number(layer.maxDistance)
          );
          forwardLimits = forwardLimitsForPositions(positions, maxDistance);
        }
        const { specs, totalNeed } = pairSpecs(offsets, count, forwardLimits);
        const rows = await readPairBytes(reader, offsets, count, specs, totalNeed);
        const matrix = makeMatrix(positions, rows, null, "ld", start, end, width);
        const result = {
          positions: matrix.positions,
          genes: null,
          values: matrix.values,
          resolution: layer.resolution,
          note: fullNote(reader, name, "ld", layer.resolution, layer, {
            span,
            maxDistance: fineLd ? maxDistance : undefined,
            decimated: matrix.decimated,
            bins: matrix.bins,
          }),
        };
        return fineLd ? withMaxDistance(result, maxDistance) : result;
      } catch (_error) {
        failed = true;
      }
    }
    if (sawFile) {
      return emptyResult(
        "ld",
        "Full tile files exist for " + chrom + " but no usable LD window covers [" + start + "," + end + "]" + (failed ? "; some reads failed." : ".")
      );
    }
    return emptyResult(
      "ld",
      "No local or HTTP tile data for " + chrom + " LD in [" + start + "," + end + "]" + (failed ? "; tile reads failed." : ".") + " No embedded lite window covers this interval."
    );
  }

  async function readBurdenMatrix(reader, base, chrom, kind, mask, n, start, end, width, options) {
    const opts = options || {};
    const noGenesPrefix = opts.noGenesPrefix || "Full burden data for ";
    const readFailurePrefix = opts.readFailurePrefix || "Burden tile read failed for ";
    const getGenes = opts.getGenes || (async (totalGenes) => loadGenes(base + ".genes.tsv", totalGenes));
    try {
      await reader.validate();
      const totalGenes = await reader.n();
      if (totalGenes > MAX_BURDEN_POSITIONS) {
        return {
          result: null,
          failure: "Too many burden genes for " + chrom + " (" + totalGenes + "); zoom in",
        };
      }
      const lo = await reader.lowerBound(start);
      const hi = await reader.upperBound(end);
      const count = hi - lo;
      if (count <= 0) {
        return {
          result: null,
          failure: noGenesPrefix + base + " has no genes in [" + start + "," + end + "]",
        };
      }
      const positions = await reader.positions(lo, count);
      const offsets = await reader.offsets(lo, count + 1);
      const genes = await getGenes(totalGenes);
      if (!genes) {
        return {
          result: null,
          failure: noGenesPrefix + base + " is missing its genes table",
        };
      }
      for (let i = 0; i < count; i += 1) {
        if (Number(genes.positions[lo + i]) !== Number(positions[i])) {
          throw new Error(base + ".genes.tsv positions do not match the matrix");
        }
      }
      const { specs, totalNeed } = pairSpecs(offsets, count);
      const rows = await readPairBytes(reader, offsets, count, specs, totalNeed);
      const matrix = makeMatrix(positions, rows, genes.genes.slice(lo, hi), kind, start, end, width);
      return {
        result: {
          positions: matrix.positions,
          genes: matrix.genes,
          values: matrix.values,
          resolution: 0,
          note: fullNote(reader, base + ".bc", kind, 0, null, {
            mask,
            n,
            decimated: matrix.decimated,
            bins: matrix.bins,
            genesBinned: matrix.decimated,
          }),
        },
        failure: null,
      };
    } catch (error) {
      return {
        result: null,
        failure:
          readFailurePrefix + base + ": " +
          (error && error.message ? error.message : String(error)),
      };
    }
  }

  async function queryFullBurden(chrom, kind, mask, n, start, end, width) {
    const base = chrom + "." + mask + "." + n;
    let reader = null;
    try {
      reader = await openReader(base + ".bc");
    } catch (error) {
      return {
        result: null,
        failure: "Burden tile open failed for " + base + ": " + error.message,
      };
    }
    if (!reader) return { result: null, failure: null };
    return readBurdenMatrix(reader, base, chrom, kind, mask, n, start, end, width);
  }

  async function queryEmbeddedBurden(chrom, kind, mask, n, start, end, width) {
    const base = chrom + "." + mask + "." + n;
    let pair = null;
    try {
      pair = await loadEmbeddedBurdenPair(base);
    } catch (error) {
      return {
        result: null,
        failure:
          "Embedded full burden open failed for " + base + ": " +
          (error && error.message ? error.message : String(error)),
      };
    }
    if (!pair) return { result: null, failure: null };
    const reader = new BinaryReader(memorySource(pair.bcName, pair.bcBytes, "embedded"));
    return readBurdenMatrix(reader, base, chrom, kind, mask, n, start, end, width, {
      noGenesPrefix: "Embedded full burden data for ",
      readFailurePrefix: "Embedded full burden read failed for ",
      getGenes: async (totalGenes) => embeddedGenes(pair, totalGenes),
    });
  }

  function normalizeWidth(value) {
    const number = value === undefined ? 850 : Number(value);
    if (!Number.isFinite(number) || number < 1) return null;
    return Math.min(MAX_DISPLAY_BINS, Math.max(1, Math.floor(number)));
  }

  async function queryFineLd(chrom, start, end, width, lite) {
    let full = null;
    try {
      full = await queryFullLd(chrom, start, end, width, { fineLd: true });
    } catch (_error) {
      full = null;
    }
    if (full && Array.isArray(full.positions) && full.positions.length > 0) {
      return withMaxDistance(full, full.maxDistance);
    }
    let embedded = null;
    let liteFailure = null;
    try {
      embedded = queryLiteLd(lite, chrom, start, end, width, { fineLd: true });
    } catch (error) {
      liteFailure = error;
    }
    if (embedded && embedded.positions.length > 0) return embedded;
    const preview = queryPreviewLd(
      root.WapPreviewLD, chrom, start, end, width, { fineLd: true }
    );
    if (preview) return preview;
    if (full) return withMaxDistance(full, full.maxDistance);
    if (embedded) return withMaxDistance(embedded, embedded.maxDistance);
    if (liteFailure) {
      return withMaxDistance(
        emptyResult(
          "ld",
          "Embedded lite LD failed for " + chrom + ": " + liteFailure.message
        ),
        0
      );
    }
    return withMaxDistance(
      emptyResult(
        "ld",
        "No local or HTTP tile data for " + chrom + " LD in [" + start + "," + end +
        "]; no embedded lite window covers this interval."
      ),
      0
    );
  }

  function emptyGenomeLd(note) {
    return {
      positions: [],
      genes: null,
      values: new Float32Array(0),
      resolution: 0,
      maxDistance: 0,
      note,
    };
  }

  function genomeLd(chrom) {
    if (typeof chrom !== "string" || !chrom) {
      return emptyGenomeLd("WapTiles.genomeLd needs a chromosome.");
    }
    const preview = root.WapPreviewLD;
    if (!preview || typeof preview !== "object") {
      return emptyGenomeLd("WapPreviewLD is unavailable for whole-chromosome LD overview.");
    }
    const entries = preview[chrom];
    if (!Array.isArray(entries)) {
      return emptyGenomeLd("WapPreviewLD has no 2 Mb / 100 Mb level for " + chrom + ".");
    }
    const bp = 2_000_000;
    const maxDistance = 100_000_000;
    const coarse = entries.filter(
      (entry) =>
        entry &&
        typeof entry === "object" &&
        Number(entry.bp) === bp &&
        Number(entry.span) === maxDistance
    );
    if (!coarse.length) {
      return emptyGenomeLd("WapPreviewLD has no 2 Mb / 100 Mb level for " + chrom + ".");
    }
    const entry = coarse[0];
    try {
      const k = Math.ceil(maxDistance / bp);
      const positions = decodePreviewPositions(entry.p);
      const bytes = base64ToBytes(entry.v);
      if (bytes.length !== positions.length * k) {
        throw new Error("Preview value payload has the wrong length");
      }
      if (positions.length < 2) {
        return emptyGenomeLd(
          "WapPreviewLD 2 Mb / 100 Mb level for " + chrom + " has fewer than 2 markers."
        );
      }
      let selected = null;
      let bounded = false;
      if (positions.length <= MAX_LD_POSITIONS) {
        selected = positions.map((_position, index) => index);
      } else {
        const step = Math.max(
          1,
          Math.ceil((positions.length - 1) / (MAX_LD_POSITIONS - 1))
        );
        selected = [];
        for (let index = 0; index < positions.length - 1; index += step) {
          selected.push(index);
        }
        selected.push(positions.length - 1);
        bounded = true;
      }
      const selectedPositions = selected.map((index) => positions[index]);
      const rows = new Array(selected.length);
      for (let row = 0; row < selected.length; row += 1) {
        const originalRow = selected[row];
        const rowBytes = new Uint8Array(selected.length - 1 - row);
        rowBytes.fill(255);
        for (let offset = 0; offset < rowBytes.length; offset += 1) {
          const originalColumn = selected[row + 1 + offset];
          if (positions[originalColumn] - positions[originalRow] > maxDistance) {
            continue;
          }
          const column = originalColumn - originalRow - 1;
          if (column < 0 || column >= k) continue;
          rowBytes[offset] = bytes[originalRow * k + column];
        }
        rows[row] = rowBytes;
      }
      const matrix = makeMatrix(
        selectedPositions,
        rows,
        null,
        "ld",
        selectedPositions[0],
        selectedPositions[selected.length - 1],
        selected.length
      );
      const note =
        "WapPreviewLD whole-chromosome " + chrom + ": " + bp +
        " bp spacing, pairs limited to " + maxDistance + " bp" +
        (bounded ? ", bounded to " + MAX_LD_POSITIONS + " markers" : "") +
        "; true marker pairs.";
      return {
        positions: matrix.positions,
        genes: null,
        values: matrix.values,
        resolution: bp,
        maxDistance,
        note,
      };
    } catch (error) {
      return emptyGenomeLd(
        "WapPreviewLD 2 Mb / 100 Mb level for " + chrom +
        " is unreadable (" + error.message + ")."
      );
    }
  }

  async function query(options) {
    const opts = options || {};
    const chrom = opts.chrom;
    if (typeof chrom !== "string" || !chrom) throw new TypeError("WapTiles.query needs a chromosome");
    const start = Number(opts.start);
    const end = Number(opts.end);
    const kind = opts.kind === undefined ? "ld" : opts.kind;
    if (!["ld", "r", "r2"].includes(kind)) throw new TypeError("Unsupported WapTiles kind: " + kind);
    const fineLd = opts.fineLd === true && kind === "ld";
    if (!Number.isFinite(start) || !Number.isFinite(end) || start > end) {
      const invalid = emptyResult(kind, "Invalid genomic interval for " + chrom + ".");
      return fineLd ? withMaxDistance(invalid, 0) : invalid;
    }
    const width = normalizeWidth(opts.width);
    if (width === null) {
      const invalid = emptyResult(kind, "Invalid tile width.");
      return fineLd ? withMaxDistance(invalid, 0) : invalid;
    }
    const mask = opts.mask === undefined ? "plof" : opts.mask;
    if (mask !== "plof" && mask !== "protein") {
      throw new TypeError("Unsupported burden mask: " + mask);
    }
    const n = opts.n === undefined ? 1981 : Number(opts.n);
    if (!Number.isInteger(n) || n <= 0) throw new TypeError("WapTiles.query needs a positive integer n");
    const lite = opts.lite || null;

    try {
      if (kind === "ld") {
        if (fineLd) return await queryFineLd(chrom, start, end, width, lite);
        let result = null;
        try {
          result = await queryFullLd(chrom, start, end, width, {});
        } catch (_error) {
          result = null;
        }
        if (result && result.note && result.note.indexOf("No local or HTTP tile data") === 0) {
          const embedded = queryLiteLd(lite, chrom, start, end, width);
          if (embedded) return embedded;
          const preview = queryPreviewLd(root.WapPreviewLD, chrom, start, end, width);
          if (preview) return preview;
          return result;
        }
        if (result && result.note && result.note.indexOf("Full tile files exist") === 0) {
          const embedded = queryLiteLd(lite, chrom, start, end, width);
          if (embedded) return embedded;
          const preview = queryPreviewLd(root.WapPreviewLD, chrom, start, end, width);
          if (preview) return preview;
          return result;
        }
        if (result) return result;
        const embedded = queryLiteLd(lite, chrom, start, end, width);
        if (embedded) return embedded;
        const preview = queryPreviewLd(root.WapPreviewLD, chrom, start, end, width);
        if (preview) return preview;
        return emptyResult(
          "ld",
          "No local or HTTP tile data for " + chrom + " LD in [" + start + "," + end + "]; no embedded lite window covers this interval."
        );
      }

      let full = { result: null, failure: null };
      try {
        full = await queryFullBurden(chrom, kind, mask, n, start, end, width);
      } catch (error) {
        full = {
          result: null,
          failure:
            "Burden tile read failed for " + chrom + "." + mask + "." + n + ": " + error.message,
        };
      }
      if (full && full.result) return full.result;
      let fullFailure = full && full.failure ? full.failure : null;
      let embeddedFull = { result: null, failure: null };
      try {
        embeddedFull = await queryEmbeddedBurden(chrom, kind, mask, n, start, end, width);
      } catch (error) {
        embeddedFull = {
          result: null,
          failure:
            "Embedded full burden read failed for " + chrom + "." + mask + "." + n + ": " +
            (error && error.message ? error.message : String(error)),
        };
      }
      if (embeddedFull && embeddedFull.result) return embeddedFull.result;
      if (embeddedFull && embeddedFull.failure) {
        fullFailure = fullFailure ? fullFailure + "; " + embeddedFull.failure : embeddedFull.failure;
      }
      const embedded = queryLiteBurden(lite, chrom, kind, mask, n, start, end, width);
      if (embedded) {
        if (fullFailure) return annotateLiteFallback(embedded, fullFailure);
        return embedded;
      }
      if (fullFailure) {
        return emptyResult(
          kind,
          fullFailure + "; no embedded lite window covers this interval."
        );
      }
      return emptyResult(
        kind,
        "No local or HTTP burden data for " + chrom + " " + mask + " n=" + n + " in [" + start + "," + end + "]; no embedded lite window covers this interval."
      );
    } catch (error) {
      const failed = emptyResult(kind, "Tile query failed: " + error.message);
      return fineLd ? withMaxDistance(failed, 0) : failed;
    }
  }

  function attach(fileList) {
    state.files.clear();
    resetSourceCaches();
    let total = 0;
    if (fileList && typeof fileList.length === "number") {
      total = fileList.length;
      for (let i = 0; i < total; i += 1) {
        const file = fileList[i];
        if (!file) continue;
        const name = file.name || String(file.webkitRelativePath || "").split("/").pop();
        if (!name) continue;
        if (LD_NAME.test(name) || BC_NAME.test(name) || GENES_NAME.test(name)) {
          state.files.set(name, file);
        }
      }
    }
    state.hasLocalInput = total > 0;
    return state.files.size;
  }

  root.WapTiles = { attach, query, genomeLd };
})(typeof window !== "undefined" ? window : globalThis);
