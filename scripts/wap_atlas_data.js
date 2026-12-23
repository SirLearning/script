/*
 * WAP Association Atlas data runtime (classic script, no modules).
 *
 * The generated inline script installs window.__WAP_ATLAS_PAYLOAD__ first and
 * then this file.  The payload carries gzip-compressed metadata and one
 * gzip-compressed binary series per trait/mask/method family.  Metadata is
 * decoded by load(); a family series is decoded lazily by points(family).
 *
 * Public API:
 *   await WapData.load() -> {version, chroms, traits, genes, density,
 *                            families, lite, qc}
 *   await WapData.points(family) -> {genes, chroms, positions, before, after}
 *
 * Numeric arrays are typed arrays.  before and after are -log10(p) values.
 */
(function (global) {
  "use strict";

  var PAYLOAD_FORMAT = "wap-atlas-data/2";
  var VALUE_SCALE = 500;
  var OVERFLOW_SENTINEL = 65535;
  var HEADER_ALIGNMENT = 8;

  var payload = global.__WAP_ATLAS_PAYLOAD__;
  if (!payload || typeof payload !== "object") {
    throw new Error(
      "WAP Atlas data payload is missing. The inline WAP data script must be " +
      "installed after the atlas HTML template marker."
    );
  }
  if (payload.format !== PAYLOAD_FORMAT) {
    throw new Error(
      "WAP Atlas data payload has unsupported format " + JSON.stringify(payload.format)
    );
  }

  var meta = null;
  var metaPromise = null;
  var familyByKey = null;
  var geneIds = null;
  var geneChroms = null;
  var pointCache = new Map();
  var pointPromises = new Map();
  var locusCache = new Map();
  var locusPromises = new Map();

  function familyKey(family) {
    return String(family.trait) + "|" + String(family.mask) + "|" + String(family.method);
  }

  function parseHeader(text) {
    try {
      return JSON.parse(text);
    } catch (error) {
      throw new Error("WAP Atlas series header JSON is invalid: " + error.message);
    }
  }

  function decodeBase64(text, label) {
    if (typeof atob !== "function") {
      throw new Error(
        "WAP Atlas: this browser does not provide atob; base64 payloads cannot be decoded."
      );
    }
    var binary;
    try {
      binary = atob(text);
    } catch (error) {
      throw new Error("WAP Atlas " + label + " base64 decode failed: " + error.message);
    }
    var bytes = new Uint8Array(binary.length);
    for (var i = 0; i < binary.length; i += 1) {
      bytes[i] = binary.charCodeAt(i);
    }
    return bytes;
  }

  async function gunzip(bytes, label) {
    if (
      typeof DecompressionStream !== "function" ||
      typeof Blob !== "function" ||
      typeof Response !== "function"
    ) {
      throw new Error(
        "WAP Atlas requires browser gzip support (DecompressionStream, Blob and " +
        "Response). Open the atlas in a current desktop browser; " + label +
        " could not be decoded."
      );
    }
    var stream;
    try {
      stream = new Blob([bytes]).stream().pipeThrough(new DecompressionStream("gzip"));
    } catch (error) {
      throw new Error(
        "WAP Atlas " + label + " gzip decoder setup failed: " + error.message
      );
    }
    try {
      var buffer = await new Response(stream).arrayBuffer();
      return new Uint8Array(buffer);
    } catch (error) {
      throw new Error("WAP Atlas " + label + " gzip decode failed: " + error.message);
    }
  }

  function buildGeneDictionary(data) {
    if (!Array.isArray(data.chroms)) {
      throw new Error("WAP Atlas metadata has no chromosome list");
    }
    if (!data.genes || typeof data.genes !== "object") {
      throw new Error("WAP Atlas metadata has no gene dictionary");
    }
    var known = new Set();
    var ids = [];
    var chroms = [];
    for (var ci = 0; ci < data.chroms.length; ci += 1) {
      var chrom = data.chroms[ci].chrom;
      known.add(chrom);
      var rows = data.genes[chrom];
      if (rows === undefined) {
        continue;
      }
      if (!Array.isArray(rows)) {
        throw new Error("WAP Atlas gene rows for " + chrom + " are not an array");
      }
      for (var gi = 0; gi < rows.length; gi += 1) {
        var row = rows[gi];
        if (!Array.isArray(row) || row.length < 4) {
          throw new Error("WAP Atlas has a malformed gene row on " + chrom);
        }
        ids.push(String(row[0]));
        chroms.push(chrom);
      }
    }
    var unknownGenes = Object.keys(data.genes).filter(function (chrom) {
      return !known.has(chrom);
    });
    if (unknownGenes.length) {
      throw new Error(
        "WAP Atlas gene dictionary includes chromosomes absent from chroms: " +
        unknownGenes.join(", ")
      );
    }
    geneIds = ids;
    geneChroms = chroms;
  }

  async function load() {
    if (meta) {
      return meta;
    }
    if (!metaPromise) {
      metaPromise = (async function () {
        if (typeof payload.meta !== "string") {
          throw new Error("WAP Atlas metadata gzip payload is missing");
        }
        var compressed = decodeBase64(payload.meta, "metadata");
        var raw = await gunzip(compressed, "metadata");
        var decoded;
        try {
          decoded = JSON.parse(new TextDecoder().decode(raw));
        } catch (error) {
          throw new Error("WAP Atlas metadata JSON is invalid: " + error.message);
        }
        if (!decoded || typeof decoded !== "object") {
          throw new Error("WAP Atlas metadata is not an object");
        }
        if (decoded.version !== "lite" && decoded.version !== "full") {
          throw new Error(
            "WAP Atlas metadata has unsupported version " + JSON.stringify(decoded.version)
          );
        }
        if (payload.version && payload.version !== decoded.version) {
          throw new Error(
            "WAP Atlas payload version " + payload.version +
            " differs from metadata version " + decoded.version
          );
        }
        if (!Array.isArray(decoded.traits) || !Array.isArray(decoded.families)) {
          throw new Error("WAP Atlas metadata has no trait or family list");
        }
        buildGeneDictionary(decoded);
        familyByKey = new Map();
        for (var fi = 0; fi < decoded.families.length; fi += 1) {
          var family = decoded.families[fi];
          if (
            !family || typeof family.trait !== "string" ||
            typeof family.mask !== "string" || typeof family.method !== "string"
          ) {
            throw new Error("WAP Atlas metadata has a malformed family entry");
          }
          var key = familyKey(family);
          if (familyByKey.has(key)) {
            throw new Error("WAP Atlas metadata has duplicate family " + key);
          }
          familyByKey.set(key, family);
        }
        meta = decoded;
        return meta;
      })().catch(function (error) {
        metaPromise = null;
        throw error;
      });
    }
    return metaPromise;
  }

  function overflowMap(entries, n, label) {
    var result = new Map();
    if (entries === undefined) {
      return result;
    }
    if (!Array.isArray(entries)) {
      throw new Error("WAP Atlas " + label + " overflow table is malformed");
    }
    for (var i = 0; i < entries.length; i += 1) {
      var entry = entries[i];
      if (!Array.isArray(entry) || entry.length !== 2) {
        throw new Error("WAP Atlas " + label + " overflow entry is malformed");
      }
      var index = entry[0];
      var value = entry[1];
      if (
        !Number.isInteger(index) || index < 0 || index >= n ||
        typeof value !== "number" || !Number.isFinite(value)
      ) {
        throw new Error("WAP Atlas " + label + " overflow entry is out of range");
      }
      result.set(index, value);
    }
    return result;
  }

  function decodeLocusTable(mask) {
    var encoded = payload.loci && payload.loci[mask];
    if (typeof encoded !== "string") {
      throw new Error("WAP Atlas has no locus position table for mask " + mask);
    }
    if (locusCache.has(mask)) {
      return Promise.resolve(locusCache.get(mask));
    }
    if (!locusPromises.has(mask)) {
      locusPromises.set(
        mask,
        (async function () {
          var compressed = decodeBase64(encoded, "loci " + mask);
          var raw = await gunzip(compressed, "loci " + mask);
          if (raw.byteLength !== geneIds.length * 4) {
            throw new Error(
              "WAP Atlas locus table " + mask +
              " has " + raw.byteLength + " bytes; expected " + (geneIds.length * 4)
            );
          }
          var table = new Uint32Array(raw.buffer, raw.byteOffset, geneIds.length);
          locusCache.set(mask, table);
          locusPromises.delete(mask);
          return table;
        })().catch(function (error) {
          locusPromises.delete(mask);
          throw error;
        })
      );
    }
    return locusPromises.get(mask);
  }

  function decodeSeries(key, expectedCount, mask) {
    var encoded = payload.chunks && payload.chunks[key];
    if (typeof encoded !== "string") {
      throw new Error("WAP Atlas has no encoded point series for " + key);
    }
    return (async function () {
      var loci = await decodeLocusTable(mask);
      var compressed = decodeBase64(encoded, "points " + key);
      var raw = await gunzip(compressed, "points " + key);
      if (raw.byteLength < 4) {
        throw new Error("WAP Atlas point series " + key + " is truncated");
      }
      var view = new DataView(raw.buffer, raw.byteOffset, raw.byteLength);
      var headerLength = view.getUint32(0, true);
      var headerEnd = 4 + headerLength;
      if (headerEnd > raw.byteLength) {
        throw new Error("WAP Atlas point series " + key + " header is truncated");
      }
      var header = parseHeader(new TextDecoder().decode(raw.subarray(4, headerEnd)));
      var n = header.n;
      if (!Number.isInteger(n) || n < 0) {
        throw new Error("WAP Atlas point series " + key + " has an invalid count");
      }
      if (n !== expectedCount) {
        throw new Error(
          "WAP Atlas point series " + key + " count " + n +
          " differs from family count " + expectedCount
        );
      }
      var dataStart = headerEnd + ((HEADER_ALIGNMENT - (headerEnd % HEADER_ALIGNMENT)) % HEADER_ALIGNMENT);
      var expectedBytes = dataStart + n * 4 + n * 2 + n * 2;
      if (raw.byteLength !== expectedBytes) {
        throw new Error("WAP Atlas point series " + key + " has an unexpected byte length");
      }
      var offset = raw.byteOffset + dataStart;
      var geneIndices = new Uint32Array(raw.buffer, offset, n);
      var beforeQ = new Uint16Array(raw.buffer, offset + n * 4, n);
      var afterQ = new Uint16Array(raw.buffer, offset + n * 6, n);
      var beforeOverflow = overflowMap(header.b, n, key + " before");
      var afterOverflow = overflowMap(header.a, n, key + " after");

      var genes = new Array(n);
      var chroms = new Array(n);
      var positions = new Uint32Array(n);
      for (var i = 0; i < n; i += 1) {
        var geneIndex = geneIndices[i];
        if (geneIndex >= geneIds.length) {
          throw new Error(
            "WAP Atlas point series " + key + " references an unknown gene index"
          );
        }
        genes[i] = geneIds[geneIndex];
        chroms[i] = geneChroms[geneIndex];
        if (geneChroms[geneIndex] === undefined) {
          throw new Error("WAP Atlas point series " + key + " gene has no chromosome");
        }
        var position = loci[geneIndex];
        if (!position) {
          throw new Error(
            "WAP Atlas point series " + key + " has no tested position for " +
            geneIds[geneIndex] + " under mask " + mask
          );
        }
        positions[i] = position;
      }

      function decodeValues(quantized, overflow, label) {
        var values = new Float64Array(n);
        for (var j = 0; j < n; j += 1) {
          var q = quantized[j];
          var value;
          if (q === OVERFLOW_SENTINEL) {
            if (!overflow.has(j)) {
              throw new Error(
                "WAP Atlas point series " + key + " " + label +
                " has an overflow sentinel without a value"
              );
            }
            value = overflow.get(j);
          } else {
            value = q / VALUE_SCALE;
          }
          if (!Number.isFinite(value)) {
            throw new Error(
              "WAP Atlas point series " + key + " " + label +
              " contains a non-finite value"
            );
          }
          values[j] = value;
        }
        return values;
      }

      return {
        genes: genes,
        chroms: chroms,
        positions: positions,
        before: decodeValues(beforeQ, beforeOverflow, "before"),
        after: decodeValues(afterQ, afterOverflow, "after"),
      };
    })();
  }

  async function points(family) {
    if (!family || typeof family !== "object") {
      throw new Error("WAP Atlas points() requires a family object");
    }
    if (
      typeof family.trait !== "string" ||
      typeof family.mask !== "string" ||
      typeof family.method !== "string"
    ) {
      throw new Error("WAP Atlas points() family lacks trait, mask or method");
    }
    var data = await load();
    var key = familyKey(family);
    var known = familyByKey.get(key);
    if (!known) {
      throw new Error("WAP Atlas has no family " + key);
    }
    if (pointCache.has(key)) {
      return pointCache.get(key);
    }
    if (!pointPromises.has(key)) {
      pointPromises.set(
        key,
        decodeSeries(key, known.count, known.mask).then(function (result) {
          pointCache.set(key, result);
          pointPromises.delete(key);
          return result;
        }).catch(function (error) {
          pointPromises.delete(key);
          throw error;
        })
      );
    }
    return pointPromises.get(key);
  }

  var WapData = {
    load: load,
    points: points,
  };
  if (global.WapData && global.WapData !== WapData) {
    throw new Error("WAP Atlas runtime would overwrite an existing window.WapData");
  }
  global.WapData = WapData;
})(typeof window !== "undefined" ? window : globalThis);
