"""Build compact embedded windows for the WAP Atlas LD/burden tiles.

The browser reader lives in ``wap_atlas_tiles.js``.  This module only reads
the fixed binary contracts and returns a JSON-serialisable lite object.  It
never synthesises a matrix: a missing file or a missing pair stays absent.

Output shape::

    {"format": "wap-atlas-tiles-lite", "version": 1,
     "chromosomes": {chrom: {
         "ld": [{"start", "end", "resolution", "preview", "binned",
                 "positions", "values"}],
         "burden": {mask: {str(sample_count): [{"start", "end", "binned",
                                                 "positions", "genes",
                                                 "values"}]}}}}}

``values`` is a base64 row-major uint8 square (255 missing; diagonals are
missing because the binary contract excludes them).  LD bytes are
``round(r2 * 254)`` and burden bytes are ``round((r + 1) * 127)``.  Coordinates
are 1-based with inclusive start and end.  Window extraction keeps at most
``LITE_MAX_POSITIONS`` positions: dense exact windows fall back to the 1 kb
layer, and any still-dense window is bin-mean aggregated rather than padded.
"""

import base64
import math
import os
import sys
from array import array
from collections import OrderedDict
from pathlib import Path

LITE_FORMAT = "wap-atlas-tiles-lite"
LITE_VERSION = 1
LITE_MAX_POSITIONS = 1024

# Contract layer tag, resolution in bp, and maximum inclusive pair distance.
LD_LAYERS = (
    ("0", 0, 100_000),
    ("1000", 1000, 100_000),
    ("5000", 5000, 1_000_000),
    ("50000", 50000, 10_000_000),
    ("100000", 100000, 100_000_000),
)
BURDEN_MAX_DISTANCE = 10_000_000

_META_CHUNK_BYTES = 64 * 1024
_META_CACHE_CHUNKS = 32


class _BinaryReader:
    """Lazy range reader for the shared LD and burden binary layout."""

    def __init__(self, path):
        self.path = Path(path)
        self._file = open(self.path, "rb")
        self._size = os.fstat(self._file.fileno()).st_size
        self._n = None
        self._validated = False
        self._position_cache = OrderedDict()
        self._offset_cache = OrderedDict()

    def close(self):
        self._file.close()

    def __enter__(self):
        return self

    def __exit__(self, *_exc):
        self.close()

    def _read(self, offset, length):
        if offset < 0 or length < 0 or offset + length > self._size:
            raise ValueError(
                f"{self.path.name}: byte range {offset}:{offset + length} "
                f"exceeds {self._size}-byte file"
            )
        self._file.seek(offset)
        data = self._file.read(length)
        if len(data) != length:
            raise ValueError(f"{self.path.name}: short read at {offset}:{length}")
        return data

    def _chunk(self, cache, base, item_size, items_per_chunk, chunk_index):
        cached = cache.get(chunk_index)
        if cached is not None:
            cache.move_to_end(chunk_index)
            return cached
        chunk_start = base + chunk_index * item_size * items_per_chunk
        length = min(item_size * items_per_chunk, self._size - chunk_start)
        if length <= 0:
            raise ValueError(f"{self.path.name}: metadata chunk beyond file end")
        data = self._read(chunk_start, length)
        cache[chunk_index] = data
        while len(cache) > _META_CACHE_CHUNKS:
            cache.popitem(last=False)
        return data

    def _cached_items(self, cache, base, item_size, items_per_chunk, first, count):
        if count <= 0:
            return b""
        out = bytearray()
        index = first
        remaining = count
        while remaining:
            chunk_index = index // items_per_chunk
            within = index % items_per_chunk
            take = min(items_per_chunk - within, remaining)
            data = self._chunk(
                cache, base, item_size, items_per_chunk, chunk_index
            )
            start = within * item_size
            out += data[start:start + take * item_size]
            index += take
            remaining -= take
        return bytes(out)

    @property
    def n(self):
        if self._n is None:
            if self._size < 4:
                raise ValueError(f"{self.path.name}: missing uint32 header")
            self._n = int.from_bytes(self._read(0, 4), "little")
        return self._n

    @property
    def value_start(self):
        n = self.n
        return 4 + 4 * n + 8 * (n + 1)

    def _validate_layout(self):
        if self._validated:
            return
        n = self.n
        if self._size < self.value_start:
            raise ValueError(f"{self.path.name}: truncated positions/offsets")
        first = self.offsets(0, 1)[0]
        last = self.offsets(n, 1)[0]
        if first != 0:
            raise ValueError(f"{self.path.name}: first offset is not zero")
        if self.value_start + last > self._size:
            raise ValueError(f"{self.path.name}: value area exceeds file size")
        self._validated = True

    def positions(self, first, count):
        n = self.n
        if first < 0 or count < 0 or first + count > n:
            raise ValueError(f"{self.path.name}: position range outside matrix")
        raw = self._cached_items(
            self._position_cache, 4, 4, _META_CHUNK_BYTES // 4,
            first, count,
        )
        values = array("I")
        values.frombytes(raw)
        if sys.byteorder != "little":
            values.byteswap()
        return [int(value) for value in values]

    def offsets(self, first, count):
        n = self.n
        if first < 0 or count < 0 or first + count > n + 1:
            raise ValueError(f"{self.path.name}: offset range outside matrix")
        raw = self._cached_items(
            self._offset_cache, 4 + 4 * n, 8,
            _META_CHUNK_BYTES // 8, first, count,
        )
        values = array("d")
        values.frombytes(raw)
        if sys.byteorder != "little":
            values.byteswap()
        integers = []
        previous = None
        for value in values:
            if not math.isfinite(value) or value < 0 or int(value) != value:
                raise ValueError(f"{self.path.name}: invalid cumulative offset")
            integer = int(value)
            if previous is not None and integer < previous:
                raise ValueError(f"{self.path.name}: offsets are not monotonic")
            integers.append(integer)
            previous = integer
        return integers

    def lower_bound(self, target):
        low = 0
        high = self.n
        while low < high:
            middle = (low + high) // 2
            if self.positions(middle, 1)[0] < target:
                low = middle + 1
            else:
                high = middle
        return low

    def upper_bound(self, target):
        low = 0
        high = self.n
        while low < high:
            middle = (low + high) // 2
            if self.positions(middle, 1)[0] <= target:
                low = middle + 1
            else:
                high = middle
        return low

    def values(self, offset, length):
        self._validate_layout()
        if offset < 0 or length < 0:
            raise ValueError(f"{self.path.name}: invalid value range")
        if length == 0:
            return b""
        return self._read(self.value_start + offset, length)


def _decode_value(byte, kind):
    if kind == "ld":
        return byte / 254.0
    if kind == "r":
        return byte / 127.0 - 1.0
    raise ValueError(f"Unknown tile kind: {kind}")


def _encode_value(value, kind):
    if kind == "ld":
        scaled = 0.0 if value < 0 else value * 254.0
    elif kind == "r":
        clamped = min(1.0, max(-1.0, value))
        scaled = (clamped + 1.0) * 127.0
    else:
        raise ValueError(f"Unknown tile kind: {kind}")
    encoded = int(math.floor(scaled + 0.5))
    return max(0, min(254, encoded))


def _extract_window(reader, start, end, cap, kind, genes=None):
    """Extract pairs in [start, end], binning to cap bins only if needed."""
    lo = reader.lower_bound(start)
    hi = reader.upper_bound(end)
    count = hi - lo
    if count <= 0:
        return None
    positions = reader.positions(lo, count)
    offsets = reader.offsets(lo, count + 1)
    for index in range(1, len(positions)):
        if positions[index] < positions[index - 1]:
            raise ValueError(f"{reader.path.name}: positions are not sorted")

    if count <= cap:
        dimension = count
        out_positions = positions
        out_genes = genes[lo:hi] if genes is not None else None
        values = bytearray([255]) * (dimension * dimension)
        binned = False
        for t in range(count):
            row_length = offsets[t + 1] - offsets[t]
            need = min(row_length, count - 1 - t)
            if need <= 0:
                continue
            raw = reader.values(offsets[t], need)
            row = t * dimension
            for offset, byte in enumerate(raw):
                column = t + 1 + offset
                values[row + column] = byte
                values[column * dimension + t] = byte
        return out_positions, out_genes, bytes(values), binned

    span = end - start + 1
    raw_to_compacted = {}
    bin_of = [0] * count
    out_positions = []
    out_genes = [] if genes is not None else None
    for index, position in enumerate(positions):
        raw_bin = min(cap - 1, max(0, (position - start) * cap // span))
        compacted = raw_to_compacted.get(raw_bin)
        if compacted is None:
            compacted = len(out_positions)
            raw_to_compacted[raw_bin] = compacted
            out_positions.append(position)
            if out_genes is not None:
                out_genes.append(genes[lo + index])
        bin_of[index] = compacted
    dimension = len(out_positions)
    sums = [0.0] * (dimension * dimension)
    counts = [0] * (dimension * dimension)
    for t in range(count):
        row_length = offsets[t + 1] - offsets[t]
        need = min(row_length, count - 1 - t)
        if need <= 0:
            continue
        raw = reader.values(offsets[t], need)
        row_bin = bin_of[t]
        for offset, byte in enumerate(raw):
            if byte == 255:
                continue
            column_bin = bin_of[t + 1 + offset]
            cell = row_bin * dimension + column_bin
            sums[cell] += _decode_value(byte, kind)
            counts[cell] += 1
    values = bytearray([255]) * (dimension * dimension)
    for row_bin in range(dimension):
        for column_bin in range(row_bin, dimension):
            cell = row_bin * dimension + column_bin
            if counts[cell]:
                encoded = _encode_value(sums[cell] / counts[cell], kind)
                values[cell] = encoded
                values[column_bin * dimension + row_bin] = encoded
    return out_positions, out_genes, bytes(values), True


def _values_payload(values, dimension):
    return {
        "encoding": "base64-u8",
        "size": dimension,
        "data": base64.b64encode(values).decode("ascii"),
    }


def _open_reader(root, cache, filename):
    reader = cache.get(filename)
    if reader is not None:
        return reader
    path = root / filename
    if not path.is_file():
        return None
    reader = _BinaryReader(path)
    reader.n
    reader._validate_layout()
    cache[filename] = reader
    return reader


def _ld_window(root, cache, chrom, start, end):
    """Return one embedded LD window, preferring exact over 1 kb preview."""
    exact = _open_reader(root, cache, f"{chrom}.0.ld")
    if exact is not None:
        lo = exact.lower_bound(start)
        hi = exact.upper_bound(end)
        count = hi - lo
        if count == 0:
            return None
        if count <= LITE_MAX_POSITIONS:
            positions, _genes, values, binned = _extract_window(
                exact, start, end, LITE_MAX_POSITIONS, "ld"
            )
            return {
                "start": start,
                "end": end,
                "resolution": 0,
                "preview": False,
                "binned": binned,
                "positions": positions,
                "values": _values_payload(values, len(positions)),
            }

    preview = _open_reader(root, cache, f"{chrom}.1000.ld")
    if preview is not None:
        lo = preview.lower_bound(start)
        hi = preview.upper_bound(end)
        if hi - lo > 0:
            positions, _genes, values, binned = _extract_window(
                preview, start, end, LITE_MAX_POSITIONS, "ld"
            )
            return {
                "start": start,
                "end": end,
                "resolution": 1000,
                "preview": True,
                "binned": binned,
                "positions": positions,
                "values": _values_payload(values, len(positions)),
            }
        return None

    if exact is not None:
        # No preview file exists; keep the exact data, bounded by binning.
        positions, _genes, values, binned = _extract_window(
            exact, start, end, LITE_MAX_POSITIONS, "ld"
        )
        return {
            "start": start,
            "end": end,
            "resolution": 0,
            "preview": False,
            "binned": binned,
            "positions": positions,
            "values": _values_payload(values, len(positions)),
        }
    return None


def _load_genes(path, expected_count):
    genes = []
    positions = []
    with path.open(encoding="utf8") as handle:
        header = handle.readline().lstrip("\ufeff").split()
        if header != ["gene", "position"]:
            raise ValueError(f"{path.name}: expected 'gene position' header")
        for line_number, line in enumerate(handle, start=2):
            parts = line.split()
            if len(parts) != 2:
                raise ValueError(f"{path.name}:{line_number}: expected two columns")
            try:
                position = int(parts[1])
            except ValueError as exc:
                raise ValueError(
                    f"{path.name}:{line_number}: invalid gene position"
                ) from exc
            genes.append(parts[0])
            positions.append(position)
    if len(genes) != expected_count:
        raise ValueError(
            f"{path.name}: {len(genes)} genes for {expected_count} matrix rows"
        )
    return genes, positions


def _burden_window(root, cache, gene_cache, chrom, start, end, mask, sample_count):
    base = f"{chrom}.{mask}.{sample_count}"
    reader = _open_reader(root, cache, base + ".bc")
    if reader is None:
        return None
    gene_path = root / (base + ".genes.tsv")
    if not gene_path.is_file():
        return None
    cached = gene_cache.get(gene_path.name)
    if cached is None:
        cached = _load_genes(gene_path, reader.n)
        gene_cache[gene_path.name] = cached
    genes, gene_positions = cached
    lo = reader.lower_bound(start)
    hi = reader.upper_bound(end)
    if hi <= lo:
        return None
    if reader.positions(lo, hi - lo) != gene_positions[lo:hi]:
        raise ValueError(f"{gene_path.name}: positions do not match {base}.bc")
    positions, out_genes, values, binned = _extract_window(
        reader, start, end, LITE_MAX_POSITIONS, "r", genes
    )
    return {
        "start": start,
        "end": end,
        "binned": binned,
        "positions": positions,
        "genes": out_genes,
        "values": _values_payload(values, len(positions)),
    }


def _validate_region(region):
    try:
        chrom = str(region["chrom"])
        start = int(region["start"])
        end = int(region["end"])
        mask = str(region["mask"])
        sample_count = int(region["n"])
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError(
            "Each region needs chrom, start, end, mask and n"
        ) from exc
    if not chrom:
        raise ValueError("Region chrom is empty")
    if start > end:
        raise ValueError("Region start must not exceed end")
    if mask not in {"plof", "protein"}:
        raise ValueError(f"Unsupported burden mask: {mask}")
    if sample_count <= 0:
        raise ValueError("Region n must be positive")
    return chrom, start, end, mask, sample_count


def build_lite(data_dir, regions):
    """Return embedded LD/burden windows for the requested regions.

    Region coordinates follow the browser reader: 1-based positions with an
    inclusive start and end.  The output is deterministic JSON data.
    """
    root = Path(data_dir)
    if not root.is_dir():
        raise FileNotFoundError(f"Tile data directory not found: {root}")

    validated = [_validate_region(region) for region in regions]
    ld_keys = []
    seen_ld = set()
    burden_keys = []
    seen_burden = set()
    for chrom, start, end, mask, sample_count in validated:
        ld_key = (chrom, start, end)
        if ld_key not in seen_ld:
            seen_ld.add(ld_key)
            ld_keys.append(ld_key)
        burden_key = (chrom, start, end, mask, sample_count)
        if burden_key not in seen_burden:
            seen_burden.add(burden_key)
            burden_keys.append(burden_key)
    ld_keys.sort()
    burden_keys.sort()

    cache = {}
    gene_cache = {}
    chromosomes = {}
    try:
        for chrom, start, end in ld_keys:
            window = _ld_window(root, cache, chrom, start, end)
            if window is None:
                continue
            chromosome = chromosomes.setdefault(chrom, {"ld": [], "burden": {}})
            chromosome["ld"].append(window)
        for chrom, start, end, mask, sample_count in burden_keys:
            window = _burden_window(
                root, cache, gene_cache, chrom, start, end, mask, sample_count
            )
            if window is None:
                continue
            chromosome = chromosomes.setdefault(chrom, {"ld": [], "burden": {}})
            by_sample = chromosome["burden"].setdefault(mask, {})
            by_sample.setdefault(str(sample_count), []).append(window)
        for chromosome in chromosomes.values():
            chromosome["ld"].sort(key=lambda window: (window["start"], window["end"]))
            for by_sample in chromosome["burden"].values():
                for windows in by_sample.values():
                    windows.sort(key=lambda window: (window["start"], window["end"]))
    finally:
        for reader in cache.values():
            reader.close()

    return {
        "format": LITE_FORMAT,
        "version": LITE_VERSION,
        "chromosomes": chromosomes,
    }
