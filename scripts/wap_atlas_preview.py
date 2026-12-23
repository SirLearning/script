"""Build the compact genome-wide LD preview source for WAP Atlas v5.

The source uses the already-published LD layers only.  Each requested
``(bp, span, source_tag)`` level selects one real source SNP per fixed
``bp`` bin, keeps the SNP nearest the geometric bin center (first on a
tie), and stores exact source pair bytes in forward rows.

The emitted JavaScript is one uncompressed statement::

    window.WapPreviewLD = {"chr1D": [...], ...};

For a level ``k = ceil(span / bp)`` and selected positions ``p``, ``v`` is
an ``n * k`` row-major uint8 matrix.  For ``i < j`` and
``j - i - 1 < k`` the byte is read from row ``i``, column ``j - i - 1``
of the selected matrix, but only when ``p[j] - p[i] <= span``; pairs
longer than the advertised span are ``255`` even if the source layer
retains their bytes.  Bytes within both bounds are copied verbatim;
``255`` is also used for source-missing pairs and out-of-range padding.
Values are ``b / 254``.
"""

from __future__ import annotations

import argparse
import base64
import json
import struct
from pathlib import Path
from typing import Iterable, Sequence

import numpy as np

CHROMS = tuple(
    f"chr{index}{sub}"
    for index in range(1, 8)
    for sub in ("A", "B", "D")
)

# (bin width bp, pair span, source LD layer tag)
LEVELS = (
    (15000, 100000, "5000"),
    (80000, 1000000, "5000"),
    (400000, 10000000, "50000"),
    (2000000, 100000000, "100000"),
)

MISSING = 255


def level_k(bp: int, span: int) -> int:
    """Return the fixed forward-row width for a preview level."""
    if bp <= 0 or span <= 0:
        raise ValueError("bp and span must be positive")
    return (span + bp - 1) // bp


class SourceLD:
    """Read-only, memory-mapped source LD layer in the tile binary format.

    Layout: uint32 n; uint32 positions[n]; float64 offsets[n + 1];
    uint8 values[offsets[n]].  Only the metadata and requested pair bytes
    are touched; the value matrix is never loaded as a whole.
    """

    def __init__(self, path: str | Path):
        self.path = Path(path)
        self._map = np.memmap(self.path, dtype=np.uint8, mode="r")
        try:
            if self._map.size < 4:
                raise ValueError(f"{self.path.name}: missing uint32 header")
            self.n = struct.unpack_from("<I", self._map, 0)[0]
            self.value_start = 4 + 4 * self.n + 8 * (self.n + 1)
            if self._map.size < self.value_start:
                raise ValueError(f"{self.path.name}: truncated positions/offsets")
            self.positions = np.frombuffer(
                self._map, dtype="<u4", count=self.n, offset=4
            )
            raw_offsets = np.frombuffer(
                self._map,
                dtype="<f8",
                count=self.n + 1,
                offset=4 + 4 * self.n,
            )
            if not np.all(np.isfinite(raw_offsets)):
                raise ValueError(f"{self.path.name}: non-finite cumulative offset")
            if np.any(raw_offsets < 0) or not np.all(
                raw_offsets == np.floor(raw_offsets)
            ):
                raise ValueError(f"{self.path.name}: invalid cumulative offset")
            offsets = raw_offsets.astype(np.int64)
            if offsets[0] != 0:
                raise ValueError(f"{self.path.name}: first offset is not zero")
            if np.any(np.diff(offsets) < 0):
                raise ValueError(f"{self.path.name}: offsets are not monotonic")
            if self.value_start + int(offsets[-1]) > self._map.size:
                raise ValueError(f"{self.path.name}: value area exceeds file size")
            if self.n > 1 and np.any(self.positions[1:] <= self.positions[:-1]):
                raise ValueError(f"{self.path.name}: positions are not sorted")
            if self.n and int(self.positions.min()) < 1:
                raise ValueError(f"{self.path.name}: positions are not 1-based")
            self.offsets = offsets
        except Exception:
            self.close()
            raise

    def close(self) -> None:
        if getattr(self, "_map", None) is not None:
            self._map._mmap.close()
            self._map = None

    def __enter__(self) -> "SourceLD":
        return self

    def __exit__(self, *_exc) -> None:
        self.close()


def select_bin_markers(positions: np.ndarray, bp: int) -> np.ndarray:
    """Select one actual source marker per nonempty fixed-width bp bin.

    Bins are 1-based coordinate bins ``(position - 1) // bp``.  Within a
    nonempty bin the marker closest to the geometric center is selected;
    an exact distance tie selects the first (lowest-position) marker.
    """
    if bp <= 0:
        raise ValueError("bp must be positive")
    values = np.asarray(positions, dtype=np.int64)
    if values.size == 0:
        return np.empty(0, dtype=np.int64)
    zero_based = values - 1
    bins = zero_based // bp
    local = zero_based % bp
    distance2 = np.abs(2 * local - (bp - 1))
    # Primary bin, then center distance, then original source order: the
    # third key makes an exact-distance tie choose the first position.
    order = np.lexsort((np.arange(values.size), distance2, bins))
    ordered_bins = bins[order]
    first = np.empty(order.size, dtype=bool)
    first[0] = True
    first[1:] = ordered_bins[1:] != ordered_bins[:-1]
    selected = order[first]
    selected.sort()
    return selected.astype(np.int64)


def _base64(data: bytes) -> str:
    return base64.b64encode(data).decode("ascii")


def build_level_entry(source: SourceLD, bp: int, span: int) -> dict:
    """Build one chromosome-level preview entry from one source LD layer.

    A source byte is retained only when its row offset is in bounds and
    the actual marker positions are at most ``span`` bp apart (inclusive).
    """
    k = level_k(bp, span)
    selected = select_bin_markers(source.positions, bp)
    positions = source.positions[selected]
    position_values = np.asarray(positions, dtype=np.int64)
    n = int(selected.size)
    values = np.full((n, k), MISSING, dtype=np.uint8)
    if n:
        row_lengths = (
            source.offsets[selected + 1] - source.offsets[selected]
        )
        for column in range(k):
            count = n - 1 - column
            if count <= 0:
                break
            first = selected[:count]
            later = selected[1 + column :]
            relative = later - first - 1
            within_span = (
                position_values[1 + column :] - position_values[:count]
            ) <= span
            available = (relative < row_lengths[:count]) & within_span
            if np.any(available):
                rows = np.flatnonzero(available)
                source_offset = (
                    source.offsets[first[rows]] + relative[rows]
                )
                values[rows, column] = source._map[
                    source.value_start + source_offset
                ]

    return {
        "bp": int(bp),
        "span": int(span),
        "p": _base64(np.asarray(positions, dtype="<u4").tobytes()),
        "v": _base64(values.tobytes(order="C")),
    }


def build_preview(
    full_data_dir: str | Path,
    chroms: Sequence[str] = CHROMS,
    levels: Sequence[tuple[int, int, str]] = LEVELS,
) -> dict:
    """Build the per-chromosome, per-level preview object."""
    root = Path(full_data_dir)
    if not root.is_dir():
        raise ValueError(f"full data directory not found: {root}")
    result: dict[str, list[dict]] = {}
    for chrom in chroms:
        sources: dict[str, SourceLD] = {}
        entries: list[dict] = []
        try:
            for bp, span, tag in levels:
                if tag not in sources:
                    sources[tag] = SourceLD(root / f"{chrom}.{tag}.ld")
                entries.append(build_level_entry(sources[tag], bp, span))
        finally:
            for source in sources.values():
                source.close()
        result[chrom] = entries
    return result


def _decode_base64(text: str, label: str) -> bytes:
    try:
        return base64.b64decode(text, validate=True)
    except Exception as exc:
        raise ValueError(f"{label}: invalid base64") from exc


def validate_preview(
    full_data_dir: str | Path,
    preview: dict,
    chroms: Sequence[str] = CHROMS,
    levels: Sequence[tuple[int, int, str]] = LEVELS,
) -> dict[str, list[int]]:
    """Re-read source layers and validate every preview position and byte.

    A non-255 byte is valid only when its source row offset is in bounds
    and the actual marker positions are at most ``span`` bp apart
    (inclusive).  Returns the selected position count for each chromosome
    and level.
    """
    root = Path(full_data_dir)
    if set(preview) != set(chroms):
        raise ValueError(
            f"preview chromosomes {sorted(preview)} != requested {sorted(chroms)}"
        )
    counts: dict[str, list[int]] = {}
    for chrom in chroms:
        entries = preview[chrom]
        if len(entries) != len(levels):
            raise ValueError(
                f"{chrom}: {len(entries)} preview levels != {len(levels)}"
            )
        sources: dict[str, SourceLD] = {}
        chrom_counts: list[int] = []
        try:
            for (bp, span, tag), entry in zip(levels, entries):
                if set(entry) != {"bp", "span", "p", "v"}:
                    raise ValueError(f"{chrom}: unexpected preview entry keys")
                if entry["bp"] != bp or entry["span"] != span:
                    raise ValueError(
                        f"{chrom}: level metadata {entry['bp']}/{entry['span']} "
                        f"does not match requested {bp}/{span}"
                    )
                if tag not in sources:
                    sources[tag] = SourceLD(root / f"{chrom}.{tag}.ld")
                source = sources[tag]
                p_raw = _decode_base64(entry["p"], f"{chrom}:{bp}:p")
                if len(p_raw) % 4:
                    raise ValueError(f"{chrom}:{bp}:p length is not uint32-aligned")
                positions = np.frombuffer(p_raw, dtype="<u4").astype(np.int64)
                expected_indices = select_bin_markers(source.positions, bp)
                expected_positions = source.positions[expected_indices]
                if not np.array_equal(positions, expected_positions):
                    raise ValueError(f"{chrom}:{bp}: preview positions differ from source")
                expected_position_values = np.asarray(
                    expected_positions, dtype=np.int64
                )
                n = int(positions.size)
                k = level_k(bp, span)
                v_raw = _decode_base64(entry["v"], f"{chrom}:{bp}:v")
                if len(v_raw) != n * k:
                    raise ValueError(
                        f"{chrom}:{bp}: value bytes {len(v_raw)} != n*k {n * k}"
                    )
                observed = np.frombuffer(v_raw, dtype=np.uint8).reshape(n, k)
                expected = np.full((n, k), MISSING, dtype=np.uint8)
                if n:
                    row_lengths = (
                        source.offsets[expected_indices + 1]
                        - source.offsets[expected_indices]
                    )
                    for column in range(k):
                        count = n - 1 - column
                        if count <= 0:
                            break
                        first = expected_indices[:count]
                        later = expected_indices[1 + column :]
                        relative = later - first - 1
                        within_span = (
                            expected_position_values[1 + column :]
                            - expected_position_values[:count]
                        ) <= span
                        available = (relative < row_lengths[:count]) & within_span
                        if np.any(available):
                            rows = np.flatnonzero(available)
                            source_offset = (
                                source.offsets[first[rows]] + relative[rows]
                            )
                            expected[rows, column] = source._map[
                                source.value_start + source_offset
                            ]
                if not np.array_equal(observed, expected):
                    changed = np.argwhere(observed != expected)
                    row, column = (int(v) for v in changed[0])
                    raise ValueError(
                        f"{chrom}:{bp}: value bytes differ at row {row} "
                        f"column {column}: observed {int(observed[row, column])} "
                        f"expected {int(expected[row, column])}"
                    )
                chrom_counts.append(n)
        finally:
            for source in sources.values():
                source.close()
        counts[chrom] = chrom_counts
    return counts


def write_preview_js(path: str | Path, preview: dict) -> None:
    """Write the one uncompressed JS statement, refusing any existing file."""
    output = Path(path)
    payload = json.dumps(preview, separators=(",", ":"), ensure_ascii=False)
    text = "window.WapPreviewLD = " + payload + ";\n"
    with output.open("xb") as handle:
        handle.write(text.encode("utf-8"))


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Build the WAP Atlas v5 genome-wide LD preview source."
    )
    parser.add_argument("--data-dir", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    preview = build_preview(args.data_dir)
    counts = validate_preview(args.data_dir, preview)
    write_preview_js(args.output, preview)
    print(
        json.dumps(
            {
                "chromosomes": list(preview),
                "counts": counts,
            },
            separators=(",", ":"),
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
