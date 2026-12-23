"""Focused tests for the v5 genome-wide LD preview source."""

import base64
import json
import struct

import numpy as np
import pytest

from scripts import wap_atlas_preview as preview


def write_ld(path, positions, max_distance, values):
    """Write a contract-conformant LD matrix with sparse byte values."""
    payload = bytearray()
    offsets = [0]
    for i, first_position in enumerate(positions):
        for j in range(i + 1, len(positions)):
            if positions[j] - first_position <= max_distance:
                payload.append(values.get((i, j), 255))
        offsets.append(len(payload))
    header = struct.pack("<I", len(positions))
    header += struct.pack(f"<{len(positions)}I", *positions)
    header += struct.pack(f"<{len(positions) + 1}d", *offsets)
    path.write_bytes(header + bytes(payload))


def decode_entry(entry):
    p = np.frombuffer(base64.b64decode(entry["p"]), dtype="<u4").astype(np.int64)
    v = np.frombuffer(base64.b64decode(entry["v"]), dtype=np.uint8)
    return p, v


def test_requested_levels_k_and_nearest_center_tie_first():
    assert preview.LEVELS == (
        (15000, 100000, "5000"),
        (80000, 1000000, "5000"),
        (400000, 10000000, "50000"),
        (2000000, 100000000, "100000"),
    )
    assert [preview.level_k(bp, span) for bp, span, _ in preview.LEVELS] == [
        7,
        13,
        25,
        50,
    ]
    positions = np.array([1, 40, 50, 51, 90, 120, 180, 201], dtype=np.uint32)
    selected = preview.select_bin_markers(positions, 100)
    # 50 and 51 are equidistant from bin center 50.5; pick the first.
    assert selected.tolist() == [2, 6, 7]
    assert positions[selected].tolist() == [50, 180, 201]


def test_build_level_preserves_source_bytes_and_pads_missing(tmp_path):
    path = tmp_path / "chr1D.5000.ld"
    write_ld(
        path,
        [10, 20, 50, 110, 140, 190, 210, 220, 250],
        150,
        {(2, 4): 123, (4, 8): 42},
    )
    with preview.SourceLD(path) as source:
        entry = preview.build_level_entry(source, 100, 300)
    assert entry["bp"] == 100
    assert entry["span"] == 300
    p, v = decode_entry(entry)
    assert p.tolist() == [50, 140, 250]
    # k=3. Row 0 keeps the 50-140 byte but pads its missing 50-250 pair;
    # row 1 keeps the 140-250 byte; row 2 and trailing columns are padding.
    assert v.tolist() == [
        123, 255, 255,
        42, 255, 255,
        255, 255, 255,
    ]


def test_build_preview_routes_source_tags_and_validates(tmp_path):
    chrom = "chr1D"
    positions = [10, 20, 50, 110, 140, 190, 210, 220, 250]
    write_ld(
        tmp_path / f"{chrom}.5000.ld",
        positions,
        150,
        {(2, 4): 123, (4, 8): 42},
    )
    write_ld(
        tmp_path / f"{chrom}.50000.ld",
        positions,
        150,
        {(2, 4): 77, (4, 8): 88},
    )
    levels = ((100, 300, "5000"), (100, 300, "50000"))
    built = preview.build_preview(tmp_path, chroms=(chrom,), levels=levels)
    assert list(built) == [chrom]
    entries = built[chrom]
    assert [entry["bp"] for entry in entries] == [100, 100]
    assert decode_entry(entries[0])[1].tolist() == [123, 255, 255, 42, 255, 255, 255, 255, 255]
    assert decode_entry(entries[1])[1].tolist() == [77, 255, 255, 88, 255, 255, 255, 255, 255]
    assert preview.validate_preview(
        tmp_path, built, chroms=(chrom,), levels=levels
    ) == {chrom: [3, 3]}


def test_validate_rejects_changed_source_value(tmp_path):
    chrom = "chr1D"
    positions = [10, 20, 50, 110, 140, 190, 210, 220, 250]
    write_ld(
        tmp_path / f"{chrom}.5000.ld",
        positions,
        150,
        {(2, 4): 123, (4, 8): 42},
    )
    levels = ((100, 300, "5000"),)
    built = preview.build_preview(tmp_path, chroms=(chrom,), levels=levels)
    values = bytearray(base64.b64decode(built[chrom][0]["v"]))
    values[0] = 124
    built[chrom][0]["v"] = base64.b64encode(values).decode("ascii")
    with pytest.raises(ValueError, match="value"):
        preview.validate_preview(tmp_path, built, chroms=(chrom,), levels=levels)


def test_write_preview_js_is_a_separate_statement_and_exclusive(tmp_path):
    obj = {
        "chr1D": [
            {"bp": 15000, "span": 100000, "p": "", "v": ""},
        ]
    }
    output = tmp_path / "preview.js"
    preview.write_preview_js(output, obj)
    expected = "window.WapPreviewLD = " + json.dumps(
        obj, separators=(",", ":"), ensure_ascii=False
    ) + ";\n"
    assert output.read_text(encoding="utf8") == expected
    with pytest.raises(FileExistsError):
        preview.write_preview_js(output, obj)
    assert output.read_text(encoding="utf8") == expected


def _manual_level_entry(positions, bp, span, values):
    k = preview.level_k(bp, span)
    matrix = np.asarray(values, dtype=np.uint8)
    assert matrix.size == len(positions) * k
    return {
        "bp": bp,
        "span": span,
        "p": base64.b64encode(
            np.asarray(positions, dtype="<u4").tobytes()
        ).decode("ascii"),
        "v": base64.b64encode(matrix.tobytes()).decode("ascii"),
    }


def _span_fixture(tmp_path):
    """Real 15 kb/100 kb level over a longer (1 Mb) .5000 source row.

    Selected bins are 0, 7, 8; bins 1-6 are empty.  The 10 kb-110 kb pair
    is exactly at the advertised 100 kb span, while 10 kb-120010 is 110010
    bp apart and must be masked even though the source row has its byte.
    """
    chrom = "chr1D"
    positions = [10000, 110000, 120010]
    path = tmp_path / f"{chrom}.5000.ld"
    write_ld(
        path,
        positions,
        1000000,
        {(0, 1): 111, (0, 2): 122, (1, 2): 133},
    )
    return chrom, positions, path, ((15000, 100000, "5000"),)


def test_build_level_masks_pairs_beyond_advertised_span_with_bin_gaps(tmp_path):
    chrom, positions, path, levels = _span_fixture(tmp_path)
    bp, span, _ = levels[0]
    with preview.SourceLD(path) as source:
        # The 1 Mb source row really contains both later markers.
        assert source.offsets[1] - source.offsets[0] == 2
        entry = preview.build_level_entry(source, bp, span)
    p, v = decode_entry(entry)
    assert p.tolist() == positions
    assert v.tolist() == [
        111, 255, 255, 255, 255, 255, 255,
        133, 255, 255, 255, 255, 255, 255,
        255, 255, 255, 255, 255, 255, 255,
    ]


def test_validate_level_enforces_span_inclusive_with_bin_gaps(tmp_path):
    chrom, positions, _path, levels = _span_fixture(tmp_path)
    bp, span, _ = levels[0]
    k = preview.level_k(bp, span)
    valid = np.full((3, k), 255, dtype=np.uint8)
    valid[0, 0] = 111  # distance exactly 100000: keep
    valid[1, 0] = 133  # distance 10010: keep
    valid_preview = {
        chrom: [_manual_level_entry(positions, bp, span, valid)],
    }
    assert preview.validate_preview(
        tmp_path, valid_preview, chroms=(chrom,), levels=levels
    ) == {chrom: [3]}

    invalid = valid.copy()
    invalid[0, 1] = 122  # source has it, but distance 110010 exceeds span
    invalid_preview = {
        chrom: [_manual_level_entry(positions, bp, span, invalid)],
    }
    with pytest.raises(ValueError, match="value"):
        preview.validate_preview(
            tmp_path, invalid_preview, chroms=(chrom,), levels=levels
        )
