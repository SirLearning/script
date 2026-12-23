"""Focused tests for the WAP Atlas tile binary/lite helpers."""

import base64
import json
import struct

from scripts import wap_atlas_tiles as tiles
from scripts.wap_atlas_tiles import build_lite


def write_ld(path, positions, max_distance, values):
    """Write a contract-conformant LD matrix with sparse dict values."""
    payload = bytearray()
    offsets = [0]
    for i in range(len(positions)):
        for j in range(i + 1, len(positions)):
            if positions[j] - positions[i] <= max_distance:
                payload.append(values.get((i, j), 255))
        offsets.append(len(payload))
    header = struct.pack("<I", len(positions))
    header += struct.pack(f"<{len(positions)}I", *positions)
    header += struct.pack(f"<{len(positions) + 1}d", *offsets)
    path.write_bytes(header + bytes(payload))


def write_bc(path, positions, values, max_distance=10_000_000):
    """Write a contract-conformant burden correlation matrix."""
    payload = bytearray()
    offsets = [0]
    for i in range(len(positions)):
        for j in range(i + 1, len(positions)):
            if positions[j] - positions[i] <= max_distance:
                payload.append(values.get((i, j), 255))
        offsets.append(len(payload))
    header = struct.pack("<I", len(positions))
    header += struct.pack(f"<{len(positions)}I", *positions)
    header += struct.pack(f"<{len(positions) + 1}d", *offsets)
    path.write_bytes(header + bytes(payload))


def write_genes(path, genes):
    path.write_text(
        "gene\tposition\n"
        + "".join(f"{gene}\t{position}\n" for gene, position in genes),
        encoding="utf8",
    )


def lite_bytes(window):
    values = window["values"]
    assert values["encoding"] == "base64-u8"
    data = base64.b64decode(values["data"])
    assert len(data) == values["size"] * values["size"]
    return list(data)


def test_build_lite_extracts_real_ld_window_without_burden_synthesis(tmp_path):
    write_ld(
        tmp_path / "chr1A.0.ld",
        [100, 250, 400],
        100_000,
        {(0, 1): 127, (0, 2): 254, (1, 2): 0},
    )
    region = {"chrom": "chr1A", "start": 100, "end": 400, "mask": "plof", "n": 1981}

    lite = build_lite(tmp_path, [region])

    json.dumps(lite)
    assert lite["format"] == "wap-atlas-tiles-lite"
    assert lite["version"] == 1
    chromosome = lite["chromosomes"]["chr1A"]
    assert chromosome["burden"] == {}
    window = chromosome["ld"][0]
    assert (window["start"], window["end"]) == (100, 400)
    assert window["resolution"] == 0
    assert window["preview"] is False
    assert window["binned"] is False
    assert window["positions"] == [100, 250, 400]
    assert lite_bytes(window) == [255, 127, 254, 127, 255, 0, 254, 0, 255]


def test_build_lite_uses_1kb_preview_when_exact_window_is_dense(tmp_path, monkeypatch):
    monkeypatch.setattr(tiles, "LITE_MAX_POSITIONS", 256)
    dense_positions = list(range(1, 258))
    write_ld(tmp_path / "chr1A.0.ld", dense_positions, 100_000, {})
    write_ld(
        tmp_path / "chr1A.1000.ld",
        [1, 50_000, 100_000],
        100_000,
        {(0, 1): 254, (0, 2): 127, (1, 2): 0},
    )
    region = {"chrom": "chr1A", "start": 1, "end": 100_000,
              "mask": "plof", "n": 1981}

    window = build_lite(tmp_path, [region])["chromosomes"]["chr1A"]["ld"][0]

    assert window["resolution"] == 1000
    assert window["preview"] is True
    assert window["binned"] is False
    assert window["positions"] == [1, 50_000, 100_000]
    assert lite_bytes(window) == [255, 254, 127, 254, 255, 0, 127, 0, 255]


def test_build_lite_bins_exact_window_when_no_preview_exists(tmp_path, monkeypatch):
    monkeypatch.setattr(tiles, "LITE_MAX_POSITIONS", 256)
    write_ld(tmp_path / "chr1A.0.ld", list(range(1, 258)), 100_000, {})
    region = {"chrom": "chr1A", "start": 1, "end": 100_000,
              "mask": "plof", "n": 1981}

    window = build_lite(tmp_path, [region])["chromosomes"]["chr1A"]["ld"][0]

    assert window["resolution"] == 0
    assert window["preview"] is False
    assert window["binned"] is True
    assert len(window["positions"]) <= 256
    assert window["values"]["size"] == len(window["positions"])


def test_build_lite_keeps_exactly_1017_ld_positions_at_default_limit(tmp_path):
    positions = list(range(1, 1018))
    write_ld(tmp_path / "chr1A.0.ld", positions, 100_000, {})
    region = {"chrom": "chr1A", "start": 1, "end": 100_000,
              "mask": "plof", "n": 1981}

    window = build_lite(tmp_path, [region])["chromosomes"]["chr1A"]["ld"][0]

    assert window["resolution"] == 0
    assert window["preview"] is False
    assert window["binned"] is False
    assert len(window["positions"]) == 1017
    assert window["positions"][0] == 1
    assert window["positions"][-1] == 1017
    assert window["values"]["size"] == 1017
    assert len(base64.b64decode(window["values"]["data"])) == 1017 * 1017


def test_build_lite_default_ld_boundary_is_1024_exact_and_1025_preview(tmp_path):
    assert tiles.LITE_MAX_POSITIONS == 1024
    preview_positions = [1, 50_000, 100_000]
    preview_values = {(0, 1): 254, (0, 2): 127, (1, 2): 0}
    for count, expected in ((1024, (0, False, False)), (1025, (1000, True, False))):
        root = tmp_path / str(count)
        root.mkdir()
        write_ld(root / "chr1A.0.ld", list(range(1, count + 1)), 100_000, {})
        write_ld(
            root / "chr1A.1000.ld",
            preview_positions,
            100_000,
            preview_values,
        )
        region = {"chrom": "chr1A", "start": 1, "end": 100_000,
                  "mask": "plof", "n": 1981}

        window = build_lite(root, [region])["chromosomes"]["chr1A"]["ld"][0]

        resolution, preview, binned = expected
        assert window["resolution"] == resolution
        assert window["preview"] is preview
        assert window["binned"] is binned
        if count == 1024:
            assert len(window["positions"]) == 1024
            assert window["values"]["size"] == 1024
        else:
            assert window["positions"] == preview_positions
            assert window["values"]["size"] == len(preview_positions)


def test_build_lite_default_burden_boundary_is_1024_exact_and_1025_binned(tmp_path):
    assert tiles.LITE_MAX_POSITIONS == 1024
    for count, expected_binned in ((1024, False), (1025, True)):
        root = tmp_path / str(count)
        root.mkdir()
        positions = list(range(1, count + 1))
        genes = [f"g{index}" for index in range(1, count + 1)]
        write_bc(root / "chr1A.plof.1981.bc", positions, {})
        write_genes(
            root / "chr1A.plof.1981.genes.tsv",
            list(zip(genes, positions)),
        )
        region = {"chrom": "chr1A", "start": 1, "end": 100_000,
                  "mask": "plof", "n": 1981}

        window = build_lite(root, [region])["chromosomes"]["chr1A"]["burden"]["plof"]["1981"][0]

        assert window["binned"] is expected_binned
        if count == 1024:
            assert window["positions"] == positions
            assert window["genes"] == genes
            assert window["values"]["size"] == 1024
        else:
            assert len(window["positions"]) < 1025
            assert len(window["positions"]) <= 1024
            assert window["values"]["size"] == len(window["positions"])
            assert len(window["genes"]) == len(window["positions"])


def test_build_lite_extracts_burden_r_with_missing_genes(tmp_path):
    write_bc(
        tmp_path / "chr1B.plof.1981.bc",
        [100, 250, 400, 550],
        {(0, 1): 190, (0, 2): 254, (1, 2): 0},
    )
    write_genes(
        tmp_path / "chr1B.plof.1981.genes.tsv",
        [("geneA", 100), ("geneB", 250), ("geneC", 400), ("geneD", 550)],
    )
    region = {"chrom": "chr1B", "start": 100, "end": 550,
              "mask": "plof", "n": 1981}

    lite = build_lite(tmp_path, [region])
    chromosome = lite["chromosomes"]["chr1B"]

    assert chromosome["ld"] == []
    window = chromosome["burden"]["plof"]["1981"][0]
    assert window["positions"] == [100, 250, 400, 550]
    assert window["genes"] == ["geneA", "geneB", "geneC", "geneD"]
    assert window["binned"] is False
    assert lite_bytes(window) == [
        255, 190, 254, 255,
        190, 255, 0, 255,
        254, 0, 255, 255,
        255, 255, 255, 255,
    ]


def test_metadata_reads_stay_chunked_and_reuse_cached_chunks(tmp_path, monkeypatch):
    positions = list(range(1, 101))
    write_ld(
        tmp_path / "chr1C.0.ld",
        positions,
        100_000,
        {(i, i + 1): 254 for i in range(99)},
    )
    reader = tiles._BinaryReader(tmp_path / "chr1C.0.ld")
    try:
        assert reader.n == 100
        monkeypatch.setattr(tiles, "_META_CHUNK_BYTES", 64)
        calls = []
        original_read = reader._read

        def spy(offset, length):
            calls.append((offset, length))
            return original_read(offset, length)

        monkeypatch.setattr(reader, "_read", spy)

        assert reader.positions(10, 30) == positions[10:40]
        first_count = len(calls)
        assert first_count == 3
        assert all(length <= 64 for _offset, length in calls)
        assert reader.positions(10, 30) == positions[10:40]
        assert len(calls) == first_count

        offsets = reader.offsets(10, 30)
        assert len(offsets) == 30
        assert len(calls) > first_count
        assert all(length <= 64 for _offset, length in calls)
        assert sum(length for _offset, length in calls) < (tmp_path / "chr1C.0.ld").stat().st_size
    finally:
        reader.close()


def test_build_lite_extracts_long_spanned_burden_pairs_with_10mb_boundary(tmp_path):
    write_bc(
        tmp_path / "chr1D.plof.1981.bc",
        [1, 5_000_000, 10_000_001],
        {(0, 1): 190, (0, 2): 254, (1, 2): 0},
    )
    write_genes(
        tmp_path / "chr1D.plof.1981.genes.tsv",
        [("g1", 1), ("g2", 5_000_000), ("g3", 10_000_001)],
    )
    region = {"chrom": "chr1D", "start": 1, "end": 10_000_001,
              "mask": "plof", "n": 1981}

    window = build_lite(tmp_path, [region])["chromosomes"]["chr1D"]["burden"]["plof"]["1981"][0]

    assert window["positions"] == [1, 5_000_000, 10_000_001]
    assert window["genes"] == ["g1", "g2", "g3"]
    assert lite_bytes(window) == [
        255, 190, 254,
        190, 255, 0,
        254, 0, 255,
    ]


def test_build_lite_keeps_boundary_pairs_and_skips_missing_data(tmp_path):
    write_ld(
        tmp_path / "chr1A.0.ld",
        [1, 55_000, 100_001],
        100_000,
        {(0, 2): 254, (1, 2): 127},
    )
    present = {"chrom": "chr1A", "start": 1, "end": 100_001,
               "mask": "protein", "n": 1965}
    absent = {"chrom": "chr1D", "start": 1, "end": 100_000,
              "mask": "protein", "n": 1965}

    lite = build_lite(tmp_path, [present, absent])

    window = lite["chromosomes"]["chr1A"]["ld"][0]
    assert window["positions"] == [1, 55_000, 100_001]
    assert lite_bytes(window) == [
        255, 255, 254,
        255, 255, 127,
        254, 127, 255,
    ]
    assert "chr1D" not in lite["chromosomes"]
    assert lite["chromosomes"]["chr1A"]["burden"] == {}
