"""Tests for the WAPAtlas LD kernel in scripts/atlas_r2.cpp.

The tests generate small SNP-major PLINK datasets, run the compiled kernel, and
decode the fixed binary LD contract with an independent pure-Python reference.
"""

from __future__ import annotations

import math
import os
import random
import shutil
import struct
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
SOURCE = REPO / "scripts" / "atlas_r2.cpp"
LAYERS = (
    ("0", 0, 100000),
    ("1000", 1000, 100000),
    ("5000", 5000, 1000000),
    ("50000", 50000, 10000000),
    ("100000", 100000, 100000000),
)


def _find_compiler() -> str:
    candidates: list[str] = []
    for value in (os.environ.get("CXX"), "g++", "c++", "clang++"):
        if value:
            candidates.append(value)
    prefixes = [os.environ.get("CONDA_PREFIX"), sys.prefix]
    for prefix in prefixes:
        if not prefix:
            continue
        for name in (
            "g++",
            "x86_64-conda-linux-gnu-g++",
            "x86_64-conda_cos6-linux-gnu-g++",
            "clang++",
        ):
            candidates.append(str(Path(prefix) / "bin" / name))
    for candidate in candidates:
        resolved = shutil.which(candidate)
        if resolved:
            return resolved
        path = Path(candidate)
        if path.is_file() and os.access(path, os.X_OK):
            return str(path)
    pytest.fail("No C++ compiler found for atlas_r2 tests")


@pytest.fixture(scope="session")
def atlas_bin(tmp_path_factory: pytest.TempPathFactory) -> Path:
    assert SOURCE.is_file(), f"missing source: {SOURCE}"
    build_dir = tmp_path_factory.mktemp("atlas_r2_build")
    binary = build_dir / "atlas_r2"
    command = [
        _find_compiler(),
        "-O3",
        "-march=native",
        "-std=c++17",
        "-fopenmp",
        str(SOURCE),
        "-o",
        str(binary),
    ]
    completed = subprocess.run(command, capture_output=True, text=True)
    assert completed.returncode == 0, (
        f"compile failed: {' '.join(command)}\n{completed.stderr}"
    )
    return binary


def _write_plink(
    prefix: Path,
    chrom: str,
    positions: list[int],
    genotypes: list[list[int | None]],
    *,
    bim_chrom: str | None = None,
    phantom_code: int = 3,
) -> Path:
    """Write sorted SNP-major BED/BIM/FAM files and return the prefix."""
    if not genotypes:
        raise ValueError("at least one SNP is required")
    assert len(positions) == len(genotypes), "each SNP needs one position"
    n_samples = len(genotypes[0])
    for row in genotypes:
        assert len(row) == n_samples

    fam_lines = [f"S{i} S{i} 0 0 1 1\n" for i in range(n_samples)]
    Path(f"{prefix}.fam").write_text("".join(fam_lines))

    bim_lines = []
    for index, (position, _) in enumerate(zip(positions, genotypes)):
        chromosome = bim_chrom if bim_chrom is not None else chrom
        bim_lines.append(
            f"{chromosome}\tS{index}\t0\t{position}\tA\tG\n"
        )
    Path(f"{prefix}.bim").write_text("".join(bim_lines))

    bytes_per_snp = (n_samples + 3) // 4
    bed = bytearray(b"\x6c\x1b\x01")
    for row in genotypes:
        packed = bytearray(bytes_per_snp)
        for sample in range(bytes_per_snp * 4):
            if sample < n_samples:
                value = row[sample]
                code = 1 if value is None else {0: 0, 1: 2, 2: 3}[value]
            else:
                # Non-zero phantom genotypes verify that trailing bits are ignored.
                code = phantom_code
            byte_index = sample // 4
            shift = 2 * (sample % 4)
            packed[byte_index] |= code << shift
        bed.extend(packed)
    Path(f"{prefix}.bed").write_bytes(bytes(bed))
    return prefix


def _run_atlas(
    binary: Path,
    prefix: Path,
    chrom: str,
    length: int,
    output_dir: Path,
    threads: int = 2,
    bounds: tuple[int, int] | None = None,
    extra_env: dict[str, str] | None = None,
) -> subprocess.CompletedProcess[str]:
    command = [
        str(binary),
        str(prefix),
        chrom,
        str(length),
        str(output_dir),
        str(threads),
    ]
    if bounds is not None:
        command.extend([str(bounds[0]), str(bounds[1])])
    environment = None
    if extra_env:
        environment = dict(os.environ)
        environment.update(extra_env)
    return subprocess.run(
        command, capture_output=True, text=True, env=environment
    )


def _read_ld(path: Path) -> tuple[list[int], list[float], bytes]:
    data = path.read_bytes()
    assert len(data) >= 4, f"{path} is too short for an LD header"
    (n,) = struct.unpack_from("<I", data, 0)
    offset = 4
    positions = list(struct.unpack_from(f"<{n}I", data, offset))
    offset += 4 * n
    offsets = list(struct.unpack_from(f"<{n + 1}d", data, offset))
    offset += 8 * (n + 1)
    values = data[offset:]
    assert len(offsets) == n + 1
    assert offsets[0] == 0.0
    assert offsets[-1] == len(values)
    for start, end in zip(offsets, offsets[1:]):
        assert start <= end
        assert start == int(start) and end == int(end)
    return positions, offsets, values


def _decode_rows(
    path: Path,
    max_distance: int,
    expected_positions: list[int] | None = None,
) -> tuple[list[int], list[dict[int, int]]]:
    positions, offsets, values = _read_ld(path)
    if expected_positions is not None:
        assert positions == expected_positions
    assert positions == sorted(set(positions))
    n = len(positions)
    rows: list[dict[int, int]] = []
    for i in range(n):
        expected = [
            j
            for j in range(i + 1, n)
            if positions[j] - positions[i] <= max_distance
        ]
        start = int(offsets[i])
        end = int(offsets[i + 1])
        assert end - start == len(expected), (
            f"{path.name}: row {i} has {end - start} values, expected {len(expected)}"
        )
        row = {}
        for value_index, j in enumerate(expected):
            row[j] = values[start + value_index]
        rows.append(row)
    assert int(offsets[-1]) == len(values)
    return positions, rows


def _reference_pair(first: list[int | None], second: list[int | None]):
    pairs = [
        (a, b)
        for a, b in zip(first, second)
        if a is not None and b is not None
    ]
    n = len(pairs)
    if n == 0:
        return None
    sum_x = sum(a for a, _ in pairs)
    sum_y = sum(b for _, b in pairs)
    sum_xx = sum(a * a for a, _ in pairs)
    sum_yy = sum(b * b for _, b in pairs)
    sum_xy = sum(a * b for a, b in pairs)
    var_x = n * sum_xx - sum_x * sum_x
    var_y = n * sum_yy - sum_y * sum_y
    if var_x <= 0 or var_y <= 0:
        return None
    numerator = n * sum_xy - sum_x * sum_y
    value = Fraction(numerator * numerator, var_x * var_y)
    if value > 1:
        value = Fraction(1)
    if value < 0:
        value = Fraction(0)
    return value


def _expected_codes(r2: Fraction | None) -> set[int]:
    if r2 is None:
        return {255}
    scaled = r2 * 254
    lower = math.floor(scaled)
    if scaled == lower + Fraction(1, 2):
        return {lower, min(lower + 1, 254)}
    return {lower + 1 if scaled - lower > Fraction(1, 2) else lower}


def _assert_reference_codes(
    positions: list[int],
    rows: list[dict[int, int]],
    genotypes: list[list[int | None]],
    max_distance: int,
) -> None:
    for i, row in enumerate(rows):
        for j, actual in row.items():
            assert positions[j] - positions[i] <= max_distance
            reference = _reference_pair(genotypes[i], genotypes[j])
            allowed = _expected_codes(reference)
            assert actual in allowed, (
                f"pair ({i},{j}) at {positions[i]}-{positions[j]}: "
                f"got {actual}, expected one of {sorted(allowed)} from r2={reference}"
            )


def _called_and_alt(
    genotypes: list[list[int | None]],
) -> tuple[list[int], list[int]]:
    called = []
    alt = []
    for row in genotypes:
        called.append(sum(value is not None for value in row))
        alt.append(sum(value for value in row if value is not None))
    return called, alt


def _expected_layer_reps(
    positions: list[int],
    called: list[int],
    alt: list[int],
    n_samples: int,
    current: list[int],
    layer: int,
) -> list[int]:
    selected: list[int] = []
    index = 0
    while index < len(current):
        bin_index = (positions[current[index]] - 1) // layer
        next_index = index + 1
        while (
            next_index < len(current)
            and (positions[current[next_index]] - 1) // layer == bin_index
        ):
            next_index += 1
        center2 = 2 * bin_index * layer + layer + 1

        def key(marker: int):
            denominator = 2 * called[marker]
            if denominator:
                maf = Fraction(min(alt[marker], denominator - alt[marker]), denominator)
            else:
                maf = Fraction(0)
            return (
                n_samples - called[marker],
                abs(2 * positions[marker] - center2),
                -maf,
                positions[marker],
            )

        selected.append(min(current[index:next_index], key=key))
        index = next_index
    return selected


def _expected_layers(
    positions: list[int],
    genotypes: list[list[int | None]],
    *,
    bounds: tuple[int, int] | None = None,
) -> dict[str, tuple[list[int], int]]:
    n_samples = len(genotypes[0])
    called, alt = _called_and_alt(genotypes)
    if bounds is not None:
        start, end = bounds
        current = [
            index
            for index, position in enumerate(positions)
            if start <= position <= end
        ]
    else:
        current = list(range(len(positions)))
    result: dict[str, tuple[list[int], int]] = {}
    for label, step, max_distance in LAYERS:
        if step != 0:
            current = _expected_layer_reps(
                positions, called, alt, n_samples, current, step
            )
        result[label] = (list(current), max_distance)
    return result


def _expected_density(
    positions: list[int],
    genotypes: list[list[int | None]],
    representatives: list[int],
    length: int,
) -> list[tuple[int, int, int, Fraction | None]]:
    bin_count = (length + 999999) // 1000000
    sums = [Fraction(0) for _ in range(bin_count)]
    counts = [0 for _ in range(bin_count)]
    for first_index in range(len(representatives)):
        first = representatives[first_index]
        for second_index in range(first_index + 1, len(representatives)):
            second = representatives[second_index]
            distance = positions[second] - positions[first]
            if not 50000 <= distance <= 100000:
                continue
            r2 = _reference_pair(genotypes[first], genotypes[second])
            if r2 is None:
                continue
            bin_index = (positions[first] + positions[second] - 1) // 2000000
            if bin_index < bin_count:
                sums[bin_index] += r2
                counts[bin_index] += 1
    rows: list[tuple[int, int, int, Fraction | None]] = []
    for bin_index in range(bin_count):
        start = bin_index * 1000000 + 1
        end = min(start + 999999, length)
        mean = None if counts[bin_index] == 0 else sums[bin_index] / counts[bin_index]
        rows.append((start, end, counts[bin_index], mean))
    return rows


def _read_density(path: Path) -> list[tuple[int, int, int, float | None]]:
    lines = path.read_text().splitlines()
    assert lines, f"{path} is empty"
    assert lines[0] == "start\tend\tn\tmean_r2", lines[0]
    rows: list[tuple[int, int, int, float | None]] = []
    for line in lines[1:]:
        fields = line.split("\t")
        assert len(fields) == 4, line
        start, end, count = (int(value) for value in fields[:3])
        mean = None if fields[3] == "NA" else float(fields[3])
        rows.append((start, end, count, mean))
    return rows


def _assert_density(
    actual: list[tuple[int, int, int, float | None]],
    expected: list[tuple[int, int, int, Fraction | None]],
) -> None:
    assert len(actual) == len(expected)
    for actual_row, expected_row in zip(actual, expected):
        assert actual_row[:3] == expected_row[:3], (actual_row, expected_row)
        actual_mean = actual_row[3]
        expected_mean = expected_row[3]
        if expected_mean is None:
            assert actual_mean is None, (actual_row, expected_row)
        else:
            assert actual_mean is not None
            reference = float(expected_mean)
            tolerance = 1e-9 + 1e-9 * abs(reference)
            assert abs(actual_mean - reference) <= tolerance, (
                actual_row,
                expected_row,
            )


def test_all_layer_pairwise_r2_reference(atlas_bin: Path, tmp_path: Path) -> None:
    chrom = "chr1A"
    length = 500000
    positions = [1, 1000, 5000, 50000, 100001, 200000, 250000]
    genotypes = [
        [0, 1, 2, None, 0, 1, 2, 0, 1, 2],
        [0, 1, 2, None, 0, 1, 2, 0, 1, 2],
        [2, 1, 0, None, 2, 1, 0, 2, 1, 0],
        [1, 1, 1, None, 1, 1, 1, 1, 1, 1],
        [None, None, None, None, None, None, None, None, None, None],
        [0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
        [0, 0, 0, 0, 0, 0, 0, 0, 0, 1],
    ]
    prefix = tmp_path / "data"
    _write_plink(prefix, chrom, positions, genotypes)
    output_dir = tmp_path / "out"
    output_dir.mkdir()
    completed = _run_atlas(atlas_bin, prefix, chrom, length, output_dir)
    assert completed.returncode == 0, completed.stderr

    decoded_positions, rows = _decode_rows(
        output_dir / f"{chrom}.0.ld", 100000, positions
    )
    _assert_reference_codes(decoded_positions, rows, genotypes, 100000)

    # The constant and all-missing markers must encode missing r2.
    for i, j in ((3, 0), (4, 0), (5, 6)):
        if j in rows[i] or i in rows[j]:
            actual = rows[i][j] if j in rows[i] else rows[j][i]
            assert actual == 255


@pytest.mark.parametrize(
    ("label", "max_distance", "positions", "length"),
    [
        ("0", 100000, [1, 100001, 101002], 200000),
        ("1000", 100000, [1, 100001, 101002], 200000),
        ("5000", 1000000, [1, 1000001, 1005002], 1010000),
        ("50000", 10000000, [1, 10000001, 10050002], 10100000),
        ("100000", 100000000, [1, 100000001, 100500002], 600000000),
    ],
)
def test_inclusive_distance_boundary_per_layer(
    atlas_bin: Path,
    tmp_path: Path,
    label: str,
    max_distance: int,
    positions: list[int],
    length: int,
) -> None:
    chrom = "chr1A"
    genotypes = [
        [0, 1, 2, None],
        [1, 2, None, 0],
        [2, None, 0, 1],
    ]
    prefix = tmp_path / "data"
    _write_plink(prefix, chrom, positions, genotypes)
    output_dir = tmp_path / "out"
    output_dir.mkdir()
    completed = _run_atlas(atlas_bin, prefix, chrom, length, output_dir)
    assert completed.returncode == 0, completed.stderr

    expected = _expected_layers(positions, genotypes)
    selected_indices = expected[label][0]
    assert selected_indices == [0, 1, 2]
    selected_positions = [positions[index] for index in selected_indices]
    selected_genotypes = [genotypes[index] for index in selected_indices]
    _, rows = _decode_rows(
        output_dir / f"{chrom}.{label}.ld",
        max_distance,
        selected_positions,
    )
    assert 1 in rows[0]
    assert 2 not in rows[0]
    assert rows[0][1] != 255
    assert 2 in rows[1]
    _assert_reference_codes(
        selected_positions, rows, selected_genotypes, max_distance
    )


def test_nested_representative_layers_selection_rules(
    atlas_bin: Path, tmp_path: Path
) -> None:
    chrom = "chr1A"
    length = 100000
    positions = [1, 1000, 6500, 9500, 11000, 14000, 17000, 18001, 22000, 23001]
    genotypes = [
        [0, 1, 2, 0, 1, 2],
        [0, 1, 2, 0, 1, 2],
        [0, 1, 2, None, 0, 1],
        [0, 1, 2, 0, 1, 2],
        [0, 1, 2, 0, 1, 2],
        [0, 0, 0, 0, 0, 1],
        [0, 0, 0, 0, 0, 1],
        [0, 1, 2, 0, 1, 2],
        [0, 1, 2, 0, 1, 2],
        [0, 1, 2, 0, 1, 2],
    ]
    expected_positions = {
        "0": positions,
        "1000": [1, 6500, 9500, 11000, 14000, 17000, 18001, 22000, 23001],
        "5000": [1, 9500, 14000, 18001, 22000],
        "50000": [22000],
        "100000": [22000],
    }
    expected = _expected_layers(positions, genotypes)
    for label, _, _ in LAYERS:
        assert [
            positions[index] for index in expected[label][0]
        ] == expected_positions[label]

    prefix = tmp_path / "data"
    _write_plink(prefix, chrom, positions, genotypes)
    output_dir = tmp_path / "out"
    output_dir.mkdir()
    completed = _run_atlas(atlas_bin, prefix, chrom, length, output_dir)
    assert completed.returncode == 0, completed.stderr

    for label, _, max_distance in LAYERS:
        selected_indices = expected[label][0]
        selected_positions = [positions[index] for index in selected_indices]
        selected_genotypes = [genotypes[index] for index in selected_indices]
        _, rows = _decode_rows(
            output_dir / f"{chrom}.{label}.ld",
            max_distance,
            selected_positions,
        )
        _assert_reference_codes(
            selected_positions, rows, selected_genotypes, max_distance
        )
        assert expected[label][0] == sorted(expected[label][0])
    for fine, coarse in (
        ("0", "1000"),
        ("1000", "5000"),
        ("5000", "50000"),
        ("50000", "100000"),
    ):
        assert set(expected[coarse][0]) <= set(expected[fine][0])


def test_pilot_bounds_keep_full_chromosome_bins(
    atlas_bin: Path, tmp_path: Path
) -> None:
    chrom = "chr1A"
    length = 3000000
    positions = [101000, 101900, 102100, 160000, 200001, 300000]
    genotypes = [
        [0, 1, 2, 0],
        [0, 1, 2, 0],
        [1, 2, 0, 1],
        [0, 0, 1, 1],
        [2, 0, 1, 2],
        [0, 1, 2, 0],
    ]
    bounds = (101500, 200000)
    expected = _expected_layers(positions, genotypes, bounds=bounds)
    expected_positions = {
        "0": [101900, 102100, 160000],
        "1000": [101900, 102100, 160000],
        "5000": [102100, 160000],
        "50000": [102100, 160000],
        "100000": [160000],
    }
    for label, _, _ in LAYERS:
        assert [
            positions[index] for index in expected[label][0]
        ] == expected_positions[label]

    prefix = tmp_path / "data"
    _write_plink(prefix, chrom, positions, genotypes)
    output_dir = tmp_path / "out"
    output_dir.mkdir()
    completed = _run_atlas(
        atlas_bin, prefix, chrom, length, output_dir, bounds=bounds
    )
    assert completed.returncode == 0, completed.stderr

    for label, _, max_distance in LAYERS:
        selected_indices = expected[label][0]
        selected_positions = [positions[index] for index in selected_indices]
        selected_genotypes = [genotypes[index] for index in selected_indices]
        _, rows = _decode_rows(
            output_dir / f"{chrom}.{label}.ld",
            max_distance,
            selected_positions,
        )
        _assert_reference_codes(
            selected_positions, rows, selected_genotypes, max_distance
        )
        assert all(101500 <= position <= 200000 for position in selected_positions)

    density_rows = _read_density(output_dir / f"{chrom}.density.tsv")
    expected_density = _expected_density(
        positions, genotypes, expected["1000"][0], length
    )
    assert len(density_rows) == 3
    assert [row[2] for row in density_rows] == [2, 0, 0]
    _assert_density(density_rows, expected_density)


def test_density_bins_and_distance_window(atlas_bin: Path, tmp_path: Path) -> None:
    chrom = "chr1A"
    length = 3000000
    positions = [1, 50000, 50001, 100001, 101002, 950001, 1050001]
    genotypes = [
        [0, 1, 2, 0, 1, 2],
        [0, 1, 2, 0, 1, 2],
        [None, None, None, None, None, None],
        [2, 1, 0, 2, 1, 0],
        [0, 0, 1, 1, 2, 2],
        [0, 1, 2, 0, 1, 2],
        [2, 1, 0, 2, 1, 0],
    ]
    expected = _expected_layers(positions, genotypes)
    assert expected["1000"][0] == list(range(len(positions)))

    prefix = tmp_path / "data"
    _write_plink(prefix, chrom, positions, genotypes)
    output_dir = tmp_path / "out"
    output_dir.mkdir()
    completed = _run_atlas(atlas_bin, prefix, chrom, length, output_dir)
    assert completed.returncode == 0, completed.stderr

    _, rows = _decode_rows(
        output_dir / f"{chrom}.1000.ld",
        100000,
        positions,
    )
    _assert_reference_codes(positions, rows, genotypes, 100000)

    density_rows = _read_density(output_dir / f"{chrom}.density.tsv")
    expected_density = _expected_density(
        positions, genotypes, expected["1000"][0], length
    )
    assert [row[:3] for row in density_rows] == [
        (1, 1000000, 3),
        (1000001, 2000000, 1),
        (2000001, 3000000, 0),
    ]
    _assert_density(density_rows, expected_density)


def test_random_layers_density_and_decode(atlas_bin: Path, tmp_path: Path) -> None:
    rng = random.Random(20261220)
    chrom = "chr1A"
    n_samples = 37
    n_markers = 60
    gaps = [1, 37, 999, 1500, 50000, 200000, 1000000, 2500000]
    positions = [1]
    for _ in range(1, n_markers):
        positions.append(positions[-1] + rng.choice(gaps))
    length = positions[-1] + 10000000
    genotypes = [
        [rng.choice([0, 1, 1, 2, 2, None]) for _ in range(n_samples)]
        for _ in range(n_markers)
    ]
    genotypes[0] = [0] * n_samples
    genotypes[1] = [None] * n_samples

    expected = _expected_layers(positions, genotypes)
    expected_density = _expected_density(
        positions, genotypes, expected["1000"][0], length
    )

    prefix = tmp_path / "data"
    _write_plink(prefix, chrom, positions, genotypes)
    output_dir = tmp_path / "out"
    output_dir.mkdir()
    completed = _run_atlas(
        atlas_bin, prefix, chrom, length, output_dir, threads=4
    )
    assert completed.returncode == 0, completed.stderr

    for label, _, max_distance in LAYERS:
        selected_indices = expected[label][0]
        selected_positions = [positions[index] for index in selected_indices]
        selected_genotypes = [genotypes[index] for index in selected_indices]
        decoded_positions, rows = _decode_rows(
            output_dir / f"{chrom}.{label}.ld",
            max_distance,
            selected_positions,
        )
        _assert_reference_codes(
            decoded_positions, rows, selected_genotypes, max_distance
        )

    density_rows = _read_density(output_dir / f"{chrom}.density.tsv")
    _assert_density(density_rows, expected_density)


def test_bed_1993_samples_ignores_trailing_bits(
    atlas_bin: Path, tmp_path: Path
) -> None:
    rng = random.Random(1993)
    chrom = "chr1A"
    n_samples = 1993
    positions = [1, 5000, 50000, 100001, 200000]
    genotypes = [
        [rng.choice([0, 1, 1, 2, 2, None]) for _ in range(n_samples)]
        for _ in positions
    ]
    length = 500000
    expected = _expected_layers(positions, genotypes)

    prefix = tmp_path / "data"
    _write_plink(prefix, chrom, positions, genotypes, phantom_code=3)
    output_dir = tmp_path / "out"
    output_dir.mkdir()
    completed = _run_atlas(atlas_bin, prefix, chrom, length, output_dir)
    assert completed.returncode == 0, completed.stderr

    selected_positions = positions
    _, rows = _decode_rows(
        output_dir / f"{chrom}.0.ld",
        100000,
        selected_positions,
    )
    _assert_reference_codes(positions, rows, genotypes, 100000)
    assert expected["0"][0] == list(range(len(positions)))


def test_tiled_large_pair_block_and_offsets(
    atlas_bin: Path, tmp_path: Path
) -> None:
    rng = random.Random(6000)
    chrom = "chr1A"
    length = 200000
    n_samples = 64
    n_markers = 6000
    positions = list(range(1, n_markers + 1))
    genotypes = [
        [rng.choice([0, 1, 1, 2, 2, None]) for _ in range(n_samples)]
        for _ in range(n_markers)
    ]
    total_values = n_markers * (n_markers - 1) // 2
    # This value block exceeds the 16M-value processing tile in the kernel.
    assert total_values > 16 * 1024 * 1024

    prefix = tmp_path / "data"
    _write_plink(prefix, chrom, positions, genotypes)
    output_dir = tmp_path / "out"
    output_dir.mkdir()
    completed = _run_atlas(
        atlas_bin, prefix, chrom, length, output_dir, threads=4
    )
    assert completed.returncode == 0, completed.stderr

    decoded_positions, offsets, values = _read_ld(output_dir / f"{chrom}.0.ld")
    assert decoded_positions == positions
    assert len(values) == total_values
    for index in range(n_markers + 1):
        expected_offset = index * n_markers - index * (index + 1) // 2
        assert int(offsets[index]) == expected_offset

    for first in (0, 1, 3999, 4000, 4001, 5998):
        for second in (first + 1, min(first + 17, n_markers - 1)):
            value_index = int(offsets[first]) + (second - first - 1)
            actual = values[value_index]
            reference = _reference_pair(genotypes[first], genotypes[second])
            assert actual in _expected_codes(reference)


@pytest.fixture(scope="session")
def sanitizer_bin(tmp_path_factory: pytest.TempPathFactory) -> Path:
    compiler = _find_compiler()
    build_dir = tmp_path_factory.mktemp("atlas_r2_sanitizer")
    flags = [
        "-fsanitize=address,undefined",
        "-fno-omit-frame-pointer",
        "-O1",
        "-g",
        "-std=c++17",
        "-fopenmp",
    ]
    probe_source = build_dir / "probe.cpp"
    probe_source.write_text("int main() { return 0; }\n")
    probe_binary = build_dir / "probe"
    probe_compile = subprocess.run(
        [compiler, *flags, str(probe_source), "-o", str(probe_binary)],
        capture_output=True,
        text=True,
    )
    if probe_compile.returncode != 0:
        pytest.skip("sanitizer toolchain is unavailable")
    probe_run = subprocess.run(
        [str(probe_binary)], capture_output=True, text=True
    )
    if probe_run.returncode != 0:
        pytest.skip("sanitizer runtime is unavailable")

    binary = build_dir / "atlas_r2_sanitized"
    compile_result = subprocess.run(
        [compiler, *flags, str(SOURCE), "-o", str(binary)],
        capture_output=True,
        text=True,
    )
    assert compile_result.returncode == 0, compile_result.stderr
    return binary


def test_sanitizer_small_run(sanitizer_bin: Path, tmp_path: Path) -> None:
    chrom = "chr1A"
    length = 500000
    positions = [1, 1000, 5000, 100001, 200000]
    genotypes = [
        [0, 1, 2, None, 0, 1, 2],
        [0, 1, 2, 0, 0, 1, 1],
        [2, 1, 0, None, 2, 1, 0],
        [0, 0, 0, 0, 0, 0, 0],
        [None, None, None, None, None, None, None],
    ]
    prefix = tmp_path / "data"
    _write_plink(prefix, chrom, positions, genotypes)
    output_dir = tmp_path / "out"
    output_dir.mkdir()
    completed = _run_atlas(
        sanitizer_bin,
        prefix,
        chrom,
        length,
        output_dir,
        extra_env={
            "ASAN_OPTIONS": "detect_leaks=0:abort_on_error=1",
            "UBSAN_OPTIONS": "halt_on_error=1:print_stacktrace=1",
        },
    )
    assert completed.returncode == 0, completed.stderr
    _, rows = _decode_rows(
        output_dir / f"{chrom}.0.ld",
        100000,
        positions,
    )
    _assert_reference_codes(positions, rows, genotypes, 100000)


@pytest.mark.parametrize(
    "positions",
    ([1000, 500], [1000, 1000]),
)
def test_rejects_unsorted_or_duplicate_positions(
    atlas_bin: Path, tmp_path: Path, positions: list[int]
) -> None:
    chrom = "chr1A"
    genotypes = [[0, 1, 2], [1, 2, 0]]
    prefix = tmp_path / "data"
    _write_plink(prefix, chrom, positions, genotypes)
    output_dir = tmp_path / "out"
    output_dir.mkdir()
    completed = _run_atlas(atlas_bin, prefix, chrom, 200000, output_dir)
    assert completed.returncode != 0
    assert "strictly increasing and unique" in completed.stderr
    assert list(output_dir.iterdir()) == []


def test_rejects_chromosome_mismatch(atlas_bin: Path, tmp_path: Path) -> None:
    chrom = "chr1A"
    positions = [1, 1000]
    genotypes = [[0, 1, 2], [1, 2, 0]]
    prefix = tmp_path / "data"
    _write_plink(prefix, chrom, positions, genotypes, bim_chrom="chr2A")
    output_dir = tmp_path / "out"
    output_dir.mkdir()
    completed = _run_atlas(atlas_bin, prefix, chrom, 200000, output_dir)
    assert completed.returncode != 0
    assert "BIM chromosome does not match CHROM" in completed.stderr
    assert list(output_dir.iterdir()) == []


def test_rejects_non_snp_major_bed(atlas_bin: Path, tmp_path: Path) -> None:
    chrom = "chr1A"
    positions = [1, 1000]
    genotypes = [[0, 1, 2], [1, 2, 0]]
    prefix = tmp_path / "data"
    _write_plink(prefix, chrom, positions, genotypes)
    bed_path = Path(f"{prefix}.bed")
    bed = bytearray(bed_path.read_bytes())
    bed[2] = 0
    bed_path.write_bytes(bytes(bed))
    output_dir = tmp_path / "out"
    output_dir.mkdir()
    completed = _run_atlas(atlas_bin, prefix, chrom, 200000, output_dir)
    assert completed.returncode != 0
    assert "not SNP-major" in completed.stderr
    assert list(output_dir.iterdir()) == []


def test_refuses_to_overwrite_existing_output(
    atlas_bin: Path, tmp_path: Path
) -> None:
    chrom = "chr1A"
    positions = [1, 1000]
    genotypes = [[0, 1, 2], [1, 2, 0]]
    prefix = tmp_path / "data"
    _write_plink(prefix, chrom, positions, genotypes)
    output_dir = tmp_path / "out"
    output_dir.mkdir()
    existing = output_dir / f"{chrom}.5000.ld"
    existing.write_bytes(b"keep this")
    completed = _run_atlas(atlas_bin, prefix, chrom, 200000, output_dir)
    assert completed.returncode != 0
    assert "refusing to overwrite" in completed.stderr
    assert existing.read_bytes() == b"keep this"
    assert [path.name for path in output_dir.iterdir()] == [existing.name]


def test_requires_existing_output_directory(
    atlas_bin: Path, tmp_path: Path
) -> None:
    chrom = "chr1A"
    positions = [1, 1000]
    genotypes = [[0, 1, 2], [1, 2, 0]]
    prefix = tmp_path / "data"
    _write_plink(prefix, chrom, positions, genotypes)
    output_dir = tmp_path / "missing" / "out"
    completed = _run_atlas(atlas_bin, prefix, chrom, 200000, output_dir)
    assert completed.returncode != 0
    assert "OUTPUT_DIR must be an existing directory" in completed.stderr
