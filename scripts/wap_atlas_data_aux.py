#!/usr/bin/env python3
"""Assemble the WAP Atlas lite-window and density auxiliary JSON objects.

The production Atlas page consumes two auxiliary objects that describe the
precomputed LD/burden tiles under the published ``full/data`` directory:

* ``lite.json``: 100 kb LD and burden windows centred on every one of the 84
  family leads, using the same clamped 100 kb geometry as the UI and the
  embedded window format consumed by ``WapTiles.query``.  Only the published
  ``full/data`` tile files are read here; genotype data is never re-read.
* ``density.json``: chromosome -> ``[start, end, n, mean_r2_or_null]`` rows
  from every one of the 21 published density TSVs.

The family leads, paired-test conditions, chromosome lengths and GFF
validation come from the existing Atlas data builder, so this module cannot
accidentally accept anchors that the full edition would reject.

Public API:
    lead_window(chrom_length, position) -> (start, end)
    lead_regions(metadata) -> [region, ...]
    validate_full_tile_files(full_data_dir) -> {'ld': 105, 'density': 21, 'burden': 252}
    load_density(full_data_dir) -> {chrom: [[start, end, n, mean], ...]}
    build_aux_data(metadata, full_data_dir) -> (lite, density, stats)
    build_aux_from_sources(...) -> result dictionary
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from collections import Counter, defaultdict
from collections.abc import Mapping, Sequence
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent
SRC_PYTHON = REPO_ROOT / "src" / "python"
if str(SRC_PYTHON) not in sys.path:
    sys.path.insert(0, str(SRC_PYTHON))

if __package__:
    from . import wap_atlas_data as atlas_data
    from . import wap_atlas_tiles as atlas_tiles
else:
    if str(SCRIPT_DIR) not in sys.path:
        sys.path.insert(0, str(SCRIPT_DIR))
    import wap_atlas_data as atlas_data
    import wap_atlas_tiles as atlas_tiles

LITE_WIDTH = 100_000
DENSITY_HEADER = ["start", "end", "n", "mean_r2"]
LD_LAYERS = ("0", "1000", "5000", "50000", "100000")
BURDEN_SAMPLE_COUNTS = ("1981", "1980", "1965")
CHROMS = atlas_data.CHROMS
MASK_ORDER = atlas_data.MASK_ORDER
METHOD_ORDER = atlas_data.METHOD_ORDER


class WapAtlasAuxError(RuntimeError):
    """Raised for invalid Atlas auxiliary inputs or incomplete tile data."""


def _as_int(value, label: str) -> int:
    if isinstance(value, bool):
        raise WapAtlasAuxError(f"{label} must be an integer")
    try:
        number = int(value)
    except (TypeError, ValueError) as exc:
        raise WapAtlasAuxError(f"{label} must be an integer") from exc
    if isinstance(value, float) and number != value:
        raise WapAtlasAuxError(f"{label} must be an integer")
    if str(value).strip() != str(number):
        # JSON integer fields are ints; this also rejects "1.0" and "01".
        raise WapAtlasAuxError(f"{label} must be an integer")
    return number


def lead_window(
    chrom_length: int,
    position: int,
    *,
    width: int = LITE_WIDTH,
) -> tuple[int, int]:
    """Return the clamped 1-based inclusive 100 kb window around a lead.

    The geometry mirrors ``jumpLeadView`` in the UI: keep the full 100 kb
    width whenever the chromosome is long enough, then shift the window at
    either chromosome edge.  The returned window is a valid navigation target
    for ``liteLeadWindow`` rather than a narrow clipped edge fragment.
    """
    length = _as_int(chrom_length, "chromosome length")
    center = _as_int(position, "lead position")
    requested_width = _as_int(width, "window width")
    if length < 1:
        raise WapAtlasAuxError("chromosome length must be positive")
    if requested_width < 1:
        raise WapAtlasAuxError("window width must be positive")
    if center < 1 or center > length:
        raise WapAtlasAuxError(
            f"lead position {center} is outside chromosome length {length}"
        )
    window_width = min(requested_width, length)
    half = window_width // 2
    start = min(max(center - half, 1), max(1, length - window_width))
    end = min(length, start + window_width)
    if end - start < window_width:
        start = max(1, end - window_width)
    if not (1 <= start <= center <= end <= length):
        raise WapAtlasAuxError(
            f"cannot place a {requested_width} bp window around position {center} "
            f"on a {length} bp chromosome"
        )
    return start, end


def _family_label(family: Mapping) -> str:
    return f"{family.get('trait')}/{family.get('mask')}/{family.get('method')}"


def lead_regions(metadata: Mapping) -> list[dict]:
    """Use the 84-family lead vector to build one window region per family.

    A trait's sample count is validated against every mask/method row and the
    resulting regions always use that single trait N for both masks.  The
    metadata itself has already passed the raw 52/59 pairing and GFF checks in
    ``build_atlas_data``; this function re-checks that every family has a lead
    and that all four trait/mask/method combinations are present.
    """
    if not isinstance(metadata, Mapping):
        raise WapAtlasAuxError("metadata must be a mapping")
    families = metadata.get("families")
    chrom_rows = metadata.get("chroms")
    if not isinstance(families, list) or not isinstance(chrom_rows, list):
        raise WapAtlasAuxError("metadata must contain family and chromosome lists")
    chrom_lengths: dict[str, int] = {}
    for row in chrom_rows:
        if not isinstance(row, Mapping):
            raise WapAtlasAuxError("metadata chromosome row must be a mapping")
        chrom = str(row.get("chrom", ""))
        if not chrom:
            raise WapAtlasAuxError("metadata chromosome row has no name")
        chrom_lengths[chrom] = _as_int(row.get("length"), f"{chrom} length")

    trait_n: dict[str, int] = {}
    trait_masks: dict[str, set[str]] = defaultdict(set)
    trait_methods: dict[str, set[str]] = defaultdict(set)
    trait_counts: Counter[str] = Counter()
    regions: list[dict] = []
    for family in families:
        if not isinstance(family, Mapping):
            raise WapAtlasAuxError("metadata family must be a mapping")
        label = _family_label(family)
        trait = str(family.get("trait", ""))
        mask = str(family.get("mask", ""))
        method = str(family.get("method", ""))
        if not trait:
            raise WapAtlasAuxError(f"{label}: family has no trait")
        if mask not in MASK_ORDER:
            raise WapAtlasAuxError(f"{label}: unsupported mask")
        if method not in METHOD_ORDER:
            raise WapAtlasAuxError(f"{label}: unsupported method")
        n = _as_int(family.get("n"), f"{label} n")
        if n < 1:
            raise WapAtlasAuxError(f"{label}: sample count must be positive")
        previous_n = trait_n.get(trait)
        if previous_n is None:
            trait_n[trait] = n
        elif previous_n != n:
            raise WapAtlasAuxError(
                f"{trait}: sample count {n} for {mask}/{method} differs from "
                f"{previous_n} used for the trait's other families; both masks "
                "must use the per-trait sample count"
            )
        trait_masks[trait].add(mask)
        trait_methods[trait].add(method)
        trait_counts[trait] += 1

        chrom = str(family.get("leadChrom", ""))
        if chrom not in chrom_lengths:
            raise WapAtlasAuxError(f"{label}: lead chromosome {chrom!r} is unknown")
        lead_gene = family.get("lead")
        if lead_gene is None or not str(lead_gene):
            raise WapAtlasAuxError(f"{label}: family has no paired lead")
        position = _as_int(family.get("leadPosition"), f"{label} leadPosition")
        start, end = lead_window(chrom_lengths[chrom], position)
        regions.append(
            {
                "chrom": chrom,
                "start": start,
                "end": end,
                "mask": mask,
                "n": n,
                "trait": trait,
                "method": method,
                "lead": str(lead_gene),
                "leadPosition": position,
            }
        )

    for trait in sorted(trait_n):
        if trait_masks[trait] != set(MASK_ORDER):
            raise WapAtlasAuxError(
                f"{trait}: family rows do not cover both masks"
            )
        if trait_methods[trait] != set(METHOD_ORDER):
            raise WapAtlasAuxError(
                f"{trait}: family rows do not cover both burden and SKAT"
            )
        if trait_counts[trait] != len(MASK_ORDER) * len(METHOD_ORDER):
            raise WapAtlasAuxError(
                f"{trait}: expected 4 trait/mask/method families, got "
                f"{trait_counts[trait]}"
            )
    return regions


def _window_covers(window: Mapping, position: int) -> bool:
    try:
        start = _as_int(window["start"], "window start")
        end = _as_int(window["end"], "window end")
    except (KeyError, TypeError, WapAtlasAuxError):
        return False
    return (
        start <= position <= end
        and abs((end - start) - LITE_WIDTH) <= 1
    )


def validate_lite_coverage(
    lite: Mapping,
    families: Sequence[Mapping],
    *,
    require_ld: bool = True,
) -> dict:
    """Confirm each family lead has UI-compatible LD and burden windows.

    This is deliberately stronger than checking that ``build_lite`` was given
    84 regions: it verifies the materialised JSON using the UI's 100 kb lead
    window rule and the tile reader's per-mask/per-N burden keying.  Production
    calls keep ``require_ld=True``; the interim compact QA build sets it to
    ``False`` while the published LD layers are still incomplete.
    """
    if not isinstance(lite, Mapping) or not isinstance(lite.get("chromosomes"), Mapping):
        raise WapAtlasAuxError("lite object has no chromosomes mapping")
    chromosomes = lite["chromosomes"]
    ld_covered = 0
    burden_covered = 0
    problems: list[str] = []
    for family in families:
        label = _family_label(family)
        chrom = str(family.get("leadChrom", ""))
        info = chromosomes.get(chrom)
        if not isinstance(info, Mapping):
            problems.append(f"{label}: no lite windows for {chrom}")
            if len(problems) >= 20:
                break
            continue
        position = _as_int(family.get("leadPosition"), f"{label} leadPosition")
        mask = str(family.get("mask", ""))
        n = family.get("n")
        ld_windows = info.get("ld", [])
        if isinstance(ld_windows, list) and any(
            isinstance(window, Mapping) and _window_covers(window, position)
            for window in ld_windows
        ):
            ld_covered += 1
        elif require_ld:
            problems.append(f"{label}: no 100 kb LD window covers {chrom}:{position}")
        by_mask = info.get("burden", {})
        windows = (
            by_mask.get(mask, {}).get(str(n), [])
            if isinstance(by_mask, Mapping)
            and isinstance(by_mask.get(mask), Mapping)
            and isinstance(by_mask[mask].get(str(n)), list)
            else []
        )
        if any(
            isinstance(window, Mapping) and _window_covers(window, position)
            for window in windows
        ):
            burden_covered += 1
        else:
            problems.append(
                f"{label}: no 100 kb burden window for mask={mask} n={n} "
                f"covers {chrom}:{position}"
            )
        if len(problems) >= 20:
            break
    if problems:
        more = "" if len(problems) < 20 else "; further problems omitted"
        raise WapAtlasAuxError(
            "lite lead-window coverage failed: " + "; ".join(problems) + more
        )
    return {"ldCoveredFamilies": ld_covered, "burdenCoveredFamilies": burden_covered}


def _require_files(root: Path, labels: list[str]) -> list[str]:
    return [label for label in labels if not (root / label).is_file()]


def validate_full_tile_files(full_data_dir: str | Path) -> dict[str, int]:
    """Require the complete 105-LD/21-density/252-burden full tile set.

    The exact ``.0.ld`` check runs first because ``build_lite`` can otherwise
    satisfy lead coverage from a 1 kb preview when the exact layer is absent.
    Production aux generation is for the complete full publication, so callers
    must fail closed rather than treating that fallback as complete data.
    """
    root = Path(full_data_dir)
    if not root.is_dir():
        raise WapAtlasAuxError(f"Full tile data directory not found: {root}")

    expected_density = [f"{chrom}.density.tsv" for chrom in CHROMS]
    expected_exact = [f"{chrom}.0.ld" for chrom in CHROMS]
    expected_ld = [
        f"{chrom}.{layer}.ld"
        for chrom in CHROMS
        for layer in LD_LAYERS
    ]
    expected_burden = [
        f"{chrom}.{mask}.{sample_count}.{suffix}"
        for chrom in CHROMS
        for mask in MASK_ORDER
        for sample_count in BURDEN_SAMPLE_COUNTS
        for suffix in ("bc", "genes.tsv")
    ]

    missing_exact = _require_files(root, expected_exact)
    if missing_exact:
        raise WapAtlasAuxError(
            "Missing exact .0.ld LD layers under "
            f"{root}: {', '.join(missing_exact)}. All 21 exact layers are "
            "required for the full publication."
        )
    missing_density = _require_files(root, expected_density)
    if missing_density:
        raise WapAtlasAuxError(
            f"Missing density TSV for {', '.join(missing_density)}"
        )
    missing_ld = _require_files(root, expected_ld)
    if missing_ld:
        raise WapAtlasAuxError(
            "Missing LD layers under "
            f"{root}: {', '.join(missing_ld)}. All 105 LD layers are required."
        )
    missing_burden = _require_files(root, expected_burden)
    if missing_burden:
        raise WapAtlasAuxError(
            "Missing burden/gene files under "
            f"{root}: {', '.join(missing_burden)}. All 252 burden files are required."
        )
    return {
        "ld": len(expected_ld),
        "density": len(expected_density),
        "burden": len(expected_burden),
    }


def load_density(full_data_dir: str | Path) -> dict[str, list[list]]:
    """Read all 21 published density TSVs into the UI's array representation.

    Each row is ``[start, end, n, mean_r2_or_None]``.  Coordinates are
    1-based inclusive, must fit the true reference chromosome, and bins must
    start in strictly increasing order.  All 21 linear chromosomes are
    required; a missing or unexpected density file is an error.
    """
    root = Path(full_data_dir)
    if not root.is_dir():
        raise WapAtlasAuxError(f"Full tile data directory not found: {root}")
    expected = {chrom: root / f"{chrom}.density.tsv" for chrom in CHROMS}
    missing = [chrom for chrom, path in expected.items() if not path.is_file()]
    if missing:
        raise WapAtlasAuxError(
            "Missing density TSV for " + ", ".join(missing)
        )
    unexpected = sorted(
        path for path in root.glob("*.density.tsv") if path not in set(expected.values())
    )
    if unexpected:
        raise WapAtlasAuxError(
            "Unexpected density TSV files: " + ", ".join(str(path.name) for path in unexpected)
        )

    density: dict[str, list[list]] = {}
    for chrom in CHROMS:
        path = expected[chrom]
        length = int(atlas_data.get_ref_chromosome_length(chrom))
        rows: list[list] = []
        previous_start: int | None = None
        try:
            handle = path.open("r", encoding="utf-8", newline="")
        except OSError as exc:
            raise WapAtlasAuxError(f"Cannot read density TSV {path}: {exc}") from exc
        with handle:
            reader = csv.reader(handle, delimiter="\t")
            try:
                header = next(reader)
            except StopIteration as exc:
                raise WapAtlasAuxError(f"{path}: empty density TSV") from exc
            if header:
                header[0] = header[0].lstrip("\ufeff")
            if header != DENSITY_HEADER:
                raise WapAtlasAuxError(
                    f"{path}: expected header {' '.join(DENSITY_HEADER)!r}, "
                    f"got {' '.join(header)!r}"
                )
            for line_number, row in enumerate(reader, 2):
                if len(row) != 4:
                    raise WapAtlasAuxError(
                        f"{path}:{line_number}: expected 4 columns, got {len(row)}"
                    )
                try:
                    start = int(row[0])
                    end = int(row[1])
                    count = int(row[2])
                except ValueError as exc:
                    raise WapAtlasAuxError(
                        f"{path}:{line_number}: non-integer coordinate or count"
                    ) from exc
                if start < 1 or end < start or end > length:
                    raise WapAtlasAuxError(
                        f"{path}:{line_number}: bin {start}-{end} is outside "
                        f"{chrom} length {length} or has start > end"
                    )
                if count < 0:
                    raise WapAtlasAuxError(
                        f"{path}:{line_number}: density count must be non-negative"
                    )
                if previous_start is not None and start <= previous_start:
                    raise WapAtlasAuxError(
                        f"{path}:{line_number}: density bins must start in "
                        "strictly increasing order"
                    )
                previous_start = start
                mean_text = row[3].strip()
                if mean_text == "NA":
                    mean = None
                else:
                    try:
                        mean = float(mean_text)
                    except ValueError as exc:
                        raise WapAtlasAuxError(
                            f"{path}:{line_number}: invalid mean_r2 {row[3]!r}"
                        ) from exc
                    if not math.isfinite(mean) or not (0.0 <= mean <= 1.0):
                        raise WapAtlasAuxError(
                            f"{path}:{line_number}: mean_r2 must be in [0, 1] or NA"
                        )
                rows.append([start, end, count, mean])
        if not rows:
            raise WapAtlasAuxError(f"{path}: density TSV has no rows")
        density[chrom] = rows
    return density


def build_aux_data(
    metadata: Mapping,
    full_data_dir: str | Path,
) -> tuple[dict, dict, dict]:
    """Build lite/density JSON and coverage counts from built metadata."""
    regions = lead_regions(metadata)
    root = Path(full_data_dir)
    validate_full_tile_files(root)
    try:
        lite = atlas_tiles.build_lite(root, regions)
    except (OSError, ValueError) as exc:
        raise WapAtlasAuxError(
            f"Cannot build lite windows from {root}: {exc}"
        ) from exc
    coverage = validate_lite_coverage(lite, metadata["families"])
    density = load_density(root)
    stats = {
        "familyCount": len(metadata["families"]),
        "regionCount": len(regions),
        "traitCount": len(metadata.get("traits", [])),
        "liteChromosomes": len(lite["chromosomes"]),
        "ldWindowCount": sum(
            len(chromosome.get("ld", []))
            for chromosome in lite["chromosomes"].values()
        ),
        "burdenWindowCount": sum(
            len(windows)
            for chromosome in lite["chromosomes"].values()
            for by_mask in chromosome.get("burden", {}).values()
            for windows in by_mask.values()
        ),
        "ldCoveredFamilies": coverage["ldCoveredFamilies"],
        "burdenCoveredFamilies": coverage["burdenCoveredFamilies"],
        "densityChromosomes": len(density),
        "densityRows": sum(len(rows) for rows in density.values()),
    }
    return lite, density, stats


def build_aux_from_sources(
    *,
    before_results_glob: str,
    after_results_glob: str,
    summary: str | Path,
    gff: str | Path,
    full_data_dir: str | Path,
    traits: Sequence[str] | None = None,
) -> dict:
    """Run the validated 52/59/60 builder, then build both auxiliary objects."""
    validate_full_tile_files(full_data_dir)
    meta, _chunks, _loci = atlas_data.build_atlas_data(
        before_results_glob=before_results_glob,
        after_results_glob=after_results_glob,
        summary=summary,
        gff=gff,
        traits=traits,
    )
    lite, density, stats = build_aux_data(meta, full_data_dir)
    return {
        "meta": meta,
        "lite": lite,
        "density": density,
        "stats": stats,
    }


def _preflight_outputs(lite_path: str | Path, density_path: str | Path) -> tuple[Path, Path]:
    lite = Path(lite_path)
    density = Path(density_path)
    if lite.resolve() == density.resolve():
        raise WapAtlasAuxError("lite and density outputs must be different files")
    existing = [path for path in (lite, density) if path.exists()]
    if existing:
        raise WapAtlasAuxError(
            "Refusing to overwrite existing output: "
            + ", ".join(str(path) for path in existing)
        )
    return lite, density


def write_aux_outputs(
    lite_path: str | Path,
    density_path: str | Path,
    lite: Mapping,
    density: Mapping,
) -> None:
    """Write both new JSON objects, never replacing an existing file."""
    lite_path, density_path = _preflight_outputs(lite_path, density_path)
    for path, value in ((lite_path, lite), (density_path, density)):
        if not isinstance(value, Mapping):
            raise WapAtlasAuxError(f"auxiliary output {path} must be a JSON object")
        try:
            with path.open("x", encoding="utf-8") as handle:
                json.dump(value, handle, ensure_ascii=False, indent=2, sort_keys=True)
                handle.write("\n")
        except FileExistsError as exc:
            raise WapAtlasAuxError(
                f"Refusing to overwrite existing output: {path}"
            ) from exc
        except OSError as exc:
            raise WapAtlasAuxError(f"Cannot write auxiliary output {path}: {exc}") from exc


def _parse_traits(value: str | None) -> Sequence[str] | None:
    if value is None:
        return None
    traits = [part.strip() for part in value.split(",") if part.strip()]
    if not traits:
        raise WapAtlasAuxError("--traits did not name any traits")
    return traits


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Build lite LD/burden windows and density JSON from the published "
            "Atlas full/data tile folder."
        )
    )
    parser.add_argument("--before-results-glob", required=True,
                        help="glob for the 72 run-52 baseline shard TSVs")
    parser.add_argument("--after-results-glob", required=True,
                        help="glob for the 72 run-59 LMM shard TSVs")
    parser.add_argument("--summary", required=True,
                        help="60run inflation summary TSV")
    parser.add_argument("--gff", required=True,
                        help="canonical v1.1 Lulab gene GFF")
    parser.add_argument("--full-data-dir", required=True,
                        help="published Atlas full/data folder with LD/burden/density tiles")
    parser.add_argument("--traits", default=None,
                        help="comma-separated trait names; default: every summary trait")
    parser.add_argument("--output-lite", required=True,
                        help="new lite window JSON file; never overwritten")
    parser.add_argument("--output-density", required=True,
                        help="new density JSON file; never overwritten")
    args = parser.parse_args(argv)

    try:
        selected_traits = _parse_traits(args.traits)
        lite_path, density_path = _preflight_outputs(
            args.output_lite, args.output_density
        )
        result = build_aux_from_sources(
            before_results_glob=args.before_results_glob,
            after_results_glob=args.after_results_glob,
            summary=args.summary,
            gff=args.gff,
            full_data_dir=args.full_data_dir,
            traits=selected_traits,
        )
        write_aux_outputs(
            lite_path, density_path, result["lite"], result["density"]
        )
    except (WapAtlasAuxError, atlas_data.WapAtlasDataError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2

    summary = dict(result["stats"])
    summary.update(
        {
            "traits": result["meta"]["traits"],
            "outputLite": str(lite_path),
            "outputDensity": str(density_path),
        }
    )
    print(json.dumps(summary, ensure_ascii=False, separators=(",", ":")))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
