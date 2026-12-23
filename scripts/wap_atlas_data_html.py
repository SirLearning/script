#!/usr/bin/env python3
"""Inject the WAP Atlas tiles runtime and embedded data into the UI template.

The UI template owns the HTML and its inline UI script.  This module only
replaces the two literal, ordered script markers:

    /*__WAP_TILES__*/   with scripts/wap_atlas_tiles.js
    /*__WAP_DATA__*/    with the embedded-data inline script

The resulting document remains a single offline HTML file.  Existing outputs
are never overwritten.  Optional clone annotations are supplied either via
``--clone-architecture`` alone, or via ``--clone-wap`` together with
``--clone-architecture``, and are prepended to the data script as a safe
``window.WapClones`` JSON object.  This module also builds the AllTraits S1
evidence index and the script-safe gzip/base64 burden-file prelude used by
Atlas assembly.
"""

from __future__ import annotations

import argparse
import base64
import csv
import gzip
import hashlib
import json
import re
import sys
import zlib
from pathlib import Path

TILES_MARKER = "/*__WAP_TILES__*/"
DATA_MARKER = "/*__WAP_DATA__*/"
CLONE_DIR = (
    Path(__file__).resolve().parents[1] / "src" / "resource" / "tmp" / "clone_gene"
)
DEFAULT_CLONE_WAP = CLONE_DIR / "wap_phenotype_clone_genes.tsv"
DEFAULT_CLONE_ARCHITECTURE = CLONE_DIR / "plant_architecture_clone_genes.tsv"
TRAES_GENE_ID_RE = re.compile(
    r"(?<![A-Za-z0-9_])"
    r"TraesCS(?:[1-7][ABD]|U)0[1-3]G\d+(?:LC)?(?:\.\d+)?"
    r"(?![A-Za-z0-9_])"
)
CLONE_REQUIRED_COLUMNS = {
    "WAP": (
        "phenotype_slug",
        "match_level",
        "gene",
        "phenotype",
        "doi",
        "source_sheet",
        "source_row",
        "gene_id",
    ),
    "Architecture": (
        "gene",
        "phenotype",
        "doi",
        "source_sheet",
        "source_row",
        "gene_id",
    ),
}
ANCHORED_SEQIDS = frozenset(
    f"chr{number}{subgenome}" for number in range(1, 8) for subgenome in "ABD"
)
NON_ANCHORED_LOCATION_STATUSES = frozenset(
    {"unresolved", "symbol_hint_unverified", "unanchored_model"}
)
ALL_TRAITS_LOCUS_COLUMNS = (
    "source_sheet",
    "source_row",
    "gene_id",
    "gene",
    "mapped_name",
    "category",
    "phenotype",
    "evidence",
    "validated_in",
    "doi",
    "location_status",
    "seqid",
    "start_bp",
    "end_bp",
    "strand",
)
ALL_TRAITS_INTERVAL_COLUMNS = (
    "gene_id",
    "seqid",
    "start_bp",
    "end_bp",
    "strand",
    "model_confidence",
)
BURDEN_FILE_SUFFIXES = (".bc", ".genes.tsv")
BURDEN_CHROMOSOMES = tuple(
    f"chr{number}{subgenome}"
    for number in range(1, 8)
    for subgenome in "ABD"
)
BURDEN_MASKS = ("plof", "protein")
BURDEN_THRESHOLDS = ("1965", "1980", "1981")
BURDEN_EXPECTED_FILES = frozenset(
    f"{chrom}.{mask}.{threshold}{suffix}"
    for chrom in BURDEN_CHROMOSOMES
    for mask in BURDEN_MASKS
    for threshold in BURDEN_THRESHOLDS
    for suffix in BURDEN_FILE_SUFFIXES
)


class WapAtlasHtmlError(ValueError):
    """Raised for an unusable template, asset, or output path."""


def extract_traes_gene_ids(text: str) -> list[str]:
    """Return whole TraesCS gene IDs in source order, without converting them."""
    return TRAES_GENE_ID_RE.findall(text or "")


def build_clone_index(
    wap_path: str | Path | None = None,
    architecture_path: str | Path | None = None,
) -> dict[str, list[dict[str, object]]]:
    """Index clone-annotation source records by exact extracted gene IDs.

    Architecture may be supplied alone; WAP is included only when its path is
    given.  All IDs are retained as a source catalogue; no significance
    filtering is applied.  Cautions preserve source-level uncertainty where
    present.
    """
    clones: dict[str, list[dict[str, object]]] = {}
    sources: list[tuple[str, str | Path]] = []
    if wap_path is not None:
        sources.append(("WAP", wap_path))
    if architecture_path is not None:
        sources.append(("Architecture", architecture_path))
    for source, path in sources:
        for record in read_clone_tsv(path, source):
            for gene_id in record["ids"]:
                clones.setdefault(gene_id, []).append(record)
    return clones


def _read_required_tsv(
    path: str | Path, label: str, required_columns: tuple[str, ...]
) -> list[dict[str, str]]:
    """Read a TSV whose header must contain every required column."""
    tsv_path = Path(path)
    try:
        with tsv_path.open("r", encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            fieldnames = reader.fieldnames
            if fieldnames is None:
                raise WapAtlasHtmlError(f"{label} TSV {tsv_path} has no header")
            missing = [column for column in required_columns if column not in fieldnames]
            if missing:
                raise WapAtlasHtmlError(
                    f"{label} TSV {tsv_path} is missing columns: {', '.join(missing)}"
                )
            return list(reader)
    except (OSError, UnicodeDecodeError, csv.Error) as exc:
        raise WapAtlasHtmlError(f"Cannot read {label} TSV {tsv_path}: {exc}") from exc


def build_all_traits_index(
    loci_path: str | Path, intervals_path: str | Path
) -> dict[str, list[dict[str, object]]]:
    """Index distinct S1 evidence rows by anchored gene-model ID.

    Only S1 rows are read.  A row is retained when its model appears in the
    anchored interval table and its exact gene_id, seqid, start_bp, end_bp and
    strand agree.  The 21 anchored chromosome seqids are required; unplaced and
    inferred locations are excluded.  One dictionary key is emitted per model,
    with locus-specific ``mapped_name`` preserved in each evidence record.
    """
    loci_rows = _read_required_tsv(
        loci_path, "AllTraits loci", ALL_TRAITS_LOCUS_COLUMNS
    )
    interval_rows = _read_required_tsv(
        intervals_path, "AllTraits intervals", ALL_TRAITS_INTERVAL_COLUMNS
    )
    intervals: dict[str, dict[str, str]] = {}
    for row in interval_rows:
        gene_id = (row.get("gene_id") or "").strip()
        if not gene_id:
            continue
        if gene_id in intervals:
            raise WapAtlasHtmlError(
                f"AllTraits interval TSV has duplicate gene_id: {gene_id}"
            )
        intervals[gene_id] = row

    index: dict[str, list[dict[str, object]]] = {}
    cross_check_columns = ("seqid", "start_bp", "end_bp", "strand")
    for row in loci_rows:
        sheet = row.get("source_sheet") or ""
        if not sheet.startswith("S1:"):
            continue
        gene_id = (row.get("gene_id") or "").strip()
        if not gene_id:
            continue
        interval = intervals.get(gene_id)
        if interval is None:
            continue
        chrom = interval.get("seqid") or ""
        if chrom not in ANCHORED_SEQIDS:
            continue
        status = row.get("location_status") or ""
        status_tokens = {part.strip() for part in status.split(";") if part.strip()}
        if status_tokens & NON_ANCHORED_LOCATION_STATUSES:
            continue
        if any(
            (row.get(column) or "") != (interval.get(column) or "")
            for column in cross_check_columns
        ):
            continue
        try:
            start = int(interval["start_bp"])
            end = int(interval["end_bp"])
        except (TypeError, ValueError) as exc:
            raise WapAtlasHtmlError(
                f"Invalid AllTraits interval coordinates for {gene_id}: {exc}"
            ) from exc
        if start > end:
            raise WapAtlasHtmlError(
                f"Invalid AllTraits interval order for {gene_id}: {start} > {end}"
            )
        evidence = row.get("evidence") or ""
        cautions = []
        if "symbol_candidate" in status_tokens:
            cautions.append("symbol_candidate")
        if evidence == "no_functional_validation":
            cautions.append("no_functional_validation")
        record: dict[str, object] = {
            "source": "AllTraits",
            "gene": row.get("gene") or "",
            "mapped_name": row.get("mapped_name") or "",
            "category": row.get("category") or "",
            "phenotype": row.get("phenotype") or "",
            "evidence": evidence,
            "validated_in": row.get("validated_in") or "",
            "doi": row.get("doi") or "",
            "sheet": sheet,
            "row": row.get("source_row") or "",
            "location_status": status,
            "model_confidence": interval.get("model_confidence") or "",
            "chrom": chrom,
            "start": start,
            "end": end,
            "strand": interval.get("strand") or "",
            "caution": "; ".join(cautions),
        }
        records = index.setdefault(gene_id, [])
        if record not in records:
            records.append(record)
    return index


def read_clone_tsv(path: str | Path, source: str) -> list[dict[str, object]]:
    """Read one clone-annotation TSV and return records with extracted IDs."""
    if source not in CLONE_REQUIRED_COLUMNS:
        raise WapAtlasHtmlError(f"Unknown clone source: {source}")
    required = CLONE_REQUIRED_COLUMNS[source]
    clone_path = Path(path)
    try:
        with clone_path.open("r", encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            fieldnames = reader.fieldnames
            if fieldnames is None:
                raise WapAtlasHtmlError(f"Clone TSV {clone_path} has no header")
            missing = [column for column in required if column not in fieldnames]
            if missing:
                raise WapAtlasHtmlError(
                    f"Clone TSV {clone_path} is missing columns: {', '.join(missing)}"
                )
            records: list[dict[str, object]] = []
            for row in reader:
                record = _clone_record(row, source)
                if record is not None:
                    records.append(record)
    except (OSError, UnicodeDecodeError, csv.Error) as exc:
        raise WapAtlasHtmlError(f"Cannot read clone TSV {clone_path}: {exc}") from exc
    return records


def _clone_record(row: dict[str, str], source: str) -> dict[str, object] | None:
    ids = extract_traes_gene_ids(row.get("gene_id") or "")
    if not ids:
        return None
    if source == "WAP":
        trait = row.get("phenotype_slug") or ""
        match = row.get("match_level") or ""
    else:
        trait = ""
        match = ""
    caution_parts = []
    if "原条目映射待复核" in (row.get("location_status") or ""):
        caution_parts.append("Original mapping uncertain")
    if "No Functional Validation" in (row.get("source_sheet") or ""):
        caution_parts.append("No functional validation")
    record = {
        "gene": row.get("gene") or "",
        "phenotype": row.get("phenotype") or "",
        "source": source,
        "trait": trait,
        "match": match,
        "doi": row.get("doi") or "",
        "sheet": row.get("source_sheet") or "",
        "row": row.get("source_row") or "",
        "ids": ids,
    }
    if source == "Architecture":
        record["category"] = row.get("category") or ""
        record["relevance"] = row.get("relevance") or ""
        record["evidence"] = row.get("evidence") or ""
        record["location_note"] = row.get("location_note") or ""
    if caution_parts:
        record["caution"] = "; ".join(caution_parts)
    return record


def clone_prelude(clones: dict[str, list[dict[str, object]]]) -> str:
    """Return a script-safe assignment of the clone payload."""
    payload = json.dumps(clones, ensure_ascii=False, separators=(",", ":"))
    payload = (
        payload.replace("<", "\\u003c")
        .replace(">", "\\u003e")
        .replace("\u2028", "\\u2028")
        .replace("\u2029", "\\u2029")
    )
    return f"window.WapClones = {payload};\n"


def _script_safe_json(value: object) -> str:
    """Serialize a JSON value without breaking an enclosing inline script."""
    payload = json.dumps(value, ensure_ascii=False, separators=(",", ":"))
    return (
        payload.replace("<", "\\u003c")
        .replace(">", "\\u003e")
        .replace("\u2028", "\\u2028")
        .replace("\u2029", "\\u2029")
    )


def _read_burden_manifest(manifest_path: str | Path) -> dict[str, str]:
    """Read a sha256sum manifest and require the exact expected filename set."""
    path = Path(manifest_path)
    try:
        lines = path.read_text(encoding="utf-8").splitlines()
    except (OSError, UnicodeDecodeError) as exc:
        raise WapAtlasHtmlError(f"Cannot read burden manifest {path}: {exc}") from exc
    entries: dict[str, str] = {}
    for line_number, line in enumerate(lines, 1):
        parts = line.split("  ", 1)
        if len(parts) != 2:
            raise WapAtlasHtmlError(
                f"Malformed burden manifest {path}:{line_number}: {line!r}"
            )
        digest, name = parts
        if len(digest) != 64 or any(
            character not in "0123456789abcdef" for character in digest
        ):
            raise WapAtlasHtmlError(
                f"Malformed burden manifest SHA-256 at {path}:{line_number}"
            )
        if name in entries:
            raise WapAtlasHtmlError(
                f"Duplicate burden manifest entry at {path}:{line_number}: {name}"
            )
        entries[name] = digest
    if set(entries) != BURDEN_EXPECTED_FILES:
        missing = sorted(BURDEN_EXPECTED_FILES - set(entries))
        extra = sorted(set(entries) - BURDEN_EXPECTED_FILES)
        raise WapAtlasHtmlError(
            f"Burden manifest {path} must list exactly the expected "
            f"{len(BURDEN_EXPECTED_FILES)} paired files; "
            f"missing: {missing[:5]}; extra: {extra[:5]}"
        )
    return entries


def burden_prelude(
    data_dir: str | Path, *, manifest_path: str | Path | None = None
) -> str:
    """Return deterministic gzip/base64 burden files for inline JS.

    Only direct ``*.bc`` and ``*.genes.tsv`` files are included.  Raw bytes are
    gzip-compressed with ``mtime=0`` and base64-encoded.  If ``manifest_path`` is
    supplied, the directory must contain exactly the expected 21 x 2 x 3 paired
    filenames as regular non-symlink files, every raw SHA-256 must match the
    supplied sha256sum manifest before compression, and each gzip/base64
    roundtrip is re-hashed.  Without a manifest, the legacy one-argument
    packaging behavior is preserved.
    """
    directory = Path(data_dir)
    try:
        if not directory.is_dir():
            raise WapAtlasHtmlError(
                f"Cannot read burden data directory {directory}: not a directory"
            )
        entries = sorted(directory.iterdir(), key=lambda entry: entry.name)
    except OSError as exc:
        raise WapAtlasHtmlError(
            f"Cannot read burden data directory {directory}: {exc}"
        ) from exc
    if manifest_path is not None:
        expected_entries = {
            entry.name: entry
            for entry in entries
            if entry.name.endswith(BURDEN_FILE_SUFFIXES)
        }
        missing = sorted(BURDEN_EXPECTED_FILES - set(expected_entries))
        extra = sorted(set(expected_entries) - BURDEN_EXPECTED_FILES)
        if missing or extra:
            raise WapAtlasHtmlError(
                "Burden file set must match the exact expected 21x2x3 paired "
                f"bc/genes filenames; missing: {missing[:5]}; extra: {extra[:5]}"
            )
        expected_names = sorted(BURDEN_EXPECTED_FILES)
        for name in expected_names:
            entry = expected_entries[name]
            if entry.is_symlink():
                raise WapAtlasHtmlError(
                    f"Burden entry must not be a symlink: {entry}"
                )
            if not entry.is_file():
                raise WapAtlasHtmlError(
                    f"Burden entry must be a regular file: {entry}"
                )
        manifest = _read_burden_manifest(manifest_path)
        raw_by_name: dict[str, bytes] = {}
        for name in expected_names:
            entry = expected_entries[name]
            try:
                raw = entry.read_bytes()
            except OSError as exc:
                raise WapAtlasHtmlError(
                    f"Cannot read burden file {entry}: {exc}"
                ) from exc
            digest = hashlib.sha256(raw).hexdigest()
            if digest != manifest[name]:
                raise WapAtlasHtmlError(
                    f"Burden raw SHA-256 mismatch for {entry}: "
                    f"manifest={manifest[name]} actual={digest}"
                )
            raw_by_name[name] = raw
        payload: dict[str, str] = {}
        for name in expected_names:
            raw = raw_by_name[name]
            compressed = gzip.compress(raw, mtime=0)
            encoded = base64.b64encode(compressed).decode("ascii")
            try:
                decoded = base64.b64decode(encoded, validate=True)
                roundtrip = gzip.decompress(decoded)
            except (OSError, EOFError, ValueError, zlib.error) as exc:
                raise WapAtlasHtmlError(
                    f"Burden gzip/base64 roundtrip failed for {name}: {exc}"
                ) from exc
            roundtrip_digest = hashlib.sha256(roundtrip).hexdigest()
            if roundtrip_digest != manifest[name]:
                raise WapAtlasHtmlError(
                    f"Burden gzip/base64 roundtrip SHA-256 mismatch for {name}: "
                    f"manifest={manifest[name]} actual={roundtrip_digest}"
                )
            payload[name] = encoded
        return f"window.WapBurdenFiles = {_script_safe_json(payload)};\n"
    payload: dict[str, str] = {}
    for entry in entries:
        if not entry.name.endswith(BURDEN_FILE_SUFFIXES):
            continue
        try:
            if not entry.is_file():
                continue
            raw = entry.read_bytes()
        except OSError as exc:
            raise WapAtlasHtmlError(f"Cannot read burden file {entry}: {exc}") from exc
        compressed = gzip.compress(raw, mtime=0)
        payload[entry.name] = base64.b64encode(compressed).decode("ascii")
    return f"window.WapBurdenFiles = {_script_safe_json(payload)};\n"


def render_atlas_html(
    template_html: str,
    tiles_js: str,
    data_js: str,
    *,
    clones: dict[str, list[dict[str, object]]] | None = None,
) -> str:
    """Return the template with its tiles and data markers replaced.

    Both markers must occur exactly once and in tiles-then-data order.  The
    injected sources must be non-empty and must not contain a literal script
    end tag, which would terminate the enclosing inline script.  When clone
    annotations are supplied, a safe JSON prelude is prepended to the data JS.
    """
    if not template_html:
        raise WapAtlasHtmlError("Atlas template is empty")
    if not tiles_js.strip():
        raise WapAtlasHtmlError("Atlas tiles JS is empty")
    if not data_js.strip():
        raise WapAtlasHtmlError("Atlas data JS is empty")
    if clones is not None:
        data_js = clone_prelude(clones) + data_js
    if "</script" in tiles_js.lower() or "</script" in data_js.lower():
        raise WapAtlasHtmlError("Injected JS contains a literal script end tag")

    for marker, label in ((TILES_MARKER, "tiles"), (DATA_MARKER, "data")):
        count = template_html.count(marker)
        if count != 1:
            raise WapAtlasHtmlError(
                f"Atlas template must contain exactly one {label} marker; found {count}"
            )
    if template_html.index(TILES_MARKER) > template_html.index(DATA_MARKER):
        raise WapAtlasHtmlError("Atlas tiles marker must appear before the data marker")

    rendered = template_html.replace(TILES_MARKER, tiles_js, 1).replace(
        DATA_MARKER, data_js, 1
    )
    if TILES_MARKER in rendered or DATA_MARKER in rendered:
        raise WapAtlasHtmlError("Atlas template markers remain after injection")
    return rendered


def write_atlas_html(
    output_html: str | Path,
    *,
    template_path: str | Path,
    tiles_js_path: str | Path,
    data_js_path: str | Path,
    clones: dict[str, list[dict[str, object]]] | None = None,
) -> int:
    """Write a new offline HTML file; refuse to overwrite an existing one.

    Clone annotations, when provided, are prepended to the injected data script.
    """
    output = Path(output_html)
    if output.exists():
        raise WapAtlasHtmlError(f"Refusing to overwrite existing output: {output}")
    try:
        template_html = Path(template_path).read_text(encoding="utf-8")
    except OSError as exc:
        raise WapAtlasHtmlError(f"Cannot read atlas template {template_path}: {exc}") from exc
    try:
        tiles_js = Path(tiles_js_path).read_text(encoding="utf-8")
    except OSError as exc:
        raise WapAtlasHtmlError(f"Cannot read tiles JS {tiles_js_path}: {exc}") from exc
    try:
        data_js = Path(data_js_path).read_text(encoding="utf-8")
    except OSError as exc:
        raise WapAtlasHtmlError(f"Cannot read data JS {data_js_path}: {exc}") from exc
    rendered = render_atlas_html(template_html, tiles_js, data_js, clones=clones)
    try:
        with output.open("x", encoding="utf-8", newline="") as handle:
            handle.write(rendered)
    except FileExistsError as exc:
        raise WapAtlasHtmlError(f"Refusing to overwrite existing output: {output}") from exc
    except OSError as exc:
        raise WapAtlasHtmlError(f"Cannot write atlas HTML {output}: {exc}") from exc
    return len(rendered.encode("utf-8"))


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--template", required=True, help="UI-owned atlas HTML template")
    parser.add_argument("--tiles-js", required=True, help="classic tiles JS script")
    parser.add_argument("--data-js", required=True, help="classic embedded-data inline script")
    parser.add_argument("--output-html", required=True, help="new offline HTML target")
    parser.add_argument(
        "--clone-wap",
        nargs="?",
        const=str(DEFAULT_CLONE_WAP),
        metavar="TSV",
        help="WAP clone annotation TSV; requires --clone-architecture",
    )
    parser.add_argument(
        "--clone-architecture",
        nargs="?",
        const=str(DEFAULT_CLONE_ARCHITECTURE),
        metavar="TSV",
        help="architecture clone annotation TSV; may be used alone for architecture-only injection",
    )
    args = parser.parse_args(argv)
    if args.clone_wap is not None and args.clone_architecture is None:
        print(
            "ERROR: --clone-wap requires --clone-architecture; use "
            "--clone-architecture alone for architecture-only injection",
            file=sys.stderr,
        )
        return 2
    try:
        clones = None
        if args.clone_wap is not None:
            clones = build_clone_index(
                Path(args.clone_wap), Path(args.clone_architecture)
            )
        elif args.clone_architecture is not None:
            clones = build_clone_index(
                architecture_path=Path(args.clone_architecture)
            )
        written = write_atlas_html(
            args.output_html,
            template_path=args.template,
            tiles_js_path=args.tiles_js,
            data_js_path=args.data_js,
            clones=clones,
        )
    except WapAtlasHtmlError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    print(json.dumps({
        "output_html": str(Path(args.output_html)),
        "bytes": written,
    }, separators=(",", ":")))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
