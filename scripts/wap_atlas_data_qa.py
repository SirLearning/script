#!/usr/bin/env python3
"""Assemble an interim compact Atlas HTML from an existing all-trait payload.

This QA-only profile is used while the published LD layers and density TSVs
are still incomplete.  It reuses the already validated all-trait payload
(metadata, per-family point chunks and locus tables) and reads only the
published BC burden files under ``full/data`` to materialise the 84 lead
windows.  Raw 52/59 results and genotype data are not re-read.

The generated compact edition embeds those real burden windows and carries the
current UI template, tiles runtime and data runtime.  It keeps the inline JS as
a separate fresh artefact so QA can reassemble the same data with a later UI
template without repeating any data work.  This module never publishes to the
Atlas delivery tree; output is confined to an explicit fresh directory.

Public API:
    build_interim_compact(
        payload_js, full_data_dir, output_dir, provenance_report=None,
        template=None, tiles_js=None, runtime=None,
    ) -> summary dictionary

CLI:
    python scripts/wap_atlas_data_qa.py \\
        --payload-js existing.inline.js \\
        --full-data-dir .../atlas/full/data \\
        --provenance-report leads_report.json \\
        --output-dir .../63run_wap_atlas_data/full_qa
"""

from __future__ import annotations

import argparse
import base64
import binascii
import gzip
import json
import sys
from collections.abc import Mapping
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent
SRC_PYTHON = REPO_ROOT / "src" / "python"
if str(SRC_PYTHON) not in sys.path:
    sys.path.insert(0, str(SRC_PYTHON))

if __package__:
    from . import wap_atlas_data as atlas_data
    from . import wap_atlas_data_aux as atlas_aux
    from . import wap_atlas_data_html as atlas_html
    from . import wap_atlas_tiles as atlas_tiles
else:
    if str(SCRIPT_DIR) not in sys.path:
        sys.path.insert(0, str(SCRIPT_DIR))
    import wap_atlas_data as atlas_data
    import wap_atlas_data_aux as atlas_aux
    import wap_atlas_data_html as atlas_html
    import wap_atlas_tiles as atlas_tiles

PAYLOAD_FORMAT = "wap-atlas-data/2"
PAYLOAD_PREFIX = "window.__WAP_ATLAS_PAYLOAD__ = "
HTML_NAME = "WAP_Atlas.html"
INLINE_JS_NAME = "wap_atlas_data.inline.js"
META_NAME = "meta.json"
EXPECTED_FAMILIES = 84
EXPECTED_TRAITS = 21


class WapAtlasQaError(ValueError):
    """Raised for an unusable interim QA input or output target."""


def _fail(message: str) -> WapAtlasQaError:
    return WapAtlasQaError(message)


def _read_json(path: Path, label: str):
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise _fail(f"Cannot read {label} {path}: {exc}") from exc


def _read_source_payload(path: Path) -> tuple[dict, dict]:
    """Read window.__WAP_ATLAS_PAYLOAD__ from an existing inline data script."""
    try:
        text = path.read_text(encoding="utf-8")
    except OSError as exc:
        raise _fail(f"Cannot read source payload {path}: {exc}") from exc
    first, separator, _runtime = text.partition("\n")
    if not separator:
        raise _fail(f"Source payload has no newline after its payload line: {path}")
    first = first.removesuffix("\r")
    if not first.startswith(PAYLOAD_PREFIX) or not first.endswith(";"):
        raise _fail(
            f"Source payload must start with {PAYLOAD_PREFIX!r} on its first line: {path}"
        )
    try:
        payload = json.loads(first[len(PAYLOAD_PREFIX):-1])
    except json.JSONDecodeError as exc:
        raise _fail(f"Source payload JSON is invalid in {path}: {exc}") from exc
    if not isinstance(payload, Mapping):
        raise _fail(f"Source payload is not a JSON object: {path}")
    try:
        compressed = base64.b64decode(payload["meta"], validate=True)
        meta = json.loads(gzip.decompress(compressed).decode("utf-8"))
    except (KeyError, TypeError, ValueError, OSError, binascii.Error) as exc:
        raise _fail(f"Cannot decode source metadata in {path}: {exc}") from exc
    if not isinstance(meta, Mapping):
        raise _fail(f"Source metadata is not a JSON object: {path}")
    return dict(payload), meta


def _validate_source_payload(payload: Mapping, meta: Mapping) -> tuple[set[str], str]:
    if payload.get("format") != PAYLOAD_FORMAT:
        raise _fail(
            f"Source payload format must be {PAYLOAD_FORMAT!r}; "
            f"got {payload.get('format')!r}"
        )
    version = payload.get("version")
    if version not in {"lite", "full"} or meta.get("version") != version:
        raise _fail(
            "Source payload/metadata versions must agree and be lite or full; "
            f"got payload {version!r}, metadata {meta.get('version')!r}"
        )
    chunks = payload.get("chunks")
    loci = payload.get("loci")
    if not isinstance(chunks, Mapping) or not isinstance(loci, Mapping):
        raise _fail("Source payload has no chunks/loci mappings")
    if not isinstance(meta.get("traits"), list) or not isinstance(meta.get("families"), list):
        raise _fail("Source metadata has no trait/family lists")
    families = meta["families"]
    if len(meta["traits"]) != EXPECTED_TRAITS or len(families) != EXPECTED_FAMILIES:
        raise _fail(
            "QA compact profile needs all published traits: "
            f"expected {EXPECTED_TRAITS} traits/{EXPECTED_FAMILIES} families, "
            f"got {len(meta['traits'])} traits/{len(families)} families"
        )
    if meta.get("lite"):
        raise _fail(
            "Source payload already contains embedded lite windows; this QA "
            "profile is only for the LD-incomplete interim stage"
        )
    if "density" in meta and not isinstance(meta.get("density"), Mapping):
        raise _fail("Source metadata density is not a mapping")
    if not isinstance(meta.get("chroms"), list) or not isinstance(meta.get("genes"), Mapping):
        raise _fail("Source metadata has no chromosome/gene structures")

    keys = []
    used_masks = set()
    for family in families:
        if not isinstance(family, Mapping):
            raise _fail("Source family entry is not a mapping")
        trait = family.get("trait")
        mask = family.get("mask")
        method = family.get("method")
        if not all(isinstance(value, str) and value for value in (trait, mask, method)):
            raise _fail("Source family has an empty trait/mask/method")
        keys.append(f"{trait}|{mask}|{method}")
        used_masks.add(mask)
    if len(set(keys)) != len(keys):
        raise _fail("Source metadata has duplicate trait/mask/method families")
    if set(chunks) != set(keys):
        raise _fail("Source chunks do not match the 84 metadata families")
    if set(loci) != used_masks:
        raise _fail("Source locus tables do not match the family masks")
    if any(not isinstance(chunks[key], str) or not chunks[key] for key in keys):
        raise _fail("Source chunks contain an empty or non-string value")
    if any(not isinstance(loci[mask], str) or not loci[mask] for mask in used_masks):
        raise _fail("Source locus tables contain an empty or non-string value")
    return set(keys), version


def _validate_provenance_report(report: Mapping, meta: Mapping, version: str) -> dict:
    """Check the all-trait payload against our prior real-build report."""
    families = meta["families"]
    if report.get("version") != version:
        raise _fail(
            "Provenance report version does not match source payload: "
            f"{report.get('version')!r} versus {version!r}"
        )
    total_points = sum(int(family["count"]) for family in families)
    total_genes = sum(len(rows) for rows in meta["genes"].values())
    if report.get("familyCount") != len(families):
        raise _fail("Provenance report familyCount does not match source payload")
    if report.get("pointCount") != total_points:
        raise _fail("Provenance report pointCount does not match source metadata")
    if report.get("geneCount") != total_genes:
        raise _fail("Provenance report geneCount does not match source metadata")
    if report.get("rawLeadCount") != len(families):
        raise _fail("Provenance report rawLeadCount does not match source metadata")
    traits = report.get("traits")
    if isinstance(traits, int):
        traits_match = traits == len(meta["traits"])
    else:
        traits_match = (
            isinstance(traits, list) and list(traits) == list(meta["traits"])
        )
    if not traits_match:
        raise _fail("Provenance report traits do not match source metadata")
    raw_leads = report.get("rawLeads")
    if not isinstance(raw_leads, list) or len(raw_leads) != len(families):
        raise _fail("Provenance report rawLeads are missing or the wrong size")
    by_key: dict[str, Mapping] = {}
    for lead in raw_leads:
        if not isinstance(lead, Mapping):
            raise _fail("Provenance report has a non-object raw lead")
        key = f"{lead.get('trait')}|{lead.get('mask')}|{lead.get('method')}"
        if key in by_key:
            raise _fail(f"Provenance report repeats raw lead {key}")
        by_key[key] = lead
    if len(by_key) != len(families):
        raise _fail("Provenance report raw leads do not cover 84 unique families")
    for family in families:
        key = f"{family['trait']}|{family['mask']}|{family['method']}"
        lead = by_key.get(key)
        if lead is None:
            raise _fail(f"Provenance report is missing raw lead {key}")
        for family_key, report_key in (
            ("lead", "lead"),
            ("leadChrom", "leadChrom"),
            ("leadPosition", "leadPosition"),
            ("count", "count"),
        ):
            if family.get(family_key) != lead.get(report_key):
                raise _fail(
                    f"Provenance report {report_key} does not match source "
                    f"family {key}"
                )
    qc = report.get("anchorQc")
    if not isinstance(qc, Mapping):
        raise _fail("Provenance report has no anchorQc mapping")
    if qc.get("pointsChecked") != total_points:
        raise _fail("Provenance anchorQc.pointsChecked does not match source metadata")
    if qc.get("leadsChecked") != len(families):
        raise _fail("Provenance anchorQc.leadsChecked does not match source metadata")
    existing_qc = meta.get("qc")
    if existing_qc is not None and dict(existing_qc) != dict(qc):
        raise _fail("Source metadata QC differs from the provenance anchorQc")
    return dict(qc)


def _encode_metadata(meta: Mapping) -> str:
    try:
        raw = json.dumps(meta, ensure_ascii=False, separators=(",", ":")).encode("utf-8")
    except (TypeError, ValueError) as exc:
        raise _fail(f"Cannot encode source metadata: {exc}") from exc
    return base64.b64encode(gzip.compress(raw, compresslevel=9, mtime=0)).decode("ascii")


def _build_burden_metadata(
    meta: Mapping,
    full_data_dir: Path,
) -> tuple[dict, dict, dict, list[dict]]:
    """Attach actual BC lead windows; LD may still be absent."""
    regions = atlas_aux.lead_regions(meta)
    try:
        lite = atlas_tiles.build_lite(full_data_dir, regions)
    except (OSError, ValueError) as exc:
        raise _fail(
            f"Cannot build interim BC windows from {full_data_dir}: {exc}"
        ) from exc
    coverage = atlas_aux.validate_lite_coverage(
        lite,
        meta["families"],
        require_ld=False,
    )
    if coverage["burdenCoveredFamilies"] != len(meta["families"]):
        raise _fail(
            "Interim BC windows do not cover all 84 families: "
            f"{coverage['burdenCoveredFamilies']} covered"
        )
    updated = dict(meta)
    updated["version"] = "lite"
    updated["lite"] = lite
    updated["density"] = dict(meta.get("density") or {})
    return updated, lite, coverage, regions


def _count_windows(lite: Mapping) -> tuple[int, int]:
    ld_windows = 0
    burden_windows = 0
    for chromosome in lite.get("chromosomes", {}).values():
        ld_windows += len(chromosome.get("ld", []))
        for by_mask in chromosome.get("burden", {}).values():
            for windows in by_mask.values():
                burden_windows += len(windows)
    return ld_windows, burden_windows


def build_interim_compact(
    *,
    payload_js: str | Path,
    full_data_dir: str | Path,
    output_dir: str | Path,
    provenance_report: str | Path | None = None,
    template: str | Path | None = None,
    tiles_js: str | Path | None = None,
    runtime: str | Path | None = None,
) -> dict:
    """Write a fresh compact QA HTML, inline JS and metadata.

    The source payload is validated against the prior all-trait report when
    one is supplied.  Chunk and locus encodings are reused verbatim; only the
    metadata is recompressed after attaching the real BC windows.
    """
    output_root = Path(output_dir)
    if output_root.exists():
        raise _fail(f"Refusing to overwrite existing output directory: {output_root}")

    payload, meta = _read_source_payload(Path(payload_js))
    keys, version = _validate_source_payload(payload, meta)
    report_qc = None
    if provenance_report is not None:
        report = _read_json(Path(provenance_report), "provenance report")
        if not isinstance(report, Mapping):
            raise _fail("Provenance report is not a JSON object")
        report_qc = _validate_provenance_report(report, meta, version)

    updated_meta, lite, coverage, regions = _build_burden_metadata(
        meta,
        Path(full_data_dir),
    )
    if report_qc is not None:
        updated_meta["qc"] = report_qc

    template_path = Path(template) if template is not None else SCRIPT_DIR / "wap_atlas.html"
    tiles_path = Path(tiles_js) if tiles_js is not None else SCRIPT_DIR / "wap_atlas_tiles.js"
    runtime_path = Path(runtime) if runtime is not None else SCRIPT_DIR / "wap_atlas_data.js"
    try:
        template_html = template_path.read_text(encoding="utf-8")
        tiles_source = tiles_path.read_text(encoding="utf-8")
        runtime_source = runtime_path.read_text(encoding="utf-8")
    except OSError as exc:
        raise _fail(f"Cannot read UI/runtime source: {exc}") from exc

    new_payload = {
        "format": PAYLOAD_FORMAT,
        "version": "lite",
        "meta": _encode_metadata(updated_meta),
        "loci": payload["loci"],
        "chunks": payload["chunks"],
    }
    try:
        inline_js = atlas_data.render_inline_js(new_payload, runtime_source)
        html = atlas_html.render_atlas_html(template_html, tiles_source, inline_js)
    except (ValueError, OSError) as exc:
        raise _fail(f"Cannot render interim Atlas HTML: {exc}") from exc
    inline_js_path = output_root / INLINE_JS_NAME
    html_path = output_root / HTML_NAME
    meta_path = output_root / META_NAME

    # Compute every artifact before creating the fresh output directory.
    try:
        output_root.mkdir(parents=True, exist_ok=False)
        with html_path.open("x", encoding="utf-8", newline="") as handle:
            handle.write(html)
        with inline_js_path.open("x", encoding="utf-8", newline="") as handle:
            handle.write(inline_js)
        with meta_path.open("x", encoding="utf-8", newline="") as handle:
            json.dump(updated_meta, handle, ensure_ascii=False, separators=(",", ":"))
            handle.write("\n")
    except OSError as exc:
        raise _fail(f"Cannot write fresh QA output under {output_root}: {exc}") from exc

    ld_windows, burden_windows = _count_windows(lite)
    return {
        "outputDir": str(output_root),
        "outputHtml": str(html_path),
        "outputInlineJs": str(inline_js_path),
        "outputMeta": str(meta_path),
        "version": "lite",
        "familyCount": len(updated_meta["families"]),
        "traitCount": len(updated_meta["traits"]),
        "regionCount": len(regions),
        "ldWindowCount": ld_windows,
        "burdenWindowCount": burden_windows,
        "ldCoveredFamilies": coverage["ldCoveredFamilies"],
        "burdenCoveredFamilies": coverage["burdenCoveredFamilies"],
        "densityChromosomes": len(updated_meta["density"]),
        "qcAttached": report_qc is not None,
        "sourcePayloadReused": True,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--payload-js", required=True,
                        help="existing all-trait window.__WAP_ATLAS_PAYLOAD__ inline JS")
    parser.add_argument("--full-data-dir", required=True,
                        help="published full/data directory with actual BC files")
    parser.add_argument("--output-dir", required=True,
                        help="fresh output directory for compact QA artefacts")
    parser.add_argument("--provenance-report", default=None,
                        help="optional all-trait smoke/lead report to validate and attach QC")
    parser.add_argument("--template", default=None,
                        help="UI HTML template (default: scripts/wap_atlas.html)")
    parser.add_argument("--tiles-js", default=None,
                        help="tiles JS (default: scripts/wap_atlas_tiles.js)")
    parser.add_argument("--runtime", default=None,
                        help="data runtime JS (default: scripts/wap_atlas_data.js)")
    args = parser.parse_args(argv)
    try:
        summary = build_interim_compact(
            payload_js=args.payload_js,
            full_data_dir=args.full_data_dir,
            output_dir=args.output_dir,
            provenance_report=args.provenance_report,
            template=args.template,
            tiles_js=args.tiles_js,
            runtime=args.runtime,
        )
    except (WapAtlasQaError, OSError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(summary, separators=(",", ":")))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
