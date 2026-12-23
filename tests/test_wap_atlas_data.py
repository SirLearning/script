"""Tests for the WAP Association Atlas embedded-data builder and JS loader."""

from __future__ import annotations

import csv
import importlib.util
import json
import math
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import polars as pl
import pytest
from scipy import stats

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "scripts/wap_atlas_data.py"
RUNTIME = REPO / "scripts/wap_atlas_data.js"
LOADER_CHECK = REPO / "tests/test_wap_atlas_data_loader.cjs"
SPEC = importlib.util.spec_from_file_location("wap_atlas_data", SCRIPT)
DATA = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(DATA)

TRAIT_PH = "PH_M_cm_mean"
TRAIT_OTHER = "DTA_mean"
TRAITS = (TRAIT_PH, TRAIT_OTHER)
PANELS = ("A", "B", "D")
RAW_MASKS = ("plof_rare_wap", "protein_altering_rare_both")
MASK_ALIASES = {
    "plof_rare_wap": "plof",
    "protein_altering_rare_both": "protein",
}
N_SHARDS = 24
N_GENES_PER_PANEL = N_SHARDS
N_SAMPLES = 1981
CHI2_MEDIAN = float(stats.chi2.isf(0.5, 1))
TINY = 2.2250738585072014e-308
SCALE = DATA.VALUE_SCALE
MAX_QUANTIZED = DATA.MAX_QUANTIZED

REAL_BEFORE_GLOB = (
    "/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v1_1_exon/"
    "analysis_results/shards/*.results.tsv"
)
REAL_AFTER_GLOB = (
    "/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v1_1_exon/"
    "analysis_results/lmm_abd_production/*.lmm.results.tsv"
)
REAL_SUMMARY = (
    "/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v1_1_exon/"
    "analysis_results/abd.lmm.inflation.production/abd.lmm.inflation.summary.tsv"
)
REAL_GFF = (
    "/data/public_data/wheat/00_genome/reference/annotation/gene/v1.1/"
    "wheat_v1.1_Lulab.gff3"
)


def write_tsv(path: Path, header: list[str], rows: list[dict] | list[list]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        for row in rows:
            values = []
            for column in header:
                value = row.get(column) if isinstance(row, dict) else row[header.index(column)]
                if value is None:
                    values.append("NA")
                elif isinstance(value, float):
                    values.append(repr(value))
                else:
                    values.append(str(value))
            writer.writerow(values)


def read_summary_rows(path: Path) -> tuple[list[str], list[dict]]:
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", quotechar='"')
        return list(reader.fieldnames or []), list(reader)


def genomic_lambda(values: list[float]) -> float | None:
    if not values:
        return None
    clipped = np.clip(np.asarray(values, dtype=float), TINY, 1.0)
    return float(np.median(stats.chi2.isf(clipped, 1)) / CHI2_MEDIAN)


def status_pair(gene_index: int, raw_mask: str) -> tuple[str, str]:
    if gene_index == 0 and raw_mask == "plof_rare_wap":
        return "no_polymorphic_variants", "no_polymorphic_variants"
    if gene_index == 1 and raw_mask == "protein_altering_rare_both":
        return "ok", "skat_nonconverged"
    if gene_index == 2 and raw_mask == "plof_rare_wap":
        return "skat_liu_fallback", "skat_liu_fallback"
    if gene_index == 3 and raw_mask == "protein_altering_rare_both":
        return "skat_warning", "skat_warning"
    return "ok", "ok"


def make_pairs(panel_index: int, gene_index: int, trait: str, raw_mask: str) -> dict:
    before_status, after_status = status_pair(gene_index, raw_mask)
    if before_status == "no_polymorphic_variants":
        return {
            "status_before": before_status,
            "status_after": after_status,
            "burden_p_before": None,
            "burden_p_after": None,
            "skat_p_before": None,
            "skat_p_after": None,
        }
    if trait == TRAIT_PH and panel_index == 0 and gene_index == 10 and raw_mask == "protein_altering_rare_both":
        return {
            "status_before": before_status,
            "status_after": after_status,
            "burden_p_before": 1e-200,
            "burden_p_after": 0.0,
            "skat_p_before": 1e-200,
            "skat_p_after": 0.0,
        }
    trait_index = TRAITS.index(trait)
    mask_index = RAW_MASKS.index(raw_mask)
    rng = np.random.default_rng(
        700000 + panel_index * 100000 + gene_index * 1000 + trait_index * 10 + mask_index
    )
    return {
        "status_before": before_status,
        "status_after": after_status,
        "burden_p_before": float(rng.uniform(0.0004, 0.999)),
        "burden_p_after": float(rng.uniform(0.0004, 0.999)),
        "skat_p_before": float(rng.uniform(0.0004, 0.999)),
        "skat_p_after": float(rng.uniform(0.0004, 0.999)),
    }


def gene_layout() -> list[dict]:
    layouts: list[dict] = []
    for panel_index, panel in enumerate(PANELS):
        for gene_index in range(N_GENES_PER_PANEL):
            segment = [1, 2][0] if gene_index < 12 else [1, 2][1]
            segment = segment + panel_index * 2
            local_start = 100_000 + (gene_index % 12) * 20_000
            local_end = local_start + 8_000
            chrom, start = DATA.plink_segment_to_ref_position(segment, local_start)
            end_chrom, end = DATA.plink_segment_to_ref_position(segment, local_end)
            if end_chrom != chrom:
                raise AssertionError("fixture segment maps across chromosomes")
            expected_chrom = f"chr1{panel}"
            if f"chr{chrom}" != expected_chrom:
                raise AssertionError("fixture segment maps to the wrong chromosome")
            gene = f"TraesCS1{panel}02G{(panel_index * N_GENES_PER_PANEL + gene_index + 1):07d}"
            layouts.append({
                "panel": panel,
                "panel_index": panel_index,
                "gene_index": gene_index,
                "gene": gene,
                "chrom": expected_chrom,
                "segment": segment,
                "local_start": local_start,
                "local_end": local_end,
                "start": start,
                "end": end,
                "position": start + 1000,
                "strand": "+" if gene_index % 2 == 0 else "-",
            })
    return layouts


def build_fixture(root: Path) -> dict:
    root.mkdir(parents=True, exist_ok=True)
    genes = gene_layout()
    gff = root / "genes.gff3"
    with gff.open("w", encoding="utf-8") as handle:
        handle.write("##gff-version 3\n")
        for gene in genes:
            handle.write(
                "\t".join([
                    str(gene["segment"]), "IWGSC_v1.1_201706", "gene",
                    str(gene["local_start"]), str(gene["local_end"]), "33",
                    gene["strand"], ".",
                    f"ID={gene['gene']};previous_id=x;Name={gene['gene']}",
                ]) + "\n"
            )

    records: list[dict] = []
    for gene in genes:
        for trait in TRAITS:
            for raw_mask in RAW_MASKS:
                pair = make_pairs(gene["panel_index"], gene["gene_index"], trait, raw_mask)
                records.append({
                    **pair,
                    "trait": trait,
                    "raw_mask": raw_mask,
                    "mask": MASK_ALIASES[raw_mask],
                    "gene": gene["gene"],
                    "chrom": gene["chrom"],
                    "position": gene["position"],
                    "panel": gene["panel"],
                    "gene_index": gene["gene_index"],
                    "n_variants_input": 3 + (gene["gene_index"] % 4),
                    "n_variants_tested": 1 + (gene["gene_index"] % 3),
                    "n_missing": 100 + gene["gene_index"],
                    "n_carriers": 2 + (gene["gene_index"] % 9),
                })

    baseline_header = [
        "gene", "chrom", "position", "mask", "trait", "n_samples",
        "n_variants_input", "n_variants_tested", "n_missing", "n_carriers",
        "burden_p", "skat_p", "status",
    ]
    for side, suffix in (("before", "results.tsv"), ("after", "lmm.results.tsv")):
        for panel in PANELS:
            for shard in range(N_SHARDS):
                rows = []
                for record in records:
                    if record["panel"] != panel or record["gene_index"] != shard:
                        continue
                    rows.append({
                        "gene": record["gene"],
                        "chrom": record["chrom"],
                        "position": record["position"],
                        "mask": record["raw_mask"],
                        "trait": record["trait"],
                        "n_samples": N_SAMPLES,
                        "n_variants_input": record["n_variants_input"],
                        "n_variants_tested": record["n_variants_tested"],
                        "n_missing": record["n_missing"],
                        "n_carriers": record["n_carriers"],
                        "burden_p": record[f"burden_p_{side}"],
                        "skat_p": record[f"skat_p_{side}"],
                        "status": record[f"status_{side}"],
                    })
                path = root / ("shards" if side == "before" else "lmm") / (
                    f"{panel}.shard{shard}.{suffix}"
                )
                write_tsv(path, baseline_header, rows)

    summary_header = [
        "trait", "mask", "method", "n_samples", "n_paired",
        "lambda_before", "lambda_after", "hits_before", "hits_after", "threshold",
    ]
    summary_rows: list[dict] = []
    for trait in TRAITS:
        for raw_mask in RAW_MASKS:
            for method in ("burden", "skat"):
                p_before: list[float] = []
                p_after: list[float] = []
                for record in records:
                    if record["trait"] != trait or record["raw_mask"] != raw_mask:
                        continue
                    if method == "burden":
                        before = record["burden_p_before"]
                        after = record["burden_p_after"]
                    else:
                        before = record["skat_p_before"]
                        after = record["skat_p_after"]
                        if record["status_before"] not in DATA.SKAT_PAIRED_STATUS:
                            continue
                        if record["status_after"] not in DATA.SKAT_PAIRED_STATUS:
                            continue
                    if before is None or after is None:
                        continue
                    p_before.append(before)
                    p_after.append(after)
                n = len(p_before)
                if n:
                    threshold = 0.05 / n
                    lam_before = round(genomic_lambda(p_before), 8)
                    lam_after = round(genomic_lambda(p_after), 8)
                    hits_before = int(sum(value < threshold for value in p_before))
                    hits_after = int(sum(value < threshold for value in p_after))
                else:
                    threshold = lam_before = lam_after = None
                    hits_before = hits_after = 0
                summary_rows.append({
                    "trait": trait,
                    "mask": raw_mask,
                    "method": method,
                    "n_samples": N_SAMPLES,
                    "n_paired": n,
                    "lambda_before": lam_before,
                    "lambda_after": lam_after,
                    "hits_before": hits_before,
                    "hits_after": hits_after,
                    "threshold": threshold,
                })
    summary = root / "summary.tsv"
    write_tsv(summary, summary_header, summary_rows)

    return {
        "root": root,
        "gff": gff,
        "summary": summary,
        "before_glob": str(root / "shards/*.results.tsv"),
        "after_glob": str(root / "lmm/*.lmm.results.tsv"),
        "genes": genes,
        "records": records,
        "summary_rows": summary_rows,
    }


def copy_fixture_with_gene_position(
    synthetic: dict,
    destination: Path,
    gene: str,
    position: int,
) -> dict:
    """Copy the synthetic source and set one gene's raw anchor on both sides."""
    root = destination / "patched"
    shutil.copytree(synthetic["root"], root)
    changed = 0
    for folder in ("shards", "lmm"):
        for path in sorted((root / folder).glob("*.tsv")):
            with path.open(encoding="utf-8", newline="") as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                fieldnames = list(reader.fieldnames or [])
                rows = list(reader)
            touched = False
            for row in rows:
                if row["gene"] == gene:
                    row["position"] = str(position)
                    touched = True
            if touched:
                write_tsv(path, fieldnames, rows)
                changed += 1
    if changed == 0:
        raise AssertionError(f"synthetic gene {gene} was not present in shard files")
    return {
        "root": root,
        "gff": root / "genes.gff3",
        "summary": root / "summary.tsv",
        "before_glob": str(root / "shards/*.results.tsv"),
        "after_glob": str(root / "lmm/*.lmm.results.tsv"),
    }


def expected_points(
    records: list[dict],
    trait: str,
    mask: str,
    method: str,
) -> list[dict]:
    points: list[dict] = []
    raw_mask = next(key for key, value in MASK_ALIASES.items() if value == mask)
    for record in records:
        if record["trait"] != trait or record["raw_mask"] != raw_mask:
            continue
        if method == "burden":
            before = record["burden_p_before"]
            after = record["burden_p_after"]
        else:
            if record["status_before"] not in DATA.SKAT_PAIRED_STATUS:
                continue
            if record["status_after"] not in DATA.SKAT_PAIRED_STATUS:
                continue
            before = record["skat_p_before"]
            after = record["skat_p_after"]
        if before is None or after is None:
            continue
        points.append({
            "gene": record["gene"],
            "chrom": record["chrom"],
            "position": record["position"],
            "p_before": before,
            "p_after": after,
        })
    chrom_order = {chrom: index for index, chrom in enumerate(DATA.CHROMS)}
    points.sort(key=lambda point: (chrom_order[point["chrom"]], point["position"], point["gene"]))
    return points


def display_value(value: float) -> float:
    p = max(value, TINY)
    logged = -math.log10(p)
    quantized = int(round(logged * SCALE))
    if quantized > MAX_QUANTIZED:
        return logged
    return quantized / SCALE


def run_loader(inline_js: Path, *extra: str) -> subprocess.CompletedProcess:
    node = shutil.which("node")
    if node is None:
        pytest.skip("node is unavailable")
    return subprocess.run(
        [node, str(LOADER_CHECK), str(inline_js), *extra],
        cwd=str(REPO),
        text=True,
        capture_output=True,
        check=False,
    )


def loaded_result(inline_js: Path, *extra: str) -> dict:
    result = run_loader(inline_js, *extra)
    assert result.returncode == 0, result.stderr
    return json.loads(result.stdout)


@pytest.fixture(scope="session")
def synthetic(tmp_path_factory):
    return build_fixture(tmp_path_factory.mktemp("wap_atlas_data_fixture"))


def test_build_metadata_and_pilot_family_selection(synthetic):
    meta, chunks, loci = DATA.build_atlas_data(
        before_results_glob=synthetic["before_glob"],
        after_results_glob=synthetic["after_glob"],
        summary=synthetic["summary"],
        gff=synthetic["gff"],
        traits=[TRAIT_PH],
        version="lite",
        density={},
        lite={},
    )
    assert meta["version"] == "lite"
    assert meta["traits"] == [TRAIT_PH]
    assert len(meta["chroms"]) == 21
    assert all(chrom["chrom"].startswith("chr") for chrom in meta["chroms"])
    assert meta["density"] == {}
    assert meta["lite"] == {}
    assert meta["qc"]["pointsChecked"] == sum(family["count"] for family in meta["families"])
    assert meta["qc"]["leadsChecked"] == 4
    assert meta["qc"]["pointsOutsideRefChromosome"] == 0
    assert meta["qc"]["leadsOutsideRefChromosome"] == 0
    assert meta["qc"]["pointsOutsideGffSpan"] == 0
    assert meta["qc"]["leadsOutsideGffSpan"] == 0
    assert meta["qc"]["familiesWithPointsOutsideGffSpan"] == 0
    assert meta["qc"]["outsideGffSpanExamples"] == []
    assert "retained" in meta["qc"]["note"]
    gene_count = sum(len(rows) for rows in meta["genes"].values())
    assert set(loci) == {"plof", "protein"}
    assert all(len(table) == gene_count * 4 for table in loci.values())
    assert len(meta["families"]) == 4
    for family in meta["families"]:
        expected = expected_points(
            synthetic["records"], family["trait"], family["mask"], family["method"]
        )
        assert family["count"] == len(expected)
        assert family["n"] == N_SAMPLES
        assert family["lead"] in {point["gene"] for point in expected}
        assert family["leadChrom"] in {point["chrom"] for point in expected}
        expected_lead = min(
            expected,
            key=lambda point: (point["p_after"], point["p_before"], point["gene"]),
        )
        assert family["lead"] == expected_lead["gene"]
        assert family["leadPosition"] == expected_lead["position"]
        assert set(chunks[f"{family['trait']}|{family['mask']}|{family['method']}"]) != set()


def test_build_all_families_has_shared_gene_dictionary(synthetic):
    meta, chunks, loci = DATA.build_atlas_data(
        before_results_glob=synthetic["before_glob"],
        after_results_glob=synthetic["after_glob"],
        summary=synthetic["summary"],
        gff=synthetic["gff"],
        version="full",
    )
    assert meta["traits"] == list(TRAITS)
    assert len(meta["families"]) == 8
    assert len(chunks) == 8
    gene_ids = [row[0] for rows in meta["genes"].values() for row in rows]
    assert len(gene_ids) == len(set(gene_ids))
    assert set(gene_ids) == {gene["gene"] for gene in synthetic["genes"]}
    for family in meta["families"]:
        expected = expected_points(
            synthetic["records"], family["trait"], family["mask"], family["method"]
        )
        assert family["lead"] == min(
            expected,
            key=lambda point: (point["p_after"], point["p_before"], point["gene"]),
        )["gene"]


def test_build_rejects_summary_stat_mismatch(synthetic, tmp_path):
    _, rows = read_summary_rows(synthetic["summary"])
    rows = [dict(row) for row in rows]
    changed = False
    for row in rows:
        if row["trait"] == TRAIT_PH and row["mask"] == "plof_rare_wap" and row["method"] == "burden":
            row["lambda_before"] = repr(float(row["lambda_before"]) + 0.25)
            changed = True
            break
    assert changed
    summary = tmp_path / "summary_mismatch.tsv"
    write_tsv(summary, list(rows[0]), rows)
    with pytest.raises(DATA.WapAtlasDataError, match="lambda_before"):
        DATA.build_atlas_data(
            before_results_glob=synthetic["before_glob"],
            after_results_glob=synthetic["after_glob"],
            summary=summary,
            gff=synthetic["gff"],
            traits=[TRAIT_PH],
        )


def test_build_rejects_gene_missing_from_gff(synthetic, tmp_path):
    missing_gene = next(
        point["gene"]
        for point in expected_points(
            synthetic["records"], TRAIT_PH, "protein", "burden"
        )
    )
    gff = tmp_path / "missing.gff3"
    with synthetic["gff"].open(encoding="utf-8") as source, gff.open("w", encoding="utf-8") as sink:
        for line in source:
            if f"ID={missing_gene};" in line:
                continue
            sink.write(line)
    with pytest.raises(DATA.WapAtlasDataError, match="absent from canonical GFF"):
        DATA.build_atlas_data(
            before_results_glob=synthetic["before_glob"],
            after_results_glob=synthetic["after_glob"],
            summary=synthetic["summary"],
            gff=gff,
            traits=[TRAIT_PH],
        )


def test_build_rejects_point_past_true_reference_chromosome_length(synthetic, tmp_path):
    gene = synthetic["genes"][10]
    too_far = DATA.get_ref_chromosome_length(gene["chrom"]) + 1
    patched = copy_fixture_with_gene_position(
        synthetic, tmp_path, gene["gene"], too_far
    )
    with pytest.raises(
        DATA.WapAtlasDataError,
        match="outside reference chromosome length",
    ):
        DATA.build_atlas_data(
            before_results_glob=patched["before_glob"],
            after_results_glob=patched["after_glob"],
            summary=patched["summary"],
            gff=patched["gff"],
            traits=[TRAIT_PH],
        )


def test_build_documents_and_retains_anchor_outside_gff_span(synthetic, tmp_path):
    gene = synthetic["genes"][10]
    anchor = gene["start"] - 1
    assert anchor > 0
    patched = copy_fixture_with_gene_position(
        synthetic, tmp_path, gene["gene"], anchor
    )
    meta, chunks, loci = DATA.build_atlas_data(
        before_results_glob=patched["before_glob"],
        after_results_glob=patched["after_glob"],
        summary=patched["summary"],
        gff=patched["gff"],
        traits=[TRAIT_PH],
    )
    qc = meta["qc"]
    assert qc["pointsOutsideRefChromosome"] == 0
    assert qc["leadsOutsideRefChromosome"] == 0
    assert qc["pointsOutsideGffSpan"] == 4
    assert qc["leadsOutsideGffSpan"] == 2
    assert qc["familiesWithPointsOutsideGffSpan"] == 4
    assert qc["pointsChecked"] == sum(family["count"] for family in meta["families"])
    assert qc["leadsChecked"] == 4
    example = qc["outsideGffSpanExamples"][0]
    assert example["gene"] == gene["gene"]
    assert example["chrom"] == gene["chrom"]
    assert example["position"] == anchor
    assert example["side"] == "belowStart"
    assert example["distance"] == 1

    payload = DATA.encode_atlas_payload(meta, chunks, loci)
    inline_js = tmp_path / "outside_span.inline.js"
    inline_js.write_text(
        DATA.render_inline_js(payload, RUNTIME.read_text(encoding="utf-8")),
        encoding="utf-8",
    )
    loaded = loaded_result(inline_js, "--dump-points")
    assert loaded["pointCount"] == sum(family["count"] for family in meta["families"])
    for family in loaded["families"]:
        index = family["genes"].index(gene["gene"])
        assert family["positions"][index] == anchor


def test_inline_loader_round_trip(synthetic, tmp_path):
    meta, chunks, loci = DATA.build_atlas_data(
        before_results_glob=synthetic["before_glob"],
        after_results_glob=synthetic["after_glob"],
        summary=synthetic["summary"],
        gff=synthetic["gff"],
        version="lite",
    )
    payload = DATA.encode_atlas_payload(meta, chunks, loci)
    runtime = RUNTIME.read_text(encoding="utf-8")
    inline_js = tmp_path / "wap_atlas_data.inline.js"
    inline_js.write_text(DATA.render_inline_js(payload, runtime), encoding="utf-8")
    output = loaded_result(inline_js, "--dump-points")
    assert output["version"] == "lite"
    assert output["traits"] == list(TRAITS)
    assert output["chromCount"] == 21
    assert output["familyCount"] == 8
    assert output["geneCount"] == len(synthetic["genes"])
    assert output["pointCount"] == sum(
        family["count"] for family in meta["families"]
    )
    by_key = {
        (family["trait"], family["mask"], family["method"]): family
        for family in output["families"]
    }
    for family in meta["families"]:
        key = (family["trait"], family["mask"], family["method"])
        loaded = by_key[key]
        expected = expected_points(
            synthetic["records"], family["trait"], family["mask"], family["method"]
        )
        assert loaded["count"] == len(expected)
        assert loaded["genes"] == [point["gene"] for point in expected]
        assert loaded["chroms"] == [point["chrom"] for point in expected]
        assert loaded["positions"] == [point["position"] for point in expected]
        assert loaded["lead"] == family["lead"]
        for actual, point in zip(loaded["before"], expected):
            assert math.isclose(
                actual,
                display_value(point["p_before"]),
                rel_tol=1e-12,
                abs_tol=1e-12,
            )
        for actual, point in zip(loaded["after"], expected):
            assert math.isclose(
                actual,
                display_value(point["p_after"]),
                rel_tol=1e-12,
                abs_tol=1e-12,
            )


def test_loader_loads_metadata_without_decoding_series(synthetic, tmp_path):
    meta, chunks, loci = DATA.build_atlas_data(
        before_results_glob=synthetic["before_glob"],
        after_results_glob=synthetic["after_glob"],
        summary=synthetic["summary"],
        gff=synthetic["gff"],
        traits=[TRAIT_PH],
        version="lite",
    )
    payload = DATA.encode_atlas_payload(meta, chunks, loci)
    payload["chunks"] = {key: "*** not base64 ***" for key in payload["chunks"]}
    inline_js = tmp_path / "lazy.inline.js"
    inline_js.write_text(
        DATA.render_inline_js(payload, RUNTIME.read_text(encoding="utf-8")),
        encoding="utf-8",
    )
    loaded = loaded_result(inline_js, "--load-only")
    assert loaded["loadOnly"] is True
    assert loaded["version"] == "lite"
    assert loaded["familyCount"] == 4
    failed = run_loader(inline_js)
    assert failed.returncode != 0
    assert "base64 decode failed" in failed.stderr


def test_cli_writes_new_file_and_refuses_overwrite(synthetic, tmp_path):
    target = tmp_path / "wap_atlas_data.inline.js"
    command = [
        sys.executable,
        str(SCRIPT),
        "--before-results-glob", synthetic["before_glob"],
        "--after-results-glob", synthetic["after_glob"],
        "--summary", str(synthetic["summary"]),
        "--gff", str(synthetic["gff"]),
        "--traits", TRAIT_PH,
        "--version", "lite",
        "--output-js", str(target),
    ]
    first = subprocess.run(command, cwd=str(REPO), text=True, capture_output=True, check=False)
    assert first.returncode == 0, first.stderr
    report = json.loads(first.stdout)
    assert report["output_js"] == str(target)
    assert report["families"] == 4
    assert report["traits"] == [TRAIT_PH]
    assert report["anchor_checks"]["leadsChecked"] == 4
    assert report["anchor_checks"]["pointsOutsideGffSpan"] == 0
    assert target.exists()
    text = target.read_text(encoding="utf-8")
    assert "window.WapData" in text
    assert "window.__WAP_ATLAS_PAYLOAD__" in text

    second = subprocess.run(command, cwd=str(REPO), text=True, capture_output=True, check=False)
    assert second.returncode != 0
    assert "Refusing to overwrite" in second.stderr
    assert target.read_text(encoding="utf-8") == text


@pytest.mark.skipif(
    os.environ.get("WAP_ATLAS_REAL_PH_SMOKE") != "1",
    reason="set WAP_ATLAS_REAL_PH_SMOKE=1 for the published 52/59 PH pilot smoke",
)
def test_real_ph_pilot_smoke(tmp_path):
    meta, chunks, loci = DATA.build_atlas_data(
        before_results_glob=REAL_BEFORE_GLOB,
        after_results_glob=REAL_AFTER_GLOB,
        summary=REAL_SUMMARY,
        gff=REAL_GFF,
        traits=[TRAIT_PH],
        version="lite",
    )
    assert meta["traits"] == [TRAIT_PH]
    assert len(meta["families"]) == 4
    payload = DATA.encode_atlas_payload(meta, chunks, loci)
    inline_js = tmp_path / "real_ph.inline.js"
    inline_js.write_text(
        DATA.render_inline_js(payload, RUNTIME.read_text(encoding="utf-8")),
        encoding="utf-8",
    )
    output = loaded_result(inline_js)
    assert output["version"] == "lite"
    assert output["familyCount"] == 4
    assert output["traits"] == [TRAIT_PH]
    assert output["pointCount"] == sum(family["count"] for family in meta["families"])
    print(
        json.dumps({
            "inline_js_bytes": inline_js.stat().st_size,
            "points": output["pointCount"],
            "genes": output["geneCount"],
        })
    )


@pytest.mark.skipif(
    os.environ.get("WAP_ATLAS_REAL_ALL_SMOKE") != "1",
    reason="set WAP_ATLAS_REAL_ALL_SMOKE=1 for the published 52/59/60 84-family smoke",
)
def test_real_all_families_smoke_including_raw_leads(tmp_path):
    meta, chunks, loci = DATA.build_atlas_data(
        before_results_glob=REAL_BEFORE_GLOB,
        after_results_glob=REAL_AFTER_GLOB,
        summary=REAL_SUMMARY,
        gff=REAL_GFF,
        version="full",
    )
    assert meta["version"] == "full"
    assert len(meta["traits"]) == 21
    assert len(meta["families"]) == 84
    point_count = sum(family["count"] for family in meta["families"])
    gene_count = sum(len(rows) for rows in meta["genes"].values())
    assert point_count == 5916182
    assert gene_count == 83184
    assert meta["qc"]["pointsChecked"] == point_count
    assert meta["qc"]["leadsChecked"] == 84
    assert meta["qc"]["pointsOutsideRefChromosome"] == 0
    assert meta["qc"]["leadsOutsideRefChromosome"] == 0
    assert meta["qc"]["pointsOutsideGffSpan"] == 0
    assert meta["qc"]["leadsOutsideGffSpan"] == 0
    assert meta["qc"]["familiesWithPointsOutsideGffSpan"] == 0

    raw_frames = DATA._build_points(
        REAL_BEFORE_GLOB, REAL_AFTER_GLOB, meta["traits"]
    )
    raw_leads: dict[tuple[str, str, str], dict] = {}
    for method in DATA.METHOD_ORDER:
        frame = raw_frames[method]
        leaders = (
            frame.sort(["p_after", "p_before", "gene"])
            .unique(subset=["trait", "mask"], keep="first", maintain_order=True)
        )
        for row in leaders.iter_rows(named=True):
            raw_leads[(row["trait"], DATA.MASK_ALIASES[row["mask"]], method)] = row
    assert len(raw_leads) == 84
    lead_rows = []
    for family in meta["families"]:
        key = (family["trait"], family["mask"], family["method"])
        raw = raw_leads[key]
        assert family["lead"] == raw["gene"], key
        assert family["leadChrom"] == raw["chrom"], key
        assert family["leadPosition"] == raw["position"], key
        lead_rows.append({
            "trait": family["trait"],
            "mask": family["mask"],
            "method": family["method"],
            "count": family["count"],
            "lead": family["lead"],
            "leadChrom": family["leadChrom"],
            "leadPosition": family["leadPosition"],
            "rawPBefore": raw["p_before"],
            "rawPAfter": raw["p_after"],
        })

    payload = DATA.encode_atlas_payload(meta, chunks, loci)
    inline_js = tmp_path / "real_all.inline.js"
    inline_js.write_text(
        DATA.render_inline_js(payload, RUNTIME.read_text(encoding="utf-8")),
        encoding="utf-8",
    )
    output = loaded_result(inline_js)
    assert output["version"] == "full"
    assert output["traits"] == meta["traits"]
    assert output["familyCount"] == 84
    assert output["pointCount"] == point_count
    assert output["geneCount"] == gene_count
    loaded_by_key = {
        (family["trait"], family["mask"], family["method"]): family
        for family in output["families"]
    }
    for family in meta["families"]:
        key = (family["trait"], family["mask"], family["method"])
        loaded = loaded_by_key[key]
        assert loaded["count"] == family["count"]
        assert loaded["lead"] == family["lead"]
        assert loaded["leadChrom"] == family["leadChrom"]
        assert loaded["leadPosition"] == family["leadPosition"]

    report = {
        "version": meta["version"],
        "traits": meta["traits"],
        "familyCount": len(meta["families"]),
        "pointCount": point_count,
        "geneCount": gene_count,
        "inlineJsBytes": inline_js.stat().st_size,
        "anchorQc": meta["qc"],
        "rawLeadCount": len(lead_rows),
        "rawLeads": lead_rows,
    }
    report_path = os.environ.get("WAP_ATLAS_REAL_ALL_REPORT")
    if report_path:
        path = Path(report_path)
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("x", encoding="utf-8") as handle:
            json.dump(report, handle, ensure_ascii=False, indent=2)
            handle.write("\n")
    print(json.dumps({
        "inline_js_bytes": inline_js.stat().st_size,
        "families": len(meta["families"]),
        "points": point_count,
        "genes": gene_count,
        "raw_leads": len(lead_rows),
    }))
