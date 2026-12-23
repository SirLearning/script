"""Tests for the v1_1_exon kinship-LMM inflation comparison report."""

from __future__ import annotations

import csv
import hashlib
import importlib.util
import json
import math
import os
import shutil
import subprocess
from pathlib import Path

import numpy as np
import polars as pl
import pytest
from scipy import stats

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "scripts/v1_1_exon_lmm_inflation_report.py"
BROWSER_CHECK = REPO / "tests/check_v1_1_exon_lmm_inflation_report.cjs"
SPEC = importlib.util.spec_from_file_location("v1_1_exon_lmm_inflation_report", SCRIPT)
REPORT = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(REPORT)

TRAITS = list(REPORT.TRAITS)
MASKS = list(REPORT.MASKS)
PANELS = list(REPORT.PANELS)
CHI2_MEDIAN = float(stats.chi2.isf(0.5, 1))
TINY = 2.2250738585072014e-308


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
                elif isinstance(value, bool):
                    values.append("TRUE" if value else "FALSE")
                elif isinstance(value, float):
                    values.append(repr(value))
                else:
                    values.append(str(value))
            writer.writerow(values)


def read_tsv(path: Path) -> tuple[list[str], list[dict]]:
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", quotechar='"')
        return list(reader.fieldnames or []), list(reader)


def fake_p_before(rng: np.random.Generator) -> float:
    if rng.random() < 0.12:
        return float(10 ** (-rng.uniform(1.5, 4.5)))
    return float(rng.uniform(1e-4, 0.999))


def make_rows() -> dict[str, list[dict]]:
    before: list[dict] = []
    after: list[dict] = []
    for ti, trait in enumerate(TRAITS):
        for mi, mask in enumerate(MASKS):
            for pi, panel in enumerate(PANELS):
                for ci in range(1, 8):
                    gene = f"TraesCS{ci}{panel}02G{ti:03d}{mi}"
                    chrom = f"chr{ci}{panel}"
                    rng = np.random.default_rng(100000 + ti * 1000 + mi * 100 + pi * 10 + ci)
                    if ci == 7 and mi == 0 and ti % 4 == 0:
                        status = "no_polymorphic_variants"
                        skat_method = None
                        p_before = p_after = None
                        n_variants_tested = 0
                        converged = None
                    else:
                        p_before = fake_p_before(rng)
                        p_after = float(min(1.0, p_before ** 1.25))
                        if ci == 6 and ti % 3 == 0:
                            status = "skat_liu_fallback"
                            skat_method = "liu_mod_fallback"
                            converged = False
                        else:
                            status = "ok"
                            skat_method = "single_variant_liu" if (ci % 4 == 0 and mi == 1) else "davies"
                            converged = True
                        n_variants_tested = 1 + ((ti + ci) % 3)
                    n_variants_input = 4 + ((ti + ci) % 4)
                    common = {
                        "gene": gene, "chrom": chrom, "position": 1000 * ci + ti,
                        "mask": mask, "trait": trait, "n_samples": 100 + ti,
                        "n_variants_input": n_variants_input,
                        "n_variants_tested": n_variants_tested,
                        "n_missing": ci,
                        "n_carriers": 2 + ci,
                        "burden_beta": float(rng.normal(0, 0.4)),
                        "skat_method": skat_method,
                        "status": status,
                    }
                    before.append({
                        **common,
                        "burden_p": p_before,
                        "burden_zero_p": None if p_before is None else float(min(1.0, p_before * 1.07)),
                        "skat_p": p_before,
                        "skat_converged": converged,
                    })
                    after.append({
                        **common,
                        "burden_p": p_after,
                        "skat_p": p_after,
                    })
    return {"before": before, "after": after}


def summary_rows(rows: list[dict], methods: tuple[str, ...]) -> list[dict]:
    grouped: dict[tuple[str, str], list[dict]] = {}
    for row in rows:
        grouped.setdefault((row["trait"], row["mask"]), []).append(row)
    out: list[dict] = []
    for (trait, mask), group in sorted(grouped.items()):
        for method in methods:
            selected: list[float] = []
            n_values: list[int] = []
            for row in group:
                if method == "burden":
                    p = row.get("burden_p")
                elif method == "burden_zero_sensitivity":
                    p = row.get("burden_zero_p")
                elif method == "skat_strict":
                    if row["status"] != "ok":
                        continue
                    if "skat_converged" in row and row["skat_converged"] is not None and not row["skat_converged"]:
                        continue
                    p = row.get("skat_p")
                elif method == "skat_with_fallback":
                    if row["status"] not in {"ok", "skat_liu_fallback"}:
                        continue
                    p = row.get("skat_p")
                else:
                    raise AssertionError(method)
                if p is not None and math.isfinite(p) and 0 <= p <= 1:
                    selected.append(float(p))
                    n_values.append(int(row["n_samples"]))
            n = len(selected)
            if n:
                pvals = np.asarray(selected)
                nominal = int((pvals < 0.05).sum())
                threshold = 0.05 / n
                bonferroni = int((pvals < threshold).sum())
                lam = float(np.median(stats.chi2.isf(np.clip(pvals, TINY, 1), 1)) / CHI2_MEDIAN)
                n_min, n_max = min(n_values), max(n_values)
            else:
                nominal = bonferroni = 0
                threshold = lam = n_min = n_max = None
            out.append({
                "trait": trait, "mask": mask, "method": method,
                "expected": len(group), "finite_tests": n, "nominal": nominal,
                "bonferroni_threshold": threshold, "bonferroni": bonferroni,
                "lambda": lam, "n_samples_min": n_min, "n_samples_max": n_max,
            })
    return out


def hash_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_hash_sources(root: Path) -> dict[str, str]:
    directory = root / "hash_sources"
    directory.mkdir(parents=True, exist_ok=True)
    names = {
        "k_sha256": "kinship.tsv",
        "fam_sha256": "A.analysis.fam",
        "phenotype_sha256": "wap_v2.pheno.tsv",
        "pca_sha256": "A.wap.pca.eigenvec",
    }
    sources = {}
    for field, name in names.items():
        path = directory / name
        path.write_text(f"fixture source for {field}\n", encoding="utf-8")
        sources[field] = str(path)
    return sources


def null_rows(hashes: dict[str, str]) -> list[dict]:
    rows = []
    for index, trait in enumerate(TRAITS):
        va = round(0.18 + 0.002 * index, 6)
        ve = round(0.31 + 0.003 * index, 6)
        rows.append({
            "trait": trait, "n_samples": 100 + index,
            "h2": round(va / (va + ve), 6), "n_pcs": 10,
            "va": va, "ve": ve, "converged": True, "boundary": False,
            "null_method": "GenomicKinshipNull",
            **hashes,
        })
    return rows


def write_fixture(tmp_path: Path, with_after_summary: bool = False) -> dict:
    rows = make_rows()
    root = tmp_path / "fixture"
    before_dir = root / "before_shards"
    after_dir = root / "after_shards"
    for side, directory, name_pattern in (
        ("before", before_dir, "{panel}.shard0.results.tsv"),
        ("after", after_dir, "{panel}.shard0.lmm.results.tsv"),
    ):
        header = list(REPORT.BASELINE_REQUIRED if side == "before" else REPORT.LMM_REQUIRED)
        for panel in PANELS:
            panel_rows = [row for row in rows[side] if row["chrom"].endswith(panel)]
            write_tsv(directory / name_pattern.format(panel=panel), header, panel_rows)
    write_tsv(
        root / "abd.pooled.summary.tsv",
        REPORT.SUMMARY_COLS,
        summary_rows(rows["before"], REPORT.BASELINE_METHODS),
    )
    after_summary_path = None
    if with_after_summary:
        after_summary_path = root / "abd.lmm.summary.tsv"
        write_tsv(
            after_summary_path,
            REPORT.SUMMARY_COLS,
            summary_rows(rows["after"], ("burden", "skat_strict", "skat_with_fallback")),
        )
    hash_sources = write_hash_sources(root)
    hashes = {field: hash_file(Path(path)) for field, path in hash_sources.items()}
    write_tsv(
        root / "abd.lmm.null.tsv",
        ["trait", "n_samples", "h2", "n_pcs", "va", "ve", "converged", "boundary",
         "null_method", *REPORT.NULL_HASH_FIELDS],
        null_rows(hashes),
    )
    return {
        "root": root,
        "before": str(before_dir / "*.results.tsv"),
        "after": str(after_dir / "*.lmm.results.tsv"),
        "before_summary": str(root / "abd.pooled.summary.tsv"),
        "after_summary": str(after_summary_path) if after_summary_path else None,
        "null": str(root / "abd.lmm.null.tsv"),
        "hash_sources": hash_sources,
        "rows": rows,
        "after_dir": after_dir,
        "before_dir": before_dir,
        "html": str(tmp_path / "abd.lmm.inflation.report.html"),
        "summary": str(tmp_path / "abd.lmm.inflation.summary.tsv"),
    }


def generate(fixture: dict, **kwargs):
    return REPORT.generate_report(
        before_results=[fixture["before"]],
        after_results=[fixture["after"]],
        before_summary=fixture["before_summary"],
        null_path=fixture["null"],
        hash_sources=kwargs.pop("hash_sources", fixture["hash_sources"]),
        output_html=fixture["html"],
        output_summary=fixture["summary"],
        after_summary=kwargs.pop("after_summary", fixture.get("after_summary")),
        **kwargs,
    )


def test_report_generates_offline_html_and_numeric_summary(tmp_path):
    fixture = write_fixture(tmp_path)
    result = generate(fixture, qq_points=40, top_k=5)
    html_path = Path(fixture["html"])
    summary_path = Path(fixture["summary"])
    assert html_path.is_file() and summary_path.is_file()
    html = html_path.read_text(encoding="utf-8")
    assert html_path.stat().st_size < 20 * 1024 * 1024
    for banned in ("http://", "https://", "<link", "src=", "fetch(", "XMLHttpRequest", "@import", "url("):
        assert banned not in html
    assert str(tmp_path) not in html
    assert "Paired QQ" in html and "Diagnostic λ vs 1" in html and "Strongest leads" in html
    assert "not a formal calibration test" in html and "uncorrected" in html.lower()
    assert "Bonf threshold" in html and "0.05 / paired" in html
    assert "Full baseline n" in html and "Baseline-only" in html and "Full LMM n" in html
    assert "paired baseline p subset was verified identical" in html
    assert "n_pcs=10" in html and "source-verified" in html
    assert "Family summary CSV (84 rows, strict + fallback)" in html
    assert "84 families" in html
    assert "IID" not in html and "sample_id" not in html

    match = __import__("re").search(
        r'<script id="report-data" type="application/json">(.*?)</script>', html, __import__("re").S
    )
    assert match
    data = json.loads(match.group(1))
    assert len(data["families"]) == 84
    assert sum(f["method"] == "burden" for f in data["families"]) == 42
    assert sum(f["method"] == "skat" for f in data["families"]) == 42
    for family in data["families"]:
        if family["method"] == "skat":
            assert family["strict"] and family["fallback"]
            assert family["strict"]["n_paired"] <= family["fallback"]["n_paired"]
    assert data["validation"]["baseline_summary"]["status"] == "matched"
    assert data["validation"]["after_summary"]["status"] == "not_provided"
    assert len(data["nulls"]) == 21
    for field in ("n_samples", "h2", "n_pcs", "va", "ve", "converged", "boundary"):
        assert field in data["nulls"][0]
    assert data["nulls"][0]["n_pcs"] == 10
    validation = data["validation"]
    assert validation["baseline_summary"]["status"] == "matched"
    assert "derived from baseline shards" in validation["baseline_summary"]["role"]
    assert validation["paired_baseline_p_identity"]["status"] == "verified"
    assert validation["paired_baseline_p_identity"]["rows_checked"] > 0
    assert validation["paired_vs_full"]["paired_tests_total"] <= validation["paired_vs_full"]["full_before_tests_total"]
    assert validation["null_hash_validation"]["status"] == "matched"
    assert set(validation["null_hashes"]) == set(REPORT.NULL_HASH_FIELDS)
    assert len(data["global_leads"]) > 0
    assert len(data["leads"]) == 126
    assert result["log"]["families"] == 84

    header, rows = read_tsv(summary_path)
    assert header == REPORT.SUMMARY_HEADER
    assert len(rows) == 84
    burden_rows = [row for row in rows if row["method"] == "burden"]
    skat_rows = [row for row in rows if row["method"] == "skat"]
    assert len(burden_rows) == 42 and len(skat_rows) == 42
    assert all(row["skat_strict_lambda_before"] == "" for row in burden_rows)
    assert all(row["skat_strict_n_paired"] != "" and row["skat_fallback_n_paired"] != "" for row in skat_rows)
    assert sum(int(row["n_fallback_before"]) for row in skat_rows) > 0
    assert all(row["null_n_pcs"] == "10" for row in rows)
    assert all(row["null_va"] != "" and row["null_ve"] != "" for row in rows)
    assert all(row["null_converged"] == "true" and row["null_boundary"] == "false" for row in rows)

    # Independently verify one paired family's count and lambda.
    trait, mask = TRAITS[0], MASKS[0]
    before = [row for row in fixture["rows"]["before"] if row["trait"] == trait and row["mask"] == mask]
    after = [row for row in fixture["rows"]["after"] if row["trait"] == trait and row["mask"] == mask]
    base_p = np.asarray([row["burden_p"] for row in before if row["burden_p"] is not None])
    after_p = np.asarray([row["burden_p"] for row in after if row["burden_p"] is not None])
    assert len(base_p) == len(after_p)
    lam = float(np.median(stats.chi2.isf(np.clip(base_p, TINY, 1), 1)) / CHI2_MEDIAN)
    row = next(row for row in burden_rows if row["trait"] == trait and row["mask"] == mask)
    assert int(row["n_paired"]) == len(base_p)
    assert float(row["lambda_before"]) == pytest.approx(lam, rel=1e-7)
    assert float(row["lambda_after"]) > float(row["lambda_before"])


def test_after_summary_is_optional_but_validated_when_present(tmp_path):
    fixture = write_fixture(tmp_path, with_after_summary=True)
    result = generate(fixture)
    assert result["data"]["validation"]["after_summary"]["status"] == "matched"
    # A corrupted optional LMM summary must fail and must not create outputs.
    fixture2 = write_fixture(tmp_path / "bad", with_after_summary=True)
    header, rows = read_tsv(Path(fixture2["after_summary"]))
    rows[0]["lambda"] = "99.0"
    write_tsv(Path(fixture2["after_summary"]), header, rows)
    with pytest.raises(REPORT.ReportError, match="summary validation failed"):
        generate(fixture2)
    assert not Path(fixture2["html"]).exists()


def test_paired_sets_intersect_and_report_unpaired_counts(tmp_path):
    fixture = write_fixture(tmp_path)
    # Convert one LMM fallback row into an ok row: it enters strict after, but not strict before.
    path = Path(fixture["after_dir"]) / "A.shard0.lmm.results.tsv"
    header, rows = read_tsv(path)
    target = next(row for row in rows if row["status"] == "skat_liu_fallback")
    target["status"] = "ok"
    target["skat_method"] = "davies"
    write_tsv(path, header, rows)
    generate(fixture)
    _, summary = read_tsv(Path(fixture["summary"]))
    family = next(
        row for row in summary
        if row["method"] == "skat" and row["trait"] == target["trait"] and row["mask"] == target["mask"]
    )
    assert int(family["skat_strict_n_after_only"]) >= 1
    assert int(family["skat_fallback_n_paired"]) >= int(family["skat_strict_n_paired"])


def test_rejects_missing_panel_and_key_inventory_mismatch(tmp_path):
    fixture = write_fixture(tmp_path)
    with pytest.raises(REPORT.ReportError, match="no shards for panel D"):
        REPORT.generate_report(
            before_results=[fixture["before"]],
            after_results=[str(Path(fixture["after_dir"]) / "[AB].shard0.lmm.results.tsv")],
            before_summary=fixture["before_summary"], null_path=fixture["null"],
            hash_sources=fixture["hash_sources"],
            output_html=fixture["html"], output_summary=fixture["summary"],
        )
    header, rows = read_tsv(Path(fixture["after_dir"]) / "A.shard0.lmm.results.tsv")
    rows = rows[1:]
    write_tsv(Path(fixture["after_dir"]) / "A.shard0.lmm.results.tsv", header, rows)
    with pytest.raises(REPORT.ReportError, match="key inventory mismatch"):
        generate(fixture)
    assert not Path(fixture["html"]).exists()


def test_rejects_count_and_variant_mismatch(tmp_path):
    for column in ("n_samples", "n_variants_tested"):
        fixture = write_fixture(tmp_path / column)
        path = Path(fixture["after_dir"]) / "A.shard0.lmm.results.tsv"
        header, rows = read_tsv(path)
        rows[0][column] = str(int(rows[0][column]) + 1)
        write_tsv(path, header, rows)
        with pytest.raises(REPORT.ReportError, match=column):
            generate(fixture)
        assert not Path(fixture["html"]).exists()


def test_validates_baseline_against_run54_summary(tmp_path):
    fixture = write_fixture(tmp_path)
    path = Path(fixture["before_summary"])
    header, rows = read_tsv(path)
    rows[0]["lambda"] = "99.0"
    write_tsv(path, header, rows)
    with pytest.raises(REPORT.ReportError, match="summary validation failed"):
        generate(fixture)
    assert not Path(fixture["html"]).exists()

    fixture = write_fixture(tmp_path / "second")
    path = Path(fixture["before_summary"])
    header, rows = read_tsv(path)
    rows = rows[:-1]
    write_tsv(path, header, rows)
    with pytest.raises(REPORT.ReportError, match="incomplete summary families"):
        generate(fixture)


def test_validates_null_metadata_and_trait_n(tmp_path):
    fixture = write_fixture(tmp_path)
    path = Path(fixture["null"])
    header, rows = read_tsv(path)
    rows[0]["n_samples"] = "999"
    write_tsv(path, header, rows)
    with pytest.raises(REPORT.ReportError, match="Null metadata n_samples mismatch"):
        generate(fixture)

    fixture = write_fixture(tmp_path / "missing")
    path = Path(fixture["null"])
    header, rows = read_tsv(path)
    rows = rows[1:]
    write_tsv(path, header, rows)
    with pytest.raises(REPORT.ReportError, match="Null metadata: trait inventory mismatch"):
        generate(fixture)


def test_rejects_invalid_status_p_and_sample_id_columns(tmp_path):
    fixture = write_fixture(tmp_path)
    path = Path(fixture["after_dir"]) / "A.shard0.lmm.results.tsv"
    header, rows = read_tsv(path)
    rows[0]["status"] = "not_a_status"
    write_tsv(path, header, rows)
    with pytest.raises(REPORT.ReportError, match="unknown status"):
        generate(fixture)

    fixture = write_fixture(tmp_path / "p")
    path = Path(fixture["after_dir"]) / "A.shard0.lmm.results.tsv"
    header, rows = read_tsv(path)
    target = next(row for row in rows if row["status"] == "ok")
    target["burden_p"] = "1.5"
    write_tsv(path, header, rows)
    with pytest.raises(REPORT.ReportError, match="invalid burden_p"):
        generate(fixture)

    fixture = write_fixture(tmp_path / "id")
    path = Path(fixture["after_dir"]) / "A.shard0.lmm.results.tsv"
    header, rows = read_tsv(path)
    header_with_id = header + ["IID"]
    for row in rows:
        row["IID"] = "sample001"
    write_tsv(path, header_with_id, rows)
    with pytest.raises(REPORT.ReportError, match="Sample-level column"):
        generate(fixture)


def test_existing_outputs_are_never_overwritten(tmp_path):
    fixture = write_fixture(tmp_path)
    Path(fixture["html"]).write_text("keep", encoding="utf-8")
    with pytest.raises(FileExistsError):
        generate(fixture)
    assert not Path(fixture["summary"]).exists()
    assert Path(fixture["html"]).read_text(encoding="utf-8") == "keep"

    fixture2 = write_fixture(tmp_path / "second")
    Path(fixture2["summary"]).write_text("keep", encoding="utf-8")
    with pytest.raises(FileExistsError):
        generate(fixture2)
    assert not Path(fixture2["html"]).exists()


def test_cli_success_and_validation_exit_code(tmp_path):
    fixture = write_fixture(tmp_path)
    args = [
        "--before-results", fixture["before"],
        "--after-results", fixture["after"],
        "--before-summary", fixture["before_summary"],
        "--null", fixture["null"],
        "--hash-k-file", fixture["hash_sources"]["k_sha256"],
        "--hash-fam-file", fixture["hash_sources"]["fam_sha256"],
        "--hash-phenotype-file", fixture["hash_sources"]["phenotype_sha256"],
        "--hash-pca-file", fixture["hash_sources"]["pca_sha256"],
        "--output-html", fixture["html"],
        "--output-summary", fixture["summary"],
        "--qq-points", "30", "--top-k", "4",
    ]
    assert REPORT.main(args) == 0
    assert Path(fixture["html"]).is_file()
    assert REPORT.main(args) == 2


def test_bounded_html_size_is_enforced(tmp_path):
    fixture = write_fixture(tmp_path)
    with pytest.raises(REPORT.ReportError, match="bounded size limit"):
        generate(fixture, max_html_bytes=1024)
    assert not Path(fixture["html"]).exists()
    assert not Path(fixture["summary"]).exists()


def test_null_metadata_rejects_all_null_n_and_bad_fields(tmp_path):
    cases = [
        ("all_null_n", lambda header, rows: [row.__setitem__("n_samples", None) for row in rows], "n_samples is all null"),
        ("too_large_n", lambda header, rows: rows[0].__setitem__("n_samples", "1994"), "n_samples exceeds 1993"),
        ("bad_h2", lambda header, rows: rows[0].__setitem__("h2", "1.2"), r"h2 must be in \[0, 1\]"),
        ("bad_n_pcs", lambda header, rows: rows[0].__setitem__("n_pcs", "9"), "n_pcs must be 10"),
        ("bad_va", lambda header, rows: rows[0].__setitem__("va", "-0.01"), "va must be non-negative"),
        ("bad_ve", lambda header, rows: rows[0].__setitem__("ve", None), "ve must be finite"),
        ("not_converged", lambda header, rows: rows[0].__setitem__("converged", "FALSE"), "converged must be TRUE"),
        ("bad_boundary", lambda header, rows: rows[0].__setitem__("boundary", "maybe"), "boundary must be boolean"),
    ]
    for name, mutate, message in cases:
        fixture = write_fixture(tmp_path / name)
        path = Path(fixture["null"])
        header, rows = read_tsv(path)
        mutate(header, rows)
        write_tsv(path, header, rows)
        with pytest.raises(REPORT.ReportError, match=message):
            generate(fixture)
        assert not Path(fixture["html"]).exists()

    fixture = write_fixture(tmp_path / "missing_boundary")
    path = Path(fixture["null"])
    header, rows = read_tsv(path)
    header = [column for column in header if column != "boundary"]
    write_tsv(path, header, rows)
    with pytest.raises(REPORT.ReportError, match="boundary"):
        generate(fixture)


def test_null_boundary_can_be_inferred_from_delta(tmp_path):
    fixture = write_fixture(tmp_path / "interior")
    path = Path(fixture["null"])
    header, rows = read_tsv(path)
    header = [column for column in header if column != "boundary"] + ["delta"]
    for row in rows:
        row["delta"] = "0.5"
    write_tsv(path, header, rows)
    result = generate(fixture)
    assert all(row["boundary"] == "false" for row in result["data"]["nulls"])

    fixture = write_fixture(tmp_path / "boundary")
    path = Path(fixture["null"])
    header, rows = read_tsv(path)
    header = [column for column in header if column != "boundary"] + ["delta"]
    for row in rows:
        row["delta"] = "0.5"
    rows[0]["delta"] = str(math.exp(-10))
    write_tsv(path, header, rows)
    result = generate(fixture)
    assert result["data"]["nulls"][0]["boundary"] == "true"
    assert any("boundary REML fit" in warning for warning in result["data"]["validation"]["warnings"])


def test_null_hash_shape_and_source_validation(tmp_path):
    fixture = write_fixture(tmp_path / "mixed")
    path = Path(fixture["null"])
    header, rows = read_tsv(path)
    rows[0]["fam_sha256"] = "0" * 64
    write_tsv(path, header, rows)
    with pytest.raises(REPORT.ReportError, match="single value across the whole analysis"):
        generate(fixture)

    fixture = write_fixture(tmp_path / "mismatch")
    Path(fixture["hash_sources"]["phenotype_sha256"]).write_text("changed source\n", encoding="utf-8")
    with pytest.raises(REPORT.ReportError, match="does not match its source file"):
        generate(fixture)

    fixture = write_fixture(tmp_path / "partial")
    partial = dict(fixture["hash_sources"])
    partial.pop("pca_sha256")
    with pytest.raises(REPORT.ReportError, match="requires files for"):
        generate(fixture, hash_sources=partial)

    fixture = write_fixture(tmp_path / "missing_column")
    path = Path(fixture["null"])
    header, rows = read_tsv(path)
    header = [column for column in header if column != "k_sha256"]
    write_tsv(path, header, rows)
    with pytest.raises(REPORT.ReportError, match="k_sha256"):
        generate(fixture)


def test_kinship_sha256_matches_gcta_combined_hash(tmp_path):
    root = tmp_path / "grm"
    root.mkdir()
    binary = root / "wap.grm.bin"
    identity = root / "wap.grm.id"
    binary.write_bytes(b"binary kinship bytes")
    identity.write_text("1 sampleA 0 0 0 -9\n", encoding="utf-8")
    expected = hashlib.sha256(
        (hashlib.sha256(binary.read_bytes()).hexdigest() + "\n"
         + hashlib.sha256(identity.read_bytes()).hexdigest()).encode("utf-8")
    ).hexdigest()
    assert REPORT.kinship_sha256(binary) == expected
    assert REPORT.kinship_sha256(root / "wap") == expected
    assert REPORT.kinship_sha256(root) == expected


def test_paired_baseline_p_identity_detects_mismatch():
    base = pl.DataFrame({
        "panel": ["A"], "gene": ["g1"], "mask": ["protein_altering_rare_both"],
        "trait": [TRAITS[0]], "burden_p": [0.01],
    })
    paired = pl.DataFrame({
        "panel": ["A"], "gene": ["g1"], "mask": ["protein_altering_rare_both"],
        "trait": [TRAITS[0]], "burden_p_before": [0.01],
    })
    assert REPORT.verify_paired_baseline_p_identity(base, paired, "burden_p", "test") == 1
    paired_bad = paired.with_columns(pl.lit(0.02).alias("burden_p_before"))
    with pytest.raises(REPORT.ReportError, match="paired baseline p values differ"):
        REPORT.verify_paired_baseline_p_identity(base, paired_bad, "burden_p", "test")


def test_browser_script_smoke_with_local_fixture(tmp_path):
    node = shutil.which("node")
    if not node:
        pytest.skip("node is not available")
    fixture = write_fixture(tmp_path)
    generate(fixture, qq_points=30, top_k=5)
    proc = subprocess.run(
        [node, str(BROWSER_CHECK), fixture["html"]],
        capture_output=True, text=True, check=False,
    )
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert "SMOKE OK" in proc.stdout



REAL_SHARD_ROOT = Path("/data/home/tusr1/01projects/vmap4/20stats.genome/52run_v1_1_exon_abd_full/work")
REAL_SUMMARY = Path(
    "/data/home/tusr1/01projects/vmap4/20stats.genome/54run_v1_1_exon_abd_pool/work/"
    "da/aaad1b933c218180f26d2e6d385502/abd.pooled.summary.tsv"
)
REAL_52_MANIFEST = Path("/data/home/tusr1/01projects/vmap4/20stats.genome/52run_v1_1_exon_abd_full/inputs.before.sha256")
REAL_SOURCE_ROOT = Path("/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v1_1_exon")
REAL_FAM = REAL_SOURCE_ROOT / "analysis_input/A.analysis.fam"
REAL_PHENO = REAL_SOURCE_ROOT / "sample/wap_v2.pheno.tsv"
REAL_PCA = REAL_SOURCE_ROOT / "assoc/pca/A.wap.pca.eigenvec"
REAL_K = Path(
    "/data/home/tusr1/01projects/vmap4/20stats.genome/57run_v1_1_exon_abd_grm/preflight/wap.grm.bin"
)


def manifest_hashes(path: Path) -> dict[str, str]:
    out = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        parts = line.split()
        if len(parts) >= 2:
            out[Path(parts[1]).name] = parts[0].lower()
    return out


@pytest.mark.skipif(
    os.environ.get("RUN_V1_1_EXON_LMM_BASELINE_SMOKE") != "1"
    or not REAL_SHARD_ROOT.is_dir()
    or not REAL_SUMMARY.is_file()
    or not REAL_52_MANIFEST.is_file()
    or not all(path.is_file() for path in (REAL_FAM, REAL_PHENO, REAL_PCA, REAL_K)),
    reason="real baseline smoke is opt-in and requires the published 52 shards/54 summary/57 K preflight",
)
def test_real_baseline_self_comparison_smoke(tmp_path):
    """Read-only real baseline check; outputs are written only under pytest tmp_path."""
    header, summary = read_tsv(REAL_SUMMARY)
    trait_n = {}
    for row in summary:
        if row["method"] == "burden":
            trait_n[row["trait"]] = int(row["n_samples_max"])
    assert set(trait_n) == set(TRAITS)
    hashes = {
        "k_sha256": REPORT.kinship_sha256(REAL_K),
        "fam_sha256": REPORT.sha256_file(REAL_FAM),
        "phenotype_sha256": REPORT.sha256_file(REAL_PHENO),
        "pca_sha256": REPORT.sha256_file(REAL_PCA),
    }
    prior52 = manifest_hashes(REAL_52_MANIFEST)
    assert hashes["fam_sha256"] == prior52["A.analysis.fam"]
    assert hashes["phenotype_sha256"] == prior52["wap_v2.pheno.tsv"]
    assert hashes["pca_sha256"] == prior52["A.wap.pca.eigenvec"]
    null_path = tmp_path / "abd.lmm.null.tsv"
    write_tsv(
        null_path,
        ["trait", "n_samples", "h2", "n_pcs", "va", "ve", "converged", "boundary",
         *REPORT.NULL_HASH_FIELDS],
        [
            {
                "trait": trait, "n_samples": trait_n[trait], "h2": round(0.2 / 0.55, 6),
                "n_pcs": 10, "va": 0.2, "ve": 0.35,
                "converged": True, "boundary": False, **hashes,
            }
            for trait in TRAITS
        ],
    )
    hash_sources = {
        "k_sha256": str(REAL_K),
        "fam_sha256": str(REAL_FAM),
        "phenotype_sha256": str(REAL_PHENO),
        "pca_sha256": str(REAL_PCA),
    }
    before = str(REAL_SHARD_ROOT / "*/*/*.results.tsv")
    html_path = tmp_path / "abd.lmm.inflation.report.html"
    summary_path = tmp_path / "abd.lmm.inflation.summary.tsv"
    result = REPORT.generate_report(
        before_results=[before],
        after_results=[before],
        before_summary=str(REAL_SUMMARY),
        null_path=str(null_path),
        hash_sources=hash_sources,
        output_html=str(html_path),
        output_summary=str(summary_path),
        qq_points=30,
        top_k=5,
    )
    assert result["log"]["families"] == 84
    assert result["log"]["baseline_rows"] == 2962113
    assert result["log"]["baseline_summary_matched"] is True
    assert result["log"]["after_summary"] == "not_provided"
    assert result["log"]["html_bytes"] < 20 * 1024 * 1024
    assert result["data"]["validation"]["null_hash_validation"]["status"] == "matched"
    assert result["data"]["validation"]["paired_baseline_p_identity"]["status"] == "verified"
    assert result["data"]["validation"]["paired_baseline_p_identity"]["rows_checked"] > 0
    assert result["data"]["validation"]["paired_vs_full"]["paired_tests_total"] == (
        result["data"]["validation"]["paired_vs_full"]["full_before_tests_total"]
    )
    for family in result["data"]["families"]:
        stats = family["stats"]
        assert stats["n_before"] == stats["n_after"] == stats["n_paired"]
        assert stats["n_before_only"] == stats["n_after_only"] == 0
        assert stats["lambda_delta"] == 0
        assert stats["hits_gained"] == stats["hits_lost"] == 0
    assert not (REAL_SHARD_ROOT / "abd.lmm.inflation.report.html").exists()
    node = shutil.which("node")
    if node:
        proc = subprocess.run(
            [node, str(BROWSER_CHECK), str(html_path)],
            capture_output=True, text=True, check=False,
        )
        assert proc.returncode == 0, proc.stdout + proc.stderr
