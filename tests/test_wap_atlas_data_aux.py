"""Focused tests for the WAP Atlas lite/density auxiliary assembler.

These tests exercise the real lead vector for a synthetic 21-trait/84-family
fixture.  They verify the same 100 kb, edge-clamped windows that the UI uses,
that each trait's sample N is used for both masks, and that the resulting
objects are accepted by the browser data and tile loaders.
"""

from __future__ import annotations

import csv
import json
import os
import re
import shutil
import struct
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy import stats

from scripts import wap_atlas_data as DATA
from scripts import wap_atlas_data_aux as AUX
from scripts import wap_atlas_data_qa as QA

REPO = Path(__file__).resolve().parents[1]
RUNTIME = REPO / "scripts" / "wap_atlas_data.js"
TILES_JS = REPO / "scripts" / "wap_atlas_tiles.js"
NODE_CHECK = REPO / "tests" / "test_wap_atlas_data_aux_loader.cjs"
NODE_LOADER = REPO / "tests" / "test_wap_atlas_data_loader.cjs"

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
REAL_FULL_DATA = (
    "/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/stats/v1_1_exon/atlas/full/data"
)

TRAITS = tuple(f"Trait{i:02d}_mean" for i in range(21))
N_VALUES = (1981, 1980, 1965)
RAW_MASKS = tuple(DATA.MASK_ALIASES)
MASK_ORDER = ("plof", "protein")
N_SHARDS = DATA.SHARD_COUNT_PER_PANEL
LD_LAYER_SPECS = (
    ("0", 100_000),
    ("1000", 100_000),
    ("5000", 1_000_000),
    ("50000", 10_000_000),
    ("100000", 100_000_000),
)
BASELINE_HEADER = [
    "gene", "chrom", "position", "mask", "trait", "n_samples",
    "n_variants_input", "n_variants_tested", "n_missing", "n_carriers",
    "burden_p", "skat_p", "status",
]


def write_tsv(path: Path, header: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        for row in rows:
            writer.writerow([
                "NA" if row[column] is None else
                repr(row[column]) if isinstance(row[column], float) else
                str(row[column])
                for column in header
            ])


def write_ld(path: Path, positions: list[int], max_distance: int) -> None:
    """Write a valid LD matrix with missing pairs (255)."""
    offsets = [0]
    payload = 0
    for first in range(len(positions)):
        for second in range(first + 1, len(positions)):
            if positions[second] - positions[first] <= max_distance:
                payload += 1
        offsets.append(payload)
    header = struct.pack("<I", len(positions))
    header += struct.pack(f"<{len(positions)}I", *positions)
    header += struct.pack(f"<{len(positions) + 1}d", *offsets)
    path.write_bytes(header + b"\xff" * payload)


def write_bc(path: Path, positions: list[int], max_distance: int = 10_000_000) -> None:
    """Write a valid burden correlation matrix with missing pairs (255)."""
    offsets = [0]
    payload = 0
    for first in range(len(positions)):
        for second in range(first + 1, len(positions)):
            if positions[second] - positions[first] <= max_distance:
                payload += 1
        offsets.append(payload)
    header = struct.pack("<I", len(positions))
    header += struct.pack(f"<{len(positions)}I", *positions)
    header += struct.pack(f"<{len(positions) + 1}d", *offsets)
    path.write_bytes(header + b"\xff" * payload)


def write_genes(path: Path, genes: list[dict]) -> None:
    path.write_text(
        "gene\tposition\n"
        + "".join(f"{gene['gene']}\t{gene['position']}\n" for gene in genes),
        encoding="utf-8",
    )


def gene_layout() -> list[dict]:
    """Return 84 genes: four on each of the 21 linear chromosomes."""
    genes: list[dict] = []
    for chrom_index, chrom in enumerate(DATA.CHROMS):
        length = DATA.get_ref_chromosome_length(chrom)
        if chrom == "chr1A":
            spans = [
                ("chr1A_1", 1, 5_000, 1_000),
                ("chr1A_2", 1_000_000, 1_010_000, 1_005_000),
                ("chr1A_3", 1_050_000, 1_060_000, 1_055_000),
                ("chr1A_4", length - 4_999, length, length - 1_000),
            ]
        else:
            base = 1_000_000 + (chrom_index % 5) * 100_000
            spans = []
            for gene_index in range(4):
                start = base + gene_index * 20_000
                spans.append(
                    (
                        f"G{chrom_index + 1:02d}_{gene_index + 1}",
                        start,
                        start + 10_000,
                        start + 5_000,
                    )
                )
        for suffix, start, end, position in spans:
            gene_id = suffix if suffix.startswith("chr") else f"G{chrom_index + 1:02d}_{suffix[-1]}"
            genes.append(
                {
                    "gene": gene_id,
                    "chrom": chrom,
                    "panel": chrom[-1],
                    "start": start,
                    "end": end,
                    "position": position,
                    "strand": "+" if chrom_index % 2 == 0 else "-",
                }
            )
    return genes


def shard_groups(genes: list[dict]) -> dict[str, dict[int, list[dict]]]:
    groups: dict[str, dict[int, list[dict]]] = {
        panel: {shard: [] for shard in range(N_SHARDS)} for panel in DATA.PANELS
    }
    for panel in DATA.PANELS:
        panel_genes = sorted(
            (gene for gene in genes if gene["panel"] == panel),
            key=lambda gene: gene["gene"],
        )
        assert len(panel_genes) == 28
        for index, gene in enumerate(panel_genes):
            groups[panel][index % N_SHARDS].append(gene)
    return groups


def make_values(genes: list[dict], traits: tuple[str, ...]) -> tuple[dict, dict]:
    rng = np.random.default_rng(20261220)
    n_by_trait = {trait: N_VALUES[index % len(N_VALUES)] for index, trait in enumerate(traits)}
    chr1a = [gene for gene in genes if gene["chrom"] == "chr1A"]
    chr1a_first = min(chr1a, key=lambda gene: gene["position"])
    chr1a_last = max(chr1a, key=lambda gene: gene["position"])
    forced = {
        (traits[0], "plof_rare_wap", chr1a_first["gene"]): "edge-start",
        (traits[1], "protein_altering_rare_both", chr1a_last["gene"]): "edge-end",
    }
    values: dict = {}
    for gene in genes:
        for trait in traits:
            for raw_mask in RAW_MASKS:
                burden_before = float(rng.uniform(0.001, 0.999))
                burden_after = float(rng.uniform(0.001, 0.999))
                skat_before = float(rng.uniform(0.001, 0.999))
                skat_after = float(rng.uniform(0.001, 0.999))
                edge = forced.get((trait, raw_mask, gene["gene"]))
                if edge == "edge-start":
                    burden_after = skat_after = 1e-300
                elif edge == "edge-end":
                    burden_after = skat_after = 1e-300
                values[(gene["gene"], trait, raw_mask)] = {
                    "burden_before": burden_before,
                    "burden_after": burden_after,
                    "skat_before": skat_before,
                    "skat_after": skat_after,
                }
    return values, n_by_trait


def make_summary(genes: list[dict], traits: tuple[str, ...], values: dict, n_by_trait: dict) -> list[dict]:
    rows: list[dict] = []
    for trait in traits:
        for raw_mask in RAW_MASKS:
            for method in ("burden", "skat"):
                selected = [
                    values[(gene["gene"], trait, raw_mask)]
                    for gene in genes
                ]
                before = [record[f"{method}_before"] for record in selected]
                after = [record[f"{method}_after"] for record in selected]
                n = len(before)
                threshold = 0.05 / n
                rows.append(
                    {
                        "trait": trait,
                        "mask": raw_mask,
                        "method": method,
                        "n_samples": n_by_trait[trait],
                        "n_paired": n,
                        "lambda_before": round(DATA.genomic_lambda(before), 8),
                        "lambda_after": round(DATA.genomic_lambda(after), 8),
                        "hits_before": sum(value < threshold for value in before),
                        "hits_after": sum(value < threshold for value in after),
                        "threshold": round(threshold, 12),
                    }
                )
    return rows


def build_fixture(root: Path) -> dict:
    genes = gene_layout()
    values, n_by_trait = make_values(genes, TRAITS)
    summary_rows = make_summary(genes, TRAITS, values, n_by_trait)
    groups = shard_groups(genes)

    for side, suffix in (("before", "results.tsv"), ("after", "lmm.results.tsv")):
        folder = root / ("shards" if side == "before" else "lmm")
        folder.mkdir(parents=True)
        for panel in DATA.PANELS:
            for shard in range(N_SHARDS):
                rows = []
                for gene in groups[panel][shard]:
                    for trait in TRAITS:
                        for raw_mask in RAW_MASKS:
                            record = values[(gene["gene"], trait, raw_mask)]
                            rows.append(
                                {
                                    "gene": gene["gene"],
                                    "chrom": gene["chrom"],
                                    "position": gene["position"],
                                    "mask": raw_mask,
                                    "trait": trait,
                                    "n_samples": n_by_trait[trait],
                                    "n_variants_input": 3,
                                    "n_variants_tested": 3,
                                    "n_missing": 0,
                                    "n_carriers": 2,
                                    "burden_p": record[f"burden_{side}"],
                                    "skat_p": record[f"skat_{side}"],
                                    "status": "ok",
                                }
                            )
                write_tsv(
                    folder / f"{panel}.shard{shard}.{suffix}",
                    BASELINE_HEADER,
                    rows,
                )

    write_tsv(
        root / "summary.tsv",
        [
            "trait", "mask", "method", "n_samples", "n_paired",
            "lambda_before", "lambda_after", "hits_before", "hits_after",
            "threshold",
        ],
        summary_rows,
    )

    gff = root / "genes.gff3"
    with gff.open("w", encoding="utf-8") as handle:
        handle.write("##gff-version 3\n")
        for gene in genes:
            handle.write(
                "\t".join(
                    [
                        gene["chrom"], "WAPAtlas", "gene", str(gene["start"]),
                        str(gene["end"]), ".", gene["strand"], ".",
                        f"ID={gene['gene']}",
                    ]
                )
                + "\n"
            )

    full_data = root / "full" / "data"
    full_data.mkdir(parents=True)
    sections: dict[str, list[dict]] = {}
    for chrom in DATA.CHROMS:
        chromosome_genes = sorted(
            (gene for gene in genes if gene["chrom"] == chrom),
            key=lambda gene: gene["position"],
        )
        positions = [gene["position"] for gene in chromosome_genes]
        for layer, max_distance in LD_LAYER_SPECS:
            layer_positions = positions
            if chrom == "chr1A" and layer == "0":
                layer_positions = sorted(set(range(1, 301)) | set(positions))
            write_ld(full_data / f"{chrom}.{layer}.ld", layer_positions, max_distance)
        for mask in MASK_ORDER:
            for sample_count in N_VALUES:
                stem = f"{chrom}.{mask}.{sample_count}"
                write_bc(full_data / f"{stem}.bc", positions)
                write_genes(full_data / f"{stem}.genes.tsv", chromosome_genes)
        # Two syntactically valid bins per chromosome, one with a missing mean.
        half = DATA.get_ref_chromosome_length(chrom) // 2
        length = DATA.get_ref_chromosome_length(chrom)
        with (full_data / f"{chrom}.density.tsv").open(
            "w", encoding="utf-8", newline=""
        ) as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(["start", "end", "n", "mean_r2"])
            writer.writerow([1, half, 100, 0.25])
            writer.writerow([half + 1, length, 0, "NA"])
        sections[chrom] = chromosome_genes

    return {
        "root": root,
        "gff": gff,
        "summary": root / "summary.tsv",
        "before_glob": str(root / "shards/*.results.tsv"),
        "after_glob": str(root / "lmm/*.lmm.results.tsv"),
        "full_data": full_data,
        "genes": genes,
        "traits": TRAITS,
        "n_by_trait": n_by_trait,
        "values": values,
    }


@pytest.fixture(scope="session")
def synthetic(tmp_path_factory):
    return build_fixture(tmp_path_factory.mktemp("wap_atlas_data_aux_fixture"))


@pytest.fixture(scope="session")
def built(synthetic):
    meta, chunks, loci = DATA.build_atlas_data(
        before_results_glob=synthetic["before_glob"],
        after_results_glob=synthetic["after_glob"],
        summary=synthetic["summary"],
        gff=synthetic["gff"],
    )
    return {"meta": meta, "chunks": chunks, "loci": loci}


def expected_lead_window(length: int, position: int) -> tuple[int, int]:
    width = min(AUX.LITE_WIDTH, length)
    half = width // 2
    start = min(max(position - half, 1), max(1, length - width))
    end = min(length, start + width)
    if end - start < width:
        start = max(1, end - width)
    return start, end


def test_lead_windows_are_100kb_and_clamped_at_chromosome_edges():
    length = 600_000_000
    assert AUX.lead_window(length, 1) == (1, 100_001)
    assert AUX.lead_window(length, 50_000) == (1, 100_001)
    assert AUX.lead_window(length, 100_000) == (50_000, 150_000)
    assert AUX.lead_window(length, 300_000_000) == (299_950_000, 300_050_000)
    assert AUX.lead_window(length, length) == (599_900_000, length)
    assert AUX.lead_window(50_000, 25_000) == (1, 50_000)
    with pytest.raises(AUX.WapAtlasAuxError):
        AUX.lead_window(length, 0)
    with pytest.raises(AUX.WapAtlasAuxError):
        AUX.lead_window(length, length + 1)
    with pytest.raises(AUX.WapAtlasAuxError):
        AUX.lead_window(0, 1)


def test_synthetic_inputs_keep_84_families_and_trait_sample_n(built):
    meta = built["meta"]
    assert meta["traits"] == list(TRAITS)
    assert len(meta["families"]) == 84
    assert len(meta["chroms"]) == 21
    for family in meta["families"]:
        assert family["n"] == N_VALUES[TRAITS.index(family["trait"]) % len(N_VALUES)]
        assert family["count"] == 84
        assert family["lead"] is not None
    assert meta["qc"]["leadsChecked"] == 84
    assert meta["qc"]["leadsOutsideRefChromosome"] == 0
    assert meta["qc"]["pointsOutsideRefChromosome"] == 0


def test_lead_regions_cover_all_84_families_with_per_trait_n(built):
    meta = built["meta"]
    regions = AUX.lead_regions(meta)
    assert len(regions) == 84
    assert len(regions) == len(meta["families"])
    chromosomes = {item["chrom"]: item["length"] for item in meta["chroms"]}
    per_trait_masks: dict[str, set[str]] = {}
    for family, region in zip(meta["families"], regions):
        assert region["chrom"] == family["leadChrom"]
        assert region["mask"] == family["mask"]
        assert region["n"] == family["n"]
        assert region["trait"] == family["trait"]
        assert region["leadPosition"] == family["leadPosition"]
        start, end = expected_lead_window(
            chromosomes[family["leadChrom"]], family["leadPosition"]
        )
        assert (region["start"], region["end"]) == (start, end)
        assert 1 <= start <= family["leadPosition"] <= end <= chromosomes[family["leadChrom"]]
        assert end - start == 100_000
        per_trait_masks.setdefault(family["trait"], set()).add(family["mask"])
    assert len(per_trait_masks) == 21
    assert all(masks == {"plof", "protein"} for masks in per_trait_masks.values())
    for trait in TRAITS:
        mask_regions = [
            region for region in regions if region["trait"] == trait
        ]
        assert {region["mask"] for region in mask_regions} == {"plof", "protein"}
        assert {region["n"] for region in mask_regions} == {N_VALUES[TRAITS.index(trait) % 3]}


def test_build_aux_data_assembles_lite_and_all_21_density_files(synthetic, built):
    meta = built["meta"]
    lite, density, summary = AUX.build_aux_data(meta, synthetic["full_data"])
    assert lite["format"] == "wap-atlas-tiles-lite"
    assert lite["version"] == 1
    assert lite["chromosomes"]
    assert len(density) == 21
    assert list(density) == list(DATA.CHROMS)
    assert all(isinstance(density[chrom], list) and density[chrom] for chrom in DATA.CHROMS)
    assert all(len(row) == 4 for rows in density.values() for row in rows)
    assert [row[2] for row in density["chr1A"]] == [100, 0]
    assert density["chr1A"][1][3] is None
    assert summary["familyCount"] == 84
    assert summary["regionCount"] == 84
    assert summary["densityChromosomes"] == 21
    assert summary["ldCoveredFamilies"] == 84
    assert summary["burdenCoveredFamilies"] == 84

    # The two forced leads exercise the UI's edge-clamped 100 kb windows.
    edge_start = next(
        family for family in meta["families"]
        if family["leadChrom"] == "chr1A"
        and family["leadPosition"] == 1000
    )
    edge_end = next(
        family for family in meta["families"]
        if family["leadChrom"] == "chr1A"
        and family["leadPosition"]
        == DATA.get_ref_chromosome_length("chr1A") - 1000
    )
    start_edge_window = next(
        window for window in lite["chromosomes"]["chr1A"]["ld"]
        if window["start"] == 1 and window["end"] == 100_001
        and window["start"] <= edge_start["leadPosition"] <= window["end"]
    )
    end_edge_window = next(
        window for window in lite["chromosomes"]["chr1A"]["ld"]
        if window["end"] == DATA.get_ref_chromosome_length("chr1A")
        and window["start"] <= edge_end["leadPosition"] <= window["end"]
    )
    assert end_edge_window["end"] - end_edge_window["start"] == 100_000
    assert start_edge_window["preview"] is True
    # Every window from build_lite must be the same 100 kb width used by the UI.
    for chromosome in lite["chromosomes"].values():
        for window in chromosome["ld"]:
            assert window["end"] - window["start"] == 100_000
        for by_sample in chromosome["burden"].values():
            for windows in by_sample.values():
                for window in windows:
                    assert window["end"] - window["start"] == 100_000


def test_aux_requires_complete_full_tile_file_set(synthetic, built, tmp_path):
    assert AUX.validate_full_tile_files(synthetic["full_data"]) == {
        "ld": 105,
        "density": 21,
        "burden": 252,
    }

    missing_exact = tmp_path / "missing_exact"
    missing_exact.mkdir()
    for path in synthetic["full_data"].iterdir():
        if path.name == "chr1A.0.ld":
            continue
        (missing_exact / path.name).symlink_to(path)
    with pytest.raises(
        AUX.WapAtlasAuxError,
        match=r"Missing exact \.0\.ld.*chr1A\.0\.ld",
    ):
        AUX.build_aux_data(built["meta"], missing_exact)

    missing_burden = tmp_path / "missing_burden"
    missing_burden.mkdir()
    missing_name = "chr1A.plof.1981.genes.tsv"
    for path in synthetic["full_data"].iterdir():
        if path.name == missing_name:
            continue
        (missing_burden / path.name).symlink_to(path)
    with pytest.raises(
        AUX.WapAtlasAuxError,
        match=rf"Missing burden/gene files.*{re.escape(missing_name)}",
    ):
        AUX.build_aux_data(built["meta"], missing_burden)


def test_aux_lite_is_accepted_by_actual_loader_and_tiles_preview(synthetic, built, tmp_path):
    meta = built["meta"]
    lite, density, _ = AUX.build_aux_data(meta, synthetic["full_data"])
    inline = tmp_path / "atlas.inline.js"
    meta_with_aux = dict(meta)
    meta_with_aux["lite"] = lite
    meta_with_aux["density"] = density
    DATA.write_inline_js(
        inline,
        meta=meta_with_aux,
        chunks=built["chunks"],
        loci=built["loci"],
        runtime_path=RUNTIME,
    )
    node = shutil.which("node")
    if node is None:
        pytest.skip("node is unavailable")
    completed = subprocess.run(
        [node, str(NODE_CHECK), str(inline), str(TILES_JS)],
        capture_output=True,
        text=True,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr
    report = json.loads(completed.stdout)
    assert report["families"] == 84
    assert report["ldQueries"] == 84
    assert report["burdenQueries"] == 84 * 2
    assert report["previewWindows"] >= 1
    assert report["previewQueries"] >= 1
    assert report["densityChromosomes"] == 21
    assert report["densityRows"] == 42
    assert report["leadPointMatches"] == 84


def test_interim_compact_reuses_all_trait_payload_and_actual_bc(built, synthetic, tmp_path):
    source_meta = dict(built["meta"])
    source_meta["version"] = "full"
    source_meta.pop("qc", None)
    source_meta["lite"] = {}
    source_meta["density"] = {}
    source_js = tmp_path / "all_traits_source.inline.js"
    DATA.write_inline_js(
        source_js,
        meta=source_meta,
        chunks=built["chunks"],
        loci=built["loci"],
        runtime_path=RUNTIME,
    )

    bc_only = tmp_path / "bc_only"
    bc_only.mkdir()
    for pattern in ("*.bc", "*.genes.tsv"):
        for path in synthetic["full_data"].glob(pattern):
            (bc_only / path.name).symlink_to(path)

    raw_leads = [
        {
            "trait": family["trait"],
            "mask": family["mask"],
            "method": family["method"],
            "lead": family["lead"],
            "leadChrom": family["leadChrom"],
            "leadPosition": family["leadPosition"],
            "count": family["count"],
        }
        for family in built["meta"]["families"]
    ]
    report = {
        "version": "full",
        "traits": len(built["meta"]["traits"]),
        "familyCount": len(built["meta"]["families"]),
        "pointCount": sum(family["count"] for family in built["meta"]["families"]),
        "geneCount": sum(len(rows) for rows in built["meta"]["genes"].values()),
        "rawLeadCount": len(raw_leads),
        "rawLeads": raw_leads,
        "anchorQc": built["meta"]["qc"],
    }
    report_path = tmp_path / "leads_report.json"
    report_path.write_text(json.dumps(report), encoding="utf-8")
    template_path = tmp_path / "template.html"
    template_path.write_text(
        "<!doctype html><html><body>"
        "<script>/*__WAP_TILES__*/</script>"
        "<script>/*__WAP_DATA__*/</script>"
        "</body></html>\n",
        encoding="utf-8",
    )
    output_dir = tmp_path / "full_qa"
    summary = QA.build_interim_compact(
        payload_js=source_js,
        full_data_dir=bc_only,
        output_dir=output_dir,
        provenance_report=report_path,
        template=template_path,
        tiles_js=TILES_JS,
        runtime=RUNTIME,
    )
    assert summary["version"] == "lite"
    assert summary["familyCount"] == 84
    assert summary["traitCount"] == 21
    assert summary["sourcePayloadReused"] is True
    assert summary["qcAttached"] is True
    assert summary["ldCoveredFamilies"] == 0
    assert summary["burdenCoveredFamilies"] == 84
    assert summary["ldWindowCount"] == 0
    assert summary["densityChromosomes"] == 0

    output_meta = json.loads((output_dir / "meta.json").read_text(encoding="utf-8"))
    assert output_meta["version"] == "lite"
    assert len(output_meta["families"]) == 84
    assert output_meta["qc"] == built["meta"]["qc"]
    assert "/*__WAP_TILES__*/" not in (output_dir / "WAP_Atlas.html").read_text(encoding="utf-8")
    assert "/*__WAP_DATA__*/" not in (output_dir / "WAP_Atlas.html").read_text(encoding="utf-8")
    with pytest.raises(AUX.WapAtlasAuxError, match="no 100 kb LD window"):
        AUX.validate_lite_coverage(output_meta["lite"], output_meta["families"])

    node = shutil.which("node")
    if node is None:
        pytest.skip("node is unavailable")
    loaded = subprocess.run(
        [node, str(NODE_LOADER), str(output_dir / "wap_atlas_data.inline.js")],
        capture_output=True,
        text=True,
        check=False,
    )
    assert loaded.returncode == 0, loaded.stderr
    loader_report = json.loads(loaded.stdout)
    assert loader_report["version"] == "lite"
    assert loader_report["familyCount"] == 84
    assert len(loader_report["traits"]) == 21
    assert loader_report["pointCount"] == report["pointCount"]

    with pytest.raises(QA.WapAtlasQaError, match="Refusing to overwrite"):
        QA.build_interim_compact(
            payload_js=source_js,
            full_data_dir=bc_only,
            output_dir=output_dir,
            provenance_report=report_path,
            template=template_path,
            tiles_js=TILES_JS,
            runtime=RUNTIME,
        )


def test_aux_cli_writes_new_json_and_refuses_overwrite(synthetic, tmp_path):
    lite_path = tmp_path / "lite.json"
    density_path = tmp_path / "density.json"
    args = [
        "--before-results-glob", synthetic["before_glob"],
        "--after-results-glob", synthetic["after_glob"],
        "--summary", str(synthetic["summary"]),
        "--gff", str(synthetic["gff"]),
        "--full-data-dir", str(synthetic["full_data"]),
        "--output-lite", str(lite_path),
        "--output-density", str(density_path),
    ]
    first = subprocess.run(
        [sys.executable, str(REPO / "scripts" / "wap_atlas_data_aux.py"), *args],
        capture_output=True,
        text=True,
        check=False,
    )
    assert first.returncode == 0, first.stderr
    assert json.loads(lite_path.read_text())["format"] == "wap-atlas-tiles-lite"
    assert len(json.loads(density_path.read_text())) == 21
    assert "familyCount" in json.loads(first.stdout)
    before = (lite_path.stat().st_mtime_ns, density_path.stat().st_mtime_ns)
    second = subprocess.run(
        [sys.executable, str(REPO / "scripts" / "wap_atlas_data_aux.py"), *args],
        capture_output=True,
        text=True,
        check=False,
    )
    assert second.returncode == 2
    assert "refusing to overwrite" in second.stderr.lower()
    assert before == (lite_path.stat().st_mtime_ns, density_path.stat().st_mtime_ns)


def test_aux_requires_all_21_density_tsv_files(synthetic, tmp_path):
    target = tmp_path / "density"
    target.mkdir()
    for chrom in DATA.CHROMS[:-1]:
        (target / f"{chrom}.density.tsv").symlink_to(
            synthetic["full_data"] / f"{chrom}.density.tsv"
        )
    with pytest.raises(AUX.WapAtlasAuxError, match="chr7D"):
        AUX.load_density(target)


def test_aux_propagates_gff_validation(synthetic, tmp_path):
    original = synthetic["gff"].read_text(encoding="utf-8").splitlines()
    removed = False
    rows = []
    for line in original:
        if line.startswith("chr1A\t") and "ID=chr1A_2" in line:
            removed = True
            continue
        rows.append(line)
    assert removed
    bad_gff = tmp_path / "missing_gene.gff3"
    bad_gff.write_text("\n".join(rows) + "\n", encoding="utf-8")
    with pytest.raises(DATA.WapAtlasDataError, match="absent from canonical GFF"):
        AUX.build_aux_from_sources(
            before_results_glob=synthetic["before_glob"],
            after_results_glob=synthetic["after_glob"],
            summary=synthetic["summary"],
            gff=bad_gff,
            full_data_dir=synthetic["full_data"],
        )


@pytest.mark.skipif(
    "WAP_ATLAS_REAL_AUX_SMOKE" not in os.environ,
    reason="set WAP_ATLAS_REAL_AUX_SMOKE=1 for the published 84-family aux smoke",
)
def test_real_all_84_aux_smoke(tmp_path):
    full_data = Path(os.environ.get("WAP_ATLAS_REAL_FULL_DATA_DIR", REAL_FULL_DATA))
    if not full_data.is_dir():
        pytest.fail(f"real full/data directory is not present: {full_data}")
    result = AUX.build_aux_from_sources(
        before_results_glob=REAL_BEFORE_GLOB,
        after_results_glob=REAL_AFTER_GLOB,
        summary=REAL_SUMMARY,
        gff=REAL_GFF,
        full_data_dir=full_data,
    )
    meta = result["meta"]
    lite = result["lite"]
    density = result["density"]
    assert len(meta["families"]) == 84
    assert len(meta["traits"]) == 21
    assert len(AUX.lead_regions(meta)) == 84
    assert len(density) == 21
    assert result["stats"]["ldCoveredFamilies"] == 84
    assert result["stats"]["burdenCoveredFamilies"] == 84
    assert meta["qc"]["pointsOutsideRefChromosome"] == 0
    assert meta["qc"]["leadsOutsideRefChromosome"] == 0

    report_path = os.environ.get("WAP_ATLAS_REAL_AUX_REPORT")
    if report_path:
        report = {
            "familyCount": len(meta["families"]),
            "traitCount": len(meta["traits"]),
            "regionCount": len(AUX.lead_regions(meta)),
            "densityChromosomes": len(density),
            "densityRows": sum(len(rows) for rows in density.values()),
            "liteChromosomes": len(lite["chromosomes"]),
            "stats": result["stats"],
            "qc": meta["qc"],
        }
        with Path(report_path).open("x", encoding="utf-8") as handle:
            json.dump(report, handle, indent=2, sort_keys=True)
            handle.write("\n")
