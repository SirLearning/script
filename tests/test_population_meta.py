"""WAP population-structure cohort metadata assembly."""

import json
from pathlib import Path

import pytest

from genetics.genomics.population.meta import (
    build_sample_meta,
    load_combine_map,
    load_db_json,
    load_db_meta,
    load_wap_map,
    normalize_sample_id,
)
from infra.utils.io import load_df_from_tsv


def _write(path: Path, text: str) -> Path:
    path.write_text(text, encoding="utf-8")
    return path


WAP_MAP = """Taxa\tCoverage-Of-All-Bams\tBams
P0001\t3.00\t/data/bam/P0001.bam
P0002\t1.00\t/data/bam/P0002.bam
P0003\t2.50\t/data/bam/P0003.bam
"""

# The per-population maps shipped under 00data/05taxaBamMap carry no header.
WAP_MAP_NO_HEADER = """P0001\t3.00\t/data/bam/P0001.bam
P0002\t1.00\t/data/bam/P0002.bam
P0003\t2.50\t/data/bam/P0003.bam
"""

DB_META = """sample\tgermplasm_id\tgermplasm_name\tgermplasm_name_cn\tbiological_status\tcountry_name\tcountry_code\tlocation_name\tgenus\tspecies\tsubtaxa
P0001\tg1\tHuaimai 1\t淮麦1号\tAdvanced or improved cultivar\tChina\tCHN\tShaanxi\tTriticum\taestivum\t
P0002\tg2\t\t\t\tChina\t\t\tTriticum\taestivum\t
P0003\tg3\tZ39\tZ39\t\tChina\t\tHenan\tTriticum\taestivum\t
"""

BAM_QC = """sample\tgenome_mean\tcovered_fraction
P0001\t3.0000\t0.90
P0002\t1.0000\t0.55
P0003\t2.5000\t0.80
"""

FLAGGED = """sample\tgenome_mean\tflags
P0003\t2.5000\twindow_cv
"""

COMBINE_MAP = """germplasm_id\tgermplasm_name\tgermplasm_name_cn\tfinal_name\tmembers\tn_members\tsources
g1\tHuaimai 1\t淮麦1号\tP0001_P0003\tP0001|P0003\t2\tWAP:2
"""


def _inputs(tmp_path: Path) -> dict[str, Path]:
    return {
        "wap_map": _write(tmp_path / "WAP.taxaBamMap.txt", WAP_MAP),
        "db_meta": _write(tmp_path / "wap_sample_db_meta.tsv", DB_META),
        "combine_map": _write(tmp_path / "combine_map.tsv", COMBINE_MAP),
        "bam_qc": _write(tmp_path / "bam_quality_screen.all_samples.tsv", BAM_QC),
        "flagged": _write(tmp_path / "bam_quality_screen.flagged_only.tsv", FLAGGED),
    }


def test_load_combine_map_expands_members(tmp_path):
    path = _write(tmp_path / "combine_map.tsv", COMBINE_MAP)
    df = load_combine_map(path)
    assert sorted(df["sample"]) == ["P0001", "P0003"]
    assert df["combine_n_members"].tolist() == [2, 2]


def test_load_db_meta_prefers_row_with_status(tmp_path):
    path = _write(
        tmp_path / "meta.tsv",
        "sample\tgermplasm_id\tgermplasm_name\tgermplasm_name_cn\tbiological_status\t"
        "country_name\tcountry_code\tlocation_name\tgenus\tspecies\tsubtaxa\n"
        "P0001\tg1\tA\t\t\tChina\t\t\tTriticum\taestivum\t\n"
        "P0001\tg1\tA\t\tTraditional cultivar/landrace\tChina\t\t\tTriticum\taestivum\t\n",
    )
    df = load_db_meta(path)
    assert len(df) == 1
    assert df.loc[0, "biological_status"] == "Traditional cultivar/landrace"


def test_build_sample_meta_marks_duplicates_depth_and_flags(tmp_path):
    inputs = _inputs(tmp_path)
    paths = build_sample_meta(
        inputs["wap_map"],
        inputs["db_meta"],
        inputs["combine_map"],
        inputs["bam_qc"],
        inputs["flagged"],
        "wap.sample.popstruct",
        cohort="WAP",
        min_depth=2.0,
        out_dir=tmp_path,
    )
    meta = load_df_from_tsv(paths["meta"]).set_index("sample")

    assert list(meta.index) == ["P0001", "P0002", "P0003"]
    assert meta.loc["P0001", "dup_group_size"] == 2
    assert meta.loc["P0002", "dup_group_size"] == 1
    assert meta.loc["P0003", "dup_group_size"] == 2
    # P0002 is a 1x library and fails the depth gate; it still has a panel record.
    assert bool(meta.loc["P0001", "pass_qc"]) is True
    assert bool(meta.loc["P0002", "pass_qc"]) is False
    # P0003 is deep enough and flagged: aneuploidy is annotated, not excluded.
    assert bool(meta.loc["P0003", "pass_qc"]) is True
    assert bool(meta.loc["P0003", "qc_flagged"]) is True
    assert bool(meta.loc["P0003", "in_structure"]) is True
    assert meta.loc["P0002", "exclusion_reason"] == "low_depth"
    assert meta.loc["P0001", "exclusion_reason"] == "included"
    assert meta.loc["P0001", "country_name"] == "China"
    assert meta.loc["P0001", "biological_status"] == "Advanced or improved cultivar"
    assert meta.loc["P0003", "combine_final_name"] == "P0001_P0003"


def test_build_sample_meta_excludes_non_panel_samples(tmp_path):
    """WAP_add accessions carry no panel record and must not enter the cohort."""
    inputs = _inputs(tmp_path)
    # P9999A is in the sequencing map but absent from the panel export.
    wap_map = _write(
        tmp_path / "WAP.taxaBamMap.txt",
        "Taxa\tCoverage-Of-All-Bams\tBams\n"
        "P0001\t3.00\t/data/bam/P0001.bam\n"
        "P9999A\t3.00\t/data/bam/P9999A.bam\n",
    )
    paths = build_sample_meta(
        wap_map,
        inputs["db_meta"],
        inputs["combine_map"],
        inputs["bam_qc"],
        inputs["flagged"],
        "wap.sample.popstruct",
        out_dir=tmp_path,
    )
    meta = load_df_from_tsv(paths["meta"]).set_index("sample")
    assert bool(meta.loc["P9999A", "in_panel"]) is False
    assert bool(meta.loc["P9999A", "in_structure"]) is False
    assert meta.loc["P9999A", "exclusion_reason"] == "not_in_panel"
    assert bool(meta.loc["P0001", "in_structure"]) is True


def test_build_sample_meta_reports_cohort_flow(tmp_path):
    inputs = _inputs(tmp_path)
    paths = build_sample_meta(
        inputs["wap_map"],
        inputs["db_meta"],
        inputs["combine_map"],
        inputs["bam_qc"],
        inputs["flagged"],
        "wap.sample.popstruct",
        out_dir=tmp_path,
    )
    flow = load_df_from_tsv(paths["cohort_flow"]).set_index("step")["n"].astype(int)
    assert flow["cohort_map"] == 3
    assert flow["in_panel"] == 3
    assert flow["not_in_panel"] == 0
    assert flow["in_combine_map"] == 2  # combine_map only lists P0001|P0003
    assert flow["with_country"] == 3
    assert flow["with_biological_status"] == 1
    assert flow["depth_at_least_min"] == 2
    assert flow["aneuploidy_flagged_kept"] == 1
    # P0003 passes panel+depth despite its flag, so 2 panel samples in structure.
    assert flow["in_structure"] == 2


def test_build_sample_meta_duplicate_sizes(tmp_path):
    inputs = _inputs(tmp_path)
    paths = build_sample_meta(
        inputs["wap_map"],
        inputs["db_meta"],
        inputs["combine_map"],
        inputs["bam_qc"],
        inputs["flagged"],
        "wap.sample.popstruct",
        out_dir=tmp_path,
    )
    duplicates = load_df_from_tsv(paths["duplicates"]).set_index("dup_group_size")
    assert duplicates.loc[1, "n_groups"] == 1
    assert duplicates.loc[1, "n_samples"] == 1
    assert duplicates.loc[2, "n_groups"] == 1
    assert duplicates.loc[2, "n_samples"] == 2


def test_build_sample_meta_requires_samples(tmp_path):
    inputs = _inputs(tmp_path)
    empty = _write(tmp_path / "empty.tsv", "Taxa\tCoverage-Of-All-Bams\tBams\n")
    with pytest.raises(ValueError, match="no sample rows"):
        build_sample_meta(
            empty,
            inputs["db_meta"],
            inputs["combine_map"],
            inputs["bam_qc"],
            inputs["flagged"],
            "wap.sample.popstruct",
            out_dir=tmp_path,
        )


def test_normalize_sample_id_strips_only_the_library_suffix():
    assert normalize_sample_id("P0030A") == "P0030"
    assert normalize_sample_id("P0001") == "P0001"
    assert normalize_sample_id("P2085A") == "P2085"
    # Names outside the P<digits>A shape are untouched.
    assert normalize_sample_id("ABD_0451") == "ABD_0451"
    assert normalize_sample_id("P0030AA") == "P0030AA"
    assert normalize_sample_id("P1574A") == "P1574"


DB_JSON = {
    "count": 2,
    "germplasms": [
        {
            "sample_unit_name": "P0030",
            "iid": "P0030",
            "germplasm": {
                "id": "g30",
                "name": "Xumai856",
                "name_cn": "徐麦856",
                "biological_status": {"name": "Advanced or improved cultivar"},
                "origin_location": {
                    "country_name": "China",
                    "country_code": "",
                    "location_name": "Jiangsu",
                },
                "taxonomy": {
                    "genus": "Triticum",
                    "species": "aestivum",
                    "subtaxa": "aestivum",
                },
            },
        },
        {
            "sample_unit_name": "P0001",
            "iid": "P0001",
            "germplasm": {
                "id": "g1",
                "name": "",
                "name_cn": "陕优229",
                "biological_status": None,
                "origin_location": {"country_name": "China", "country_code": ""},
                "taxonomy": {"genus": "Triticum", "species": "aestivum"},
            },
        },
    ],
}


def test_load_wap_map_accepts_headerless_map(tmp_path):
    """WAP.taxaBamMap.txt ships without a header row; final.ALL has one."""
    headerless = _write(tmp_path / "WAP.taxaBamMap.txt", WAP_MAP_NO_HEADER)
    df = load_wap_map(headerless)
    assert list(df["sample"]) == ["P0001", "P0002", "P0003"]
    assert df["map_coverage"].tolist() == pytest.approx([3.0, 1.0, 2.5])

    headered = _write(tmp_path / "final.ALL.taxaBamMap.txt", WAP_MAP)
    df2 = load_wap_map(headered)
    assert list(df2["sample"]) == ["P0001", "P0002", "P0003"]
    assert df2["map_coverage"].tolist() == pytest.approx([3.0, 1.0, 2.5])


def test_load_db_json_flattens_nested_germplasm(tmp_path):
    path = _write(tmp_path / "anno.json", json.dumps(DB_JSON))
    df = load_db_json(path).set_index("sample")

    assert list(df.index) == ["P0030", "P0001"]
    assert df.loc["P0030", "germplasm_name"] == "Xumai856"
    assert df.loc["P0030", "biological_status"] == "Advanced or improved cultivar"
    assert df.loc["P0030", "location_name"] == "Jiangsu"
    assert df.loc["P0001", "biological_status"] is None or df.loc["P0001", "biological_status"] != df.loc[
        "P0001", "biological_status"
    ]


def test_load_db_meta_dispatches_on_extension(tmp_path):
    path = _write(tmp_path / "anno.json", json.dumps(DB_JSON))
    df = load_db_meta(path)
    assert len(df) == 2
    assert set(df["sample"]) == {"P0030", "P0001"}


def test_build_sample_meta_joins_across_library_suffix(tmp_path):
    """A map sample named P0030A must pick up the database row stored as P0030."""
    wap_map = _write(
        tmp_path / "WAP.taxaBamMap.txt",
        "Taxa\tCoverage-Of-All-Bams\tBams\n"
        "P0030A\t3.00\t/data/bam/P0030A.bam\n"
        "P0001\t3.00\t/data/bam/P0001.bam\n",
    )
    db_json = _write(tmp_path / "anno.json", json.dumps(DB_JSON))
    combine_map = _write(
        tmp_path / "combine_map.tsv",
        "germplasm_id\tgermplasm_name\tgermplasm_name_cn\tfinal_name\tmembers\tn_members\tsources\n",
    )
    bam_qc = _write(
        tmp_path / "bam_quality_screen.all_samples.tsv",
        "sample\tgenome_mean\tcovered_fraction\nP0030A\t3.0\t0.9\nP0001\t3.0\t0.9\n",
    )
    flagged = _write(
        tmp_path / "bam_quality_screen.flagged_only.tsv",
        "sample\tgenome_mean\tflags\n",
    )

    paths = build_sample_meta(
        wap_map,
        db_json,
        combine_map,
        bam_qc,
        flagged,
        "wap.sample.popstruct",
        out_dir=tmp_path,
    )
    meta = load_df_from_tsv(paths["meta"]).set_index("sample")

    assert meta.loc["P0030A", "db_match"] == "suffix_strip"
    assert meta.loc["P0030A", "germplasm_name"] == "Xumai856"
    assert meta.loc["P0030A", "country_name"] == "China"
    assert meta.loc["P0001", "db_match"] == "exact"
    assert meta.loc["P0001", "germplasm_name_cn"] == "陕优229"


def test_taxonomy_label_drops_author_citations():
    """One accession's subspecies must not split into two levels on a citation typo.

    The export really does carry both "durum (Desf.) M. van Slageren" and
    "durum (Desf.) van Slageren" for the same subspecies, which would otherwise
    become two separate levels in the figure and in every summary table.
    """
    from genetics.genomics.population.meta import taxonomy_label

    assert (
        taxonomy_label("Triticum", "turgidum", "durum (Desf.) M. van Slageren")
        == taxonomy_label("Triticum", "turgidum", "durum (Desf.) van Slageren")
        == "Triticum turgidum subsp. durum"
    )
    assert (
        taxonomy_label("Triticum", "aestivum", "sphaerococcum (Percival) Mac Key")
        == "Triticum aestivum subsp. sphaerococcum"
    )


def test_taxonomy_label_handles_partial_and_missing_records():
    """Absent taxonomy must be distinguishable from a named taxon."""
    from genetics.genomics.population.meta import taxonomy_label

    assert taxonomy_label("Triticum", "fungicidum", "") == "Triticum fungicidum"
    assert taxonomy_label("Triticum", "", "") == "Triticum"
    assert taxonomy_label("", "", "") is None
    assert taxonomy_label(None, None, None) is None
    # A pandas NaN arrives where the JSON field was absent.
    assert taxonomy_label(float("nan"), float("nan"), float("nan")) is None
