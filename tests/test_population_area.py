"""Country to geographic-area mapping for the composite annotation row."""

from pathlib import Path

import pandas as pd
import pytest

from genetics.genomics.population.area import (
    NO_DATA_LABEL,
    UNASSIGNED_LABEL,
    add_area_column,
    load_area_map,
)
from genetics.genomics.population.geo_map import load_aliases

RESOURCE = Path(__file__).resolve().parents[1] / "src/resource/popstruct"


def _write(path: Path, text: str) -> Path:
    path.write_text(text, encoding="utf-8")
    return path


AREA_TSV = """area\tarea_code\tcountry\tnote
Fertile Crescent\tfertile_crescent\tTurkey\tlisted
Fertile Crescent\tfertile_crescent\tSyria\tlisted
Central Asia\tcentral_asia\tIran\tlisted
Western Europe\twestern_europe\tUnited Kingdom\tlisted_as_UK
South America\tsouth_america\tChile\tnot_in_list
"""

ALIASES = """alias_type\traw\tcanonical
country\tUnitedStates\tUnited States
country\tCzechRepoublic\tCzech Republic
"""


def _inputs(tmp_path: Path) -> dict[str, Path]:
    return {
        "areas": _write(tmp_path / "areas.tsv", AREA_TSV),
        "aliases": _write(tmp_path / "aliases.tsv", ALIASES),
        "meta": _write(
            tmp_path / "meta.tsv",
            "sample\tcountry_name\n"
            "S1\tTurkey\n"
            "S2\tUnitedKingdom\n"
            "S3\tChile\n"
            "S4\t\n"
            "S5\tAtlantis\n",
        ),
    }


def test_load_area_map_reads_country_to_area(tmp_path):
    mapping = load_area_map(_inputs(tmp_path)["areas"])
    assert mapping["Turkey"] == "Fertile Crescent"
    assert mapping["Chile"] == "South America"
    assert len(mapping) == 5


def test_load_area_map_can_read_the_coarse_tier(tmp_path):
    """Both tiers live in one file; the column argument selects which."""
    path = _write(
        tmp_path / "two.tsv",
        "area\tarea_coarse\tcountry\n"
        "Fertile Crescent\tWest Asia\tTurkey\n"
        "Central Asia\tSouth & Central Asia\tIran\n",
    )
    fine = load_area_map(path, "area")
    coarse = load_area_map(path, "area_coarse")
    assert fine["Turkey"] == "Fertile Crescent"
    assert coarse["Turkey"] == "West Asia"
    assert coarse["Iran"] == "South & Central Asia"
    assert len(coarse) == 2


def test_load_area_map_skips_blank_cells(tmp_path):
    path = _write(
        tmp_path / "sparse.tsv",
        "area\tarea_coarse\tcountry\n"
        "Fertile Crescent\tWest Asia\tTurkey\n"
        "Central Asia\t\tIran\n",
    )
    coarse = load_area_map(path, "area_coarse")
    assert "Iran" not in coarse
    assert coarse == {"Turkey": "West Asia"}


def test_load_area_map_requires_columns(tmp_path):
    bad = _write(tmp_path / "bad.tsv", "country\tzone\nTurkey\tx\n")
    with pytest.raises(ValueError, match="missing columns"):
        load_area_map(bad)


def test_add_area_column_maps_and_marks_specials(tmp_path):
    inputs = _inputs(tmp_path)
    frame = add_area_column(
        pd.read_csv(inputs["meta"], sep="\t"),
        load_area_map(inputs["areas"]),
        load_aliases(inputs["aliases"]),
    ).set_index("sample")
    assert frame.loc["S1", "area"] == "Fertile Crescent"
    # Collapsed spelling resolves through the alias table before the lookup.
    assert frame.loc["S2", "area"] == "Western Europe"
    assert frame.loc["S3", "area"] == "South America"
    # No country -> "No data"; unknown country -> "Unassigned". Both distinct.
    assert frame.loc["S4", "area"] == NO_DATA_LABEL
    assert frame.loc["S5", "area"] == UNASSIGNED_LABEL


def test_add_area_column_matches_collapsed_spelling(tmp_path):
    """`UnitedKingdom` must resolve against `United Kingdom` without an alias row."""
    inputs = _inputs(tmp_path)
    frame = add_area_column(
        pd.read_csv(inputs["meta"], sep="\t"),
        load_area_map(inputs["areas"]),
        load_aliases(inputs["aliases"]),
    ).set_index("sample")
    assert frame.loc["S2", "area"] == "Western Europe"


def test_add_area_column_leaves_input_untouched(tmp_path):
    inputs = _inputs(tmp_path)
    meta = pd.read_csv(inputs["meta"], sep="\t")
    before = meta.copy()
    add_area_column(meta, load_area_map(inputs["areas"]), load_aliases(inputs["aliases"]))
    pd.testing.assert_frame_equal(meta, before)


def test_add_area_column_requires_country_column(tmp_path):
    inputs = _inputs(tmp_path)
    with pytest.raises(ValueError, match="missing column"):
        add_area_column(
            pd.DataFrame({"sample": ["S1"]}),
            load_area_map(inputs["areas"]),
            load_aliases(inputs["aliases"]),
        )


@pytest.mark.skipif(
    not (RESOURCE / "area_classification.tsv").exists(),
    reason="area classification resource not present",
)
def test_real_area_table_covers_every_classified_country():
    """No duplicate country rows, and every row names a real area."""
    frame = pd.read_csv(RESOURCE / "area_classification.tsv", sep="\t")
    assert "area" in frame.columns and "country" in frame.columns
    duplicated = frame["country"][frame["country"].duplicated()].tolist()
    assert not duplicated, f"duplicate country rows: {duplicated}"
    assert frame["area"].notna().all()
    # The note column is what makes a non-listed assignment reviewable.
    assert "note" in frame.columns
    not_listed = frame[~frame["note"].astype(str).str.startswith("listed")]
    assert not not_listed.empty


@pytest.mark.skipif(
    not (RESOURCE / "area_classification.tsv").exists(),
    reason="area classification resource not present",
)
def test_real_area_table_coarse_tier_is_consistent():
    """Every fine area must collapse to exactly one coarse region.

    Two tiers in one file are only useful if they agree: a fine area that maps to
    two different coarse regions would mean a mis-typed row.
    """
    frame = pd.read_csv(RESOURCE / "area_classification.tsv", sep="\t")
    assert "area_coarse" in frame.columns
    assert frame["area_coarse"].notna().all()
    mapping = frame.groupby("area")["area_coarse"].nunique()
    inconsistent = mapping[mapping > 1].to_dict()
    assert not inconsistent, f"fine area maps to several coarse regions: {inconsistent}"

    coarse = sorted(frame["area_coarse"].unique())
    # The six requested regions plus the documented Oceania exception.
    assert coarse == [
        "Africa", "Americas", "East Asia", "Europe", "Oceania", "South & Central Asia",
        "West Asia",
    ]
    # Oceanian rows must say why they stand outside the six-region scheme.
    oceania = frame[frame["area_coarse"] == "Oceania"]
    assert len(oceania) == 2
    assert oceania["area_coarse_note"].astype(str).str.contains("coarse_exception").all()
