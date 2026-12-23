"""Map germplasm countries onto broad geographic areas.

The area tiers are the ones used in the wheat population-genetics literature
(e.g. Sansaloni et al. 2020): Fertile Crescent, Central Asia, Eastern Asia,
Northern Asia, the three European tiers, Indian Peninsula, Northern and
Sub-Saharan Africa, South and North America, Oceania.

The mapping is a versioned resource
(``src/resource/popstruct/area_classification.tsv``) rather than code, because the
bucketing is a scientific judgement that belongs in a reviewable table. That file
records, per country, whether the country appeared in the original area list or
was assigned from the UN geoscheme, so an unexpected grouping is easy to spot.

Country labels in the germplasm export are not canonical (``UnitedStates``,
``CzechRepoublic``, Chinese province names), so every label is normalised through
``geo_aliases.tsv`` before lookup.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from infra.utils.io import load_df_from_tsv
from .geo_map import normalize_country

NO_DATA_LABEL = "No data"
UNASSIGNED_LABEL = "Unassigned"


def load_area_map(path: str | Path, column: str = "area") -> dict[str, str]:
    """Load ``country -> area`` from the classification table.

    ``column`` selects the tier: ``area`` for the fine regions or ``area_coarse``
    for the six-region grouping. Both live in one file so the two tiers cannot
    drift apart.
    """
    frame = load_df_from_tsv(path)
    required = {"country", column}
    missing = required - set(frame.columns)
    if missing:
        raise ValueError(f"{path}: missing columns {sorted(missing)}")

    mapping: dict[str, str] = {}
    for row in frame.itertuples(index=False):
        country = str(getattr(row, "country")).strip()
        area = str(getattr(row, column)).strip()
        if country and area and area.lower() != "nan":
            mapping[country] = area

    areas = sorted(set(mapping.values()))
    print(f"{column} map: {len(mapping)} countries in {len(areas)} level(s)")
    return mapping


def load_area_notes(path: str | Path) -> pd.DataFrame:
    """The full classification table, for audit output."""
    return load_df_from_tsv(path)


def add_area_column(
    meta: pd.DataFrame,
    area_map: dict[str, str],
    aliases: dict[str, dict[str, str]],
    *,
    country_col: str = "country_name",
    out_col: str = "area",
) -> pd.DataFrame:
    """Append an ``area`` column, normalising country labels first.

    ``No data`` marks a sample with no country; ``Unassigned`` marks a country that
    is in the cohort but absent from the classification table. Both are printed, so
    a missing entry is never silently drawn as if it were a real area.
    """
    if country_col not in meta.columns:
        raise ValueError(f"missing column {country_col!r}")

    frame = meta.copy()
    normalised = frame[country_col].map(lambda value: normalize_country(value, aliases))

    # The alias table only carries spellings that were seen in the database. Fall
    # back to a whitespace-insensitive match against the classification table's own
    # country names, so "UnitedKingdom" resolves without needing an alias entry.
    collapsed_map = {
        country.replace(" ", "").lower(): country for country in area_map
    }

    def lookup(country: str) -> str:
        if not country:
            return NO_DATA_LABEL
        if country in area_map:
            return area_map[country]
        canonical = collapsed_map.get(country.replace(" ", "").lower())
        if canonical is not None:
            return area_map[canonical]
        return UNASSIGNED_LABEL

    frame[out_col] = [lookup(country) for country in normalised]

    unassigned = sorted(
        set(normalised[frame[out_col] == UNASSIGNED_LABEL]) - {""}
    )
    if unassigned:
        print(
            f"[Warning] {len(unassigned)} country/countries have no area: "
            f"{', '.join(unassigned)}"
        )
    counts = frame[out_col].value_counts()
    print(
        f"area column: {len(counts)} level(s); "
        + ", ".join(f"{name}={n}" for name, n in counts.items())
    )
    return frame
