"""Shared categorical palettes for population-structure figures.

The palettes live here rather than in the module that happens to draw first, so the
PCA panels and the composite strips cannot drift apart: a reader who compares
``*.pca.biological_status.png`` with the composite legend expects the same sample to
be the same colour in both.

Only plain data lives in this module -- no Matplotlib, no I/O -- so anything in
``genetics.genomics.population`` may import it without pulling in a plotting stack.
"""

from __future__ import annotations

# Distinct palettes per annotation axis, so two adjacent strips cannot be confused
# for the same category just because they drew the same colour.
#
# biological_status is a *diverging gradient*, not a categorical palette: landrace ->
# cultivar is an axis of domestication intensity, so colour order carries meaning and
# the intermediate MCPD classes sit between the ends. Values are generated on an HSL
# ramp from red (hue 0) through neutral grey to blue (hue 210), increasing saturation
# after the midpoint, so each step reads as bluer than the last. Assigning colours
# positionally would let a rare class take the deep blue.
STATUS_COLORS = {
    # far red end: wild material, less domesticated than any landrace
    "Natural": "#7a1f1f",
    # red end: least domesticated
    "Traditional cultivar/landrace": "#a12b2b",
    "Traditional cultivar / landrace": "#a12b2b",
    "Landrace": "#a12b2b",
    # midpoint: unclassified status carries no position on the axis
    "Other": "#b8b8b8",
    "Genetic stock": "#b8b8b8",
    # blue end: increasing domestication / breeding intensity
    "Other genetic stocks": "#8baac6",
    "Breeding/research material": "#3b7fba",
    "Advanced or improved cultivar": "#1d61a5",
    # missing is not on the axis at all, and must not look like "Other"
    "No data": "#e8e8e8",
    # The merged germplasm export writes the literal status "unsure" where the MCPD
    # record has no status, and keeps "unsure <type>" for an unconfirmed type. That is
    # a stated unknown, not a missing record, so it gets the same muted slate the
    # evolution-class palette uses instead of a categorical colour (which would imply
    # a position on the domestication axis).
    "unsure": "#9aa5b1",
    "unsure wild emmer": "#9aa5b1",
    "unsure domesticated emmer": "#9aa5b1",
    "unsure Persian wheat": "#9aa5b1",
}

UNSURE_COLOR = "#9aa5b1"

# Lower-case lookup key. The germplasm export and the MCPD tables disagree on case and
# on the spacing around the slash, and a silent palette miss would drop the level back
# to a categorical colour from the tab20 ramp.
_STATUS_KEYS = {key.lower(): value for key, value in STATUS_COLORS.items()}


def status_color(level: str) -> str | None:
    """Colour for one biological-status level, or ``None`` if it is not on the axis."""
    if level is None:
        return None
    text = str(level).strip()
    hit = STATUS_COLORS.get(text)
    if hit is not None:
        return hit
    hit = _STATUS_KEYS.get(text.lower())
    if hit is not None:
        return hit
    # "unsure <type>" variants keep appearing as the export grows; they all mean the
    # same thing and must share one neutral colour.
    if text.lower().startswith("unsure"):
        return UNSURE_COLOR
    return None


# Evolution class: the ploidy-aware curation stored as the germplasm attribute
# `evolution_classified`. Colours are assigned along the evolution axis rather than
# per name, so the legend reads wild -> domesticated -> landrace -> cultivar and a
# reader can place an unfamiliar class without hunting for it.
#
# Families, each a hue band with a lightness step between neighbours, so adjacent
# legend entries stay apart while the family is still recognisable:
#   dark brown/olive    wild relatives (the A, B and D donors)
#   amber -> red        domesticated diploid, then the turgidum tetraploids
#   yellow-green->teal  hexaploid landraces, one step per region west to east
#   teal -> magenta     hexaploid minor types
#   blue                modern synthetic wheat and cultivars
#   violet / slate      hand-corrected ploidy, and the stated unknown
#
# The vocabulary is the germplasm export's, so it changes when the export is
# regenerated; unknown names fall back to EVOLUTION_FALLBACK.
EVOLUTION_ORDER: tuple[tuple[str, str], ...] = (
    # wild relatives, dark brown to olive
    ("wild einkorn", "#4a3728"),
    ("urartu", "#5a452f"),
    ("speltoides", "#6a5336"),
    ("tauschii (L1/L3)", "#7a613d"),
    ("strangulata (L2)", "#8a7044"),
    ("Wild emmer (WE)", "#a8823f"),
    # domesticated diploid, then the tetraploid turgidum group
    ("domesticated einkorn", "#d8a13a"),
    ("Domesticated emmer (DE)", "#db8b31"),
    ("Durum", "#d2762c"),
    ("Rivet wheat", "#c66128"),
    ("Polish wheat", "#b84d2f"),
    ("Khorasan wheat", "#a83c39"),
    ("Persian wheat", "#96313f"),
    ("Ispahanicum", "#842c48"),
    ("Georgian wheat", "#72274f"),
    # hexaploid landraces, west to east, then the unplaced class
    ("Landrace_WesternAsian (LR_WA)", "#9ba82e"),
    ("Landrace_European (LR_EU)", "#7f9c32"),
    ("Landrace_African (LR_AF)", "#649036"),
    ("Landrace_American (LR_AM)", "#4e853c"),
    ("Landrace_Central_and_SouthAsian (LR_CSA)", "#3d7a46"),
    ("Landrace_EastAsian (LR_EA)", "#2f7053"),
    ("Landrace (LR)", "#276461"),
    # hexaploid minor types
    ("Tibetan semi-wild", "#2a5a70"),
    ("Yunan wheat", "#34507c"),
    ("Xinjiang wheat", "#424684"),
    ("Other hexaploids", "#534088"),
    ("Spelt", "#653a86"),
    ("Macha", "#77347f"),
    ("Vavilovii", "#882e74"),
    ("Club wheat", "#962a66"),
    ("Indian dwarf wheat", "#a12a56"),
    # modern material
    ("Synthetic hexaploid wheat (SHW)", "#63a0d4"),
    ("Cultivar (CL)", "#2f6fb5"),
    # annotation buckets
    ("corrected AA", "#b3aed6"),
    ("corrected AABB", "#9d97c6"),
    ("corrected AABBDD", "#8781b6"),
    ("unsure", UNSURE_COLOR),
)

# Order-keyed mapping. Kept under the old name because the composite strips and the
# PCA panels must read one table.
EVOLUTION_COLORS = dict(EVOLUTION_ORDER)


def evolution_rank(level: str) -> int | None:
    """Position of one class on the evolution axis, or None if it is not named."""
    canonical = normalize_evolution_level(level)
    for position, (name, _colour) in enumerate(EVOLUTION_ORDER):
        if name == canonical:
            return position
    return None


def normalize_evolution_level(level: str | None) -> str | None:
    """Canonical label for one evolution class.

    The export writes "unsure" and, historically, "unsure (no <study>)" and
    "unsure <type>". All of them state the same thing -- the class could not be
    confirmed -- so they collapse onto one "unsure" level and one colour. Without
    this the legend lists several entries that cannot be told apart.
    """
    if level is None:
        return None
    text = str(level).strip()
    if not text:
        return None
    if text.lower().startswith("unsure"):
        return "unsure"
    return text


# Fallback order for evolution classes not named above, so a newly curated class still
# gets a stable, distinct colour instead of colliding with a named one.
EVOLUTION_FALLBACK = (
    "#8c6d31", "#4e79a7", "#9c755f", "#59a14f", "#af7aa1", "#76b7b2",
)


def evolution_color(level: str) -> str | None:
    """Colour for one evolution class, or ``None`` if the level is not named."""
    canonical = normalize_evolution_level(level)
    if canonical is None:
        return None
    return EVOLUTION_COLORS.get(canonical)


# Source population of an accession: the study/panel it was sequenced in, recorded at
# the record level of the merged germplasm export (``population``). This is a
# provenance axis, not a biological one, so the palette is deliberately neutral and
# disjoint from the evolution families: a reader must not mistake "IPK" for a landrace
# group. Ordered by how much of the cohort each source contributes, largest first.
POPULATION_ORDER: tuple[tuple[str, str], ...] = (
    ("WAP", "#4c72b0"),
    ("VMap3", "#dd8452"),
    ("Watkins", "#55a868"),
    ("IPK", "#c44e52"),
    ("HZAU", "#8172b3"),
    ("VMap3+WAP", "#937860"),
    ("WAP_SHW", "#17becf"),
)

POPULATION_COLORS = dict(POPULATION_ORDER)

# Fallback for a population label that appears in a later export.
POPULATION_FALLBACK = (
    "#bcbd22", "#e377c2", "#7f7f7f", "#aec7e8", "#ffbb78",
)


def population_rank(level: str) -> int | None:
    """Position of one source population in the legend order, or None."""
    if level is None:
        return None
    text = str(level).strip()
    for position, (name, _colour) in enumerate(POPULATION_ORDER):
        if name == text:
            return position
    return None


def population_color(level: str) -> str | None:
    """Colour for one source population, or ``None`` if the level is not named."""
    if level is None:
        return None
    return POPULATION_COLORS.get(str(level).strip())
