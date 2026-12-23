"""Coarse D-genome lineage classes and the alignment batch they must not hide.

``dd_lineage`` in the DBone curation dict is the fine label (L1, L1E, L1EX,
L1EY, L1W, L1/L2, L2, L2E, L2W, L3). Two derived views are used across the
sample QC modules:

* ``coarse`` — each family collapsed to one class, with ``L1/L2`` kept apart
  because it is an admixed label rather than a family member.
* ``new_download`` — the D_0565-D_0601 block, which was re-aligned outside the
  pipeline (bwa-mem2 against a separate reference copy). It is pulled out of
  its lineage so the batch stays visible wherever the cohort is coloured.

Keeping both here means the lineage-stacked figures, the BAM QC scatters and
the reference-IBS plots all use one definition and one palette.
"""

from __future__ import annotations

import pandas as pd

# Fine label -> coarse family.
COARSE_MAP = {
    "L1": "L1",
    "L1E": "L1",
    "L1EX": "L1",
    "L1EY": "L1",
    "L1W": "L1",
    "L1/L2": "L1/L2",
    "L2": "L2",
    "L2E": "L2",
    "L2W": "L2",
    "L3": "L3",
}

NEW_DOWNLOAD_LABEL = "new_download"
NEW_DOWNLOAD_COLOR = "#000000"
NEW_DOWNLOAD_TOKENS = frozenset(f"D_{i:04d}" for i in range(565, 602))

COARSE_ORDER = ("L1", "L1/L2", "L2", "L3", NEW_DOWNLOAD_LABEL)

COARSE_COLORS = {
    "L1": "#0173b2",
    "L1/L2": "#56b4e9",
    "L2": "#d55e00",
    "L3": "#949494",
    NEW_DOWNLOAD_LABEL: NEW_DOWNLOAD_COLOR,
}

TAXONOMY_COLUMNS = ("d_token", "dd_lineage", "taxonomy_group")


def load_dd_lineage(path) -> pd.Series:
    """Read ``d_token -> dd_lineage`` from the curation dict."""
    tax = pd.read_csv(str(path), sep="\t", dtype=str, usecols=list(TAXONOMY_COLUMNS))
    return tax.set_index("d_token")["dd_lineage"]


def coarse_lineage_series(samples, dd_lineage) -> pd.Series:
    """Map sample tokens to coarse classes, forcing the batch into ``new_download``."""
    key = pd.Series(samples, index=getattr(samples, "index", None)).astype(str)
    key = key.str.replace(r"_deduped$", "", regex=True)
    fine = key.map(dd_lineage) if dd_lineage is not None else pd.Series(index=key.index, dtype=object)
    coarse = fine.map(COARSE_MAP)
    coarse = coarse.mask(key.isin(NEW_DOWNLOAD_TOKENS), NEW_DOWNLOAD_LABEL)
    return coarse
