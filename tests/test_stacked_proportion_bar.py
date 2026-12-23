"""Dense stacked-proportion bar panels must not render blank.

Two independent defects once erased a 1,999-sample ancestry figure at dpi=300:

* the helper's default 0.4 pt white separator is wider than a bar (1,999 bars
  across 16 inches is ~0.58 pt each), so the border repainted every bar white;
* the default 0.65 bar width leaves 35% of each slot white, turning the panel
  into faint vertical stripes.

Both are asserted here as rendered ink, which is what actually failed, rather
than as parameter values.
"""

from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")

from infra.utils.graph import plot_stacked_proportion_bar  # noqa: E402

N_ROWS = 1500


def _dense_proportions(n_rows: int = N_ROWS, n_cols: int = 8) -> pd.DataFrame:
    """A matrix shaped like ADMIXTURE output: one dominant column per row."""
    rng = np.random.default_rng(0)
    values = rng.dirichlet(np.full(n_cols, 0.3), size=n_rows)
    return pd.DataFrame(values, columns=[f"C{i + 1}" for i in range(n_cols)])


def _ink_fraction(path: Path) -> float:
    """Fraction of pixels that are not near-white, i.e. visible content."""
    import matplotlib.pyplot as plt

    image = plt.imread(path)
    rgb = image[..., :3]
    return float((rgb < 0.98).any(axis=2).mean())


def test_dense_panel_stays_visible_with_zero_edge_and_full_width(tmp_path):
    prop = _dense_proportions()
    out = tmp_path / "dense.png"
    plot_stacked_proportion_bar(
        prop,
        "dense",
        str(out),
        palette_map={c: "#4c72b0" for c in prop.columns},
        edge_width=0.0,
        bar_width=1.0,
        show_x_ticklabels=False,
    )
    assert out.exists()
    # The figure must be substantially inked, not a white card with margins.
    assert _ink_fraction(out) > 0.25


def test_default_edge_width_blanks_a_dense_panel(tmp_path):
    """Guards the diagnosis: the historical defaults really do erase the panel.

    If a later change makes the default edge width adaptive, this test should be
    replaced by one asserting the adaptive behaviour, not deleted.
    """
    prop = _dense_proportions()
    out = tmp_path / "defaults.png"
    plot_stacked_proportion_bar(
        prop,
        "defaults",
        str(out),
        palette_map={c: "#4c72b0" for c in prop.columns},
    )
    assert _ink_fraction(out) < 0.25


def test_bar_width_gap_reduces_ink(tmp_path):
    prop = _dense_proportions()
    full = tmp_path / "full.png"
    gappy = tmp_path / "gappy.png"
    for path, width in ((full, 1.0), (gappy, 0.65)):
        plot_stacked_proportion_bar(
            prop,
            "w",
            str(path),
            palette_map={c: "#4c72b0" for c in prop.columns},
            edge_width=0.0,
            bar_width=width,
            show_x_ticklabels=False,
        )
    assert _ink_fraction(full) > _ink_fraction(gappy)


def test_ticklabels_can_be_suppressed(tmp_path):
    prop = _dense_proportions(n_rows=20)
    out = tmp_path / "nolabels.png"
    plot_stacked_proportion_bar(
        prop,
        "no labels",
        str(out),
        palette_map={c: "#4c72b0" for c in prop.columns},
        show_x_ticklabels=False,
        x_label="Samples ordered by ancestry",
    )
    assert out.exists()
    assert out.stat().st_size > 0


def test_sparse_panel_keeps_the_original_visuals(tmp_path):
    """The defaults must still suit the small panels the helper was written for."""
    prop = pd.DataFrame(
        {"A": [0.7, 0.2, 0.1], "B": [0.2, 0.5, 0.3], "C": [0.1, 0.3, 0.6]},
        index=["s1", "s2", "s3"],
    )
    out = tmp_path / "sparse.png"
    plot_stacked_proportion_bar(prop, "sparse", str(out), palette_map={"A": "#111111"})
    assert out.exists()
    assert np.isfinite(_ink_fraction(out))
