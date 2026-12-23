"""Sample-size saturation of a variant site library."""

import numpy as np
import pandas as pd
import pytest

from genetics.genomics.variant.site_saturation import (
    _library_marker_specs,
    _plot_discovery_curve,
    _plot_library_curve,
    combine_gcounts,
    load_gcount,
    merge_mac1_share_curves,
    plot_mac1_share_comparison,
    rarefaction_polymorphic_counts,
)


def _counts(rows):
    return pd.DataFrame(rows, columns=["hom_ref", "het", "hom_alt", "missing"])


def _brute_force(counts: pd.DataFrame, n_samples: int, total: int) -> tuple[float, float]:
    """Enumerate every size-``N`` subset of ``total`` samples."""

    from itertools import combinations

    mac1 = 0.0
    mac2 = 0.0
    genotypes = []
    for row in counts.itertuples(index=False):
        alleles = [1] * int(row.het) + [2] * int(row.hom_alt)
        alleles += [0] * (total - len(alleles))
        genotypes.append(alleles)
    n_subsets = 0
    for chosen in combinations(range(total), n_samples):
        n_subsets += 1
        for alleles in genotypes:
            mac = sum(alleles[i] for i in chosen)
            if mac >= 1:
                mac1 += 1
            if mac >= 2:
                mac2 += 1
    return mac1 / n_subsets, mac2 / n_subsets


def test_rarefaction_matches_exhaustive_subsetting():
    counts = _counts(
        [
            (6, 1, 0, 0),
            (5, 2, 0, 0),
            (4, 0, 1, 2),
            (3, 2, 1, 1),
            (7, 0, 0, 0),
        ]
    )
    total = 7
    curve = rarefaction_polymorphic_counts(counts, [1, 2, 3], total_samples=total)
    assert curve["n_sites_total"].tolist() == [5, 5, 5]
    for row in curve.itertuples(index=False):
        expected_mac1, expected_mac2 = _brute_force(counts, int(row.n_samples), total)
        assert row.n_mac1 == pytest.approx(expected_mac1, rel=1e-9)
        assert row.n_mac2 == pytest.approx(expected_mac2, rel=1e-9)


def test_rarefaction_full_sample_recovers_every_site():
    counts = _counts([(10, 2, 1, 0), (12, 0, 1, 0), (13, 0, 0, 0)])
    curve = rarefaction_polymorphic_counts(counts, [13], total_samples=13)
    assert curve["n_mac1"].iloc[0] == pytest.approx(2.0)
    assert curve["n_mac2"].iloc[0] == pytest.approx(2.0)
    assert curve["frac_mac1"].iloc[0] == pytest.approx(2.0 / 3.0)


def test_rarefaction_rejects_inconsistent_totals():
    counts = _counts([(10, 1, 0, 0), (9, 1, 0, 0)])
    with pytest.raises(ValueError, match="do not add up"):
        rarefaction_polymorphic_counts(counts, [5], total_samples=11)


def test_load_gcount_maps_plink2_columns(tmp_path):
    path = tmp_path / "set.gcount"
    path.write_text(
        "#CHROM\tPOS\tID\tREF\tALT1\tHOM_REF_CT\tHET_REF_ALT1_CT\tHOM_ALT1_CT\tMISSING_CT\n"
        "1\t100\t1-100\tA\tT\t5\t1\t0\t2\n",
        encoding="utf-8",
    )
    frame = load_gcount(path)
    assert frame.loc[0, "hom_ref"] == 5
    assert frame.loc[0, "het"] == 1
    assert frame.loc[0, "hom_alt"] == 0
    assert frame.loc[0, "missing"] == 2
    assert frame.dtypes.tolist() == [np.dtype("int64")] * 4


def test_combine_gcounts_concatenates(tmp_path):
    for name, het in (("a", 1), ("b", 2)):
        (tmp_path / f"{name}.gcount").write_text(
            "#CHROM\tPOS\tID\tREF\tALT1\tHOM_REF_CT\tHET_REF_ALT1_CT\tHOM_ALT1_CT\tMISSING_CT\n"
            f"1\t100\t1-100\tA\tT\t5\t{het}\t0\t2\n",
            encoding="utf-8",
        )
    frame = combine_gcounts([tmp_path / "a.gcount", tmp_path / "b.gcount"])
    assert len(frame) == 2
    assert frame["het"].tolist() == [1, 2]


def _library_plot_frame() -> pd.DataFrame:
    curve = pd.DataFrame(
        {
            "n_samples": [50, 2000],
            "n_mac1": [10.0, 400.0],
            "n_mac2": [5.0, 300.0],
            "n_sites_total": [500, 500],
        }
    )
    curve["mac1_m"] = curve["n_mac1"] / 1e6
    curve["mac2_m"] = curve["n_mac2"] / 1e6
    return curve


def test_library_marker_specs_reports_percent_of_all_sites():
    specs = _library_marker_specs(_library_plot_frame(), 2000)

    assert specs["vlines"][0]["x"] == 2000
    assert specs["vlines"][0]["label"] == "2,000 samples"
    texts = {spec["color"]: spec["text"] for spec in specs["annotations"]}
    assert texts["steelblue"] == "MAC >= 1: 80.0%"
    assert texts["darkorange"] == "MAC >= 2: 60.0%"
    # Labels must sit on their own curve, in the plotted million-site units.
    ys = [spec["y"] for spec in specs["annotations"]]
    assert ys == [pytest.approx(400 / 1e6), pytest.approx(300 / 1e6)]


def test_library_marker_specs_rejects_absent_sample_size():
    with pytest.raises(ValueError, match="not one of the computed sample sizes"):
        _library_marker_specs(_library_plot_frame(), 1234)


def test_library_plot_with_annotation_writes_png(tmp_path):
    out = tmp_path / "annotated.png"
    _plot_library_curve(
        _library_plot_frame().drop(columns=["mac1_m", "mac2_m"]),
        "annotated smoke",
        str(out),
        annotate_sample_size=2000,
    )
    assert out.exists() and out.stat().st_size > 0


def test_discovery_plot_with_annotation_writes_png(tmp_path):
    curve = pd.DataFrame(
        {
            "n_samples": [50, 2000, 7138],
            "n_mac1": [1.0, 8.0, 10.0],
            "n_mac2": [0.5, 6.0, 10.0],
            "n_sites_total": [10, 10, 10],
            "n_sites_est": [1e8, 1.6e9, 2.6e9],
        }
    )
    curve["frac_of_full"] = curve["n_mac2"] / curve["n_mac2"].iloc[-1]
    out = tmp_path / "discovery.png"
    _plot_discovery_curve(
        curve,
        "discovery smoke",
        str(out),
        "Estimated variable sites (millions)",
        annotate_sample_size=2000,
    )
    assert out.exists() and out.stat().st_size > 0


def _curve(n_samples, n_mac1, n_sites_total):
    frame = pd.DataFrame({"n_samples": n_samples, "n_mac1": n_mac1})
    frame["n_sites_total"] = n_sites_total
    return frame


def test_merge_mac1_share_curves_normalises_by_set_size():
    a = _curve([50, 100], [1.0, 2.0], [10, 10])
    b = _curve([50, 100], [5.0, 8.0], [20, 20])
    merged = merge_mac1_share_curves([("f3", a), ("nof3", b)])

    assert merged["n_samples"].tolist() == [50, 100]
    assert merged["pct_mac1_f3"].tolist() == [pytest.approx(10.0), pytest.approx(20.0)]
    assert merged["pct_mac1_nof3"].tolist() == [pytest.approx(25.0), pytest.approx(40.0)]
    assert merged["n_sites_f3"].tolist() == [10, 10]
    assert merged["n_sites_nof3"].tolist() == [20, 20]


def test_merge_mac1_share_curves_aligns_different_grids():
    a = _curve([50, 100], [1.0, 2.0], [10, 10])
    b = _curve([50, 150], [5.0, 9.0], [10, 10])
    merged = merge_mac1_share_curves([("a", a), ("b", b)])

    assert merged["n_samples"].tolist() == [50, 100, 150]
    assert merged.loc[merged["n_samples"] == 100, "pct_mac1_b"].isna().all()
    assert merged.loc[merged["n_samples"] == 150, "pct_mac1_a"].isna().all()


def test_merge_mac1_share_curves_rejects_empty_input():
    with pytest.raises(ValueError, match="no curves given"):
        merge_mac1_share_curves([])


def test_plot_mac1_share_comparison_writes_png(tmp_path):
    a = _curve([50, 100, 200], [1.0, 2.0, 3.0], [10, 10, 10])
    b = _curve([50, 100, 200], [5.0, 8.0, 9.0], [20, 20, 20])
    merged = merge_mac1_share_curves([("f3", a), ("nof3", b)])
    out = tmp_path / "compare.png"
    plot_mac1_share_comparison(
        merged,
        ["f3", "nof3"],
        "compare smoke",
        str(out),
        annotate_sample_size=200,
    )
    assert out.exists() and out.stat().st_size > 0
