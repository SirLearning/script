"""Cluster assignment from an ADMIXTURE Q matrix."""

from pathlib import Path

import pandas as pd
import pytest

from genetics.genomics.population.clusters import (
    ADMIXED_LABEL,
    assign_clusters,
    join_clusters_to_meta,
    load_q_table,
    run_cluster_assignment,
    summarize_clusters,
)
from infra.utils.io import load_df_from_tsv


def _write(path: Path, text: str) -> Path:
    path.write_text(text, encoding="utf-8")
    return path


Q_TABLE = """sample\tQ1\tQ2\tQ3
P0001\t0.90\t0.05\t0.05
P0002\t0.10\t0.85\t0.05
P0003\t0.40\t0.35\t0.25
P0004\t0.02\t0.03\t0.95
"""

META = """sample\tcohort\tin_structure\tcountry_name\tbiological_status
P0001\tWAP\tTrue\tChina\tAdvanced or improved cultivar
P0002\tWAP\tTrue\tTurkey\tTraditional cultivar/landrace
P0003\tWAP\tTrue\tChina\tTraditional cultivar/landrace
P0004\tWAP\tTrue\tChina\tAdvanced or improved cultivar
P0005\tWAP\tFalse\tChina\t
"""


def _inputs(tmp_path: Path) -> dict[str, Path]:
    return {
        "q": _write(tmp_path / "wm.admixture.k3.Q.tsv", Q_TABLE),
        "meta": _write(tmp_path / "wm.meta.tsv", META),
    }


def test_load_q_table_requires_sample_and_q_columns(tmp_path):
    frame = load_q_table(_inputs(tmp_path)["q"])
    assert "sample" in frame.columns
    assert [c for c in frame.columns if c.startswith("Q")] == ["Q1", "Q2", "Q3"]

    bad = _write(tmp_path / "bad.tsv", "a\tb\n1\t2\n")
    with pytest.raises(ValueError, match="no 'sample' column"):
        load_q_table(bad)


def test_assign_clusters_uses_the_dominant_component():
    q = pd.DataFrame(
        {
            "sample": ["s1", "s2", "s3"],
            "Q1": [0.9, 0.1, 0.2],
            "Q2": [0.05, 0.85, 0.3],
            "Q3": [0.05, 0.05, 0.5],
        }
    )
    out = assign_clusters(q, confident_threshold=0.7)
    assert out["admix_cluster"].tolist() == ["C1", "C2", "C3"]
    assert out["dominant_component"].tolist() == [1, 2, 3]
    assert out["max_q"].tolist() == pytest.approx([0.9, 0.85, 0.5])


def test_assign_clusters_labels_by_descending_size():
    # Q2 dominates three samples and Q1 only one, so Q2's group must become C1.
    q = pd.DataFrame(
        {
            "sample": ["s1", "s2", "s3", "s4"],
            "Q1": [0.9, 0.1, 0.2, 0.3],
            "Q2": [0.1, 0.8, 0.7, 0.6],
        }
    )
    out = assign_clusters(q, confident_threshold=0.7).set_index("sample")
    assert out.loc["s1", "admix_cluster"] == "C2"
    for sample in ("s2", "s3", "s4"):
        assert out.loc[sample, "admix_cluster"] == "C1"
    # The raw component index is still recorded, so provenance is not lost.
    assert out.loc["s2", "dominant_component"] == 2


def test_assign_clusters_size_order_is_stable_under_component_swap():
    # Same solution, components emitted in the opposite order: labels must match.
    q = pd.DataFrame(
        {
            "sample": ["s1", "s2", "s3"],
            "Q1": [0.9, 0.1, 0.2],
            "Q2": [0.1, 0.9, 0.8],
        }
    )
    swapped = q[["sample", "Q2", "Q1"]].rename(columns={"Q2": "Q1", "Q1": "Q2"})
    left = assign_clusters(q, confident_threshold=0.7).set_index("sample")["admix_cluster"]
    right = assign_clusters(swapped, confident_threshold=0.7).set_index("sample")["admix_cluster"]
    assert left.to_dict() == right.to_dict()


def test_assign_clusters_splits_low_confidence_into_admixed():
    q = pd.DataFrame(
        {
            "sample": ["confident", "weak"],
            "Q1": [0.9, 0.4],
            "Q2": [0.1, 0.35],
        }
    )
    out = assign_clusters(q, confident_threshold=0.7).set_index("sample")
    assert out.loc["confident", "admix_cluster"] == "C1"
    assert out.loc["confident", "admix_cluster_confident"] == "C1"
    # Hard assignment still names a component, but the confident column admits it.
    assert out.loc["weak", "admix_cluster"] == "C1"
    assert out.loc["weak", "admix_cluster_confident"] == ADMIXED_LABEL


def test_assign_clusters_records_the_threshold():
    q = pd.DataFrame({"sample": ["s"], "Q1": [0.8], "Q2": [0.2]})
    out = assign_clusters(q, confident_threshold=0.65)
    assert out["confident_threshold"].iloc[0] == pytest.approx(0.65)


def test_summarize_clusters_counts_sizes_and_confidence(tmp_path):
    q = load_q_table(_inputs(tmp_path)["q"])
    clusters = assign_clusters(q, confident_threshold=0.7)
    meta = load_df_from_tsv(_inputs(tmp_path)["meta"])
    paths = summarize_clusters(clusters, meta, "wm", k=3)

    sizes = load_df_from_tsv(paths["sizes"])
    assert sizes["n_samples"].sum() == 4
    # P0001 (0.90) and P0003 (0.40 of a 0.40/0.35/0.25 split) both peak at Q1,
    # but only P0001 clears the 0.7 confidence threshold.
    c1 = sizes.loc[sizes["admix_cluster"] == "C1"].iloc[0]
    assert int(c1["n_samples"]) == 2
    assert int(c1["n_confident"]) == 1
    assert c1["frac_confident"] == pytest.approx(0.5)

    summary = load_df_from_tsv(paths["summary"])
    assert summary["n_clusters"].iloc[0] == 3
    assert summary["n_samples"].iloc[0] == 4


def test_summarize_clusters_reports_metadata_composition(tmp_path):
    q = load_q_table(_inputs(tmp_path)["q"])
    clusters = assign_clusters(q, confident_threshold=0.7)
    meta = load_df_from_tsv(_inputs(tmp_path)["meta"])
    paths = summarize_clusters(clusters, meta, "wm", k=3)
    composition = load_df_from_tsv(paths["composition"])
    country = composition[composition["dimension"] == "country_name"]
    assert set(country["cluster"]) <= {"C1", "C2", "C3"}
    # Turkey is unique to C2 in this fixture.
    c2 = country[country["cluster"] == "C2"].iloc[0]
    assert c2["top_level"] == "Turkey"
    assert c2["top_frac"] == pytest.approx(1.0)


def test_summarize_clusters_skips_composition_without_metadata(tmp_path):
    q = load_q_table(_inputs(tmp_path)["q"])
    clusters = assign_clusters(q)
    paths = summarize_clusters(clusters, None, "wm", k=3)
    assert "composition" not in paths
    assert paths["sizes"].exists()


def test_join_clusters_to_meta_keeps_unclustered_samples(tmp_path):
    q = load_q_table(_inputs(tmp_path)["q"])
    clusters = assign_clusters(q)
    meta_path = _inputs(tmp_path)["meta"]
    out = join_clusters_to_meta(meta_path, clusters, tmp_path / "clustered.tsv")
    merged = load_df_from_tsv(out).set_index("sample")
    # P0005 has no Q row and must be labelled, not dropped.
    assert merged.loc["P0005", "admix_cluster"] == "not_clustered"
    assert merged.loc["P0001", "admix_cluster"] == "C1"
    assert len(merged) == 5


def test_run_cluster_assignment_end_to_end(tmp_path):
    inputs = _inputs(tmp_path)
    paths = run_cluster_assignment(
        inputs["q"], inputs["meta"], "wm", k=3, confident_threshold=0.7
    )
    for key in ("clusters", "meta", "sizes", "summary"):
        assert paths[key].exists(), key
    clusters = load_df_from_tsv(paths["clusters"])
    assert len(clusters) == 4
    merged = load_df_from_tsv(paths["meta"])
    assert "admix_cluster" in merged.columns
    assert len(merged) == 5
