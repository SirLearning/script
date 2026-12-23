"""Mean versus BLUE association summary."""

from pathlib import Path

import pandas as pd

from genetics.gwas.mean_blue import compare_p_tables


def test_compare_reports_shared_hit_and_same_top(tmp_path: Path):
    mean = tmp_path / "mean.tsv"
    blue = tmp_path / "blue.tsv"
    pd.DataFrame(
        {"ID": ["s1", "s2", "s3"], "P": [1e-10, 0.2, 0.4], "TEST": ["ADD", "ADD", "ADD"]}
    ).to_csv(mean, sep="\t", index=False)
    pd.DataFrame(
        {"ID": ["s1", "s2", "s3"], "P": [1e-9, 0.3, 0.5], "TEST": ["ADD", "ADD", "ADD"]}
    ).to_csv(blue, sep="\t", index=False)
    stats = compare_p_tables(mean, blue)
    assert stats["n_shared"] == 3
    assert stats["n_hit_mean"] == 1
    assert stats["n_hit_shared"] == 1
    assert stats["same_top"] == 1
    assert stats["top_mean"] == "s1"
    assert stats["spearman_logp"] > 0.9
