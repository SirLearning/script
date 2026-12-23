"""Pooled, per-chromosome, and leave-one-chromosome-out inbreeding on one panel."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from genetics.genomics.sample.inbreeding_panel import (
    ana_inbreeding_panel,
    f_from_hom_counts,
    summarize_inbreeding,
)


def test_f_from_hom_counts_matches_plink_row():
    # ABD_0001 on the A panel: O(HOM)=717625, E(HOM)=511332, OBS_CT=726665.
    got = f_from_hom_counts(717625, 511332, 726665)
    assert float(np.asarray(got)) == pytest.approx(0.958018, rel=1e-5)
    assert np.isnan(float(np.asarray(f_from_hom_counts(1, 1, 1))))


def _frame(rows):
    records = []
    for sample, observed_hom, expected_hom, observed_n in rows:
        records.append(
            {
                "Sample": sample,
                "O_HOM": observed_hom,
                "E_HOM": expected_hom,
                "OBS_CT": observed_n,
                "F": float(np.asarray(f_from_hom_counts(observed_hom, expected_hom, observed_n))),
            }
        )
    return pd.DataFrame(records)


def test_summary_ignores_sparse_chromosomes_and_reports_residual_ratio():
    panel = {"A": _frame([("s1", 90, 50, 100)])}
    chromosomes = {
        ("A", "1"): _frame([("s1", 80, 40, 100)]),
        ("A", "43"): _frame([("s1", 1, 0.4, 1)]),
    }
    loco = {("A", "1"): _frame([("s1", 10, 5, 80)])}
    samples, chrom = summarize_inbreeding(panel, chromosomes, loco, min_obs=50)
    assert bool(chrom.loc[chrom["chromosome"] == "43", "usable"].iloc[0]) is False
    assert bool(chrom.loc[chrom["chromosome"] == "1", "usable"].iloc[0]) is True
    row = samples.iloc[0]
    assert row["F_panel"] == pytest.approx(0.8)
    assert row["F_chr_median"] == pytest.approx(40 / 60)
    assert row["residual_ratio_chr"] == pytest.approx((20 / 60) / 0.2)
    assert row["n_chr"] == 1
    assert row["F_loco_median"] == pytest.approx(5 / 75)


def _write_het(path: Path, rows):
    lines = ["#IID\tO(HOM)\tE(HOM)\tOBS_CT\tF"]
    for sample, observed_hom, expected_hom, observed_n in rows:
        f_val = float(np.asarray(f_from_hom_counts(observed_hom, expected_hom, observed_n)))
        lines.append(f"{sample}\t{observed_hom}\t{expected_hom}\t{observed_n}\t{f_val:.6f}")
    path.write_text("\n".join(lines) + "\n")


def test_ana_inbreeding_panel_writes_figures(tmp_path: Path):
    panel = tmp_path / "A.info.het"
    chrom = tmp_path / "A.1.chr.het"
    loco = tmp_path / "A.1.loco.het"
    panel_rows = [(f"s{i}", 90 + i, 50, 100) for i in range(12)]
    chr_rows = [(f"s{i}", 80, 40, 100) for i in range(12)]
    loco_rows = [(f"s{i}", 70, 40, 100) for i in range(12)]
    _write_het(panel, panel_rows)
    _write_het(chrom, chr_rows)
    _write_het(loco, loco_rows)
    prefix = str(tmp_path / "test_v2.inbreeding")
    ana_inbreeding_panel([str(panel)], [str(chrom)], [str(loco)], prefix, min_obs=50)
    for name in (
        "f_panel.dist.png",
        "one_minus_f.dist.png",
        "residual_ratio_chr.dist.png",
        "residual_ratio_loco.dist.png",
        "chromosome_median_f.png",
        "f_panel_vs_chr_median.png",
        "f_panel_vs_loco.png",
        "sample.f_compare.info.tsv",
        "chromosome.f.info.tsv",
    ):
        assert (tmp_path / f"test_v2.inbreeding.{name}").exists(), name
