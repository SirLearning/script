"""Tests for the mosdepth / window-based BAM quality screen."""

import numpy as np
import pandas as pd
import pytest

from genetics.genomics.variant.mosdepth_bam_qc_screen import (
    DEFAULT_THRESHOLDS,
    _depth_density,
    classify_samples,
    flag_bam_quality,
    load_aneuploidy_calls,
    measure_sample,
    measure_window_dispersion,
    sample_name_from_path,
    summarize_flags,
)

# 1A-1, 1A-2 and 1B-1 are enough to exercise the per-subgenome aggregation: A gets two
# contigs, B one, D none. Equal lengths keep the arithmetic in the tests obvious.
CONTIGS = {1: 1_000_000, 2: 1_000_000, 3: 1_000_000}


def _poisson_pmf(mean: float, max_depth: int) -> np.ndarray:
    """Poisson pmf for depths 0..max_depth."""
    pmf = np.exp(-mean)
    values = [pmf]
    for k in range(1, max_depth + 1):
        pmf *= mean / k
        values.append(pmf)
    values = np.asarray(values)
    return values / values.sum()


def _write_mosdepth(tmp_path, pmf: np.ndarray, *, bases_per_contig: int = 2_000_000):
    """Write a synthetic summary/global.dist pair whose depth pmf is ``pmf``."""
    summary = tmp_path / "S1.mosdepth.summary.txt"
    dist = tmp_path / "S1.mosdepth.global.dist.txt"
    with open(summary, "w", encoding="utf-8") as handle:
        handle.write("chrom\tlength\tbases\tmean\tmin\tmax\n")
        for chrom, length in CONTIGS.items():
            handle.write(f"{chrom}\t{length}\t{bases_per_contig}\t2.0\t0\t{len(pmf)}\n")
        handle.write("0\t480980714\t1000\t0.0000\t0\t1\n")
        handle.write("43\t452528\t0\t0.0000\t0\t0\n")
        handle.write("44\t134545\t0\t0.0000\t0\t0\n")
    cumulative = np.cumsum(pmf[::-1])[::-1]
    with open(dist, "w", encoding="utf-8") as handle:
        for chrom in CONTIGS:
            # Descending depth, as mosdepth writes it.
            for depth in range(len(pmf) - 1, -1, -1):
                handle.write(f"{chrom}\t{depth}\t{cumulative[depth]:.6f}\n")
    return summary, dist


def test_depth_density_handles_missing_depths():
    # Depth 1 is absent; the density of depth 0 must still use depth 2's cumulative.
    cumulative = {0: 1.0, 2: 0.25, 3: 0.05}
    density = dict(_depth_density(cumulative))
    assert density[0] == pytest.approx(0.75)
    assert density[2] == pytest.approx(0.20)
    assert density[3] == pytest.approx(0.05)
    assert sum(density.values()) == pytest.approx(1.0)


def test_sample_name_strips_read_processing_suffixes():
    assert sample_name_from_path("P0255.mosdepth.summary.txt") == "P0255"
    assert sample_name_from_path("D_0565.rmdup.bam.mosdepth.summary.txt") == "D_0565"
    assert sample_name_from_path("6-371.sorted.bam.mosdepth.summary.txt") == "6-371"
    assert (
        sample_name_from_path("CS_sg_2014_3X_deduped.bam.mosdepth.summary.txt")
        == "CS_sg_2014_3X"
    )


def test_measure_sample_poisson_library_has_fano_one(tmp_path):
    pmf = _poisson_pmf(2.0, 40)
    summary, dist = _write_mosdepth(tmp_path, pmf)
    row = measure_sample(summary, dist)
    assert row["sample"] == "S1"
    assert row["genome_mean"] == pytest.approx(2.0, abs=0.02)
    assert row["fano_site_max"] == pytest.approx(1.0, abs=0.05)
    assert row["sg_coverage_ratio_min"] == pytest.approx(1.0, abs=0.05)


def test_measure_sample_pileup_library_has_fano_above_one(tmp_path):
    # Same 2x mean, but the mass sits at 0 and 40x: a two-point mixture, not Poisson.
    pmf = np.zeros(41)
    pmf[0] = 0.95
    pmf[40] = 0.05
    summary, dist = _write_mosdepth(tmp_path, pmf)
    row = measure_sample(summary, dist)
    assert row["genome_mean"] == pytest.approx(2.0, abs=0.02)
    # var = 0.05 * 40^2 - 2^2 = 76, so Fano = 38.
    assert row["fano_site_max"] == pytest.approx(38.0, rel=0.05)
    assert row["fano_site_max"] > DEFAULT_THRESHOLDS["fano_site_ratio_max"]


def _window_tsv(tmp_path, *, uniform: bool, n_windows: int = 2000):
    """Write a synthetic mapq_depth_bin table for one subgenome."""
    path = tmp_path / "S1.mapq_depth_bin.tsv"
    header = (
        "logical_chr\tbin_idx\tbin_start\tbin_end\tmq_0_10\tmq_10_20\tmq_20_30\t"
        "mq_30_40\tmq_40_50\tmq_50_60\ttotal_reads\tbin_mean_depth\n"
    )
    rng = np.random.default_rng(0)
    if uniform:
        depths = np.full(n_windows, 3.0) + rng.normal(0, 0.15, n_windows)
    else:
        depths = np.zeros(n_windows)
        depths[: int(n_windows * 0.05)] = 60.0
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(header)
        for i, depth in enumerate(depths):
            low = 5000 if uniform else 40000
            handle.write(
                f"chr1A\t{i}\t{i * 1000000}\t{(i + 1) * 1000000}\t"
                f"{low}\t{low}\t100\t100\t100\t100\t{low * 2 + 400}\t{depth:.4f}\n"
            )
    return path


def test_measure_window_dispersion_uniform_library(tmp_path):
    row = measure_window_dispersion(_window_tsv(tmp_path, uniform=True))
    assert row["window_sg_present"] == "A"
    assert row["window_cv_max"] < 0.1
    assert row["mapq_low_frac"] == pytest.approx(0.98, abs=0.02)


def test_measure_window_dispersion_pileup_library(tmp_path):
    row = measure_window_dispersion(_window_tsv(tmp_path, uniform=False))
    assert row["window_cv_max"] > 2.0
    assert row["window_zero_frac_max"] > 0.9


def test_measure_window_dispersion_ignores_empty_subgenomes(tmp_path):
    """An A-only line must not be judged on its empty B/D chromosomes."""
    path = tmp_path / "S2.mapq_depth_bin.tsv"
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(
            "logical_chr\tbin_idx\tbin_start\tbin_end\tmq_0_10\tmq_10_20\tmq_20_30\t"
            "mq_30_40\tmq_40_50\tmq_50_60\ttotal_reads\tbin_mean_depth\n"
        )
        for i in range(100):
            handle.write(f"chr1A\t{i}\t0\t1000000\t0\t0\t0\t0\t0\t0\t100\t3.0\n")
            handle.write(f"chr1B\t{i}\t0\t1000000\t0\t0\t0\t0\t0\t0\t0\t0.0\n")
            handle.write(f"chr1D\t{i}\t0\t1000000\t0\t0\t0\t0\t0\t0\t0\t0.0\n")
    row = measure_window_dispersion(path)
    assert row["window_sg_present"] == "A"
    assert row["window_cv_max"] == pytest.approx(0.0)


BASE_ROW = {
    "cohort": "c1",
    "genome_mean": 2.0,
    "fano_site_max": 1.1,
    "window_cv_max": 0.3,
    "sg_coverage_ratio_min": 0.95,
    "tail_ratio": 4.0,
    "organelle_frac": 0.004,
    "unplaced_frac": 0.017,
    "chr_min_frac": 0.94,
}


def _frame(rows: list[dict]) -> pd.DataFrame:
    """Build a frame from per-row overrides, filling the rest from ``BASE_ROW``."""
    return pd.DataFrame([{**BASE_ROW, **row} for row in rows])


def _cohort_rows(n_good: int, extra: list[dict] | None = None) -> list[dict]:
    """``n_good`` baseline samples plus the rows under test, all in one cohort.

    ``min_group_samples`` is 20, so a unit test needs at least that many rows before the
    cohort median becomes the peer baseline.
    """
    rows = [{"sample": f"good_{i}"} for i in range(n_good)]
    return rows + (extra or [])


def test_flag_bam_quality_flags_dispersion_only():
    frame = _frame(
        _cohort_rows(20, [{"sample": "piled", "fano_site_max": 22.0, "window_cv_max": 4.0}])
    )
    flagged = flag_bam_quality(frame)
    good = flagged[flagged["sample"] == "good_0"].iloc[0]
    piled = flagged[flagged["sample"] == "piled"].iloc[0]
    assert good["flag_count"] == 0
    assert bool(piled["poisson_site"]) is True
    assert bool(piled["window_uneven"]) is True
    assert piled["flags"] == "poisson_site|window_uneven"


def test_cohort_normalisation_protects_a_systematically_noisy_cohort():
    """A whole cohort with elevated Fano must not be flagged sample by sample."""
    frame = pd.DataFrame(
        {
            "sample": [f"n{i}" for i in range(40)] + [f"q{i}" for i in range(40)],
            "cohort": ["noisy"] * 40 + ["clean"] * 40,
            "genome_mean": [3.0] * 80,
            "fano_site_max": [10.0] * 40 + [1.2] * 40,
            "window_cv_max": [1.3] * 40 + [0.3] * 40,
            "sg_coverage_ratio_min": [0.9] * 80,
            "tail_ratio": [4.0] * 80,
            "organelle_frac": [0.004] * 80,
            "unplaced_frac": [0.017] * 80,
            "chr_min_frac": [0.94] * 80,
        }
    )
    flagged = flag_bam_quality(frame)
    assert int(flagged["flag_count"].sum()) == 0


def test_small_cohort_is_left_unjudged():
    """A cohort below ``min_group_samples`` has no baseline, so it is not flagged."""
    frame = pd.DataFrame(
        {
            "sample": [f"s{i}" for i in range(8)],
            "cohort": ["tiny"] * 8,
            "genome_mean": [9.0] * 8,
            "fano_site_max": [48.0] * 8,
            "window_cv_max": [2.0] * 8,
            "sg_coverage_ratio_min": [0.9] * 8,
            "tail_ratio": [4.0] * 8,
            "organelle_frac": [0.004] * 8,
            "unplaced_frac": [0.017] * 8,
            "chr_min_frac": [0.94] * 8,
        }
    )
    flagged = flag_bam_quality(frame)
    assert flagged["fano_site_max_ratio"].isna().all()
    assert int(flagged["flag_count"].sum()) == 0


def test_empty_library_rule():
    frame = _frame(
        _cohort_rows(
            20,
            [
                {"sample": "empty", "genome_mean": 0.001, "fano_site_max": np.nan, "window_cv_max": np.nan},
                {"sample": "ok", "genome_mean": 2.0},
            ],
        )
    )
    flagged = flag_bam_quality(frame)
    empty = flagged[flagged["sample"] == "empty"].iloc[0]
    assert bool(empty["empty_library"]) is True


def test_tail_rule_ignores_sub_one_x_libraries():
    frame = _frame(
        _cohort_rows(
            20,
            [
                {"sample": "shallow", "genome_mean": 0.3, "tail_ratio": 25.0},
                {"sample": "deep", "genome_mean": 2.0, "tail_ratio": 25.0},
            ],
        )
    )
    flagged = flag_bam_quality(frame)
    shallow = flagged[flagged["sample"] == "shallow"].iloc[0]
    deep = flagged[flagged["sample"] == "deep"].iloc[0]
    assert bool(shallow["tail"]) is False
    assert bool(deep["tail"]) is True


def test_chr_dropout_and_organelle_rules():
    frame = _frame(
        _cohort_rows(
            20,
            [
                {"sample": "aneuploid", "chr_min_frac": 0.05},
                {"sample": "contaminated", "organelle_frac": 0.06},
            ],
        )
    )
    flagged = flag_bam_quality(frame)
    aneu = flagged[flagged["sample"] == "aneuploid"].iloc[0]
    cont = flagged[flagged["sample"] == "contaminated"].iloc[0]
    assert aneu["flags"] == "chr_dropout"
    assert cont["flags"] == "organelle"


def test_summarize_flags_counts_each_rule():
    frame = _frame(
        _cohort_rows(20, [{"sample": "piled", "fano_site_max": 22.0, "window_cv_max": 4.0}])
    )
    flagged = flag_bam_quality(frame)
    summary = summarize_flags(flagged)
    assert set(summary["flag"]) == set(
        {
            "empty_library",
            "poisson_site",
            "window_uneven",
            "coverage_breadth",
            "tail",
            "organelle",
            "unplaced",
            "chr_dropout",
            "subgenome_imbalance",
        }
    )
    poisson_row = summary[summary["flag"] == "poisson_site"].iloc[0]
    assert poisson_row["n_samples"] == 1


def test_classify_aneuploidy_outranks_poor_sample():
    """A sample that is both aneuploid and low quality is labelled aneuploidy."""
    frame = _frame(
        _cohort_rows(
            20,
            [
                {"sample": "both", "fano_site_max": 22.0, "window_cv_max": 4.0, "chr_min_frac": 0.05},
                {"sample": "only_aneu", "chr_min_frac": 0.05},
                {"sample": "only_poor", "fano_site_max": 22.0, "window_cv_max": 4.0},
            ],
        )
    )
    flagged = classify_samples(flag_bam_quality(frame), {"both", "only_aneu", "good_0"})
    classes = dict(zip(flagged["sample"], flagged["sample_class"]))
    assert classes["both"] == "aneuploidy"
    assert classes["only_aneu"] == "aneuploidy"
    assert classes["only_poor"] == "poor_sample"
    assert classes["good_1"] == "pass"


def test_chr_dropout_alone_is_not_a_poor_sample():
    """Chromosome dosage is the aneuploidy signature, not a library defect."""
    frame = _frame(
        _cohort_rows(20, [{"sample": "dosage", "chr_min_frac": 0.05}])
    )
    flagged = classify_samples(flag_bam_quality(frame), set())
    row = flagged[flagged["sample"] == "dosage"].iloc[0]
    assert bool(row["chr_dropout"]) is True
    assert row["sample_class"] == "pass"


def test_classify_unplaced_only():
    frame = _frame(
        _cohort_rows(20, [{"sample": "chrUn_batch", "unplaced_frac": 0.09}])
    )
    flagged = classify_samples(flag_bam_quality(frame), set())
    row = flagged[flagged["sample"] == "chrUn_batch"].iloc[0]
    assert row["sample_class"] == "unplaced_only"


def test_load_aneuploidy_calls_normalises_names(tmp_path):
    path = tmp_path / "sample_aneuploidy_summary.tsv"
    path.write_text(
        "sample\tcohort\taneuploid_flag\n"
        "JZ174_deduped\t05HZNU\tTrue\n"
        "ABD_0001\t03ABD\tFalse\n"
        "D_0565.rmdup.bam\t04D\tTrue\n",
        encoding="utf-8",
    )
    calls = load_aneuploidy_calls(path)
    assert calls == {"JZ174", "D_0565"}


def test_collect_mosdepth_outputs_prefers_later_cohort_for_same_sample(tmp_path):
    """A re-aligned copy in a newer cohort folder replaces the superseded depth files."""
    from genetics.genomics.variant.mosdepth_bam_qc_screen import collect_mosdepth_outputs

    for cohort, mean in (("04D", "53"), ("10new_D", "3.4")):
        folder = tmp_path / cohort
        folder.mkdir()
        summary = folder / "D_0565.bam.mosdepth.summary.txt"
        summary.write_text(
            f"chrom\tlength\tbases\tmean\tmin\tmax\n1\t100\t{mean}\t{mean}\t0\t1\n",
            encoding="utf-8",
        )
        (folder / "D_0565.bam.mosdepth.global.dist.txt").write_text(
            "1\t0\t1.00\n1\t1\t0.00\n", encoding="utf-8"
        )

    jobs = collect_mosdepth_outputs(tmp_path, ("04D", "10new_D"))
    assert len(jobs) == 1
    cohort, summary_path, _dist_path = jobs[0]
    assert cohort == "10new_D"
    assert "10new_D" in summary_path

    # Reversing the order flips the winner: the rule is "later in the tuple wins".
    reversed_jobs = collect_mosdepth_outputs(tmp_path, ("10new_D", "04D"))
    assert reversed_jobs[0][0] == "04D"


def _ab_rows(n_good: int, extra: dict | None = None) -> pd.DataFrame:
    """An A/B cohort large enough to define its own peer median."""
    rows = [
        {
            "sample": f"good_{i}",
            "sg_share_A": 0.512,
            "sg_share_B": 0.488,
            "sg_share_D": np.nan,
        }
        for i in range(n_good)
    ]
    if extra is not None:
        rows.append(extra)
    return _frame(rows)


def test_subgenome_share_flags_a_partial_b_deficit():
    """A diploid AB line that lost 13% of its B share is an imbalance, not a depth issue."""
    flagged = flag_bam_quality(
        _ab_rows(
            30,
            {"sample": "b_low", "sg_share_A": 0.58, "sg_share_B": 0.42, "sg_share_D": np.nan},
        )
    )
    row = flagged[flagged["sample"] == "b_low"].iloc[0]
    assert row["sg_share_ratio_dev_max"] == pytest.approx(0.13, abs=0.02)
    assert bool(row["subgenome_imbalance"]) is True
    baseline = flagged[flagged["sample"] == "good_0"].iloc[0]
    assert bool(baseline["subgenome_imbalance"]) is False


def test_subgenome_share_ignores_absent_subgenome():
    """A line that carries only A and B is compared with A/B peers, not A/B/D ones."""
    rows = [
        {
            "sample": f"good_{i}",
            "sg_share_A": 0.335,
            "sg_share_B": 0.325,
            "sg_share_D": 0.340,
        }
        for i in range(30)
    ]
    rows.append({"sample": "ab_only", "sg_share_A": 0.512, "sg_share_B": 0.488, "sg_share_D": np.nan})
    flagged = flag_bam_quality(_frame(rows))
    row = flagged[flagged["sample"] == "ab_only"].iloc[0]
    assert bool(row["subgenome_imbalance"]) is False


def test_subgenome_share_leaves_shallow_libraries_unjudged():
    """Below 1x the per-subgenome share is noise, so the composition rule stays off."""
    rows = [
        {
            "sample": f"good_{i}",
            "sg_share_A": 0.34,
            "sg_share_B": 0.30,
            "sg_share_D": 0.36,
        }
        for i in range(30)
    ]
    rows.append(
        {
            "sample": "shallow",
            "genome_mean": 0.4,
            "sg_share_A": 0.60,
            "sg_share_B": 0.25,
            "sg_share_D": 0.15,
        }
    )
    flagged = flag_bam_quality(_frame(rows))
    row = flagged[flagged["sample"] == "shallow"].iloc[0]
    assert row["sg_share_ratio_dev_max"] > 0.10
    assert bool(row["subgenome_imbalance"]) is False


def test_replot_fano_depth_linear_writes_linear_axis_panel(tmp_path):
    """The linear-axis Fano panel is reproduced from the published per-sample table."""
    import matplotlib

    matplotlib.use("Agg")

    from genetics.genomics.variant.mosdepth_bam_qc_screen import replot_fano_depth_linear

    rows = [
        {
            "sample": f"s{i}",
            "genome_mean": 2.0 + 0.01 * i,
            "fano_site_max_ratio": 0.4 + 0.02 * i,
            "sample_class": "pass",
        }
        for i in range(40)
    ]
    rows.append(
        {
            "sample": "P0255",
            "genome_mean": 0.34,
            "fano_site_max_ratio": 5.44,
            "sample_class": "aneuploidy",
        }
    )
    table = tmp_path / "screen.flagged.tsv"
    pd.DataFrame(rows).to_csv(table, sep="\t", index=False)

    png = tmp_path / "screen.fano_ratio_vs_depth.linear.png"
    written = replot_fano_depth_linear(table, png, highlight="P0255")

    assert written == png
    assert png.exists() and png.stat().st_size > 0


def test_plot_quality_screen_emits_both_fano_axes(tmp_path):
    """A fresh screen must publish the linear panel next to the log one."""
    import matplotlib

    matplotlib.use("Agg")

    from genetics.genomics.variant.mosdepth_bam_qc_screen import plot_quality_screen

    rows = []
    for i in range(40):
        rows.append(
            {
                "sample": f"s{i}",
                "cohort": "03ABD",
                "genome_mean": 2.0 + 0.01 * i,
                "fano_site_max": 2.0,
                "fano_site_max_ratio": 0.9 + 0.005 * i,
                "window_cv_max_ratio": 1.0,
                "organelle_frac": 0.002,
                "sg_coverage_ratio_min": 0.9,
                "tail_ratio": 6.0,
                "chr_min_frac": 0.95,
                "sg_share_ratio_dev_max": 0.01,
                "flag_count": 0,
                "flags": "",
                "sample_class": "pass",
            }
        )
    paths = plot_quality_screen(pd.DataFrame(rows), tmp_path, "screen", highlight=None)

    assert paths["poisson"].name.endswith("fano_ratio_vs_depth.png")
    assert paths["poisson_linear"].name.endswith("fano_ratio_vs_depth.linear.png")
    assert paths["poisson"].exists() and paths["poisson_linear"].exists()


def test_plot_quality_screen_linear_panel_keeps_full_range(tmp_path):
    """The linear panel must not clip the cohort: its y range covers ratio 0-16."""
    import matplotlib

    matplotlib.use("Agg")

    from genetics.genomics.variant.mosdepth_bam_qc_screen import replot_fano_depth_linear

    rows = [
        {"sample": f"s{i}", "genome_mean": 3.0, "fano_site_max_ratio": v,
         "sample_class": "pass"}
        for i, v in enumerate([0.18, 0.5, 1.0, 2.5, 14.27])
    ]
    table = tmp_path / "t.tsv"
    pd.DataFrame(rows).to_csv(table, sep="\t", index=False)

    png = tmp_path / "linear.png"
    replot_fano_depth_linear(table, png, highlight=None, ylim=(0.0, 16.0))
    assert png.exists() and png.stat().st_size > 0


def test_linear_fano_panel_draws_poisson_reference_line(tmp_path):
    """The linear panel carries a line at Fano = 1 while the log panel does not."""
    import matplotlib
    import matplotlib.pyplot as plt

    matplotlib.use("Agg")

    from genetics.genomics.variant.mosdepth_bam_qc_screen import (
        POISSON_FANO_LINE,
        _plot_screen_panel,
    )

    frame = pd.DataFrame(
        {
            "sample": [f"s{i}" for i in range(20)],
            "genome_mean": [2.0] * 20,
            "fano_site_max_ratio": [0.9 + 0.01 * i for i in range(20)],
            "sample_class": ["pass"] * 20,
        }
    )

    png = tmp_path / "linear.png"
    _plot_screen_panel(
        frame,
        "fano_site_max_ratio",
        "Fano factor / cohort median",
        "synthetic",
        png,
        threshold=3.0,
        threshold_label="cutoff",
        log_y=False,
        ylim=(0.0, 16.0),
        highlight=None,
        reference_lines=[POISSON_FANO_LINE],
    )

    assert png.exists() and png.stat().st_size > 0
    assert POISSON_FANO_LINE["value"] == 1.0
    # the reference must stay visually distinct from the dashed red cutoff
    assert POISSON_FANO_LINE["linestyle"] == "-"
    assert POISSON_FANO_LINE["color"] != "#d62728"

    # reproduce the two-line case in-memory to prove both are drawn
    from infra.utils.graph import plot_scatter_with_thresholds

    ax = plot_scatter_with_thresholds(
        frame.assign(**{"sample class": "pass"}),
        "genome_mean",
        "fano_site_max_ratio",
        title="synthetic",
        filename=None,
        thresholds_h=[
            {"value": 3.0, "label": "cutoff", "color": "#d62728", "linestyle": "--"},
            POISSON_FANO_LINE,
        ],
        xlabel="depth",
        ylabel="ratio",
        group_col="sample class",
        log_y=False,
        save=False,
    )
    # axhline artists carry [y, y]; other artists on the axes may have empty data
    ys = {
        round(float(line.get_ydata()[0]), 3)
        for line in ax.lines
        if len(line.get_ydata())
    }
    assert 1.0 in ys, ys
    assert 3.0 in ys, ys
    plt.close(ax.get_figure())
