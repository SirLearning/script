"""Minor-allele-count classes from afreq tables (MAO=1 vs MAO=2 low end)."""

from pathlib import Path

import numpy as np
import pandas as pd

from genetics.genomics.variant.maf import (
    compare_minor_count_low_end,
    load_maf_obs_from_afreq,
    load_minor_counts_from_afreqs,
    plot_mac_panels_from_arrays,
    plot_maf_vs_an_from_arrays,
)


AFREQ_HEADER = "#CHROM\tID\tREF\tALT\tALT_FREQS\tOBS_CT\n"


def _write_afreq(path: Path, rows):
    """rows: (id, alt_freqs, obs_ct) with alt_freqs kept verbatim as text."""
    body = "".join(f"2\t{pos}\t2-{pos}\tA\tC\t{freq}\t{obs}\n" for pos, freq, obs in rows)
    path.write_text(AFREQ_HEADER + body)
    return path


def test_load_maf_obs_parses_multiallelic_and_drops_monomorphic(tmp_path: Path):
    afreq = _write_afreq(
        tmp_path / "A.afreq",
        [
            (100, "0.0", 1000),          # monomorphic -> dropped
            (200, "0.0005", 1000),       # MAF 5e-4
            (300, "0.7", 1000),          # MAF 0.3
            (400, "0.02,0.01", 1000),    # multiallelic -> MAF 0.01
        ],
    )

    maf, obs = load_maf_obs_from_afreq(afreq)

    assert maf.size == 3
    assert np.allclose(np.sort(maf), [0.0005, 0.01, 0.3])
    assert np.all(obs == 1000)


def test_load_minor_counts_rounds_maf_times_obs(tmp_path: Path):
    afreq = _write_afreq(
        tmp_path / "A.afreq",
        [
            (100, "0.0", 10000),       # dropped
            (200, "0.0001", 10000),    # MC 1
            (300, "0.0002", 10000),    # MC 2
            (400, "0.00035", 10000),   # MC 3.5 -> 4
        ],
    )

    mc = load_minor_counts_from_afreqs([afreq])

    assert list(np.sort(mc)) == [1, 2, 4]


def test_compare_minor_count_low_end_writes_info_and_plots(tmp_path: Path):
    mao2 = _write_afreq(
        tmp_path / "mao2.afreq",
        [(100 + i, f"{0.0002 + i * 1e-5}", 10000) for i in range(50)],
    )
    mao1 = _write_afreq(
        tmp_path / "mao1.afreq",
        [(900 + i, f"{0.0001 + i * 1e-5}", 10000) for i in range(50)],
    )

    prefix = tmp_path / "compare"
    compare_minor_count_low_end(
        [("MAO1", [mao1]), ("MAO2", [mao2])],
        str(prefix),
        max_mc=6,
    )

    info = pd.read_csv(f"{prefix}.info.tsv", sep="\t")
    assert set(info["Dataset"]) == {"MAO1", "MAO2"}
    assert set(info["MinorAlleleCount"]) == {1, 2, 3, 4, 5, 6}
    assert (tmp_path / "compare.png").exists()
    assert (tmp_path / "compare.log.png").exists()
    assert (tmp_path / "compare.x_count.png").exists()

    # MAO1 keeps its MC1 sites, MAO2 has none at that class.
    mc1 = info[info["MinorAlleleCount"] == 1].set_index("Dataset")["Count"]
    assert mc1["MAO1"] > 0
    assert mc1["MAO2"] == 0


def test_plot_maf_vs_an_from_arrays_writes_both_panels(tmp_path: Path):
    rng = np.random.default_rng(7)
    n = 40_000
    an = rng.integers(8_000, 12_000, size=n)
    mac = rng.choice(np.arange(1, 6), size=n, p=[0.4, 0.3, 0.15, 0.1, 0.05])
    maf = mac / an

    prefix = tmp_path / "panels"
    plot_maf_vs_an_from_arrays(maf, an, str(prefix), maf_max=0.001)

    assert (tmp_path / "panels.scatter.png").exists()
    assert (tmp_path / "panels.hexbin.png").exists()


def test_plot_maf_vs_an_from_arrays_skips_empty(tmp_path: Path):
    prefix = tmp_path / "empty"
    plot_maf_vs_an_from_arrays(
        np.empty(0), np.empty(0), str(prefix), maf_max=0.001
    )
    assert not (tmp_path / "empty.scatter.png").exists()


def test_plot_mac_panels_from_arrays_writes_four_panels(tmp_path: Path):
    rng = np.random.default_rng(11)
    n = 40_000
    an = rng.integers(8_000, 10_000, size=n)
    mac = rng.choice(np.arange(1, 9), size=n, p=[0.4, 0.25, 0.12, 0.08, 0.06, 0.04, 0.03, 0.02])
    maf = mac / an

    prefix = tmp_path / "mac"
    plot_mac_panels_from_arrays(maf, an, str(prefix))

    for suffix in (".mac_vs_an.scatter.png", ".mac_vs_an.hexbin.png",
                   ".mac.dist.png", ".mac.dist.log.png"):
        assert (tmp_path / f"mac{suffix}").exists(), suffix


def test_plot_mac_panels_caps_y_at_one_percent_of_an_max(tmp_path: Path, capsys):
    an = np.array([1000, 2000, 3000, 4000])
    mac = np.array([1, 2, 3, 400])  # 400 > 0.01 * 4000 -> above the cap
    prefix = tmp_path / "cap"
    plot_mac_panels_from_arrays(mac / an, an, str(prefix))

    out = capsys.readouterr().out
    assert "MAC cap=40.0" in out
    assert "sites above cap=1" in out
    assert (tmp_path / "cap.mac_vs_an.hexbin.png").exists()
