"""Per-sub-genome MAF vs missing-rate scatter helpers."""

from pathlib import Path

import numpy as np
import pandas as pd

from genetics.genomics.variant.maf_miss_scatter import (
    _maf_bin_mean_table,
    _maf_frame_from_afreq,
    plot_variant_maf_miss_scatter,
)


def test_maf_frame_handles_biallelic_and_multiallelic():
    df = pd.DataFrame(
        {
            "ID": ["0-1", "0-2", "0-3"],
            "ALT_FREQS": ["0.2", "0.7", "0.1,0.2"],
        }
    )
    out = _maf_frame_from_afreq(df)
    assert out["ID"].tolist() == ["0-1", "0-2", "0-3"]
    assert np.allclose(out["MAF"].to_numpy(), [0.2, 0.3, 0.1])


def test_maf_miss_scatter_writes_info_and_panels(tmp_path: Path):
    afreq = tmp_path / "A.info.afreq"
    afreq.write_text(
        "#CHROM\tID\tREF\tALT\tALT_FREQS\tOBS_CT\n"
        "0\t0-1\tA\tT\t0.01\t20\n"
        "0\t0-2\tA\tT\t0.1\t20\n"
        "0\t0-3\tA\tT\t0.4\t20\n",
        encoding="utf-8",
    )
    vmiss = tmp_path / "A.info.vmiss"
    vmiss.write_text(
        "#CHROM\tID\tMISSING_CT\tOBS_CT\tF_MISS\n"
        "0\t0-1\t1\t10\t0.1\n"
        "0\t0-2\t2\t10\t0.2\n"
        "0\t0-3\t3\t10\t0.3\n",
        encoding="utf-8",
    )

    prefix = str(tmp_path / "A.variant.maf_miss")
    plot_variant_maf_miss_scatter(str(afreq), str(vmiss), prefix, label="A")

    info = pd.read_csv(f"{prefix}.info.tsv", sep="\t")
    assert len(info) == 3
    assert np.allclose(info["MAF"].to_numpy(), [0.01, 0.1, 0.4])
    assert np.allclose(info["F_MISS"].to_numpy(), [0.1, 0.2, 0.3])
    assert (tmp_path / "A.variant.maf_miss.scatter.png").exists()
    assert (tmp_path / "A.variant.maf_miss.scatter.maf0.05.png").exists()
    assert (tmp_path / "A.variant.maf_miss.th.tsv").exists()

    linear = pd.read_csv(f"{prefix}.maf_bin.linear0.05.info.tsv", sep="\t")
    # Only the MAF 0.01 site falls inside the 0-0.05 zoom; MAF 0.1 and 0.4 do not.
    assert len(linear) == 1
    assert np.allclose(linear["mean_F_MISS"].to_numpy(), [0.1])
    assert (tmp_path / "A.variant.maf_miss.maf_bin.linear.png").exists()
    assert (tmp_path / "A.variant.maf_miss.maf_bin.log.png").exists()


def test_maf_bin_mean_table_aggregates_by_bin_and_skips_out_of_range():
    df = pd.DataFrame(
        {
            "MAF": [0.001, 0.001, 0.001, 0.002, 0.003, 0.9],
            "F_MISS": [0.1, 0.3, 0.2, 0.05, 0.4, 0.5],
        }
    )
    edges = np.array([0.0, 0.002, 0.004])
    table = _maf_bin_mean_table(df, edges)
    # Bins are [low, high); 0.9 is outside the edges and must not appear.
    assert table["n_sites"].sum() == 5
    first = table.iloc[0]
    assert first["n_sites"] == 3
    assert np.isclose(first["mean_F_MISS"], 0.2)
    assert np.isclose(first["median_F_MISS"], 0.2)
    assert np.isclose(first["MAF_center"], 0.001)
    assert np.isclose(first["se_F_MISS"], first["sd_F_MISS"] / np.sqrt(3.0))
    second = table.iloc[1]
    assert second["n_sites"] == 2
    assert np.isclose(second["mean_F_MISS"], 0.225)
    assert np.allclose(table["MAF_low"], edges[:-1])
    assert np.allclose(table["MAF_high"], edges[1:])
