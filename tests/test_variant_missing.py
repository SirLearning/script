"""Per-site missing-rate distribution from a PLINK2 ``.vmiss`` table."""

from pathlib import Path

import numpy as np
import pandas as pd

from genetics.genomics.variant.miss import ana_variant_missing


def _write_vmiss(path: Path, rates: list[float]) -> None:
    lines = ["#CHROM\tID\tMISSING_CT\tOBS_CT\tF_MISS"]
    for idx, rate in enumerate(rates):
        obs = 100
        miss = int(round(rate * obs))
        lines.append(f"0\t0-{idx + 1}\t{miss}\t{obs}\t{rate:.6g}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def test_variant_missing_writes_thresholds_and_panels(tmp_path: Path):
    # Most sites are clean, a handful are badly missing; the p95/p99 must follow.
    rates = [0.0] * 80 + [0.01] * 10 + [0.15] * 5 + [0.55] * 3 + [0.85] * 2
    vmiss = tmp_path / "A.info.vmiss"
    _write_vmiss(vmiss, rates)

    prefix = str(tmp_path / "A.variant.miss")
    ana_variant_missing(str(vmiss), prefix)

    th = pd.read_csv(f"{prefix}.th.tsv", sep="\t").iloc[0]
    assert int(th["n_variants"]) == len(rates)
    assert int(th["n_F_MISS_gt_0.1"]) == 10  # 5 x 0.15, 3 x 0.55, 2 x 0.85
    assert int(th["n_F_MISS_gt_0.5"]) == 5
    assert int(th["n_F_MISS_gt_0.8"]) == 2
    assert int(th["n_F_MISS_gt_0.01"]) == 10
    assert np.isclose(th["frac_complete"], 80 / len(rates))
    assert np.isclose(th["median_F_MISS"], 0.0)

    info = pd.read_csv(f"{prefix}.info.tsv", sep="\t")
    assert len(info) == len(rates)
    assert "F_MISS" in info.columns

    for suffix in ("dist.png", "dist.logy.png", "dist.zoom0.2.png", "ecdf.png"):
        assert (tmp_path / f"A.variant.miss.{suffix}").exists(), suffix
