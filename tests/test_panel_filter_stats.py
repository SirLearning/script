"""Step tables and figures of the release sample and f3 site filters."""

from pathlib import Path

import pandas as pd

from genetics.genomics.variant.panel_filter_stats import (
    ana_sample_filter_steps,
    ana_site_filter_steps,
    site_removed_breakdown,
    site_step_totals,
)


def _counts(chrom: str, sub_genome: str, values: tuple[int, int, int, int, int]) -> dict:
    keys = ("n_rows", "n_polymorphic", "n_mac", "n_mac_popdep", "n_pass")
    return {"chrom": chrom, "sub_genome": sub_genome, **dict(zip(keys, values))}


def _write_counts(tmp_path: Path) -> list[Path]:
    paths = []
    for row in (
        _counts("chr001", "A", (100, 80, 40, 30, 25)),
        _counts("chr003", "B", (50, 40, 20, 10, 9)),
    ):
        path = tmp_path / f"{row['chrom']}.counts.tsv"
        pd.DataFrame([row]).to_csv(path, sep="\t", index=False)
        paths.append(path)
    return paths


def test_step_totals_and_breakdown(tmp_path: Path):
    counts = pd.concat([pd.read_csv(p, sep="\t") for p in _write_counts(tmp_path)])
    totals = site_step_totals(counts)
    assert totals["n_remaining"].tolist() == [150, 120, 60, 40, 34]
    assert totals["n_removed"].tolist() == [0, 30, 60, 20, 6]
    breakdown = site_removed_breakdown(counts, "sub_genome")
    assert breakdown.loc["A"].tolist() == [25, 5, 10, 40, 20]
    assert int(breakdown.sum(axis=1).sum()) == 150


def test_steps_stop_at_popdep_without_het(tmp_path: Path):
    counts = pd.concat([pd.read_csv(p, sep="\t") for p in _write_counts(tmp_path)])
    counts["n_pass"] = counts["n_mac_popdep"]
    counts["het_filter"] = False
    totals = site_step_totals(counts)
    assert totals["step"].tolist()[-1] == "PopDep keep80"
    assert totals["n_remaining"].tolist() == [150, 120, 60, 40]
    breakdown = site_removed_breakdown(counts, "sub_genome")
    assert "Excess heterozygosity" not in breakdown.columns
    assert breakdown.loc["A", "Kept"] == 30


def test_steps_append_indel_removal(tmp_path: Path):
    counts = pd.concat([pd.read_csv(p, sep="\t") for p in _write_counts(tmp_path)])
    counts["n_pass"] = counts["n_mac_popdep"]
    counts["het_filter"] = False
    counts["n_snp"] = [28, 9]
    totals = site_step_totals(counts)
    assert totals["step"].tolist() == [
        "Input sites",
        "Polymorphic after sample filter",
        "MAC >= 5",
        "PopDep keep80",
        "Indels removed",
    ]
    assert totals["n_remaining"].tolist() == [150, 120, 60, 40, 37]
    assert totals["n_removed"].tolist()[-1] == 3
    breakdown = site_removed_breakdown(counts, "sub_genome")
    assert breakdown.loc["A", "Kept"] == 28
    assert breakdown.loc["A", "Indel"] == 2
    assert "Excess heterozygosity" not in breakdown.columns


def test_steps_append_fixed_f_het(tmp_path: Path):
    counts = pd.concat([pd.read_csv(p, sep="\t") for p in _write_counts(tmp_path)])
    counts["n_pass"] = counts["n_mac_popdep"]
    counts["het_filter"] = False
    counts["n_snp"] = [28, 9]
    counts["n_het"] = [20, 7]
    counts["f_panel"] = [0.6, 0.6]
    totals = site_step_totals(counts)
    assert totals["step"].tolist()[-2:] == ["Indels removed", "Excess het F=0.6, P > alpha"]
    assert totals["n_remaining"].tolist()[-2:] == [37, 27]
    assert totals["n_removed"].tolist()[-1] == 10
    breakdown = site_removed_breakdown(counts, "sub_genome")
    assert breakdown.loc["A", "Kept"] == 20
    assert breakdown.loc["A", "Excess heterozygosity"] == 8
    assert breakdown.loc["A", "Indel"] == 2


def test_site_and_sample_figures(tmp_path: Path):
    prefix = str(tmp_path / "all.variant.f3_filter")
    totals = ana_site_filter_steps(_write_counts(tmp_path), prefix, alpha=1e-6)
    assert totals["step"].iloc[-1] == "Excess het P > 1e-06"
    for suffix in ("steps.tsv", "by_chr.tsv", "by_subgenome.tsv", "steps.png", "by_chr.png", "by_subgenome.png"):
        assert Path(f"{prefix}.{suffix}").exists(), suffix

    steps = tmp_path / "steps.tsv"
    pd.DataFrame(
        {
            "sub_genome": ["A"] * 4,
            "step": ["input", "excluded_sample", "low_depth", "cohort"],
            "n_removed": [0, 1, 2, 3],
            "n_remaining": [10, 9, 7, 4],
        }
    ).to_csv(steps, sep="\t", index=False)
    composition = tmp_path / "composition.tsv"
    pd.DataFrame(
        {"sub_genome": ["A", "A"], "ploidy_class": ["hexaploid", "tetraploid"], "cohorts": ["WAP", "VMap3"], "n_samples": [3, 1]}
    ).to_csv(composition, sep="\t", index=False)
    sample_prefix = str(tmp_path / "all.sample.release_filter")
    ana_sample_filter_steps(steps, composition, sample_prefix)
    wide = pd.read_csv(f"{sample_prefix}.steps_wide.tsv", sep="\t")
    assert wide.loc[0, "Kept"] == 4
    assert wide.loc[0, "Not hexaploid / relative"] == 3
    assert Path(f"{sample_prefix}.steps.png").exists()
    assert Path(f"{sample_prefix}.kept_by_class.png").exists()
