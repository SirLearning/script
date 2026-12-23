"""v4_filtered: ploidy-clean sample removal and the missing-rate site cut."""

from pathlib import Path

import pandas as pd

from genetics.genomics.variant.panel_filter_stats import ana_v4_filter_stats
from infra.utils.io import count_data_lines
from infra.wheat.ref_v1 import get_ref_v1_name_subgenome


def test_refchr_name_subgenome_maps_arms_and_unplaced():
    for name, expected in {
        "chr1A": "A",
        "chr7D": "D",
        "chr4B": "B",
        "chrUn": "Others",
        "Mit": "Others",
        "Chl": "Others",
        "2": "A",
        "43": "Others",
    }.items():
        assert get_ref_v1_name_subgenome(name) == expected, name


def _counts_row(chrom: str, sg: str, before: int, passed: int, samples_after: int,
                geno_pass: int | None = None) -> dict:
    row = {
        "chrom": chrom,
        "sub_genome": sg,
        "n_sites_before": before,
        "n_sites_pass": passed,
        "n_samples_before": samples_after + 13,
        "n_samples_after": samples_after,
        "n_removed_samples": 13,
        "max_missing": 0.5,
    }
    if geno_pass is not None:
        row["n_sites_geno_pass"] = geno_pass
        row["n_sites_monomorphic"] = geno_pass - passed
    return row


def test_v4_stats_summarises_sites_and_drop_share(tmp_path: Path):
    counts_dir = tmp_path / "counts"
    counts_dir.mkdir()
    pd.DataFrame(
        [
            _counts_row("chr1A", "A", 1000, 990, 5709),
            _counts_row("chr1D", "D", 2000, 1900, 5270),
            _counts_row("chr2D", "D", 1000, 1000, 5270),
        ]
    ).to_csv(counts_dir / "all.counts.tsv", sep="\t", index=False)

    removed = pd.DataFrame(
        [
            {
                "Sample": "ABD_0042",
                "Subgenome": "D",
                "Study": "VMap3",
                "Study_detail": "VMap3 (unspecified)",
                "Population": "VMap3",
                "Ploidy_group": "AABB",
                "Evolution_class": "corrected AABB",
            }
        ]
    )
    removed_path = tmp_path / "D.v4_ploidy_absent.info.tsv"
    removed.to_csv(removed_path, sep="\t", index=False)

    prefix = str(tmp_path / "v4_filtered.v4_filter")
    summary = ana_v4_filter_stats(
        sorted(counts_dir.glob("*.counts.tsv")),
        [removed_path],
        prefix,
        max_missing=0.5,
    )

    by_sg = summary.set_index("sub_genome")
    assert int(by_sg.loc["A", "n_sites_before"]) == 1000
    assert int(by_sg.loc["A", "n_sites_pass"]) == 990
    assert int(by_sg.loc["D", "n_sites_before"]) == 3000
    assert int(by_sg.loc["D", "n_sites_pass"]) == 2900
    assert int(by_sg.loc["D", "n_samples_after"]) == 5270
    # 100 of 3000 D sites dropped by the missing cut.
    assert abs(float(by_sg.loc["D", "frac_dropped"]) - 100 / 3000) < 1e-12

    assert (tmp_path / f"{prefix}.by_chr.tsv").exists()
    assert (tmp_path / f"{prefix}.by_subgenome.tsv").exists()
    assert (tmp_path / f"{prefix}.by_subgenome.png").exists()
    removed_out = pd.read_csv(f"{prefix}.removed_samples.tsv", sep="\t")
    assert removed_out["Sample"].tolist() == ["ABD_0042"]


def test_v4_stats_rejects_missing_columns(tmp_path: Path):
    bad = tmp_path / "bad.counts.tsv"
    bad.write_text("chrom\tsub_genome\tn_sites_before\nchr1A\tA\t10\n", encoding="utf-8")
    try:
        ana_v4_filter_stats([bad], [], "x")
    except Exception as exc:  # DataLoadError from infra.utils.errors.fail
        assert "v4 counts lack columns" in str(exc)
    else:
        raise AssertionError("expected a failure for a counts table without the v4 columns")


def _psam_samples(path: Path) -> list[str]:
    return [
        line.split()[0]
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.startswith("#")
    ]


def test_ploidy_absent_list_matches_the_operator_overrides():
    """The 13 AABBDD->AABB and 5 AABB->AA overrides drive the D and B removals."""
    from genetics.germplasm.sample.study_anno import (
        load_germplasm_study_table,
        ploidy_absent_samples,
    )

    json_path = Path(
        "/data/home/tusr1/01projects/vmap4/00data/07germplasm/anno_merged_layer2_germplasm.json"
    )
    d_psam = Path(
        "/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v3_refchr/chr1D.plink2.psam"
    )
    b_psam = Path(
        "/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v3_refchr/chr1B.plink2.psam"
    )
    if not (json_path.exists() and d_psam.exists() and b_psam.exists()):
        return  # annotation or panel not mounted; synthetic tests cover the logic
    table = load_germplasm_study_table(json_path)

    d_absent = set(ploidy_absent_samples(table, "D", _psam_samples(d_psam)))
    b_absent = set(ploidy_absent_samples(table, "B", _psam_samples(b_psam)))
    assert d_absent == {
        "ABD_0042", "ABD_0298", "ABD_0315", "ABD_0317", "JZ174",
        "P1499A", "P1508A", "P1567A", "P1568A", "P1581A", "P1613A",
        "P1828A", "P2029A",
    }
    assert b_absent == {"AB_0043", "AB_0092", "AB_0144", "AB_0205", "WE092A"}
    # A never loses a sample, and the unplaced contigs are not judged.
    assert ploidy_absent_samples(table, "A", _psam_samples(b_psam)) == []
    assert ploidy_absent_samples(table, "Others", _psam_samples(b_psam)) == []


def test_count_data_lines_skips_pvar_header(tmp_path: Path):
    """A pvar has 11 ## lines plus #CHROM; only the data rows must be counted."""
    pvar = tmp_path / "x.plink2.pvar"
    pvar.write_text(
        "".join(f"##INFO=<ID=K{i},Number=1,Type=Integer>\n" for i in range(11))
        + "#CHROM\tPOS\tID\tREF\tALT\n"
        + "".join(f"chr1A\t{i}\t1-{i}\tA\tT\n" for i in range(5)),
        encoding="utf-8",
    )
    assert count_data_lines(pvar) == 5
    assert count_data_lines(pvar, skip_prefix=None) == 17


def test_published_v4_counts_match_source_n_het():
    """Published v4 n_sites_before must equal the source n_het sum, not wc -l - 1."""
    counts_dir = Path(
        "/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/process/v3_filtered/variant"
    )
    v4_info = Path(
        "/data1/dazheng_tusr1/vmap4.VCF.v1/test_plink/stats/v4_filtered/info/"
        "v4_filtered.v4_filter.by_chr.tsv"
    )
    if not (counts_dir.exists() and v4_info.exists()):
        return  # publish tree not mounted
    src = sum(
        int(pd.read_csv(p, sep="\t")["n_het"].iloc[0])
        for p in sorted(counts_dir.glob("chr*.f3_filter.counts.tsv"))
    )
    published = int(pd.read_csv(v4_info, sep="\t")["n_sites_before"].sum())
    # 1,241,313,921 on the current release panel; the recount removed the
    # 11-per-chromosome header overcount (23 chromosomes = 253).
    assert published == src


def test_v4_stats_reports_mac_step_separately(tmp_path: Path):
    """Missing-rate and MAC steps are attributed separately when columns exist."""
    counts_dir = tmp_path / "counts"
    counts_dir.mkdir()
    pd.DataFrame(
        [
            _counts_row("chr1A", "A", 1000, 900, 5470, geno_pass=1000 - 50),
            _counts_row("chr2A", "A", 1000, 950, 5470, geno_pass=1000 - 20),
        ]
    ).to_csv(counts_dir / "all.counts.tsv", sep="\t", index=False)

    prefix = str(tmp_path / "v4_filtered.v4_filter")
    summary = ana_v4_filter_stats(
        sorted(counts_dir.glob("*.counts.tsv")), [], prefix, min_mac=1
    ).set_index("sub_genome")

    assert int(summary.loc["A", "n_sites_before"]) == 2000
    assert int(summary.loc["A", "n_sites_geno_pass"]) == 1930
    assert int(summary.loc["A", "n_sites_pass"]) == 1850
    # 80 sites lost to the MAC floor (monomorphic after sample removal).
    assert int(summary.loc["A", "n_sites_monomorphic"]) == 80
    assert int(summary.loc["A", "n_sites_dropped"]) == 150
