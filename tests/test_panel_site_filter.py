"""All-sample MAC, PopDep and excess-het filters on a pvar INFO field."""

from pathlib import Path

import pandas as pd

from genetics.genomics.variant.panel_site_filter import (
    filter_gcount_panel,
    filter_pvar_panel,
    load_half_open_intervals,
    position_in_intervals,
    write_excess_het_keep_ids,
    write_maf_above_ids,
)


def test_position_uses_half_open_bed(tmp_path: Path):
    bed = tmp_path / "keep.bed"
    bed.write_text("1\t10\t20\n1\t18\t25\n", encoding="utf-8")
    intervals = load_half_open_intervals(bed)
    starts = [start for start, _end in intervals]
    # 1-based 11..25 are inside the merged [10, 25).
    assert position_in_intervals(11, starts, intervals)
    assert position_in_intervals(25, starts, intervals)
    assert not position_in_intervals(10, starts, intervals)
    assert not position_in_intervals(26, starts, intervals)


def test_filter_keeps_mac_popdep_and_nonexcess_het(tmp_path: Path):
    bed = tmp_path / "keep.bed"
    # 0-based [10, 30) covers 1-based positions 11..30.
    bed.write_text("1\t10\t30\n", encoding="utf-8")
    pvar = tmp_path / "sites.pvar"
    pvar.write_text(
        "\n".join(
            [
                "#CHROM\tPOS\tID\tREF\tALT\tINFO",
                # MAC 10, no het, inside the BED: keep.
                "1\t15\tkeep\tA\tC\tAC=90,10;HT=0;NZ=100",
                # MAC 10, every allele in a heterozygote, inside the BED: drop.
                "1\t16\texcess\tA\tC\tAC=90,10;HT=10;NZ=100",
                # MAC 2: drop before PopDep.
                "1\t17\tlowmac\tA\tC\tAC=98,2;HT=0;NZ=100",
                # MAC 10, no het, outside the PopDep BED: drop.
                "1\t40\toutside\tA\tC\tAC=90,10;HT=0;NZ=100",
                # Panel pass, not on this chromosome's exon. A same-coordinate
                # interval on chromosome 2 must not count.
                "1\t22\totherarm\tA\tC\tAC=90,10;HT=0;NZ=100",
                # Missing AC: counted as bad, not kept.
                "1\t18\tbad\tA\tC\tHT=0;NZ=100",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    ids = tmp_path / "pass.ids"
    exon_ids = tmp_path / "exon.ids"
    exon_bed = tmp_path / "exon.bed"
    # 1-based position 15 is inside chrom 1 [14, 16). Chrom 2 [21, 23)
    # covers position 22 but must not mark the chrom-1 site as exon.
    exon_bed.write_text("1\t14\t16\n2\t21\t23\n", encoding="utf-8")
    counts = tmp_path / "counts.tsv"
    stats = filter_pvar_panel(
        pvar,
        bed,
        f_panel=0.99,
        output_ids=ids,
        output_counts=counts,
        output_exon_ids=exon_ids,
        exon_bed_path=exon_bed,
        chrom="1",
        min_mac=5,
        alpha=1e-6,
    )
    assert ids.read_text(encoding="utf-8").split() == ["keep", "otherarm"]
    assert exon_ids.read_text(encoding="utf-8").split() == ["keep"]
    assert stats["n_exon"] == 1
    assert stats["n_rows"] == 6
    assert stats["n_bad_info"] == 1
    assert stats["n_mac"] == 4
    assert stats["n_mac_popdep"] == 3
    assert stats["n_pass"] == 2


def test_gcount_filter_uses_kept_sample_counts(tmp_path: Path):
    bed = tmp_path / "keep.bed"
    bed.write_text("1\t10\t30\n", encoding="utf-8")
    gcount = tmp_path / "sub.gcount"
    gcount.write_text(
        "\n".join(
            [
                "#CHROM\tPOS\tID\tHOM_REF_CT\tHET_REF_ALT_CTS\tTWO_ALT_GENO_CTS",
                # MAC 10 from hom-alt, inside: keep.
                "1\t15\tkeep\t95\t0\t5",
                # MAC 10, all het: excess, drop.
                "1\t16\texcess\t90\t10\t0",
                # Monomorphic in the kept samples.
                "1\t17\tmono\t100\t0\t0",
                # MAC 2 (minor is REF): drop at MAC.
                "1\t18\tlowmac\t1\t0\t99",
                # MAC 10, outside the BED.
                "1\t40\toutside\t95\t0\t5",
                # Minor allele is REF, MAC 6, inside: keep.
                "1\t30\trefminor\t3\t0\t97",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    ids = tmp_path / "pass.ids"
    counts = tmp_path / "counts.tsv"
    stats = filter_gcount_panel(
        gcount,
        bed,
        f_panel=0.99,
        output_ids=ids,
        output_counts=counts,
        chunk_size=2,
        labels={"chrom": "chr001", "sub_genome": "A"},
    )
    assert ids.read_text(encoding="utf-8").split() == ["keep", "refminor"]
    assert stats["n_rows"] == 6
    assert stats["n_polymorphic"] == 5
    assert stats["n_mac"] == 4
    assert stats["n_mac_popdep"] == 3
    assert stats["n_pass"] == 2
    table = pd.read_csv(counts, sep="\t")
    assert table.loc[0, "chrom"] == "chr001"
    assert table.loc[0, "n_pass"] == 2

    no_het = filter_gcount_panel(
        gcount,
        bed,
        f_panel=None,
        output_ids=ids,
        output_counts=counts,
        chunk_size=2,
    )
    assert ids.read_text(encoding="utf-8").split() == ["keep", "excess", "refminor"]
    assert no_het["n_pass"] == no_het["n_mac_popdep"] == 3
    assert not no_het["het_filter"]


def test_excess_het_keep_drops_only_the_tail(tmp_path: Path):
    gcount = tmp_path / "sites.gcount"
    gcount.write_text(
        "\n".join(
            [
                "POS\tID\tHOM_REF_CT\tHET_REF_ALT_CTS\tTWO_ALT_GENO_CTS",
                # H = 0: not an excess-het candidate.
                "15\tkeep\t90\t0\t10",
                # Every called sample is heterozygous, so the tail is far below 1e-6.
                "16\texcess\t0\t100\t0",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    out = tmp_path / "keep.ids"
    n_keep = write_excess_het_keep_ids(gcount, out, f_panel=0.6, alpha=1e-6)
    assert n_keep == 1
    assert out.read_text(encoding="utf-8").split() == ["keep"]


def test_maf_filter_is_strict(tmp_path: Path):
    afreq = tmp_path / "sites.afreq"
    afreq.write_text(
        "#CHROM\tID\tREF\tALT\tALT_FREQS\tOBS_CT\n"
        "1\tat\tA\tC\t0.01\t1000\n"
        "1\tabove\tA\tC\t0.02\t1000\n"
        "1\thigh\tA\tC\t0.99\t1000\n",
        encoding="utf-8",
    )
    out = tmp_path / "common.ids"
    n_keep = write_maf_above_ids(afreq, out, min_maf=0.01)
    assert n_keep == 1
    assert out.read_text(encoding="utf-8").split() == ["above"]
