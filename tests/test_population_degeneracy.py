"""Codon-degeneracy site lists for the WAP population-structure trees."""

from pathlib import Path

import pytest

from genetics.genomics.population.degeneracy import (
    codons_fold,
    fold_of,
    read_mask_folds,
    read_pvar_maf,
    write_degeneracy_sitelist,
)


def _write(path: Path, text: str) -> Path:
    path.write_text(text, encoding="utf-8")
    return path


def test_fold_of_scores_every_degeneracy_class():
    # Third codon positions of CTG, TTT, ATT and the first of AAA.
    assert fold_of("CTG", 2) == "4fold"
    assert fold_of("TTT", 2) == "2fold"
    assert fold_of("ATT", 2) == "3fold"
    assert fold_of("AAA", 0) == "0fold"


def test_fold_of_rejects_stops_and_ambiguity():
    assert fold_of("TAA", 0) is None
    assert fold_of("TGA", 2) is None
    assert fold_of("NNN", 1) is None
    assert fold_of("CTG", 3) is None


def test_codons_fold_reads_the_upper_cased_base():
    # VEP upper-cases exactly the edited base; the rest stay lower case.
    assert codons_fold("ctG/ctA") == "4fold"
    assert codons_fold("ccG/ccC") == "4fold"
    assert codons_fold("Aaa/Gaa") == "0fold"
    assert codons_fold("atT/atC") == "3fold"


def test_codons_fold_skips_rows_without_one_edited_base():
    assert codons_fold("-") is None
    assert codons_fold("ttt/ttc") is None
    assert codons_fold("AtG/AcG") is None
    assert codons_fold("ATG") is None


def test_read_mask_folds_keeps_unscored_rows(tmp_path):
    mask = _write(
        tmp_path / "A.coding_mask.tsv",
        "Uploaded_variation\tCodons\n"
        "1-100\tctG/ctA\n"
        "1-200\tAaa/Gaa\n"
        "1-300\t-\n"
        "1-400\tgtg/gtA\n",
    )
    table = read_mask_folds(mask)
    folds = dict(zip(table["Uploaded_variation"], table["fold"]))
    assert folds["1-100"] == "4fold"
    assert folds["1-200"] == "0fold"
    assert folds["1-300"] is None
    assert folds["1-400"] is None


def test_read_pvar_maf_reads_the_info_field(tmp_path):
    pvar = _write(
        tmp_path / "A_test.plink2.pvar",
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tINFO\n"
        "chr1A\t100\t1-100\tC\tT\tDP=10;MAF=0.08\n"
        "chr1A\t200\t1-200\tA\tG\tDP=10\n"
        "chr1A\t300\t1-300\tA\tG\tDP=10;MAF=0.02\n",
    )
    table = read_pvar_maf(pvar)
    maf = dict(zip(table["ID"], table["maf"]))
    assert maf == {"1-100": pytest.approx(0.08), "1-300": pytest.approx(0.02)}


def test_sitelist_joins_reference_coordinates_and_applies_filters(tmp_path):
    pvar = _write(
        tmp_path / "A_test.plink2.pvar",
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tINFO\n"
        "chr1A\t100\t1-100\tC\tT\tDP=10;MAF=0.20\n"
        "chr1A\t200\t1-200\tC\tT\tDP=10;MAF=0.01\n"
        "chr1A\t300\t1-300\tC\tT\tDP=10;MAF=0.30\n",
    )
    mask = _write(
        tmp_path / "A.coding_mask.tsv",
        "Uploaded_variation\tCodons\n"
        "1-100\tctG/ctA\n"
        "1-200\tctG/ctA\n"
        "1-300\tAaa/Gaa\n",
    )
    out = tmp_path / "wap.wholegenome.4fold.snplist"
    counts = write_degeneracy_sitelist(
        [pvar],
        [mask],
        out,
        fold="4fold",
        maf_min=0.05,
        universe_ids={"chr1A:100", "chr1A:200", "chr1A:300"},
    )
    assert counts["n_sites"] == 1
    assert counts["n_A"] == 1
    assert out.read_text().strip() == "chr1A:100"
    info = out.with_suffix(".info.tsv").read_text().splitlines()
    assert info[1].split("\t")[:2] == ["chr1A:100", "4fold"]


def test_sitelist_honours_the_pfile_universe(tmp_path):
    pvar = _write(
        tmp_path / "A_test.plink2.pvar",
        "#CHROM\tPOS\tID\tREF\tALT\tINFO\n"
        "chr1A\t100\t1-100\tC\tT\tMAF=0.20\n",
    )
    mask = _write(
        tmp_path / "A.coding_mask.tsv",
        "Uploaded_variation\tCodons\n1-100\tctG/ctA\n",
    )
    counts = write_degeneracy_sitelist(
        [pvar], [mask], tmp_path / "out.snplist", universe_ids={"chr1B:100"}
    )
    assert counts["n_sites"] == 0


def test_sitelist_rejects_mismatched_subgenomes(tmp_path):
    pvar = _write(
        tmp_path / "A_test.plink2.pvar",
        "#CHROM\tPOS\tID\tREF\tALT\tINFO\nchr1A\t100\t1-100\tC\tT\tMAF=0.20\n",
    )
    mask = _write(
        tmp_path / "B.coding_mask.tsv",
        "Uploaded_variation\tCodons\n1-100\tctG/ctA\n",
    )
    with pytest.raises(ValueError, match="subgenome mismatch"):
        write_degeneracy_sitelist([pvar], [mask], tmp_path / "out.snplist")
