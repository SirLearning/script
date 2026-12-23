"""PopDep grid directory resolution."""

from pathlib import Path

from genetics.genomics.variant.popdep import popdep_chr_ref_bgz_path, popdep_grid_dir


def test_popdep_grid_dir_prefers_site(tmp_path: Path):
    site = tmp_path / "site"
    site.mkdir()
    (site / "chr001.popdep.txt.bgz").write_bytes(b"")
    (tmp_path / "variant").mkdir()

    assert popdep_grid_dir(tmp_path) == site
    assert popdep_chr_ref_bgz_path(tmp_path, 1) == site / "chr001.popdep.txt.bgz"


def test_popdep_grid_dir_falls_back_to_variant(tmp_path: Path):
    variant = tmp_path / "variant"
    variant.mkdir()

    assert popdep_grid_dir(tmp_path) == variant
    assert popdep_chr_ref_bgz_path(tmp_path, 2) == variant / "chr002.popdep.txt.bgz"
