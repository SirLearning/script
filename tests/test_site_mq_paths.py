"""Site-MQ reference path resolution."""

from pathlib import Path

from genetics.genomics.variant.mq import site_mq_ref_bgz_path, site_mq_store_dir


def test_site_mq_store_dir_prefers_root(tmp_path: Path):
    (tmp_path / "chr001.site_mq.ref.txt.bgz").write_bytes(b"")
    nested = tmp_path / "reference"
    nested.mkdir()
    (nested / "chr001.site_mq.ref.txt.gz").write_bytes(b"")

    assert site_mq_store_dir(tmp_path) == tmp_path
    assert site_mq_ref_bgz_path("chr001", tmp_path) == tmp_path / "chr001.site_mq.ref.txt.bgz"


def test_site_mq_store_dir_falls_back_to_reference(tmp_path: Path):
    nested = tmp_path / "reference"
    nested.mkdir()
    (nested / "chr002.site_mq.ref.txt.gz").write_bytes(b"")

    assert site_mq_store_dir(tmp_path) == nested
