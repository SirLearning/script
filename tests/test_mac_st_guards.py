from pathlib import Path
from unittest.mock import patch

import numpy as np
import pytest

from scripts import mac_st_extract
from scripts.mac_st_analyze import bh_adjust, panel_genotypes, site_counts
from scripts.mac_st_batch import BATCH_FIELDS, PU_RUNLANE_RE, _norm_platform
from scripts.mac_st_guard import RUN_ROOT, require_new_output, require_single_chr001


def test_only_chr001_is_allowed():
    assert require_single_chr001(["chr001"]) == "chr001"
    for bad in ([], ["chr003"], ["chr001", "chr011"], ["chr001", "chr001"], [""]):
        with pytest.raises(ValueError):
            require_single_chr001(bad)


def test_output_must_be_new_real_path_under_dedicated_run():
    new = require_new_output(RUN_ROOT / "work" / "guard_test_new_output.tsv")
    assert new.is_relative_to(RUN_ROOT)
    with pytest.raises(FileExistsError):
        require_new_output(RUN_ROOT / "logs" / "vcf_stat_before.tsv")
    with pytest.raises(ValueError):
        require_new_output(Path("/tmp/mac_st_guard_outside.tsv"))
    with pytest.raises(ValueError):
        require_new_output(RUN_ROOT)


def test_output_symlink_is_rejected():
    target = RUN_ROOT / "work" / "guard_test_symlink_target.tsv"
    with patch.object(Path, "is_symlink", return_value=True):
        with pytest.raises(ValueError, match="symlink"):
            require_new_output(target)


def test_bh_uses_only_the_tested_mask_size():
    # The excluded 0.02 must not inflate the BH multiplicity.
    p = np.asarray([0.01, 0.02, 0.5], dtype=float)
    tested = np.asarray([True, False, True], dtype=bool)
    q = bh_adjust(p, tested)
    assert q[0] == pytest.approx(0.02)
    assert q[1] == pytest.approx(1.0)
    assert q[2] == pytest.approx(0.5)


def test_bh_is_monotone_in_p_order():
    p = np.asarray([0.04, 0.001, 0.02, 0.1])
    tested = np.ones(4, dtype=bool)
    q = bh_adjust(p, tested)
    order = np.argsort(p)
    assert np.all(np.diff(q[order]) >= -1e-15)
    assert np.all(q >= p - 1e-15)
    assert np.all(q <= 1.0)


def test_panel_genotype_recount_uses_only_called_bed_genotypes():
    # BED GT codes: 0 hom ALT, 1 missing, 2 het, 3 hom REF.
    gt = np.asarray([
        [0, 2, 3, 1],
        [2, 2, 2, 2],
        [3, 3, 3, 3],
    ], dtype=np.uint8)
    an, ac, mac = panel_genotypes(gt)
    assert an.tolist() == [6, 8, 8]
    assert ac.tolist() == [3, 4, 0]
    assert mac.tolist() == [3, 4, 0]


def test_site_counts_are_recount_not_frame_values():
    d = np.asarray([3, 2, 0, 4], dtype=np.int64)
    a = np.asarray([1, 0, 0, 2], dtype=np.int64)
    carriers = np.asarray([True, False, False, True], dtype=bool)
    D, A, R, M, nc = site_counts(d, a, carriers)
    assert (D, A, R, M, nc) == (9, 3, 6, 3, 2)


def test_study_source_is_not_an_allowed_batch_field():
    assert "study_source" not in BATCH_FIELDS
    assert set(BATCH_FIELDS) <= {"platform", "platform_norm", "run_lane"}


def test_extraction_parser_defaults_to_chr001_and_rejects_other_arms():
    base = [
        "--out-npz", "x.npz", "--out-sites", "x.tsv",
        "--out-samples", "x.txt", "--out-meta", "x.json",
        "--work-dir", "xwork",
    ]
    args = mac_st_extract.build_parser().parse_args(base)
    assert args.arms == "chr001"
    assert require_single_chr001([args.arms]) == "chr001"
    with pytest.raises(ValueError):
        mac_st_extract.main(base + ["--arms", "chr003"])


def test_batch_platform_normalization_and_run_lane_parsing():
    assert _norm_platform("illumina") == "ILLUMINA"
    assert _norm_platform("ILLUMINA") == "ILLUMINA"
    assert _norm_platform("IL") == "IL"
    assert _norm_platform("") == ""
    assert _norm_platform(None) == ""

    match = PU_RUNLANE_RE.match("190220_I6_V300015154_L3_WHEpdvRAABE-501")
    assert match is not None
    assert match.group("run") == "190220_I6_V300015154"
    assert match.group("lane") == "3"
    match2 = PU_RUNLANE_RE.match("EXC_PE_300bp_AB061DABXX_CGATGT_L6")
    assert match2 is not None
    assert match2.group("run") == "EXC_PE_300bp_AB061DABXX_CGATGT"
    assert match2.group("lane") == "6"
    assert PU_RUNLANE_RE.match("ABD_0002") is None
