"""GCTA/PLINK2 GRM loading and QC checks."""

import numpy as np
import pandas as pd
import pytest

from genetics.genomics.sample.grm import expand_lower_triangle, load_gcta_grm, run_grm_checks


def _write_grm(prefix, ids, matrix, n_values=None):
    values = []
    for i in range(len(ids)):
        values.extend(matrix[i, : i + 1])
    np.asarray(values, dtype=np.float32).tofile(f"{prefix}.grm.bin")
    if n_values is not None:
        np.asarray(n_values, dtype=np.float32).tofile(f"{prefix}.grm.N.bin")
    with open(f"{prefix}.grm.id", "w", encoding="utf-8") as handle:
        for sample in ids:
            handle.write(f"0\t{sample}\n")


def test_load_and_expand_gcta_grm(tmp_path):
    ids = ["S1", "S2", "S3"]
    matrix = np.array(
        [
            [1.0, 0.2, -0.1],
            [0.2, 1.1, 0.3],
            [-0.1, 0.3, 0.9],
        ]
    )
    _write_grm(tmp_path / "test", ids, matrix, [3, 3, 3, 3, 3, 3])
    got_ids, values, n_values = load_gcta_grm(tmp_path / "test")
    assert got_ids == ids
    assert n_values is not None and np.allclose(n_values, 3)
    expanded = expand_lower_triangle(values, len(ids))
    assert np.allclose(expanded, matrix)
    assert np.array_equal(expanded, expanded.T)


def test_expand_rejects_wrong_entry_count():
    with pytest.raises(ValueError):
        expand_lower_triangle(np.array([1.0, 0.0, 1.0], dtype=np.float32), 3)


def _write_marker_inputs(tmp_path):
    bim = tmp_path / "markers.bim"
    bim.write_text(
        "chr1A\t1-100\t0\t100\tA\tG\n"
        "chr1A\t1-200\t0\t200\tC\tT\n",
        encoding="utf-8",
    )
    afreq = tmp_path / "markers.afreq"
    afreq.write_text(
        "#CHROM\tID\tREF\tALT\tPROVISIONAL_REF?\tALT_FREQS\tOBS_CT\n"
        "chr1A\t1-100\tA\tG\tY\t0.2\t10\n"
        "chr1A\t1-200\tC\tT\tY\t0.3\t10\n",
        encoding="utf-8",
    )
    vmiss = tmp_path / "markers.vmiss"
    vmiss.write_text(
        "#CHROM\tID\tMISSING_CT\tOBS_CT\tF_MISS\n"
        "chr1A\t1-100\t1\t20\t0.05\n"
        "chr1A\t1-200\t2\t20\t0.1\n",
        encoding="utf-8",
    )
    return bim, afreq, vmiss


def _write_candidate_groups(tmp_path, marker_bim):
    rows = {
        "A": marker_bim.read_text(encoding="utf-8"),
        "B": "chr1B\t3-300\t0\t300\tA\tG\n",
        "D": "chr1D\t5-500\t0\t500\tA\tG\n",
    }
    groups = {}
    for group, text in rows.items():
        path = tmp_path / f"candidate.{group}.bim"
        path.write_text(text, encoding="utf-8")
        groups[group] = path
    return groups


def _rare_id_map(rare_a_id="1-999"):
    return {"A": rare_a_id, "B": "3-999", "D": "5-999"}


def _write_rare_groups(tmp_path, rare_a_id="1-999"):
    ids = _rare_id_map(rare_a_id)
    groups = {}
    for group, value in ids.items():
        path = tmp_path / f"rare.{group}.extract"
        path.write_text(value + "\n", encoding="utf-8")
        groups[group] = [path]
    return groups


def _exact_only_id(raw_id):
    prefix, pos = raw_id.split("-")
    return f"{prefix}-{int(pos) - 1}"


def _write_rare_allele_bims(tmp_path, rare_ids):
    chroms = {"A": "chr1A", "B": "chr1B", "D": "chr1D"}
    paths = {}
    for group, raw_id in rare_ids.items():
        rows = []
        for value in (raw_id, _exact_only_id(raw_id)):
            prefix, pos = value.split("-")
            rows.append(f"{chroms[group]}\t{value}\t0\t{pos}\tA\tG\n")
        path = tmp_path / f"rare.{group}.analysis.bim"
        path.write_text("".join(rows), encoding="utf-8")
        paths[group] = path
    return paths


def _write_exact_inputs(tmp_path, rare_ids):
    chroms = {"A": "chr1A", "B": "chr1B", "D": "chr1D"}
    coding_masks = {"A": "plof_high", "B": "protein_altering", "D": "protein_altering"}
    variant_sets = {}
    wap_counts = {}
    wgs_counts = {}
    exclude_rows = ["file\tID\tgene\tconsequence\tcodons\n"]
    for group, raw_id in rare_ids.items():
        values = (raw_id, _exact_only_id(raw_id))
        vs_path = tmp_path / f"{group}.variant_sets.tsv"
        vs_path.write_text(
            "ID\tGene\tcoding_mask\n"
            + "".join(
                f"{value}\tTraesCS1{group}02G000100\t{coding_masks[group]}\n"
                for value in values
            ),
            encoding="utf-8",
        )
        wap_path = tmp_path / f"{group}.assoc.acount"
        wgs_path = tmp_path / f"{group}.wgs_core.acount"
        header = "#CHROM\tID\tREF\tALT\tALT_CTS\tOBS_CT\n"
        rows = "".join(
            f"{chroms[group]}\t{value}\tA\tG\t1\t1000\n" for value in values
        )
        wap_path.write_text(header + rows, encoding="utf-8")
        wgs_path.write_text(header + rows, encoding="utf-8")
        variant_sets[group] = vs_path
        wap_counts[group] = wap_path
        wgs_counts[group] = wgs_path
        exclude_rows.append(
            f"{group}.variant_sets.tsv\t{_exact_only_id(raw_id)}\t"
            f"TraesCS1{group}02G000100\tprotein_altering\tAAA\n"
        )
    exclude_path = tmp_path / "N_codon_rows.tsv"
    exclude_path.write_text("".join(exclude_rows), encoding="utf-8")
    return {
        "rare_exact_variant_sets": variant_sets,
        "rare_exact_wap_counts": wap_counts,
        "rare_exact_wgs_counts": wgs_counts,
        "rare_exact_exclude_path": exclude_path,
    }


def test_run_grm_checks_passes_synthetic_matrix(tmp_path):
    ids = ["S1", "S2", "S3"]
    matrix = np.eye(3)
    matrix[0, 1] = matrix[1, 0] = 0.1
    _write_grm(tmp_path / "wap.grm", ids, matrix, [2, 2, 2, 2, 2, 2])
    keep = tmp_path / "keep.txt"
    keep.write_text("#IID\nS1\nS2\nS3\n", encoding="utf-8")
    bim, afreq, vmiss = _write_marker_inputs(tmp_path)
    candidate_bims = _write_candidate_groups(tmp_path, bim)
    rare_ids = _rare_id_map()
    rare_groups = _write_rare_groups(tmp_path)
    rare_allele_bims = _write_rare_allele_bims(tmp_path, rare_ids)
    exact_inputs = _write_exact_inputs(tmp_path, rare_ids)

    failed = run_grm_checks(
        tmp_path / "wap.grm",
        keep,
        bim,
        afreq,
        vmiss,
        candidate_bims,
        rare_groups,
        tmp_path / "check.tsv",
        tmp_path / "markers.tsv",
        tmp_path / "matrix.tsv",
        expected_sample_count=3,
        expected_candidate_markers=4,
        maf_min=0.05,
        miss_max=0.2,
        eig_tolerance=1e-5,
        rare_allele_bims=rare_allele_bims,
        **exact_inputs,
    )
    assert failed == 0
    checks = pd.read_csv(tmp_path / "check.tsv", sep="\t")
    assert set(checks["status"]) == {"pass"}
    assert {
        "keep_header_is_IID",
        "keep_id_count",
        "grm_id_line_count",
        "grm_id_has_no_header",
        "grm_id_two_columns",
        "sample_id_order_matches_expected",
        "sample_id_match_expected",
        "candidate_prefix_chrom_map_A",
        "rare_prefixes_match_candidate_A",
        "arm_id_example_2_82978",
        "marker_ids_parse_as_chrompos",
        "marker_prefixes_covered_by_rare_scheme",
        "marker_arm_to_ref_matches_bim",
        "marker_prefix_chrom_matches_candidate",
        "candidate_arm_to_ref_matches_bim_A",
        "rare_allele_source_arm_to_ref_matches_bim_A",
        "grm_rank",
        "grm_rank_with_identity",
        "rare_allele_source_ids_found_A",
        "rare_exact_ids_found_A",
        "final_rare_position_overlap_A",
        "final_rare_allele_overlap_A",
        "rare_exact_position_overlap_A",
        "rare_exact_allele_overlap_A",
    } <= set(checks["check"])
    by_name = checks.set_index("check")
    assert int(by_name.loc["rare_exact_pre_ids_A", "value"]) == 2
    assert int(by_name.loc["rare_exact_eligible_ids_A", "value"]) == 1
    assert int(by_name.loc["rare_exact_removed_by_exclude_A", "value"]) == 1
    assert int(by_name.loc["rare_exact_pre_not_in_extracts_A", "value"]) == 1
    assert int(by_name.loc["rare_exact_ids_found_A", "value"]) == 2
    assert int(by_name.loc["grm_rank", "value"]) == 3
    assert int(by_name.loc["grm_rank_with_identity", "value"]) == 3
    markers = pd.read_csv(tmp_path / "markers.tsv", sep="\t")
    assert list(markers["ID"]) == ["1-100", "1-200"]
    assert markers["MAF"].tolist() == pytest.approx([0.2, 0.3])
    assert (tmp_path / "matrix.tsv").exists()


def test_run_grm_checks_flags_non_psd(tmp_path):
    ids = ["S1", "S2"]
    _write_grm(tmp_path / "wap.grm", ids, np.array([[1.0, 1.2], [1.2, 1.0]]), [2, 2, 2])
    keep = tmp_path / "keep.txt"
    keep.write_text("#IID\nS1\nS2\n", encoding="utf-8")
    bim, afreq, vmiss = _write_marker_inputs(tmp_path)
    candidate_bims = _write_candidate_groups(tmp_path, bim)
    rare_ids = _rare_id_map()
    rare_groups = _write_rare_groups(tmp_path)
    rare_allele_bims = _write_rare_allele_bims(tmp_path, rare_ids)
    exact_inputs = _write_exact_inputs(tmp_path, rare_ids)

    failed = run_grm_checks(
        tmp_path / "wap.grm",
        keep,
        bim,
        afreq,
        vmiss,
        candidate_bims,
        rare_groups,
        tmp_path / "check.tsv",
        tmp_path / "markers.tsv",
        tmp_path / "matrix.tsv",
        expected_sample_count=2,
        expected_candidate_markers=4,
        rare_allele_bims=rare_allele_bims,
        **exact_inputs,
    )
    assert failed == 1
    checks = pd.read_csv(tmp_path / "check.tsv", sep="\t")
    psd = checks.loc[checks["check"] == "grm_positive_semidefinite"].iloc[0]
    assert psd["status"] == "fail"


def test_run_grm_checks_requires_keep_header(tmp_path):
    ids = ["S1", "S2", "S3"]
    _write_grm(tmp_path / "wap.grm", ids, np.eye(3), [2, 2, 2, 2, 2, 2])
    keep = tmp_path / "keep.txt"
    keep.write_text("S1\nS2\nS3\n", encoding="utf-8")
    bim, afreq, vmiss = _write_marker_inputs(tmp_path)
    candidate_bims = _write_candidate_groups(tmp_path, bim)
    rare_ids = _rare_id_map()
    rare_groups = _write_rare_groups(tmp_path)
    rare_allele_bims = _write_rare_allele_bims(tmp_path, rare_ids)
    exact_inputs = _write_exact_inputs(tmp_path, rare_ids)

    failed = run_grm_checks(
        tmp_path / "wap.grm",
        keep,
        bim,
        afreq,
        vmiss,
        candidate_bims,
        rare_groups,
        tmp_path / "check.tsv",
        tmp_path / "markers.tsv",
        tmp_path / "matrix.tsv",
        expected_sample_count=3,
        expected_candidate_markers=4,
        rare_allele_bims=rare_allele_bims,
        **exact_inputs,
    )
    assert failed == 1
    checks = pd.read_csv(tmp_path / "check.tsv", sep="\t")
    header = checks.loc[checks["check"] == "keep_header_is_IID"].iloc[0]
    assert header["status"] == "fail"


def test_run_grm_checks_flags_rare_prefix_mismatch(tmp_path):
    ids = ["S1", "S2", "S3"]
    _write_grm(tmp_path / "wap.grm", ids, np.eye(3), [2, 2, 2, 2, 2, 2])
    keep = tmp_path / "keep.txt"
    keep.write_text("#IID\nS1\nS2\nS3\n", encoding="utf-8")
    bim, afreq, vmiss = _write_marker_inputs(tmp_path)
    candidate_bims = _write_candidate_groups(tmp_path, bim)
    rare_ids = _rare_id_map("2-999")
    rare_groups = _write_rare_groups(tmp_path, rare_a_id="2-999")
    rare_allele_bims = _write_rare_allele_bims(tmp_path, rare_ids)
    # Arm 2 is chr1A with ref_start 471,304,005; local positions 999/998 must
    # map to 471,305,004/471,305,003.  This isolates the prefix mismatch from
    # the authoritative arm-to-reference coordinate check.
    rare_allele_bims["A"].write_text(
        "chr1A\t2-999\t0\t471305004\tA\tG\n"
        "chr1A\t2-998\t0\t471305003\tA\tG\n",
        encoding="utf-8",
    )
    exact_inputs = _write_exact_inputs(tmp_path, rare_ids)

    failed = run_grm_checks(
        tmp_path / "wap.grm",
        keep,
        bim,
        afreq,
        vmiss,
        candidate_bims,
        rare_groups,
        tmp_path / "check.tsv",
        tmp_path / "markers.tsv",
        tmp_path / "matrix.tsv",
        expected_sample_count=3,
        expected_candidate_markers=4,
        rare_allele_bims=rare_allele_bims,
        **exact_inputs,
    )
    assert failed == 3
    checks = pd.read_csv(tmp_path / "check.tsv", sep="\t")
    by_name = checks.set_index("check")["status"]
    assert by_name["rare_prefixes_match_candidate_A"] == "fail"
    assert by_name["marker_prefixes_covered_by_rare_scheme"] == "fail"
    assert by_name["rare_allele_source_known_prefixes_A"] == "fail"
    assert by_name["rare_allele_source_arm_to_ref_matches_bim_A"] == "pass"


@pytest.mark.parametrize(
    ("rare_alleles", "allele_overlap_status", "allele_mismatch_status"),
    [
        ("A\tG", "fail", "pass"),
        ("C\tT", "pass", "fail"),
    ],
)
def test_run_grm_checks_detects_coordinate_rare_overlap(
    tmp_path, rare_alleles, allele_overlap_status, allele_mismatch_status
):
    ids = ["S1", "S2", "S3"]
    _write_grm(tmp_path / "wap.grm", ids, np.eye(3), [2, 2, 2, 2, 2, 2])
    keep = tmp_path / "keep.txt"
    keep.write_text("#IID\nS1\nS2\nS3\n", encoding="utf-8")
    bim, afreq, vmiss = _write_marker_inputs(tmp_path)
    candidate_bims = _write_candidate_groups(tmp_path, bim)
    rare_ids = _rare_id_map("1-100")
    rare_groups = _write_rare_groups(tmp_path, rare_a_id="1-100")
    rare_allele_bims = _write_rare_allele_bims(tmp_path, rare_ids)
    rare_allele_bims["A"].write_text(
        f"chr1A\t1-100\t0\t100\t{rare_alleles}\n"
        f"chr1A\t1-99\t0\t99\t{rare_alleles}\n",
        encoding="utf-8",
    )
    exact_inputs = _write_exact_inputs(tmp_path, rare_ids)

    failed = run_grm_checks(
        tmp_path / "wap.grm",
        keep,
        bim,
        afreq,
        vmiss,
        candidate_bims,
        rare_groups,
        tmp_path / "check.tsv",
        tmp_path / "markers.tsv",
        tmp_path / "matrix.tsv",
        expected_sample_count=3,
        expected_candidate_markers=4,
        rare_allele_bims=rare_allele_bims,
        **exact_inputs,
    )
    assert failed >= 1
    checks = pd.read_csv(tmp_path / "check.tsv", sep="\t")
    by_name = checks.set_index("check")["status"]
    assert by_name["markers_overlap_tested_rare"] == "fail"
    assert by_name["candidate_rare_position_overlap_A"] == "fail"
    assert by_name["final_rare_position_overlap_A"] == "fail"
    assert by_name["rare_extract_position_overlap_A"] == "fail"
    assert by_name["rare_exact_position_overlap_A"] == "fail"
    assert by_name["final_rare_allele_overlap_A"] == allele_overlap_status
    assert (
        by_name["final_rare_allele_mismatch_at_shared_position_A"]
        == allele_mismatch_status
    )


def test_arm_id_to_ref_matches_refchr_example():
    from genetics.genomics.sample.grm import _arm_id_to_ref

    assert _arm_id_to_ref("2", 82978) == ("chr1A", 471386983)
    assert _arm_id_to_ref("4", 125526) == ("chr1B", 438845680)
