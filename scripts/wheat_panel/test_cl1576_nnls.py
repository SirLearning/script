"""Synthetic, in-memory tests for cl1576_nnls.

These tests deliberately do not create files, use temporary fixtures, write
formal results, or read CL genotypes.  One read-only test checks the official
combine plan/status binding for the D subgenome.
"""
from __future__ import annotations

import gzip
import hashlib
import io
import json
import math
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import nnls

import cl1576_nnls as nn

OFFICIAL_ROOT = Path(
    "/data/home/tusr1/01projects/vmap4/22popstruct.genome/57run_wheat_lr1964"
)


class _MemoryText(io.StringIO):
    def __init__(self, store, key):
        super().__init__()
        self._store = store
        self._key = key

    def close(self):
        if not self.closed:
            self._store[self._key] = self.getvalue().encode("utf-8")
        super().close()


class _MemoryBinary(io.BytesIO):
    def __init__(self, store, key):
        super().__init__()
        self._store = store
        self._key = key

    def close(self):
        if not self.closed:
            self._store[self._key] = self.getvalue()
        super().close()


class _MemoryOutputFile:
    def __init__(self, directory, name):
        self._directory = directory
        self._name = name
        self._key = f"{directory._root}/{name}"

    def open(self, mode, encoding=None, newline=None):
        if mode not in ("x", "xb"):
            raise AssertionError(f"unexpected exclusive mode: {mode}")
        if self._key in self._directory._files:
            raise FileExistsError(self._key)
        if self._name in self._directory._fail_names:
            raise OSError(f"injected output failure: {self._name}")
        if mode == "x":
            return _MemoryText(self._directory._files, self._key)
        return _MemoryBinary(self._directory._files, self._key)

    def read_bytes(self):
        return self._directory._files[self._key]

    def __str__(self):
        return self._key


class _MemoryOutputDirectory:
    def __init__(self, files, fail_names=()):
        self._files = files
        self._fail_names = set(fail_names)
        self._root = "/synthetic/output"

    def __truediv__(self, name):
        return _MemoryOutputFile(self, str(name))

    def __str__(self):
        return self._root


def _matrix_bytes(
    row_ids,
    donor_ids,
    values,
    *,
    cfactor=None,
    trailing=b"",
    header_prefix=b"Recipient",
):
    lines = []
    if cfactor is not None:
        lines.append(f"#Cfactor {cfactor:.16g}".encode())
    lines.append(header_prefix + b" " + b" ".join(d.encode() for d in donor_ids))
    for row_id, row in zip(row_ids, values):
        line = row_id.encode() + b" " + b" ".join(
            format(float(value), ".17g").encode() for value in row
        )
        lines.append(line)
    return b"\n".join(lines) + b"\n" + trailing


def _normalized_rows(counts):
    rows = np.asarray(counts, dtype=np.float64)
    return rows / rows.sum(axis=1, keepdims=True)


def _manual_full_basis(X, labels, K):
    means = np.vstack([X[labels == group].mean(axis=0) for group in range(K)])
    return means / means.sum(axis=1, keepdims=True)


def _split_counts(counts):
    chromosomes = [np.zeros_like(counts) for _ in range(7)]
    for row in range(counts.shape[0]):
        for donor in range(counts.shape[1]):
            for unit in range(int(counts[row, donor])):
                chromosome = (row * 3 + donor * 2 + unit) % 7
                chromosomes[chromosome][row, donor] += 1.0
    assert np.allclose(sum(chromosomes), counts)
    return chromosomes


def _synthetic_run_result(cl_ids=("C1", "C2"), cl_counts=None):
    labels = np.asarray([0, 0, 1, 1], dtype=np.int64)
    lr_ids = ("L1", "L2", "L3", "L4")
    if cl_counts is None:
        cl_counts = np.asarray(
            [[0.0, 2.0, 1.0, 1.0], [1.0, 0.0, 2.0, 3.0]], dtype=np.float64
        )
    cl_counts = np.asarray(cl_counts, dtype=np.float64)
    lr_counts = np.asarray(
        [
            [0.0, 3.0, 2.0, 1.0],
            [2.0, 0.0, 1.0, 3.0],
            [1.0, 2.0, 0.0, 3.0],
            [3.0, 1.0, 2.0, 0.0],
        ],
        dtype=np.float64,
    )
    partitions = {
        "strict": _partition("strict", labels),
        "raw": _partition("raw", labels),
    }
    return nn.run_analysis(
        "D",
        lr_ids,
        tuple(cl_ids),
        lr_counts,
        _split_counts(lr_counts),
        cl_counts,
        _split_counts(cl_counts),
        partitions,
        {"synthetic": True},
        {"synthetic": True},
        0.1,
        None,
    )


def _partition(mode, labels):
    labels = np.asarray(labels, dtype=np.int64)
    K = int(labels.max()) + 1
    sizes = np.bincount(labels, minlength=K).astype(np.int64)
    return nn.Partition(
        mode=mode,
        run_id=f"{mode}_run",
        seed=1,
        K=K,
        groups=tuple(str(i) for i in range(K)),
        group_keys=tuple(f"{mode}_run:{i}" for i in range(K)),
        labels=labels,
        sizes=sizes,
        membership_sha256="0" * 64,
    )


def test_parse_chunkcounts_valid_with_and_without_cfactor():
    rows = ("t1", "t2")
    donors = ("d1", "d2", "d3")
    values = [[0.0, 1.0, 2.0], [3.0, 0.0, 4.0]]
    data = _matrix_bytes(rows, donors, values, cfactor=0.25)
    parsed, cfactor = nn.parse_chunkcounts_bytes(
        data, rows, donors, "fixture", require_cfactor=True
    )
    assert cfactor == 0.25
    np.testing.assert_allclose(parsed, np.asarray(values))
    no_cfactor = _matrix_bytes(rows, donors, values)
    parsed2, cfactor2 = nn.parse_chunkcounts_bytes(
        no_cfactor, rows, donors, "fixture", require_cfactor=False
    )
    assert cfactor2 is None
    np.testing.assert_allclose(parsed2, np.asarray(values))
    with pytest.raises(nn.NNLSRefusal):
        nn.parse_chunkcounts_bytes(
            no_cfactor, rows, donors, "fixture", require_cfactor=True
        )


def test_parse_chunkcounts_rejects_order_duplicates_and_junk():
    rows = ("t1", "t2")
    donors = ("d1", "d2", "d3")
    values = [[0.0, 1.0, 2.0], [3.0, 0.0, 4.0]]
    with pytest.raises(nn.NNLSRefusal, match="donor order"):
        bad = _matrix_bytes(rows, ("d2", "d1", "d3"), values)
        nn.parse_chunkcounts_bytes(bad, rows, donors, "fixture")
    with pytest.raises(nn.NNLSRefusal, match="duplicate"):
        bad = _matrix_bytes(rows, ("d1", "d1", "d3"), values)
        nn.parse_chunkcounts_bytes(bad, rows, donors, "fixture")
    with pytest.raises(nn.NNLSRefusal, match="recipient order"):
        bad = _matrix_bytes(("t2", "t1"), donors, values)
        nn.parse_chunkcounts_bytes(bad, rows, donors, "fixture")
    with pytest.raises(nn.NNLSRefusal, match="trailing"):
        bad = _matrix_bytes(rows, donors, values, trailing=b"junk\n")
        nn.parse_chunkcounts_bytes(bad, rows, donors, "fixture")


@pytest.mark.parametrize(
    "bad_value, message",
    [
        (float("nan"), "non-finite"),
        (float("inf"), "non-finite"),
        (-1.0, "negative"),
    ],
)
def test_parse_chunkcounts_rejects_nonfinite_and_negative(bad_value, message):
    rows = ("t1",)
    donors = ("d1", "d2")
    bad = _matrix_bytes(rows, donors, [[bad_value, 1.0]])
    with pytest.raises(nn.NNLSRefusal, match=message):
        nn.parse_chunkcounts_bytes(bad, rows, donors, "fixture")


def test_parse_chunkcounts_rejects_width_header_and_missing_rows():
    rows = ("t1", "t2")
    donors = ("d1", "d2", "d3")
    values = [[0.0, 1.0, 2.0], [3.0, 0.0, 4.0]]
    malformed_header = _matrix_bytes(rows, donors, values, header_prefix=b"Other")
    with pytest.raises(nn.NNLSRefusal, match="Recipient"):
        nn.parse_chunkcounts_bytes(malformed_header, rows, donors, "fixture")
    short = b"Recipient d1 d2 d3\nt1 0 1 2\n"
    with pytest.raises(nn.NNLSRefusal, match="ended before"):
        nn.parse_chunkcounts_bytes(short, rows, donors, "fixture")
    no_header = b"t1 0 1 2\nt2 3 0 4\n"
    with pytest.raises(nn.NNLSRefusal, match="Recipient"):
        nn.parse_chunkcounts_bytes(no_header, rows, donors, "fixture")


def test_parse_ids_bytes_contract():
    assert nn.parse_ids_bytes(b"a\nb\n", 2, "ids") == ("a", "b")
    assert nn.parse_ids_bytes(b"a\nb", 2, "ids") == ("a", "b")
    with pytest.raises(nn.NNLSRefusal, match="duplicates"):
        nn.parse_ids_bytes(b"a\na\n", 2, "ids")
    with pytest.raises(nn.NNLSRefusal, match="exactly"):
        nn.parse_ids_bytes(b"a\n", 2, "ids")
    with pytest.raises(nn.NNLSRefusal, match="whitespace"):
        nn.parse_ids_bytes(b"a b\nc\n", 2, "ids")


def test_validate_lr_matrices_requires_exact_sum_and_zero_diagonal():
    base = np.asarray(
        [[0.0, 1.0, 2.0], [3.0, 0.0, 4.0], [5.0, 6.0, 0.0]], dtype=np.float64
    )
    chromosomes = [base / 7.0 for _ in range(6)]
    chromosomes.append(base - 6.0 * (base / 7.0))
    checks = nn.validate_lr_matrices(
        base,
        chromosomes,
        combined_cfactor=0.1,
        chromosome_cfactors=[None] * 7,
        n_individuals=3,
    )
    assert checks["sum_max_abs_difference"] == pytest.approx(0.0, abs=1e-15)
    assert checks["diagonal_max_abs"] == 0.0

    wrong_sum = base.copy()
    wrong_sum[0, 1] += 0.25
    with pytest.raises(nn.NNLSRefusal, match="do not sum"):
        nn.validate_lr_matrices(
            wrong_sum,
            chromosomes,
            combined_cfactor=0.1,
            chromosome_cfactors=[None] * 7,
            n_individuals=3,
        )
    nonzero_diagonal = base.copy()
    nonzero_diagonal[0, 0] = 0.1
    with pytest.raises(nn.NNLSRefusal, match="diagonal"):
        nn.validate_lr_matrices(
            nonzero_diagonal,
            chromosomes,
            combined_cfactor=0.1,
            chromosome_cfactors=[None] * 7,
            n_individuals=3,
        )


def test_profile_normalization_precedes_group_means():
    labels = np.asarray([0, 0, 1, 1], dtype=np.int64)
    sizes = np.asarray([2, 2], dtype=np.int64)
    counts = np.asarray(
        [[1.0, 3.0, 0.0, 2.0], [2.0, 0.0, 2.0, 2.0], [0.0, 1.0, 3.0, 1.0], [4.0, 1.0, 0.0, 0.0]],
        dtype=np.float64,
    )
    X, row_sums = nn._normalize_counts(counts, "fixture")
    np.testing.assert_allclose(row_sums, [6.0, 6.0, 5.0, 5.0])
    np.testing.assert_allclose(X.sum(axis=1), 1.0)
    batch = nn.fit_projection_batch(
        X,
        X,
        labels,
        sizes,
        np.arange(4, dtype=np.int64),
        compute_basis_hash=True,
    )
    np.testing.assert_allclose(batch.full_basis, _manual_full_basis(X, labels, 2))
    np.testing.assert_allclose(batch.full_basis.sum(axis=1), 1.0)
    assert len(batch.basis_hash) == 4


def test_self_exclusion_and_cl_full_group_basis():
    labels = np.asarray([0, 0, 0, 1, 1, 1], dtype=np.int64)
    sizes = np.asarray([3, 3], dtype=np.int64)
    X = np.zeros((6, 6), dtype=np.float64)
    X[1] = [0.6, 0.3, 0.1, 0.0, 0.0, 0.0]
    X[2] = [0.7, 0.1, 0.2, 0.0, 0.0, 0.0]
    X[3] = [0.0, 0.0, 0.0, 0.8, 0.1, 0.1]
    X[4] = [0.0, 0.0, 0.0, 0.6, 0.3, 0.1]
    X[5] = [0.0, 0.0, 0.0, 0.7, 0.2, 0.1]
    own_without_self = (X[1] + X[2]) / 2.0
    own_without_self = own_without_self / own_without_self.sum()
    other = (X[3] + X[4] + X[5]) / 3.0
    other = other / other.sum()
    X[0] = 0.7 * own_without_self + 0.3 * other
    full_own = (X[0] + X[1] + X[2]) / 3.0
    full_own = full_own / full_own.sum()
    cl_profile = 0.4 * full_own + 0.6 * other
    targets = np.vstack([X[0], cl_profile])
    batch = nn.fit_projection_batch(
        X,
        targets,
        labels,
        sizes,
        np.asarray([0, -1], dtype=np.int64),
        compute_basis_hash=True,
    )
    np.testing.assert_allclose(batch.normalized_weights[0], [0.7, 0.3], atol=1e-12)
    np.testing.assert_allclose(batch.normalized_weights[1], [0.4, 0.6], atol=1e-12)
    np.testing.assert_allclose(batch.S[:2], [1.0, 1.0], atol=1e-12)
    assert batch.residual_norm.max() < 1e-12
    assert batch.basis_hash[0] != batch.basis_hash[1]
    indicator = nn._group_indicator(labels, 2)
    np.testing.assert_allclose(
        targets @ indicator.T, [[0.7, 0.3], [0.36, 0.64]], atol=1e-12
    )
    assert not np.allclose(batch.normalized_weights[1], targets[1] @ indicator.T)


def test_zero_target_is_invalid_and_is_not_force_solved():
    labels = np.asarray([0, 1], dtype=np.int64)
    sizes = np.asarray([1, 1], dtype=np.int64)
    X = np.asarray([[1.0, 0.0], [0.0, 1.0]], dtype=np.float64)
    batch = nn.fit_projection_batch(
        X,
        np.vstack([X[0], np.zeros(2)]),
        labels,
        sizes,
        np.asarray([0, -1], dtype=np.int64),
    )
    assert not bool(batch.target_valid[1])
    assert batch.S[1] == 0.0
    assert math.isnan(float(batch.normalized_weights[1, 0]))
    assert int(batch.rank[0]) == 1


def test_annotate_residuals_uses_lr95_and_empirical_rank():
    lr_raw = np.asarray([0.1, 0.2, 0.3, 0.4], dtype=np.float64)
    lr_norm = np.asarray([0.1, 0.2, 0.3, 0.4], dtype=np.float64)
    res_raw = np.asarray([0.38, 0.39, 0.5, 0.2, math.nan], dtype=np.float64)
    res_norm = np.asarray([0.38, 0.39, 0.5, 0.2, math.nan], dtype=np.float64)
    annotation = nn.annotate_residuals(res_raw, res_norm, lr_raw, lr_norm)
    assert annotation.threshold_raw == pytest.approx(0.385)
    assert annotation.threshold_norm == pytest.approx(0.385)
    np.testing.assert_array_equal(
        annotation.above_raw, [False, True, True, False, False]
    )
    np.testing.assert_array_equal(annotation.rank_raw, [4, 4, 5, 2, -1])
    np.testing.assert_allclose(
        annotation.percentile_raw[:4], [0.75, 0.75, 1.0, 0.5], atol=1e-15
    )
    assert math.isnan(float(annotation.percentile_raw[4]))


def test_fit_state_blocks_high_residual_and_rank_deficient_candidates():
    batch = nn.FitBatch(
        raw_weights=np.zeros((4, 2)),
        normalized_weights=np.zeros((4, 2)),
        S=np.ones(4),
        residual_raw=np.zeros(4),
        residual_norm=np.zeros(4),
        rank=np.asarray([2, 2, 1, 2], dtype=np.int64),
        condition=np.ones(4),
        target_valid=np.asarray([True, True, True, False]),
    )
    annotation = nn.ResidualAnnotation(
        threshold_raw=0.1,
        threshold_norm=0.1,
        rank_raw=np.asarray([1, 1, 1, -1]),
        percentile_raw=np.asarray([0.1, 0.1, 0.1, math.nan]),
        rank_norm=np.asarray([1, 1, 1, -1]),
        percentile_norm=np.asarray([0.1, 0.1, 0.1, math.nan]),
        above_raw=np.asarray([True, False, False, False]),
        above_norm=np.asarray([False, False, False, False]),
    )
    states, admissible = nn.classify_targets(batch, annotation, 2)
    assert states == ["high_residual", "ok", "rank_deficient", "invalid_target"]
    np.testing.assert_array_equal(admissible, [False, True, False, False])


def test_leave_one_chromosome_recomputes_basis_and_targets():
    labels = np.asarray([0, 0, 1, 1], dtype=np.int64)
    sizes = np.asarray([2, 2], dtype=np.int64)
    counts = np.asarray(
        [
            [0.0, 3.0, 2.0, 1.0],
            [2.0, 0.0, 1.0, 3.0],
            [1.0, 2.0, 0.0, 3.0],
            [3.0, 1.0, 2.0, 0.0],
        ],
        dtype=np.float64,
    )
    chromosomes = [np.zeros_like(counts) for _ in range(7)]
    for row in range(counts.shape[0]):
        for donor in range(counts.shape[1]):
            for unit in range(int(counts[row, donor])):
                chromosome = (row * 3 + donor * 2 + unit) % 7
                chromosomes[chromosome][row, donor] += 1.0
    np.testing.assert_allclose(sum(chromosomes), counts)
    partitions = {"strict": _partition("strict", labels), "raw": _partition("raw", labels)}
    leave = nn.fit_leave_one_chromosome(
        partitions, counts, chromosomes, None, None
    )
    assert len(leave["strict"]) == 7 and len(leave["raw"]) == 7
    remaining = counts - chromosomes[0]
    X, _ = nn._normalize_counts(remaining, "remaining")
    manual_full = _manual_full_basis(X, labels, 2)
    batch0 = leave["strict"][0]
    np.testing.assert_allclose(batch0.full_basis, manual_full)
    for target in range(4):
        group = int(labels[target])
        B = manual_full.copy()
        column = (X[labels == group].sum(axis=0) - X[target]) / (sizes[group] - 1)
        B[group] = column / column.sum()
        expected_raw, _ = nnls(B.T, X[target])
        np.testing.assert_allclose(batch0.raw_weights[target], expected_raw)
        np.testing.assert_allclose(batch0.S[target], expected_raw.sum())
        np.testing.assert_allclose(
            batch0.normalized_weights[target], expected_raw / expected_raw.sum()
        )
    full_X, _ = nn._normalize_counts(counts, "total")
    main = nn.fit_projection_batch(
        full_X,
        full_X,
        labels,
        sizes,
        np.arange(4, dtype=np.int64),
    )
    assert not np.allclose(batch0.full_basis, main.full_basis)
    np.testing.assert_allclose(
        batch0.full_basis.sum(axis=1), np.ones(2), atol=1e-15
    )


def test_run_analysis_builds_output_rows_without_writing_files():
    labels = np.asarray([0, 0, 1, 1], dtype=np.int64)
    lr_ids = ("L1", "L2", "L3", "L4")
    cl_ids = ("C1", "C2")
    lr_counts = np.asarray(
        [
            [0.0, 3.0, 2.0, 1.0],
            [2.0, 0.0, 1.0, 3.0],
            [1.0, 2.0, 0.0, 3.0],
            [3.0, 1.0, 2.0, 0.0],
        ],
        dtype=np.float64,
    )
    cl_counts = np.asarray(
        [[0.0, 2.0, 1.0, 1.0], [1.0, 0.0, 2.0, 3.0]], dtype=np.float64
    )

    def split_counts(counts):
        chromosomes = [np.zeros_like(counts) for _ in range(7)]
        for row in range(counts.shape[0]):
            for donor in range(counts.shape[1]):
                for unit in range(int(counts[row, donor])):
                    chromosome = (row * 3 + donor * 2 + unit) % 7
                    chromosomes[chromosome][row, donor] += 1.0
        assert np.allclose(sum(chromosomes), counts)
        return chromosomes

    partitions = {
        "strict": _partition("strict", labels),
        "raw": _partition("raw", labels),
    }
    result = nn.run_analysis(
        "D",
        lr_ids,
        cl_ids,
        lr_counts,
        split_counts(lr_counts),
        cl_counts,
        split_counts(cl_counts),
        partitions,
        {"synthetic": True},
        {"synthetic": True},
        0.1,
        None,
    )
    assert result.target_kinds == ("LR", "LR", "LR", "LR", "CL", "CL")
    assert result.target_ids == lr_ids + cl_ids
    for mode_name in ("strict", "raw"):
        run = result.runs[mode_name]
        assert run.batch.normalized_weights.shape == (6, 2)
        assert run.direct_shares.shape == (6, 2)
        assert len(run.holdout_batches) == 7
        assert len(run.donor_indices) == 6
        assert tuple(len(rows) for _, rows in (
            nn._projection_rows(result, mode_name),
            nn._weight_rows(result, mode_name),
            nn._holdout_weight_rows(result, mode_name),
            nn._holdout_range_rows(result, mode_name),
            nn._donor_target_rows(result, mode_name),
            nn._donor_weight_rows(result, mode_name),
            nn._labels_rows(result, mode_name),
        )) == (6, 12, 84, 12, 6, 12, 4)
    assert len(nn._group_rows(result)[1]) == 4
    payload = nn.summary_payload(result, mode="dry-run")
    assert payload["target_counts"] == {"LR": 4, "CL": 2}
    assert payload["lr_only"] is False
    assert payload["cl_loaded"] is True
    json.dumps(payload, allow_nan=False)
    projection_rows = nn._projection_rows(result, "strict")[1]
    assert projection_rows[0][5] != ""
    assert projection_rows[4][5] == ""
    donor_rows = nn._donor_target_rows(result, "strict")[1]
    assert all(row[7] not in ("", "NA") for row in donor_rows[:4])


def test_lr95_scope_and_condition_policy_are_explicit():
    result = _synthetic_run_result()
    payload = nn.summary_payload(result, mode="dry-run")
    notes = payload["interpretation_notes"]
    assert notes["lr95_reference_includes_self"] is True
    assert notes["condition_policy"] == "report_only"
    assert notes["condition_used_for_fit_state"] is False
    for partition in payload["partitions"]:
        assert partition["lr95_reference_includes_self"] is True
        assert partition["lr95_reference_scope"] == (
            "all_LR_targets_including_each_target_itself"
        )
        assert partition["lr95_reference_n"] == 4
        assert partition["condition_policy"] == "report_only"
        assert partition["condition_used_for_fit_state"] is False
    for mode_name in ("strict", "raw"):
        header, rows = nn._projection_rows(result, mode_name)
        self_flag = header.index("lr95_reference_includes_self")
        condition_flag = header.index("condition_report_only")
        assert all(row[self_flag] == "true" for row in rows)
        assert all(row[condition_flag] == "true" for row in rows)

    batch = nn.FitBatch(
        raw_weights=np.ones((2, 2)),
        normalized_weights=np.ones((2, 2)),
        S=np.ones(2),
        residual_raw=np.zeros(2),
        residual_norm=np.zeros(2),
        rank=np.asarray([2, 2], dtype=np.int64),
        condition=np.asarray([1e300, np.inf]),
        target_valid=np.asarray([True, True]),
    )
    annotation = nn.ResidualAnnotation(
        threshold_raw=0.1,
        threshold_norm=0.1,
        rank_raw=np.asarray([1, 1]),
        percentile_raw=np.asarray([0.1, 0.1]),
        rank_norm=np.asarray([1, 1]),
        percentile_norm=np.asarray([0.1, 0.1]),
        above_raw=np.asarray([False, False]),
        above_norm=np.asarray([False, False]),
    )
    states, admissible = nn.classify_targets(batch, annotation, 2)
    assert states == ["ok", "ok"]
    np.testing.assert_array_equal(admissible, [True, True])


def test_write_outputs_in_memory_success_and_refuses_overwrite(monkeypatch):
    result = _synthetic_run_result()
    first_store = {}
    memory_dir = _MemoryOutputDirectory(first_store)
    monkeypatch.setattr(nn, "_create_new_output_dir", lambda _path: memory_dir)
    outputs = nn.write_outputs(result, "/synthetic/output")
    assert len(outputs) == 18
    assert len(first_store) == 18
    assert "/synthetic/output/summary.json" in first_store
    summary = json.loads(first_store["/synthetic/output/summary.json"])
    assert summary["interpretation_notes"]["lr95_reference_includes_self"] is True
    assert summary["interpretation_notes"]["condition_policy"] == "report_only"
    assert summary["status"] == "written_read_only_inputs"
    projection = first_store["/synthetic/output/projection_strict.tsv"].decode(
        "utf-8"
    ).splitlines()
    projection_header = projection[0].split("\t")
    assert "lr95_reference_includes_self" in projection_header
    assert "condition_report_only" in projection_header
    sha_lines = first_store["/synthetic/output/SHA256SUMS"].decode("utf-8").splitlines()
    assert len(sha_lines) == 17
    for line in sha_lines:
        digest, name = line.split("  ", 1)
        assert hashlib.sha256(
            first_store[f"/synthetic/output/{name}"]
        ).hexdigest() == digest

    conflict_store = {"/synthetic/output/weights_strict.tsv": b"SENTINEL"}
    conflict_dir = _MemoryOutputDirectory(conflict_store)
    monkeypatch.setattr(nn, "_create_new_output_dir", lambda _path: conflict_dir)
    with pytest.raises(nn.NNLSRefusal, match="refusing to overwrite"):
        nn.write_outputs(result, "/synthetic/output")
    assert conflict_store["/synthetic/output/weights_strict.tsv"] == b"SENTINEL"
    assert "/synthetic/output/strict_labels.tsv" in conflict_store
    assert "/synthetic/output/summary.json" not in conflict_store


def test_write_outputs_mid_write_failure_keeps_partial_files(monkeypatch):
    result = _synthetic_run_result()
    store = {}
    failing = _MemoryOutputDirectory(store, fail_names={"basis_means.npz"})
    monkeypatch.setattr(nn, "_create_new_output_dir", lambda _path: failing)
    with pytest.raises(OSError, match="injected output failure"):
        nn.write_outputs(result, "/synthetic/output")
    assert "/synthetic/output/weights_strict.tsv" in store
    assert "/synthetic/output/basis_means.npz" not in store
    assert "/synthetic/output/summary.json" not in store
    assert "/synthetic/output/SHA256SUMS" not in store


def test_output_directory_refusal_happens_before_mkdir(monkeypatch):
    def unexpected_mkdir(*args, **kwargs):
        raise AssertionError("mkdir must not be called for an existing output path")

    monkeypatch.setattr(Path, "mkdir", unexpected_mkdir)
    with pytest.raises(nn.NNLSRefusal, match="already exists"):
        nn._create_new_output_dir(Path(__file__).resolve().parent)


def test_remove_max_donor_deletes_dimension_and_reference_person():
    labels = np.asarray([0, 0, 1, 1], dtype=np.int64)
    sizes = np.asarray([2, 2], dtype=np.int64)
    X = _normalized_rows(
        np.asarray(
            [
                [0.0, 3.0, 2.0, 1.0],
                [2.0, 0.0, 1.0, 3.0],
                [1.0, 2.0, 0.0, 3.0],
                [3.0, 1.0, 2.0, 0.0],
            ],
            dtype=np.float64,
        )
    )
    donor_indices = np.asarray([2, 2, 3, 3], dtype=np.int64)
    group_sums = nn._group_indicator(labels, 2) @ X
    batch = nn.fit_remove_max_donor_batch(
        X,
        X,
        labels,
        sizes,
        np.arange(4, dtype=np.int64),
        donor_indices,
        compute_basis_hash=True,
    )
    for target in range(4):
        self_index = target
        donor_index = int(donor_indices[target])
        remaining = np.ones(4, dtype=bool)
        remaining[donor_index] = False
        B = np.zeros((2, 3), dtype=np.float64)
        for group in range(2):
            available = int(sizes[group])
            column = group_sums[group].copy()
            if int(labels[self_index]) == group:
                available -= 1
                column -= X[self_index]
            if donor_index != self_index and int(labels[donor_index]) == group:
                available -= 1
                column -= X[donor_index]
            if available > 0:
                vector = column[remaining]
                B[group] = vector / vector.sum()
        target_profile = X[target, remaining]
        target_profile = target_profile / target_profile.sum()
        expected_raw, _ = nnls(B.T, target_profile)
        np.testing.assert_allclose(batch.raw_weights[target], expected_raw)
        np.testing.assert_allclose(
            batch.normalized_weights[target], expected_raw / expected_raw.sum()
        )
        np.testing.assert_allclose(batch.S[target], expected_raw.sum())
    assert labels.tolist() == [0, 0, 1, 1]
    assert sizes.tolist() == [2, 2]
    assert len(batch.basis_hash) == 4

    selected = nn.select_max_donors(
        np.asarray([[0.0, 1.0, 3.0, 2.0], [5.0, 0.0, 2.0, 1.0]])
    )
    assert selected.tolist() == [2, 0]


def test_network_partitions_use_official_run_id_and_keep_labels_separate():
    samples = [f"s{i}" for i in range(1, 7)]
    summary = (
        "sg\tmode\trepresentative_seed\trepresentative_selection_match\tK\t"
        "top1_size\tn_nodes\tnonisolated_nodes\tedge_count_t0.01\n"
        "D\tstrict\t11\tTRUE\t2\t3\t6\t6\t7\n"
        "D\traw\t22\tTRUE\t3\t2\t6\t6\t7\n"
    ).encode()
    representative = (
        "mode\tthreshold\tresolution\tseed\tselected\n"
        "strict\t0.01\t1\t11\t1\n"
        "raw\t0.01\t1\t22\t1\n"
    ).encode()
    membership_rows = ["run_id\tsample\tcommunity"]
    for sample, label in zip(samples, ["1", "1", "1", "2", "2", "2"]):
        membership_rows.append(f"strict_t0.01_r1_s11\t{sample}\t{label}")
    for sample, label in zip(samples, ["1", "1", "2", "2", "3", "3"]):
        membership_rows.append(f"raw_t0.01_r1_s22\t{sample}\t{label}")
    membership_rows.append("another_run\ts1\t9")
    membership = gzip.compress(("\n".join(membership_rows) + "\n").encode())
    parsed = nn.parse_network_summary_bytes(summary)
    assert len(parsed["rows"]) == 2
    partitions = nn.build_network_partitions(
        "D",
        summary,
        representative,
        membership,
        samples,
        "0" * 64,
    )
    strict = partitions["strict"]
    raw = partitions["raw"]
    assert strict.run_id == "strict_t0.01_r1_s11"
    assert raw.run_id == "raw_t0.01_r1_s22"
    assert strict.K == 2 and raw.K == 3
    assert strict.groups == ("1", "2")
    assert raw.groups == ("1", "2", "3")
    assert strict.sizes.tolist() == [3, 3]
    assert raw.sizes.tolist() == [2, 2, 2]
    assert strict.group_keys[0] != raw.group_keys[0]
    assert strict.labels.tolist() == [0, 0, 0, 1, 1, 1]
    assert raw.labels.tolist() == [0, 0, 1, 1, 2, 2]
    assert sum(int(size) for size in strict.sizes) == len(samples)
    assert sum(int(size) for size in raw.sizes) == len(samples)
    assert strict.membership_sha256 == "0" * 64

    missing_sample = (
        "\n".join(row for row in membership_rows if "s6" not in row) + "\n"
    ).encode()
    with pytest.raises(nn.NNLSRefusal, match="does not cover"):
        nn.build_network_partitions(
            "D",
            summary,
            representative,
            gzip.compress(missing_sample),
            samples,
            "0" * 64,
        )
    bad_match = summary.replace(b"\tTRUE\t", b"\tFALSE\t", 1)
    with pytest.raises(nn.NNLSRefusal, match="not matched"):
        nn.build_network_partitions(
            "D", bad_match, representative, membership, samples, "0" * 64
        )
    seed_mismatch = representative.replace(
        b"raw\t0.01\t1\t22\t1", b"raw\t0.01\t1\t23\t1"
    )
    with pytest.raises(nn.NNLSRefusal, match="official representative table seed"):
        nn.build_network_partitions(
            "D", summary, seed_mismatch, membership, samples, "0" * 64
        )
    no_selected = b"mode\tthreshold\tresolution\tseed\tselected\nstrict\t0.01\t1\t11\t0\nraw\t0.01\t1\t22\t0\n"
    with pytest.raises(nn.NNLSRefusal, match="no selected"):
        nn.parse_representative_bytes(no_selected)


def test_network_representative_is_fixed_at_001_r1_and_non_degenerate():
    samples = ["s1", "s2", "s3", "s4"]
    representative = (
        "mode\tthreshold\tresolution\tseed\tselected\n"
        "strict\t0.01\t1\t11\t1\n"
        "raw\t0.01\t1\t22\t1\n"
    ).encode()
    summary = (
        "sg\tmode\trepresentative_seed\trepresentative_selection_match\tK\t"
        "top1_size\tn_nodes\tnonisolated_nodes\tedge_count_t0.01\n"
        "D\tstrict\t11\tTRUE\t2\t2\t4\t4\t6\n"
        "D\traw\t22\tTRUE\t2\t2\t4\t4\t6\n"
    ).encode()
    with pytest.raises(nn.NNLSRefusal, match="threshold must be 0.01"):
        nn.parse_representative_bytes(
            representative.replace(b"strict\t0.01", b"strict\t0.05")
        )
    with pytest.raises(nn.NNLSRefusal, match="resolution must be 1"):
        nn.parse_representative_bytes(
            representative.replace(b"strict\t0.01\t1", b"strict\t0.01\t2")
        )
    degenerate = (
        "sg\tmode\trepresentative_seed\trepresentative_selection_match\tK\t"
        "top1_size\tn_nodes\tnonisolated_nodes\tedge_count_t0.01\n"
        "D\tstrict\t11\tTRUE\t1\t4\t4\t4\t6\n"
        "D\traw\t22\tTRUE\t2\t2\t4\t4\t6\n"
    ).encode()
    with pytest.raises(nn.NNLSRefusal, match="degenerate"):
        nn.build_network_partitions(
            "D", degenerate, representative, b"", samples, "0" * 64
        )
    empty_graph = summary.replace(b"\t4\t4\t6\n", b"\t4\t4\t0\n", 1)
    with pytest.raises(nn.NNLSRefusal, match="graph is empty"):
        nn.build_network_partitions(
            "D", empty_graph, representative, b"", samples, "0" * 64
        )
    wrong_n = summary.replace(b"\t4\t4\t6\n", b"\t5\t4\t6\n", 1)
    with pytest.raises(nn.NNLSRefusal, match="n_nodes"):
        nn.build_network_partitions(
            "D", wrong_n, representative, b"", samples, "0" * 64
        )


def _synthetic_source_documents(n_individuals=4):
    chroms = nn._chromosomes("D")
    merges = []
    documents = {}
    for chrom in chroms:
        status_path = f"/synthetic/{chrom}/status.json"
        status_sha = hashlib.sha256(f"status-{chrom}".encode()).hexdigest()
        declared = {
            suffix: hashlib.sha256(f"out-{chrom}-{suffix}".encode()).hexdigest()
            for suffix in nn.COMBINE_INPUT_SUFFIXES
        }
        parameters = hashlib.sha256(f"parameters-{chrom}".encode()).hexdigest()
        provenance = hashlib.sha256(f"input-{chrom}".encode()).hexdigest()
        output_prefix = f"/synthetic/{chrom}/out"
        shard = {
            "tag": "0001-0004",
            "chromosome": chrom,
            "status_file": status_path,
            "status_sha256": status_sha,
            "recipient_range": [1, n_individuals],
            "output_prefix": output_prefix,
            "parameters_sha256": parameters,
            "input_provenance_sha256": provenance,
            "declared_sha256": declared,
        }
        merge = {
            "chromosome": chrom,
            "rows": n_individuals,
            "columns": n_individuals,
            "root": f"/synthetic/{chrom}/root",
            "files": {"chunkcounts.out": f"/synthetic/{chrom}/merged.chunkcounts.out"},
            "shards": [shard],
        }
        merges.append(merge)
        documents[status_path] = (
            {
                "schema": nn.SHARD_STATUS_SCHEMA,
                "stage": nn.SOURCE_STAGE,
                "status": "complete",
                "validated": True,
                "dry_run": False,
                "error": None,
                "launch_error": None,
                "launch_skipped": False,
                "timed_out": False,
                "input_unchanged_after_run": True,
                "runtime_verified": True,
                "self_exclusion_runtime_verified": True,
                "empar_runtime_verified": True,
                "chromosome": chrom,
                "recipient_range": [1, n_individuals],
                "recipient_count": n_individuals,
                "parameters_sha256": parameters,
                "input_provenance_sha256": provenance,
                "output_prefix": output_prefix,
                "output_sha256": {
                    f"cp.{suffix}": declared[suffix]
                    for suffix in nn.COMBINE_INPUT_SUFFIXES
                },
            },
            status_sha,
        )
    plan = {
        "subgenomes": {
            "D": {
                "chromosomes": list(chroms),
                "merge": merges,
            }
        }
    }
    return plan, documents


def _json_bytes(value):
    return json.dumps(
        value, sort_keys=True, separators=(",", ":"), allow_nan=False
    ).encode("utf-8")


def _synthetic_lr_bundle(lr_ids, lr_counts, cfactor=0.1):
    lr_ids = tuple(lr_ids)
    n = len(lr_ids)
    files = {}
    ids_path = "/synthetic/cohort/lr.ids"
    ids_bytes = ("\n".join(lr_ids) + "\n").encode("utf-8")
    files[ids_path] = ids_bytes
    ids_sha = hashlib.sha256(ids_bytes).hexdigest()
    chroms = nn._chromosomes("D")
    chromosome_counts = _split_counts(np.asarray(lr_counts, dtype=np.float64))
    merges = []
    specs = []
    for chrom, counts in zip(chroms, chromosome_counts):
        path = f"/synthetic/lr/merged/{chrom}.chunkcounts.out"
        data = _matrix_bytes(lr_ids, lr_ids, counts)
        files[path] = data
        sha = hashlib.sha256(data).hexdigest()
        specs.append(nn.ChromSpec(chrom, Path(path), sha))
        status_path = f"/synthetic/lr/source/{chrom}/status.json"
        status_doc = {
            "schema": nn.SHARD_STATUS_SCHEMA,
            "stage": nn.SOURCE_STAGE,
            "status": "complete",
            "validated": True,
            "dry_run": False,
            "error": None,
            "launch_error": None,
            "launch_skipped": False,
            "timed_out": False,
            "input_unchanged_after_run": True,
            "runtime_verified": True,
            "self_exclusion_runtime_verified": True,
            "empar_runtime_verified": True,
            "chromosome": chrom,
            "recipient_range": [1, n],
            "recipient_count": n,
            "parameters_sha256": hashlib.sha256(
                f"lr-parameters-{chrom}".encode()
            ).hexdigest(),
            "input_provenance_sha256": hashlib.sha256(
                f"lr-input-{chrom}".encode()
            ).hexdigest(),
            "output_prefix": f"/synthetic/lr/source/{chrom}/out",
            "output_sha256": {
                f"cp.{suffix}": hashlib.sha256(
                    f"lr-output-{chrom}-{suffix}".encode()
                ).hexdigest()
                for suffix in nn.COMBINE_INPUT_SUFFIXES
            },
        }
        status_bytes = _json_bytes(status_doc)
        files[status_path] = status_bytes
        status_sha = hashlib.sha256(status_bytes).hexdigest()
        merges.append(
            {
                "chromosome": chrom,
                "rows": n,
                "columns": n,
                "root": f"/synthetic/lr/source/{chrom}/root",
                "files": {"chunkcounts.out": path},
                "shards": [
                    {
                        "tag": "0001-0004",
                        "chromosome": chrom,
                        "status_file": status_path,
                        "status_sha256": status_sha,
                        "recipient_range": [1, n],
                        "output_prefix": f"/synthetic/lr/source/{chrom}/out",
                        "parameters_sha256": status_doc["parameters_sha256"],
                        "input_provenance_sha256": status_doc[
                            "input_provenance_sha256"
                        ],
                        "declared_sha256": {
                            suffix: status_doc["output_sha256"][f"cp.{suffix}"]
                            for suffix in nn.COMBINE_INPUT_SUFFIXES
                        },
                    }
                ],
            }
        )
    combined_path = "/synthetic/lr/combined.chunkcounts.out"
    combined_data = _matrix_bytes(
        lr_ids, lr_ids, lr_counts, cfactor=cfactor
    )
    files[combined_path] = combined_data
    combined_sha = hashlib.sha256(combined_data).hexdigest()
    run_dir = "/synthetic/lr/run"
    shard_plan_path = f"{run_dir}/shard_plan.json"
    cohort = {
        "chromosomes": list(chroms),
        "donor_columns": n,
        "individuals": n,
        "recipient_rows": n,
        "subgenomes": ["D"],
    }
    plan = {
        "schema": nn.COMBINE_PLAN_SCHEMA,
        "stage": nn.PLAN_STAGE,
        "run_dir": run_dir,
        "shard_plan": {
            "path": shard_plan_path,
            "sha256": hashlib.sha256(b"synthetic-shard-plan").hexdigest(),
        },
        "sha_binding": {"verified": True},
        "cohort": cohort,
        "target_chromosomes": list(chroms),
        "target_subgenomes": ["D"],
        "subgenomes": {
            "D": {
                "chromosomes": list(chroms),
                "merge": merges,
                "combine": {
                    "outputs": {"chunkcounts.out": combined_path},
                    "roots": [merge["root"] for merge in merges],
                },
            }
        },
    }
    plan_bytes = _json_bytes(plan)
    plan_path = "/synthetic/lr/plans/plan.json"
    files[plan_path] = plan_bytes
    plan_sha = hashlib.sha256(plan_bytes).hexdigest()
    status = {
        "schema": nn.COMBINE_STATUS_SCHEMA,
        "stage": nn.COMBINE_STAGE,
        "status": "complete",
        "validated": True,
        "tool_exit_code": 0,
        "legacy_24_c_used": False,
        "legacy_24_c_usable_for_1964": False,
        "plan_sha256": plan_sha,
        "plan_file": plan_path,
        "sha_binding": {"verified": True},
        "run_dir": run_dir,
        "shard_plan": plan["shard_plan"],
        "cohort": cohort,
        "c_factors": {"D": cfactor},
    }
    status_bytes = _json_bytes(status)
    status_path = f"{run_dir}/status.json"
    files[status_path] = status_bytes
    status_sha = hashlib.sha256(status_bytes).hexdigest()
    return {
        "files": files,
        "ids_path": ids_path,
        "ids_sha256": ids_sha,
        "chrom_specs": tuple(specs),
        "combined_path": combined_path,
        "combined_sha256": combined_sha,
        "status_path": status_path,
        "status_sha256": status_sha,
        "plan_path": plan_path,
        "plan_sha256": plan_sha,
        "lr_counts": np.asarray(lr_counts, dtype=np.float64),
    }


def _synthetic_network_bundle(lr_ids):
    labels = ["1", "1", "2", "2"]

    summary = (
        "sg\tmode\trepresentative_seed\trepresentative_selection_match\tK\t"
        "top1_size\tn_nodes\tnonisolated_nodes\tedge_count_t0.01\n"
        "D\tstrict\t11\tTRUE\t2\t2\t4\t4\t6\n"
        "D\traw\t22\tTRUE\t2\t2\t4\t4\t6\n"
    ).encode("utf-8")
    representative = (
        "mode\tthreshold\tresolution\tseed\tselected\n"
        "strict\t0.01\t1\t11\t1\n"
        "raw\t0.01\t1\t22\t1\n"
    ).encode("utf-8")
    membership_rows = ["run_id\tsample\tcommunity"]
    for sample, label in zip(lr_ids, labels):
        membership_rows.append(f"strict_t0.01_r1_s11\t{sample}\t{label}")
        membership_rows.append(f"raw_t0.01_r1_s22\t{sample}\t{label}")
    membership = gzip.compress(("\n".join(membership_rows) + "\n").encode("utf-8"))
    return {
        "summary": summary,
        "summary_sha256": hashlib.sha256(summary).hexdigest(),
        "representative": representative,
        "representative_sha256": hashlib.sha256(representative).hexdigest(),
        "membership": membership,
        "membership_sha256": hashlib.sha256(membership).hexdigest(),
    }


def _synthetic_cl_bundle(
    cl_ids,
    lr_ids,
    *,
    expected_shards=3,
    chunk_size=2,
    final_size=1,
    source_status_mutator=None,
):
    cl_ids = tuple(cl_ids)
    lr_ids = tuple(lr_ids)
    n_targets = len(cl_ids)
    n_donors = len(lr_ids)
    if expected_shards * chunk_size - (chunk_size - final_size) != n_targets:
        raise AssertionError("synthetic CL shard settings do not match CL IDs")
    files = {}
    cl_ids_path = "/synthetic/cohort/cl.ids"
    lr_ids_path = "/synthetic/cohort/lr.ids"
    cl_bytes = ("\n".join(cl_ids) + "\n").encode("utf-8")
    lr_bytes = ("\n".join(lr_ids) + "\n").encode("utf-8")
    files[cl_ids_path] = cl_bytes
    files[lr_ids_path] = lr_bytes
    cl_sha = hashlib.sha256(cl_bytes).hexdigest()
    lr_sha = hashlib.sha256(lr_bytes).hexdigest()
    output_dir = "/synthetic/cl/out"
    parameters_sha = hashlib.sha256(b"synthetic-cl-parameters").hexdigest()
    runner_sha = hashlib.sha256(b"synthetic-cl-runner").hexdigest()
    cp_binary_sha = hashlib.sha256(b"synthetic-cp-binary").hexdigest()
    blocks = []
    start = 0
    for index in range(expected_shards):
        size = chunk_size if index < expected_shards - 1 else final_size
        blocks.append(tuple(cl_ids[start : start + size]))
        start += size
    assert start == n_targets

    cl_counts = np.asarray(
        [
            [(row + 1) * (donor + 1) % 4 + 1 for donor in range(n_donors)]
            for row in range(n_targets)
        ],
        dtype=np.float64,
    )
    chromosome_counts = _split_counts(cl_counts)
    matrix_info = {}
    subgenome_totals = {}
    manifest_rows = []
    manifest_header = list(nn.CL_MANIFEST_HEADER)
    for sg in nn.SUBGENOMES:
        sg_meta = {"chromosomes": {}, "total": {}, "fs_shares": {}}
        chromosome_files = []
        for chrom_index, chrom in enumerate(nn._chromosomes(sg)):
            relative = f"matrices/{sg}/{chrom}.chunkcounts.tsv"
            if sg == "D":
                counts = chromosome_counts[chrom_index]
                data = _matrix_bytes(cl_ids, lr_ids, counts)
                sha = hashlib.sha256(data).hexdigest()
                byte_count = len(data)
                files[f"{output_dir}/{relative}"] = data
                row_sums = counts.sum(axis=1)
                row_min = format(float(row_sums.min()), ".17g")
                row_max = format(float(row_sums.max()), ".17g")
            else:
                sha = hashlib.sha256(f"{sg}-{chrom}".encode()).hexdigest()
                byte_count = 200 + chrom_index
                row_min, row_max = "1", "2"
            sg_meta["chromosomes"][chrom] = {
                "file": relative,
                "sha256": sha,
                "bytes": byte_count,
                "nnls_arg": f"{chrom}={output_dir}/{relative}={sha}",
            }
            matrix_info[f"{sg}/{chrom}"] = {
                "file": relative,
                "sha256": sha,
                "bytes": byte_count,
            }
            chromosome_files.append(relative)
            manifest_rows.append(
                [
                    "chromosome_matrix",
                    sg,
                    chrom,
                    relative,
                    str(byte_count),
                    sha,
                    str(n_targets),
                    str(n_donors),
                    row_min,
                    row_max,
                    "",
                ]
            )
        total_file = f"matrices/{sg}/{sg}.total.chunkcounts.tsv"
        if sg == "D":
            total_data = _matrix_bytes(cl_ids, lr_ids, cl_counts)
            total_sha = hashlib.sha256(total_data).hexdigest()
            total_bytes = len(total_data)
            files[f"{output_dir}/{total_file}"] = total_data
            total_sums = cl_counts.sum(axis=1)
            total_min = format(float(total_sums.min()), ".17g")
            total_max = format(float(total_sums.max()), ".17g")
        else:
            total_sha = hashlib.sha256(f"{sg}-total".encode()).hexdigest()
            total_bytes = 300
            total_min, total_max = "1", "2"
        sg_meta["total"] = {
            "file": total_file,
            "sha256": total_sha,
            "bytes": total_bytes,
            "sum_of_seven": True,
        }
        subgenome_totals[sg] = {"file": total_file, "sha256": total_sha}
        manifest_rows.append(
            [
                "sg_total_matrix",
                sg,
                "",
                total_file,
                str(total_bytes),
                total_sha,
                str(n_targets),
                str(n_donors),
                total_min,
                total_max,
                ";".join(chromosome_files),
            ]
        )
        fs_file = f"fs_shares/{sg}.chain_cluster_shares.tsv.gz"
        fs_sha = hashlib.sha256(f"{sg}-fs".encode()).hexdigest()
        fs_records = {
            "file": fs_file,
            "sha256": fs_sha,
            "bytes": 40 + len(sg),
            "uncompressed_bytes": 80,
            "rows": 3,
            "chain_count": 2,
            "chains": [
                {"chain_id": f"{sg}0", "representative": "x"},
                {"chain_id": f"{sg}1", "representative": "y"},
            ],
        }
        sg_meta["fs_shares"] = fs_records
        manifest_rows.append(
            [
                "fs_chain_cluster_shares",
                sg,
                "",
                fs_file,
                str(fs_records["bytes"]),
                fs_sha,
                "3",
                "",
                "",
                "",
                total_file,
            ]
        )
        matrix_info[sg] = sg_meta

    manifest_bytes = (
        "\n".join(
            ["\t".join(manifest_header)]
            + ["\t".join(row) for row in manifest_rows]
        )
        + "\n"
    ).encode("utf-8")
    manifest_path = f"{output_dir}/manifest.tsv"
    files[manifest_path] = manifest_bytes
    manifest_sha = hashlib.sha256(manifest_bytes).hexdigest()

    source_rows = []
    for sg in nn.SUBGENOMES:
        for chrom in nn._chromosomes(sg):
            for block_index, block in enumerate(blocks, 1):
                shard_id = f"s{block_index}"
                source_output = (
                    f"/synthetic/cl_sources/{chrom}/{shard_id}"
                )
                provenance_sha = hashlib.sha256(
                    f"provenance-{chrom}-{shard_id}".encode()
                ).hexdigest()
                log_sha = hashlib.sha256(
                    f"log-{chrom}-{shard_id}".encode()
                ).hexdigest()
                chunk_sha = hashlib.sha256(
                    f"chunk-{chrom}-{shard_id}".encode()
                ).hexdigest()
                status_path = f"{source_output}/status.json"
                document = {
                    "schema": nn.CL_SHARD_STATUS_SCHEMA,
                    "stage": nn.CL_SHARD_STAGE,
                    "status": "complete",
                    "validated": True,
                    "runtime_verified": True,
                    "empar_runtime_verified": True,
                    "dry_run": False,
                    "chromosome": chrom,
                    "shard_id": shard_id,
                    "chunk_index": block_index,
                    "manifest_sha256": hashlib.sha256(
                        f"job-{chrom}-{shard_id}".encode()
                    ).hexdigest(),
                    "output_dir": source_output,
                    "output_prefix": f"{source_output}/cp",
                    "provenance_manifest": f"{source_output}/provenance.json",
                    "provenance_manifest_sha256": provenance_sha,
                    "log_file": f"{source_output}/cp.stdout",
                    "log_sha256": log_sha,
                    "recipient_ids": list(block),
                    "recipient_count": len(block),
                    "donor_count": n_donors,
                    "parameters_sha256": parameters_sha,
                    "runner_sha256": runner_sha,
                    "cp_binary": {
                        "path": "/synthetic/cp",
                        "sha256": cp_binary_sha,
                    },
                    "expected": {
                        "donor_populations": n_donors,
                        "recipient_count": len(block),
                    },
                    "fold_requested": True,
                    "fold_used": True,
                    "fold_runtime_verified": True,
                    "input_unchanged_after_run": True,
                    "exit_code": 0,
                    "launch_skipped": False,
                    "launch_error": None,
                    "timed_out": False,
                    "disk_reserve_hit": False,
                    "error": None,
                    "output_sha256": {"cp.chunkcounts.out": chunk_sha},
                }
                if source_status_mutator is not None:
                    source_status_mutator(document)
                document_bytes = _json_bytes(document)
                files[status_path] = document_bytes
                status_sha = hashlib.sha256(document_bytes).hexdigest()
                source_rows.append(
                    [
                        sg,
                        chrom,
                        shard_id,
                        status_path,
                        status_sha,
                        f"{source_output}/provenance.json",
                        provenance_sha,
                        f"{source_output}/cp.stdout",
                        log_sha,
                        f"{source_output}/cp.chunkcounts.out",
                        chunk_sha,
                        parameters_sha,
                        runner_sha,
                        cp_binary_sha,
                        str(len(block)),
                    ]
                )
    source_rows.sort(key=lambda row: (row[1], row[2]))
    sources_bytes = (
        "\n".join(
            ["\t".join(nn.CL_SOURCES_HEADER)]
            + ["\t".join(row) for row in source_rows]
        )
        + "\n"
    ).encode("utf-8")
    sources_path = f"{output_dir}/sources.tsv"
    files[sources_path] = sources_bytes
    sources_sha = hashlib.sha256(sources_bytes).hexdigest()
    shard_count = len(source_rows)
    status = {
        "schema": nn.CL_COMBINE_STATUS_SCHEMA,
        "status": "complete",
        "formal_ancestry": False,
        "nonformal": {
            "formal_ancestry": False,
            "chains_separate": True,
            "representative_chain_aggregated": False,
        },
        "scope": "synthetic CL combine status",
        "cl_ids": {"path": cl_ids_path, "sha256": cl_sha, "count": n_targets},
        "lr_ids": {"path": lr_ids_path, "sha256": lr_sha, "count": n_donors},
        "output_dir": output_dir,
        "combiner_sha256": nn._official_script_sha256("cl1576_combine.py"),
        "cl1576_cp_sha256": nn._official_script_sha256("cl1576_cp.py"),
        "batches": [
            {
                "summary_file": "/synthetic/cl/batch/summary.json",
                "summary_sha256": hashlib.sha256(b"batch-summary").hexdigest(),
                "dispatch_file": "/synthetic/cl/batch/dispatch.json",
                "dispatch_sha256": hashlib.sha256(b"batch-dispatch").hexdigest(),
                "runner_sha256": runner_sha,
                "parameters_sha256": parameters_sha,
                "cp_binary_sha256": cp_binary_sha,
                "job_count": shard_count,
            }
        ],
        "shard_count": shard_count,
        "parameters": {"synthetic": True},
        "parameters_sha256": parameters_sha,
        "cp_binary_sha256": cp_binary_sha,
        "matrix_info": matrix_info,
        "subgenome_totals": subgenome_totals,
        "manifest": {"file": "manifest.tsv", "sha256": manifest_sha},
        "sources": {"file": "sources.tsv", "sha256": sources_sha},
    }
    status_bytes = _json_bytes(status)
    status_path = f"{output_dir}/combine_status.json"
    files[status_path] = status_bytes
    status_sha = hashlib.sha256(status_bytes).hexdigest()
    specs = []
    for chrom in nn._chromosomes("D"):
        record = matrix_info["D"]["chromosomes"][chrom]
        specs.append(
            nn.ChromSpec(
                chrom,
                Path(f"{output_dir}/{record['file']}"),
                record["sha256"],
            )
        )
    return {
        "files": files,
        "cl_ids": cl_ids,
        "lr_ids": lr_ids,
        "cl_ids_path": cl_ids_path,
        "cl_ids_sha256": cl_sha,
        "lr_ids_path": lr_ids_path,
        "lr_ids_sha256": lr_sha,
        "output_dir": output_dir,
        "status_path": status_path,
        "status_sha256": status_sha,
        "status": status,
        "manifest_path": manifest_path,
        "manifest_sha256": manifest_sha,
        "sources_path": sources_path,
        "sources_sha256": sources_sha,
        "specs": tuple(specs),
        "expected_shards": expected_shards,
        "chunk_size": chunk_size,
        "final_size": final_size,
        "block_sizes": [len(block) for block in blocks],
    }


def _install_memory_files(monkeypatch, files):
    def fake_read_bytes(path, label, expected_sha256=None):
        key = str(Path(path))
        if key not in files:
            nn._refuse(f"{label} is not present in the synthetic file map: {key}")
        data = files[key]
        actual = hashlib.sha256(data).hexdigest()
        if expected_sha256 is not None:
            nn._require_sha(expected_sha256, f"{label} expected SHA-256")
            if actual != expected_sha256:
                nn._refuse(
                    f"{label} SHA-256 mismatch: actual={actual} "
                    f"expected={expected_sha256}"
                )
        return data, actual

    monkeypatch.setattr(nn, "_read_bytes", fake_read_bytes)


def _patch_small_cl_constants(monkeypatch, bundle):
    monkeypatch.setattr(nn, "N_LR", len(bundle["lr_ids"]))
    monkeypatch.setattr(nn, "N_CL", len(bundle["cl_ids"]))
    monkeypatch.setattr(nn, "CL_EXPECTED_SHARDS", bundle["expected_shards"])
    monkeypatch.setattr(nn, "CL_CHUNK_SIZE", bundle["chunk_size"])
    monkeypatch.setattr(nn, "CL_FINAL_SHARD_SIZE", bundle["final_size"])
    monkeypatch.setattr(nn, "CL_IDS_SHA256", bundle["cl_ids_sha256"])


def _call_cl_validator(bundle, **overrides):
    kwargs = {
        "sg": "D",
        "status_path": bundle["status_path"],
        "status_sha256": bundle["status_sha256"],
        "cl_chrom_specs": bundle["specs"],
        "cl_manifest_path": bundle["manifest_path"],
        "cl_manifest_sha256": bundle["manifest_sha256"],
        "cl_sources_path": bundle["sources_path"],
        "cl_sources_sha256": bundle["sources_sha256"],
        "cl_ids_path": bundle["cl_ids_path"],
        "cl_ids_sha256": bundle["cl_ids_sha256"],
        "lr_ids_path": bundle["lr_ids_path"],
        "lr_ids_sha256": bundle["lr_ids_sha256"],
        "cl_ids": bundle["cl_ids"],
        "lr_ids": bundle["lr_ids"],
        "n_targets": len(bundle["cl_ids"]),
        "n_donors": len(bundle["lr_ids"]),
        "expected_shards": bundle["expected_shards"],
        "chunk_size": bundle["chunk_size"],
        "final_size": bundle["final_size"],
    }
    kwargs.update(overrides)
    status = kwargs.pop("status", bundle["status"])
    return nn.validate_cl_combine_status(status, **kwargs)


def test_cl_combine_bindings_cover_manifest_sources_and_recipient_order(monkeypatch):
    bundle = _synthetic_cl_bundle(
        ("C1", "C2", "C3", "C4", "C5"), ("L1", "L2", "L3", "L4")
    )
    monkeypatch.setattr(nn, "CL_IDS_SHA256", bundle["cl_ids_sha256"])
    _install_memory_files(monkeypatch, bundle["files"])
    checks = _call_cl_validator(bundle)
    assert checks["shard_count"] == 63
    assert checks["source_status_files"] == 63
    assert checks["recipient_block_sizes"] == [2, 2, 1]
    assert checks["selected_matrix_sha256"]["chr1D"] == dict(
        zip(
            [spec.chromosome for spec in bundle["specs"]],
            [spec.sha256 for spec in bundle["specs"]],
        )
    )["chr1D"]

    with pytest.raises(nn.NNLSRefusal, match="frozen official cl1576_cp"):
        _call_cl_validator(bundle, cl_ids_sha256="f" * 64)
    with pytest.raises(nn.NNLSRefusal, match="overlap"):
        _call_cl_validator(
            bundle, lr_ids=("C1", "L2", "L3", "L4")
        )
    with pytest.raises(nn.NNLSRefusal, match="must each be unique"):
        _call_cl_validator(
            bundle, cl_ids=("C1", "C1", "C3", "C4", "C5")
        )
    with pytest.raises(nn.NNLSRefusal, match="must each be unique"):
        _call_cl_validator(
            bundle, lr_ids=("L1", "L1", "L3", "L4")
        )
    bad_specs = list(bundle["specs"])
    bad_specs[0] = nn.ChromSpec(
        bad_specs[0].chromosome, bad_specs[0].path, "f" * 64
    )
    with pytest.raises(nn.NNLSRefusal, match="SHA-256 differs from the official combine"):
        _call_cl_validator(bundle, cl_chrom_specs=tuple(bad_specs))
    with pytest.raises(nn.NNLSRefusal, match="CL sources external SHA-256"):
        _call_cl_validator(bundle, cl_sources_sha256="e" * 64)
    bad_combiner = json.loads(json.dumps(bundle["status"]))
    bad_combiner["combiner_sha256"] = "f" * 64
    with pytest.raises(nn.NNLSRefusal, match="actual cl1576_combine.py"):
        _call_cl_validator(bundle, status=bad_combiner)
    bad_driver = json.loads(json.dumps(bundle["status"]))
    bad_driver["cl1576_cp_sha256"] = "f" * 64
    with pytest.raises(nn.NNLSRefusal, match="does not bind the actual cl1576_cp.py"):
        _call_cl_validator(bundle, status=bad_driver)


def test_cl_recipient_order_is_exact_and_swaps_are_rejected(monkeypatch):
    def swap_recipients(document):
        document["recipient_ids"] = list(reversed(document["recipient_ids"]))

    bundle = _synthetic_cl_bundle(
        ("C1", "C2", "C3", "C4", "C5"),
        ("L1", "L2", "L3", "L4"),
        source_status_mutator=swap_recipients,
    )
    monkeypatch.setattr(nn, "CL_IDS_SHA256", bundle["cl_ids_sha256"])
    _install_memory_files(monkeypatch, bundle["files"])
    with pytest.raises(nn.NNLSRefusal, match="recipient order"):
        _call_cl_validator(bundle)


def test_cl_source_failure_and_manifest_override_are_rejected(monkeypatch):
    def fail_first(document):
        if document["chromosome"] == "chr1A" and document["shard_id"] == "s1":
            document["status"] = "failed"

    bundle = _synthetic_cl_bundle(
        ("C1", "C2", "C3", "C4", "C5"),
        ("L1", "L2", "L3", "L4"),
        source_status_mutator=fail_first,
    )
    monkeypatch.setattr(nn, "CL_IDS_SHA256", bundle["cl_ids_sha256"])
    _install_memory_files(monkeypatch, bundle["files"])
    with pytest.raises(nn.NNLSRefusal, match="not complete"):
        _call_cl_validator(bundle)

    clean = _synthetic_cl_bundle(
        ("C1", "C2", "C3", "C4", "C5"), ("L1", "L2", "L3", "L4")
    )
    monkeypatch.setattr(nn, "CL_IDS_SHA256", clean["cl_ids_sha256"])
    tampered = dict(clean["files"])
    tampered[clean["manifest_path"]] = tampered[
        clean["manifest_path"]
    ].replace(b"chr1D\t", b"chrXD\t", 1)
    _install_memory_files(monkeypatch, tampered)
    with pytest.raises(nn.NNLSRefusal, match="manifest"):
        _call_cl_validator(clean)

    def move_first_output(document):
        if document["chromosome"] == "chr1A" and document["shard_id"] == "s1":
            document["output_dir"] = "/synthetic/cl_sources/moved"

    moved = _synthetic_cl_bundle(
        ("C1", "C2", "C3", "C4", "C5"),
        ("L1", "L2", "L3", "L4"),
        source_status_mutator=move_first_output,
    )
    monkeypatch.setattr(nn, "CL_IDS_SHA256", moved["cl_ids_sha256"])
    _install_memory_files(monkeypatch, moved["files"])
    with pytest.raises(nn.NNLSRefusal, match="status_file differs"):
        _call_cl_validator(moved)


def _synthetic_cli_case():
    lr_ids = ("L1", "L2", "L3", "L4")
    cl_ids = ("C1", "C2", "C3", "C4", "C5")
    lr_counts = np.asarray(
        [
            [0.0, 3.0, 2.0, 1.0],
            [2.0, 0.0, 1.0, 3.0],
            [1.0, 2.0, 0.0, 3.0],
            [3.0, 1.0, 2.0, 0.0],
        ],
        dtype=np.float64,
    )
    lr_bundle = _synthetic_lr_bundle(lr_ids, lr_counts)
    cl_bundle = _synthetic_cl_bundle(cl_ids, lr_ids)
    network_bundle = _synthetic_network_bundle(lr_ids)
    files = {}
    files.update(lr_bundle["files"])
    files.update(cl_bundle["files"])
    network_files = {
        "/synthetic/network/summary.tsv": (
            network_bundle["summary"],
            network_bundle["summary_sha256"],
        ),
        "/synthetic/network/representative.tsv": (
            network_bundle["representative"],
            network_bundle["representative_sha256"],
        ),
        "/synthetic/network/membership.tsv.gz": (
            network_bundle["membership"],
            network_bundle["membership_sha256"],
        ),
    }
    for path, (data, _sha) in network_files.items():
        files[path] = data
    args = [
        "--sg",
        "D",
        "--lr-ids",
        lr_bundle["ids_path"],
        "--lr-ids-sha256",
        lr_bundle["ids_sha256"],
        "--lr-combined",
        lr_bundle["combined_path"],
        "--lr-combined-sha256",
        lr_bundle["combined_sha256"],
        "--lr-combine-status",
        lr_bundle["status_path"],
        "--lr-combine-status-sha256",
        lr_bundle["status_sha256"],
        "--lr-combine-plan",
        lr_bundle["plan_path"],
        "--lr-combine-plan-sha256",
        lr_bundle["plan_sha256"],
        "--network-summary",
        "/synthetic/network/summary.tsv",
        "--network-summary-sha256",
        network_bundle["summary_sha256"],
        "--network-representative",
        "/synthetic/network/representative.tsv",
        "--network-representative-sha256",
        network_bundle["representative_sha256"],
        "--network-membership",
        "/synthetic/network/membership.tsv.gz",
        "--network-membership-sha256",
        network_bundle["membership_sha256"],
        "--cl-ids",
        cl_bundle["cl_ids_path"],
        "--cl-ids-sha256",
        cl_bundle["cl_ids_sha256"],
        "--cl-combine-status",
        cl_bundle["status_path"],
        "--cl-combine-status-sha256",
        cl_bundle["status_sha256"],
        "--cl-manifest",
        cl_bundle["manifest_path"],
        "--cl-manifest-sha256",
        cl_bundle["manifest_sha256"],
        "--cl-sources",
        cl_bundle["sources_path"],
        "--cl-sources-sha256",
        cl_bundle["sources_sha256"],
    ]
    for spec in lr_bundle["chrom_specs"]:
        args.extend(
            ["--lr-chrom", f"{spec.chromosome}={spec.path}={spec.sha256}"]
        )
    for spec in cl_bundle["specs"]:
        args.extend(
            ["--cl-chrom", f"{spec.chromosome}={spec.path}={spec.sha256}"]
        )
    return args, files, cl_bundle, network_bundle


def test_simulated_cl_cli_in_memory_success_and_failures(monkeypatch, capsys):
    args, files, cl_bundle, _network = _synthetic_cli_case()
    _patch_small_cl_constants(monkeypatch, cl_bundle)
    _install_memory_files(monkeypatch, files)
    monkeypatch.setattr(nn, "_assert_real_file", lambda path, label: Path(path))
    assert nn.main(args) == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["cl_loaded"] is True
    assert payload["target_counts"] == {"LR": 4, "CL": 5}
    assert payload["validation"]["cl_combine"]["source_status_files"] == 63
    assert payload["validation"]["cl_combine"]["recipient_block_sizes"] == [2, 2, 1]
    assert payload["outputs"] == []

    bad_sha_args = list(args)
    index = bad_sha_args.index("--cl-combine-status-sha256")
    bad_sha_args[index + 1] = "f" * 64
    assert nn.main(bad_sha_args) == 2
    assert "CL combine status SHA-256 mismatch" in capsys.readouterr().err

    for option in (
        "--cl-ids",
        "--cl-ids-sha256",
        "--cl-combine-status",
        "--cl-combine-status-sha256",
        "--cl-manifest",
        "--cl-manifest-sha256",
        "--cl-sources",
        "--cl-sources-sha256",
    ):
        missing_args = list(args)
        index = missing_args.index(option)
        del missing_args[index : index + 2]
        assert nn.main(missing_args) == 2
        assert f"CL mode requires {option}" in capsys.readouterr().err

    lr_only_args = list(args)
    lr_only_args.insert(0, "--lr-only")
    assert nn.main(lr_only_args) == 2
    assert "forbids all CL arguments" in capsys.readouterr().err

    execute_args = list(args)
    execute_args.append("--execute")
    assert nn.main(execute_args) == 2
    assert "--execute and --output-dir" in capsys.readouterr().err
    assert not Path("/synthetic/output").exists()

    memory = {}
    def fake_create_output_dir(output_dir):
        assert str(output_dir) == "/synthetic/cli_out"
        return _MemoryOutputDirectory(memory)

    monkeypatch.setattr(nn, "_create_new_output_dir", fake_create_output_dir)
    execute_args = list(args) + [
        "--execute",
        "--output-dir",
        "/synthetic/cli_out",
    ]
    assert nn.main(execute_args) == 0
    execute_payload = json.loads(capsys.readouterr().out)
    assert execute_payload["status"] == "written_read_only_inputs"
    assert len(execute_payload["outputs"]) == 18
    assert len(memory) == 18
    assert "SHA256SUMS" in execute_payload["outputs"][-1]["path"]
    assert not Path("/synthetic/cli_out").exists()


def test_source_status_documents_bind_hashes_and_exact_coverage():
    plan, documents = _synthetic_source_documents()
    checks = nn.validate_source_status_documents(
        plan, "D", documents, n_individuals=4
    )
    assert checks["source_status_files"] == 7
    assert checks["source_shards"] == 7
    assert checks["chromosomes"] == 7
    assert checks["recipient_range"] == [1, 4]

    missing = dict(documents)
    missing.pop(next(iter(missing)))
    with pytest.raises(nn.NNLSRefusal, match="missing source status"):
        nn.validate_source_status_documents(
            plan, "D", missing, n_individuals=4
        )
    bad_sha = dict(documents)
    first_path = next(iter(bad_sha))
    bad_sha[first_path] = (bad_sha[first_path][0], "f" * 64)
    with pytest.raises(nn.NNLSRefusal, match="SHA-256 mismatch"):
        nn.validate_source_status_documents(
            plan, "D", bad_sha, n_individuals=4
        )
    bad_output = dict(documents)
    document, actual_sha = bad_output[first_path]
    changed = dict(document)
    changed["output_sha256"] = dict(document["output_sha256"])
    changed["output_sha256"]["cp.chunkcounts.out"] = "e" * 64
    bad_output[first_path] = (changed, actual_sha)
    with pytest.raises(nn.NNLSRefusal, match="hash differs"):
        nn.validate_source_status_documents(
            plan, "D", bad_output, n_individuals=4
        )


def test_official_d_combine_status_and_plan_read_only():
    run_name = "D__48__f8479c19a784__20261221T194333"
    status_path = OFFICIAL_ROOT / "cp_combine_v1" / "runs" / run_name / "status.json"
    plan_path = OFFICIAL_ROOT / "cp_combine_v1" / "plans" / run_name / "plan.json"
    if not status_path.exists() or not plan_path.exists():
        pytest.skip("official D combine status/plan are unavailable")
    status = json.loads(status_path.read_bytes())
    plan = json.loads(plan_path.read_bytes())
    plan_sha = hashlib.sha256(plan_path.read_bytes()).hexdigest()
    specs = []
    for merge in plan["subgenomes"]["D"]["merge"]:
        specs.append(
            nn.ChromSpec(
                merge["chromosome"],
                Path(merge["files"]["chunkcounts.out"]),
                "0" * 64,
            )
        )
    combined = plan["subgenomes"]["D"]["combine"]["outputs"]["chunkcounts.out"]
    checks = nn.validate_combine_status_and_plan(
        status,
        plan,
        sg="D",
        plan_path=str(plan_path),
        plan_sha256=plan_sha,
        lr_chrom_specs=specs,
        lr_combined_path=combined,
    )
    assert checks["c_factor"] == pytest.approx(0.0366707749)
    assert checks["target_chromosomes"] == list(nn._chromosomes("D"))
    assert set(checks["merge_paths"]) == set(nn._chromosomes("D"))
