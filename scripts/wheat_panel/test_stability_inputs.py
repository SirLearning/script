import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import pytest

import stability_inputs as si


def marker(pos, ref="A", alt="G", ident=None, chrom="chr1"):
    return si.Marker(chrom, pos, ident or f"m{pos}", ref, alt)


def write_tsv(path, header, rows):
    path.write_text("\t".join(header) + "\n" + "\n".join("\t".join(map(str, r)) for r in rows) + "\n")


def make_rec(markers, rate=1e-8):
    positions = tuple(m.pos for m in markers)
    rates = tuple([rate] * (len(positions) - 1) + [0.0])
    cm = {}
    value = 0.0
    for i, pos in enumerate(positions):
        cm[pos] = value
        if i + 1 < len(positions):
            value += rates[i] * (positions[i + 1] - pos) * 100.0
    return si.RecMap(positions, rates, cm)


def test_marker_intersection_requires_exact_chr_pos_ref_alt():
    a = [marker(100, "A", "G"), marker(200, "C", "T"), marker(300, "A", "C", chrom="chr2")]
    b = [marker(100, "A", "G", ident="other"), marker(200, "C", "A"), marker(300, "A", "C", chrom="chr2")]
    common, id_mismatches = si.marker_intersection(a, b)
    assert [m.pos for m in common] == [100, 300]
    assert id_mismatches == 1


def test_one_based_odd_even():
    markers = [marker(p) for p in (1, 2, 3, 4, 5)]
    splits = si.split_one_based_odd_even(markers)
    assert [m.pos for m in splits["odd"]] == [1, 3, 5]
    assert [m.pos for m in splits["even"]] == [2, 4]
    assert len(splits["full"]) == 5


def test_phase_parser_and_value_consistency(tmp_path):
    positions = [100, 200, 300]
    a = tmp_path / "a.phase"
    b = tmp_path / "b.phase"
    a.write_text("2\n3\nP " + " ".join(map(str, positions)) + "\n000\n111\n")
    b.write_text("2\n3\nP " + " ".join(map(str, positions)) + "\n010\n111\n")
    pa, pb = si.read_phase(a), si.read_phase(b)
    assert pa.n_ind == 2 and pa.positions == (100, 200, 300)
    result = si.phase_consistency(pa, pb, ["s1", "s2"], ["s1", "s2"], [marker(100), marker(200), marker(300)])
    assert result.compared_values == 6
    assert result.mismatches == 1
    assert result.mismatches_by_id == {"s1": 1}


def test_phase_accepts_frozen_missing_code_9(tmp_path):
    path = tmp_path / "m.phase"
    path.write_text("1\n3\nP 100 200 300\n019\n")
    phase = si.read_phase(path)
    assert phase.haplotypes == ("019",)


def test_rec_integration_and_spacing_gate():
    markers = [marker(i * 100_000) for i in range(100)]
    gate = si.gate_metrics(markers, make_rec(markers))
    assert gate.n == 100
    assert gate.site_gate and gate.spacing_gate and gate.step_fraction_gate and gate.gate
    assert gate.span_cm == pytest.approx(9.9)
    assert gate.max_step_cm == pytest.approx(0.1)

    gapped = markers[:-1] + [marker(15_000_000)]
    failed_gap = si.gate_metrics(gapped, make_rec(gapped))
    assert failed_gap.site_gate
    assert not failed_gap.gap_gate
    assert not failed_gap.spacing_gate
    assert not failed_gap.gate


def test_step_gate_fails_above_two_cm():
    markers = [marker(i * 100_000) for i in range(100)]
    high_rate = make_rec(markers, rate=2.5e-7)
    gate = si.gate_metrics(markers, high_rate)
    assert gate.site_gate
    assert not gate.step_gate
    assert not gate.spacing_gate
    assert not gate.gate


def test_read_rec_and_donor_roles(tmp_path):
    rec = tmp_path / "x.rec"
    rec.write_text("start.pos\trecom.rate.perbp\n0\t1e-8\n100\t2e-8\n200\t0\n")
    map_ = si.read_rec(rec)
    assert map_.positions == (0, 100, 200)
    assert map_.cm_by_position[100] == pytest.approx(1e-4)
    assert map_.cm_by_position[200] == pytest.approx(3e-4)

    donors = tmp_path / "x.donors"
    donors.write_text("s1\tD\ns2\tD\ns3\tR\n")
    roles = si.read_donor_file(donors)
    assert roles == {"D": ["s1", "s2"], "R": ["s3"]}
    assert si.read_donor_rows(donors) == [("s1", "D"), ("s2", "D"), ("s3", "R")]


def test_read_ids_requires_strict_three_columns(tmp_path):
    path = tmp_path / "x.ids"
    path.write_text("s1\ts1\t1\ns2\ts2\t1\n")
    assert si.read_ids(path) == ["s1", "s2"]
    for text in (
        "s1\ts1\n",
        "s1\ts1\t1\textra\n",
        "s1\ts1\t0\n",
        "s1\ts2\t1\n",
        "\n",
    ):
        path.write_text(text)
        with pytest.raises(ValueError):
            si.read_ids(path)


@pytest.mark.parametrize(
    "text",
    [
        "chrom\tpos\tid\tref\talt\nchr1\t200\tm200\tA\tG\nchr1\t100\tm100\tA\tG\n",
        "chrom\tpos\tid\tref\talt\nchr1\t100\tm100\tA\tG\nchr2\t200\tm200\tA\tG\n",
    ],
)
def test_marker_reader_requires_strict_order_and_single_chrom(tmp_path, text):
    path = tmp_path / "x.markers.tsv"
    path.write_text(text)
    with pytest.raises(ValueError):
        si.read_marker_tsv(path)


def test_phase_reader_requires_strictly_increasing_positions(tmp_path):
    path = tmp_path / "x.phase"
    path.write_text("1\n3\nP 100 300 200\n000\n")
    with pytest.raises(ValueError, match="strictly increasing"):
        si.read_phase(path)


def test_rec_reader_requires_final_zero_rate(tmp_path):
    path = tmp_path / "x.rec"
    path.write_text("start.pos\trecom.rate.perbp\n100\t1e-8\n200\t1e-9\n")
    with pytest.raises(ValueError, match="final"):
        si.read_rec(path)


def test_window_alignment_checks_rec_marker_phase_order_chrom_and_bounds():
    markers = [marker(100), marker(200)]
    phase = si.Phase(1, (100, 200), ("01",))
    rec = si.RecMap((100, 200), (1e-8, 0.0), {100: 0.0, 200: 1e-4})
    si.validate_window_alignment(
        markers, phase, rec, ["s1"],
        label="test", chrom="chr1", start_bp=50, end_bp=300,
    )
    with pytest.raises(ValueError, match="order"):
        si.validate_window_alignment(
            markers, phase,
            si.RecMap((100, 250), (1e-8, 0.0), {100: 0.0, 250: 1e-4}),
            ["s1"], label="test", chrom="chr1", start_bp=50, end_bp=300,
        )
    with pytest.raises(ValueError, match="chromosome"):
        si.validate_window_alignment(
            [marker(100, chrom="chr2"), marker(200, chrom="chr2")],
            phase, rec, ["s1"],
            label="test", chrom="chr1", start_bp=50, end_bp=300,
        )
    with pytest.raises(ValueError, match="window"):
        si.validate_window_alignment(
            [marker(100), marker(400)], phase, rec, ["s1"],
            label="test", chrom="chr1", start_bp=50, end_bp=300,
        )
    with pytest.raises(ValueError, match="final"):
        si.validate_window_alignment(
            markers, phase,
            si.RecMap((100, 200), (1e-8, 1e-9), {100: 0.0, 200: 1e-4}),
            ["s1"], label="test", chrom="chr1", start_bp=50, end_bp=300,
        )


def test_phase_codes_require_complete_binary_donors_and_allow_missing_recipient():
    phase = si.Phase(2, (100, 200, 300), ("010", "019"))
    si.validate_phase_codes(phase, ["d1", "r1"], {"d1"}, {"r1"})
    with pytest.raises(ValueError, match="donor"):
        si.validate_phase_codes(
            si.Phase(2, (100, 200, 300), ("090", "019")),
            ["d1", "r1"], {"d1"}, {"r1"},
        )


def test_phase_identity_fails_closed_on_common_id_or_value_mismatch():
    positions = (100, 200, 300)
    pa = si.Phase(2, positions, ("000", "111"))
    pb = si.Phase(2, positions, ("010", "111"))
    markers = [marker(100), marker(200), marker(300)]
    with pytest.raises(ValueError, match="phase mismatch"):
        si.require_phase_identity(
            pa, pb, ["s1", "s2"], ["s1", "s2"], markers, {"s1", "s2"}
        )
    with pytest.raises(ValueError, match="common IDs"):
        si.require_phase_identity(
            pa, pa, ["s1", "s2"], ["s1", "s2"], markers, {"s1", "s2", "s3"}
        )


def test_panel_id_order_uses_manifest_roles_and_can_differ_between_panels():
    training = ["d1", "d2", "r1", "r2"]
    lr24 = si.expected_panel_id_order(training, ["d1", "d2"], ["r1", "r2"])
    lr23 = si.expected_panel_id_order(training, ["d2"], ["r1", "r2"])
    assert lr24 == ["d1", "d2", "r1", "r2"]
    assert lr23 == ["d2", "r1", "r2"]
    assert lr23 != lr24


def test_role_rows_must_match_ids_and_manifest_panel_order():
    training = ["d1", "d2", "r1", "r2"]
    rows = [("d2", "D"), ("r1", "R"), ("r2", "R")]
    roles = si.validate_role_rows(["d2", "r1", "r2"], rows, training)
    assert roles == {"D": ["d2"], "R": ["r1", "r2"]}
    with pytest.raises(ValueError):
        si.validate_role_rows(["d2", "r2", "r1"], rows, training)


def test_cm_integration_skips_uneven_rate_intermediate_markers(tmp_path):
    path = tmp_path / "uneven.rec"
    path.write_text(
        "start.pos\trecom.rate.perbp\n"
        "100\t1e-8\n200\t5e-8\n350\t2e-8\n500\t0\n"
    )
    rec = si.read_rec(path)
    assert rec.cm_by_position[100] == pytest.approx(0.0)
    assert rec.cm_by_position[350] == pytest.approx(8.5e-4)
    assert rec.cm_by_position[500] == pytest.approx(1.15e-3)
    # Markers skip the intermediate 200 site.  The span must integrate every
    # intervening rate, not extrapolate from the rate at the first marker.
    gate = si.gate_metrics([marker(100), marker(350), marker(500)], rec)
    assert gate.span_cm == pytest.approx(1.15e-3)
    assert abs(gate.span_cm - 4e-4) > 1e-4


def test_write_outputs_only_in_verified_new_audit_child(tmp_path):
    run = tmp_path / "56run"
    run.mkdir()
    prior = run / "audit_v2"
    prior.mkdir()
    with pytest.raises(ValueError):
        si.write_outputs([], {"a": 1}, prior, run_dir=run)
    wrong = run / "not_audit_v3"
    wrong.mkdir()
    with pytest.raises(ValueError):
        si.write_outputs([], {"a": 1}, wrong, run_dir=run)
    audit = run / si.AUDIT_SUBDIR
    tsv_path, summary_path = si.write_outputs([], {"a": 1}, audit, run_dir=run)
    assert audit.is_dir()
    assert tsv_path.is_file() and summary_path.is_file()
    with pytest.raises(FileExistsError):
        si.write_outputs([], {"a": 2}, audit, run_dir=run)


def test_write_outputs_rejects_symlinked_audit_child(tmp_path):
    run = tmp_path / "56run"
    run.mkdir()
    outside = tmp_path / "outside"
    outside.mkdir()
    (run / si.AUDIT_SUBDIR).symlink_to(outside, target_is_directory=True)
    with pytest.raises(ValueError):
        si.write_outputs([], {"a": 1}, run / si.AUDIT_SUBDIR, run_dir=run)


def test_removed_donor_must_be_exactly_abd_0339():
    roles_a = {"D": ["ABD_0339", "d2", "d3"], "R": ["r1"]}
    assert si.validate_removed_donor(roles_a, {"D": ["d2", "d3"], "R": ["r1"]}) == "ABD_0339"
    with pytest.raises(ValueError, match="ABD_0339"):
        si.validate_removed_donor(roles_a, {"D": ["d2"], "R": ["r1"]})
    with pytest.raises(ValueError, match="ABD_0339"):
        si.validate_removed_donor(
            {"D": ["ABD_0338", "d2"], "R": ["r1"]},
            {"D": ["d2"], "R": ["r1"]},
        )


def _failure_summary():
    return {
        "failures": [
            {
                "window": "chr1A",
                "density": "full",
                "lr24_gate": False,
                "lr23_gate": True,
            }
        ],
        "common_marker_total": 0,
        "gate_counts": {},
        "phase": {},
        "same_start_rate_diagnostic": {"by_density": {}},
        "no_cp_invoked": True,
    }


def test_main_gate_failures_write_diagnostic_and_exit_nonzero(
    tmp_path, monkeypatch, capsys
):
    summary = _failure_summary()
    writes = []

    monkeypatch.setattr(si, "build_audit", lambda manifest: ([], summary))

    def fake_write_outputs(rows, summary_arg, outdir, **kwargs):
        writes.append((rows, summary_arg, Path(outdir)))
        return tmp_path / "inputs_audit.tsv", tmp_path / "inputs_summary.json"

    monkeypatch.setattr(si, "write_outputs", fake_write_outputs)
    code = si.main(["--outdir", str(tmp_path / "audit_v3")])
    captured = capsys.readouterr()
    assert code == si.GATE_FAILURE_EXIT_CODE
    assert code != 0
    assert writes and writes[0][2] == tmp_path / "audit_v3"
    diagnostic = json.loads(captured.err)
    assert diagnostic["status"] == "GATE_FAILURES_PRESENT"
    assert diagnostic["failures"] == summary["failures"]


def test_main_check_only_gate_failures_exit_nonzero(monkeypatch, capsys):
    summary = _failure_summary()
    monkeypatch.setattr(si, "build_audit", lambda manifest: ([], summary))
    code = si.main(["--check-only"])
    captured = capsys.readouterr()
    assert code == si.GATE_FAILURE_EXIT_CODE
    assert code != 0
    assert json.loads(captured.err)["status"] == "GATE_FAILURES_PRESENT"
